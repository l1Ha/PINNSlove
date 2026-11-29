"""Cross-validation of the 2D reference + first physical observables.

Method A: DVR box reference (400x60, CAP eta*) -- the existing converged
          reference.
Method B: Legendre close-coupling (n_ch channels, exact quadrature potential
          matrix) -- independent angular discretisation of the SAME BVP.

Outputs (all recomputable, no post-hoc scaling):
  * interior L2 between A and B (validation of the DVR diagonal approximation
    and the 60-node angular resolution);
  * transition probabilities P_{0->j} = k_j|c_j|^2/K from BOTH methods
    (channel decomposition of A obtained by Legendre projection of the grid
    solution; B read off its own channel coefficients);
  * flux sum, back-reflection level, CAP-strength and grid uncertainties;
  * channel-truncation convergence (n_ch = 8/12/16 at E_c = 200).
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from numpy.polynomial.legendre import leggauss
from scipy.special import eval_legendre

from src.potentials import WaterPES
from src.conventional.legendre_cc_2d import (LegendreCC2D, legendre_norm,
                                             fit_q)
from run_scatter_2d_cap_benchmark import compare, fd

ETA_DEFAULT = {100.0: 100.0, 200.0: 100.0, 300.0: 150.0, 400.0: 150.0,
               500.0: 200.0}
N_GAMMA_REF = 60


def project_channels(chi, gamma_grid, n_ch):
    """u_j(R_i) = int phi_j(x) chi(R_i, x) dx via Gauss-Legendre quadrature
    (interpolating the grid solution onto the quadrature nodes first)."""
    from scipy.interpolate import RegularGridInterpolator
    x, w = leggauss(len(gamma_grid) + 8)
    gam_q = np.arccos(x)
    gam_s = np.sort(np.asarray(gamma_grid, float))
    order = np.argsort(gamma_grid)
    n_R = chi.shape[0]
    f = RegularGridInterpolator((np.arange(n_R), gam_s), chi[:, order],
                                bounds_error=False, fill_value=None)
    RR, GG = np.meshgrid(np.arange(n_R), gam_q, indexing='ij')
    chi_q = f(np.stack([RR.ravel(), GG.ravel()], axis=-1)).reshape(RR.shape)
    norm = legendre_norm(n_ch)
    P = norm[:, None] * eval_legendre(np.arange(n_ch)[:, None], x[None, :])
    return np.einsum('ia,ja->ij', chi_q, P * w[None, :])


def extract_P_from_grid(chi, gamma_grid, R, pes, E_c, win=(3.5, 4.8),
                        n_ch=8):
    """Channel-project + fit outgoing amplitudes for a grid solution."""
    u = project_channels(chi, gamma_grid, n_ch)
    h = R[1] - R[0]
    K = float(np.sqrt(E_c / pes.BR))
    B_rot = pes.Br / pes.re ** 2
    j = np.arange(n_ch)
    k_ch = np.sqrt(np.maximum((E_c - B_rot * j * (j + 1)) / pes.BR, 0.0))
    m = (R >= win[0]) & (R <= win[1])
    Rw = R[m]
    P = np.zeros(n_ch)
    back = np.zeros(n_ch)
    for jj in range(n_ch):
        if k_ch[jj] == 0.0:
            continue
        q = fit_q(k_ch[jj], h)
        M = np.column_stack([np.exp(-1j * q * Rw), np.exp(1j * q * Rw)])
        c, *_ = np.linalg.lstsq(M, u[m, jj], rcond=None)
        P[jj] = k_ch[jj] * abs(c[0]) ** 2 / K
        back[jj] = k_ch[jj] * abs(c[1]) ** 2 / K
    return P, back


def main():
    pes = WaterPES()
    root = Path(__file__).resolve().parents[2]
    eta_file = root / 'results' / 'server_2d' / 'scatter2d_cap_benchmark.json'
    if not eta_file.exists():
        eta_file = root / 'results' / 'scatter2d_cap_benchmark.json'
    eta_star = {}
    if eta_file.exists():
        for rec in json.load(open(eta_file))['energies']:
            eta_star[rec['E_c']] = rec['eta_star']
    out = {'energies': []}

    # channel truncation convergence at E_c = 200
    eta = float(eta_star.get(200.0, ETA_DEFAULT[200.0]))
    trunc = []
    for n_ch in (8, 12, 16):
        cc = LegendreCC2D(pes, 200.0, n_ch=n_ch, cap_eta=eta)
        u = cc.solve()
        P, back = cc.transition_probabilities()
        trunc.append(dict(n_ch=n_ch, P=[float(x) for x in P[:6]],
                          sumP=float(P.sum())))
        print(f'truncation n_ch={n_ch}: sumP={P.sum():.4f} '
              f'P[:4]={np.round(P[:4], 4)}', flush=True)
    out['truncation_Ec200'] = trunc

    for E_c in (100.0, 200.0, 300.0, 400.0, 500.0):
        eta = float(eta_star.get(E_c, ETA_DEFAULT[E_c]))
        t0 = time.time()
        chi_ref, R, g, K, E_tot = fd(pes, E_c, 400, N_GAMMA_REF, eta)
        chi_lo, R2, g2, *_ = fd(pes, E_c, 250, 50, eta)
        ref_unc = compare(chi_ref, R, g, chi_lo, R2, g2)
        # Method B
        cc = LegendreCC2D(pes, E_c, n_ch=12, n_R=400, cap_eta=eta)
        u = cc.solve()
        chi_B = cc.reconstruct(g)
        l2_AB = compare(chi_B, R, g, chi_ref, R, g, 4.9)
        # CAP-strength sensitivity of B
        cc2 = LegendreCC2D(pes, E_c, n_ch=12, n_R=400, cap_eta=eta / 2.0)
        chi_B2 = cc2.solve()
        l2_eta = compare(cc2.reconstruct(g), R, g, chi_B, R, g, 4.9)
        # observables
        P_A, back_A = extract_P_from_grid(chi_ref, g, R, pes, E_c)
        P_B, back_B = cc.transition_probabilities()
        # grid uncertainty of A's observables
        chi_lo_g = chi_lo
        P_A_lo, _ = extract_P_from_grid(chi_lo, g2, R2, pes, E_c)
        rec = dict(E_c=E_c, eta_star=eta, ref_unc_l2=ref_unc,
                   l2_A_vs_B=l2_AB, l2_B_eta_halved=l2_eta,
                   P_A=[float(x) for x in P_A[:6]],
                   P_B=[float(x) for x in P_B[:6]],
                   P_A_250x50=[float(x) for x in P_A_lo[:6]],
                   back_A=float(back_A[:6].sum()),
                   back_B=float(back_B[:6].sum()),
                   sumP_A=float(P_A.sum()), sumP_B=float(P_B.sum()),
                   wall_s=round(time.time() - t0, 1))
        out['energies'].append(rec)
        print(f'E_c={E_c:.0f}: L2(A,B)={l2_AB:.4f} ref_unc={ref_unc:.4f} '
              f'P00 A/B = {P_A[0]:.4f}/{P_B[0]:.4f}  '
              f'P01 = {P_A[1]:.4f}/{P_B[1]:.4f}  '
              f'P02 = {P_A[2]:.4f}/{P_B[2]:.4f}  '
              f'sumP A/B = {P_A.sum():.3f}/{P_B.sum():.3f} ({rec["wall_s"]}s)',
              flush=True)
        np.savez(root / 'results' / f'_scatter2d_cc_{int(E_c)}.npz',
                 R=R, gamma=g, chi_ref=chi_ref, chi_cc=chi_B)
        json.dump(out, open(root / 'results' / 'scatter2d_observables.json',
                            'w'), indent=2)
    print('可观测提取完成 -> results/scatter2d_observables.json', flush=True)


if __name__ == '__main__':
    main()
