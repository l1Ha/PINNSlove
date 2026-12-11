"""Wavefunction-level reference from the Johnson propagation: validation of
the coefficient-recurrence reconstruction (theory section 16).

For each collision energy the stabilized fundamental is propagated with the
QR step and its per-sector triangular factors stored; the physical
coefficients are then carried backward (z_k = Rup_k^{-1} z_{k+1}) to give
u(R) and u'(R) pointwise -- no actual-unit fundamental matrix, no particular
solution, no two-side matching.

Acceptance evidence recorded (all recomputable from this script):
  1. singular triangular solves (must be 0) and rescale events;
  2. far-field fit at R in [8, 11] with the continuous wavenumber: incoming
     amplitudes a_j (a_0 = 1) and outgoing b_j vs the Johnson S column;
  3. Wronskian/flux invariant  C(R) = sum_j Im(u_j^* u_j')  (constant for
     any solution of the real-symmetric W);
  4. channel sets without closed channels (n_ch = 1, 3, 5) pointwise
     cross-check against an INDEPENDENT integrator (scipy solve_ivp,
     DOP853, rtol 1e-13) with an n_sub = 4/8/16 ladder showing the residual
     difference is the second-order sector discretisation;
  5. n_sub = 4 vs 8 pointwise convergence of the reconstructed interior wave;
  6. closed-channel suppression at R_hi vs the physical e^{-kappa(R_hi-R_lo)};
  7. residual profile (u'' - W u) of the reconstructed wave on the well region.

The sector map itself is pinned by regression Level 1c (exact constant-W
propagator).  The missing dt in W^{-1/2} sinh(S) was a real defect in the
first Johnson commit and is documented in theory section 16.1.

Output: results/wave_reconstruction.json + results/_wave_reconstruction.npz
"""

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from src.potentials import WaterPES
from src.conventional.logderivative_2d import Johnson2D

ROOT = Path(__file__).resolve().parents[2]
E_LIST = [120.0, 200.0, 500.0]
WIN = (8.0, 11.0)
R_LO = 0.3        # converged inner cutoff (section 16.2)
N_QUAD = 192


def _W(pes, E_tot, Rg, n_ch, j, B_rot):
    """W(R) = (H_ch(R) - E_tot)/B_R on the given radius array."""
    from src.conventional.legendre_cc_2d import legendre_potential_matrix
    Vm = legendre_potential_matrix(pes, Rg, n_ch)
    C = pes.BR / Rg ** 2 + B_rot
    rot = (C[:, None] * (j * (j + 1))[None, :])
    H = rot[:, :, None] * np.eye(n_ch)[None] \
        + Vm - pes.De * np.eye(n_ch)[None]
    return (H - E_tot * np.eye(n_ch)[None]) / pes.BR


def ivp_reference(pes, E_c, n_ch, R_eval, R_lo=R_LO, R_hi=12.0):
    """Independent high-accuracy solution: integrate the 2n fundamental
    system with DOP853 and apply the same physical asymptotic condition
    (Riccati-Bessel incoming amplitude = e_0).  Only meaningful for channel
    sets with no exponentially growing closed channels."""
    from src.conventional.logderivative_2d import asymptotic_rows

    E_tot = E_c + float(pes.V_valence(pes.re, pes.re, pes.theta_e)) + pes.De
    B_rot = pes.Br / pes.re ** 2
    j = np.arange(n_ch)
    k_ch = np.sqrt(np.maximum((E_c - B_rot * j * (j + 1)) / pes.BR, 0.0))
    kappa = np.sqrt(np.maximum((B_rot * j * (j + 1) - E_c) / pes.BR, 0.0))
    n = n_ch
    t_eval = np.unique(np.round(np.concatenate([R_eval, [R_hi]]), 12))

    def rhs(R, s):
        s = s.reshape(2 * n, n)
        W = _W(pes, E_tot, np.array([R]), n, j, B_rot)[0]
        return np.concatenate([s[n:], W @ s[:n]]).ravel()

    s0 = np.zeros((2 * n, n), dtype=complex)
    s0[n:] = np.eye(n)
    sol = solve_ivp(rhs, (t_eval[0], t_eval[-1]), s0.ravel(), t_eval=t_eval,
                    method='DOP853', rtol=1e-13, atol=1e-13)
    F = sol.y.T.reshape(len(t_eval), 2 * n, n)      # (N, 2n, n)
    alpha, beta, gamma, delta = asymptotic_rows(k_ch, kappa, R_hi, j)
    rows_a = alpha[:, None] * F[-1, :n] + beta[:, None] * F[-1, n:]
    norms = np.linalg.norm(rows_a, axis=1)
    e0 = np.zeros(n, dtype=complex)
    e0[0] = 1.0 / norms[0]
    y, *_ = np.linalg.lstsq(rows_a / norms[:, None], e0, rcond=None)
    u = F[:, :n] @ y                                 # (N, n)
    du = F[:, n:] @ y
    # return values only at the requested evaluation radii
    sel = np.searchsorted(t_eval, np.round(R_eval, 12))
    return u[sel], du[sel], sol.nfev


def flux_invariant(u, du, k_ch):
    op = k_ch > 0
    return np.sum(np.imag(np.conj(u[:, op]) * du[:, op]), axis=1)


def farfield_fit(pr, Rfit, ufit):
    """Fit u_j = a_j I_j(R) + b_j O_j(R) in the window, with (I_j, O_j) the
    EXACT centrifugal Riccati-Bessel reference (unit-amplitude incoming /
    outgoing).  a_j is the incoming, b_j the outgoing coefficient; b_j
    equals the Johnson S column when the window is coupling-free, and the
    residual fit error measures how free it actually is."""
    from src.conventional.logderivative_2d import reference_basis

    n = pr.n_ch
    m = (Rfit >= WIN[0]) & (Rfit <= WIN[1])
    w = Rfit[m]
    a = np.zeros(n, dtype=complex)
    b = np.zeros(n, dtype=complex)
    for jj in range(n):
        if pr.k_ch[jj] == 0.0:
            continue
        Iv, Ov = reference_basis(pr.k_ch[jj], jj, w)
        M = np.column_stack([Iv, Ov])
        c, *_ = np.linalg.lstsq(M, ufit[m, jj], rcond=None)
        a[jj], b[jj] = c
    return a, b


def main():
    pes = WaterPES()
    out = {'energies': [], 'note': 'theory section 16; wave-level reference'}
    npz = {}
    for E_c in E_LIST:
        t0 = time.time()
        pr = Johnson2D(pes, E_c, n_ch=12, n_R=400, n_sub=4,
                       n_quad=N_QUAD, R_lo=R_LO)
        s, P = pr.propagate(verbose=False, store_basis=True)
        Rs, u, du, info = pr.reconstruct_wave_stable(verbose=True)
        n_open = int((pr.k_ch > 0).sum())

        rec = dict(E_c=E_c, n_ch=12, n_sub=4, n_fine=len(Rs),
                   info=info, n_open=n_open,
                   sumP=float(P.sum()), box_dep=float(pr.box_dependence()),
                   S=[complex(x) for x in s[:6]],
                   P=[float(x) for x in P[:6]])

        # 2. far-field fit vs the Johnson S column.  A channel is "free" at
        #    the window start only if its centrifugal term B_R*j(j+1)/R^2 is
        #    negligible against its own kinetic energy (near-threshold
        #    channels still feel the 1/R^2 barrier at R~8 and are reported
        #    separately, never silently dropped).
        pick = np.linspace(0, len(Rs) - 1, pr.n_R).round().astype(int)
        a, b = farfield_fit(pr, Rs[pick], u[pick])
        jj = pr.j * (pr.j + 1)
        kk2 = (E_c - pr.B_rot * jj) / pes.BR
        free = (kk2 > 0) & (jj / WIN[0] ** 2 <= 1e-2 * kk2)
        op = pr.k_ch > 0
        per_ch = np.abs(b[:n_open] - s[:n_open])
        rec['fit_a'] = [complex(x) for x in a[:6]]
        rec['fit_b'] = [complex(x) for x in b[:6]]
        rec['free_channels'] = [int(x) for x in np.where(free)[0]]
        rec['n_free'] = int(free.sum())
        rec['fit_incoming_err'] = float(
            np.max(np.abs(a[:n_open] - (np.arange(n_open) == 0).astype(float))))
        rec['fit_S_err'] = float(np.max(per_ch))
        rec['fit_S_err_free'] = float(
            np.max(np.abs(b[free & op] - s[free & op])) if (free & op).any()
            else float('nan'))
        rec['fit_S_err_per_channel'] = [float(x) for x in per_ch]

        # 3. flux invariant along the whole grid (ALL channels: the invariant
        #    sum_j Im(u_j^* u_j') is constant for any solution, closed columns
        #    contribute exactly zero)
        C_R = np.sum(np.imag(np.conj(u) * du), axis=1)
        rec['flux_abs_max'] = float(np.max(np.abs(C_R)))
        rec['flux_dev'] = float(np.max(np.abs(C_R - C_R[-1])))
        rec['flux_far_end'] = complex(C_R[-1])
        rec['flux_open_end'] = complex(flux_invariant(u, du, pr.k_ch)[-1])

        # 5. n_sub = 4 vs 8 pointwise convergence (coarse nodes)
        pr8 = Johnson2D(pes, E_c, n_ch=12, n_R=400, n_sub=8,
                        n_quad=N_QUAD, R_lo=R_LO)
        pr8.propagate(verbose=False, store_basis=True)
        Rs8, u8, du8, info8 = pr8.reconstruct_wave_stable(verbose=False)
        idx8 = np.searchsorted(Rs8, Rs[pick])
        idx8 = np.clip(idx8, 0, len(Rs8) - 1)
        op = pr.k_ch > 0
        d8 = np.max(np.abs(u8[idx8][:, op] - u[pick][:, op]))
        sc = np.max(np.abs(u[pick][:, op]))
        rec['nsub_conv'] = dict(max_abs=float(d8),
                                rel=float(d8 / sc),
                                info8=info8)

        # 6. closed-channel suppression at R_hi
        open_ch = np.where(op)[0]
        clos = np.where(~op)[0]
        u0rm = np.max(np.abs(u[pick][:, open_ch]))
        rec['closed'] = dict(
            max_at_Rhi=[float(x) for x in np.abs(u[pick][-1, clos])],
            kappa=[float(x) for x in pr.kappa[clos]],
            ratio_to_open=float(np.max(np.abs(u[pick][-1, clos])) / u0rm),
            expected_e_minus_kappa_L=float(
                np.exp(-np.min(pr.kappa[clos]) * (pr.R[-1] - pr.R[0]))))

        # 7. residual profile on the well region R in [1, 5]
        dt = Rs[1] - Rs[0]
        Wf = pr.W_fine
        r = np.zeros(len(Rs), dtype=float)
        rr = np.zeros(len(Rs), dtype=float)
        for i in range(1, len(Rs) - 1):
            res = (u[i + 1] - 2 * u[i] + u[i - 1]) / dt ** 2 - Wf[i] @ u[i]
            r[i] = np.max(np.abs(res))
            rr[i] = max(np.max(np.abs(Wf[i] @ u[i])), 1e-30)
        well = (Rs >= 1.0) & (Rs <= 5.0)
        with np.errstate(divide='ignore', invalid='ignore'):
            rel = np.where(r > 0, r, 0.0) / np.where(r > 0, rr, 1.0)
        rec['residual_rel_well'] = float(np.max(rel[well]))
        rec['residual_rel_out'] = float(np.max(rel[Rs >= 8.0]))

        out['energies'].append(rec)
        npz['E%d_R' % int(E_c)] = Rs[pick]
        npz['E%d_u' % int(E_c)] = u[pick]
        npz['E%d_du' % int(E_c)] = du[pick]
        print(f'E_c={E_c:4.0f}: |z|max={info["max_abs_z"]:.2e} '
              f'sing={info["n_singular"]} res={info["n_rescale"]} '
              f'sumP={P.sum():.10f} fita0={abs(a[0]):.6f} '
              f'fitS(free)={rec["fit_S_err_free"]:.2e} '
              f'free={rec["free_channels"]} per-ch='
              f'{np.round(rec["fit_S_err_per_channel"], 10)} '
              f'fluxdev={rec["flux_dev"]:.2e} nsub_rel={rec["nsub_conv"]["rel"]:.2e} '
              f'closedratio={rec["closed"]["ratio_to_open"]:.2e} '
              f'res_well={rec["residual_rel_well"]:.2e} '
              f'({time.time() - t0:.1f}s)', flush=True)

    # 4. independent-integrator cross-check, channel sets without closed
    #    channels (no exponential growth -> solve_ivp is a valid reference).
    #    A sub-step ladder shows the residual difference is the second-order
    #    sector discretisation of the propagation, NOT the reconstruction.
    ivp = {}
    Rc = np.linspace(R_LO, 12.0, 400)
    for E_c, n_ch in ((200.0, 1), (200.0, 3), (500.0, 5)):
        t0 = time.time()
        ui, dui, nfev = ivp_reference(pes, E_c, n_ch, Rc)
        ladder = {}
        for n_sub in (4, 8, 16):
            pr = Johnson2D(pes, E_c, n_ch=n_ch, n_R=400, n_sub=n_sub,
                           n_quad=N_QUAD, R_lo=R_LO)
            pr.propagate(verbose=False, store_basis=True)
            Rs, u, du, info = pr.reconstruct_wave_stable(verbose=False)
            pick = np.linspace(0, len(Rs) - 1, 400).round().astype(int)
            uu = u[pick]
            rel = float(np.max(np.abs(uu - ui)) / np.max(np.abs(ui)))
            ladder['n_sub%d' % n_sub] = dict(rel=rel, info=info,
                                             sumP=float(pr.P.sum()))
        ivp['E%d_n_ch%d' % (int(E_c), n_ch)] = dict(
            E_c=E_c, n_ch=n_ch, ladder=ladder, nfev=int(nfev),
            flux_ivp=float(np.max(np.abs(
                np.sum(np.imag(np.conj(ui) * dui), axis=1)))))
        print(f'ivp E_c={E_c} n_ch={n_ch}: rel(n_sub=4/8/16)='
              f'{ladder["n_sub4"]["rel"]:.2e}/{ladder["n_sub8"]["rel"]:.2e}/'
              f'{ladder["n_sub16"]["rel"]:.2e} ({time.time() - t0:.1f}s)',
              flush=True)
    out['ivp_crosscheck'] = ivp

    # 8. the converged channel set (n_ch=64, n_quad=128; section 16.2): this
    #    is the wave-level physical reference delivered for PINN comparisons,
    #    with the full closed-channel tower included.
    t0 = time.time()
    pr = Johnson2D(pes, 200.0, n_ch=64, n_R=400, n_sub=8, n_quad=N_QUAD,
                   R_lo=R_LO)
    s, P = pr.propagate(verbose=False, store_basis=True)
    Rs, u, du, info = pr.reconstruct_wave_stable(verbose=False)
    op = pr.k_ch > 0
    pick = np.linspace(0, len(Rs) - 1, pr.n_R).round().astype(int)
    Rf = Rs[pick]
    a_f, b_f = farfield_fit(pr, Rf, u[pick])
    C = np.sum(np.imag(np.conj(u) * du), axis=1)
    out['converged_wave'] = dict(
        E_c=200.0, n_ch=64, n_quad=N_QUAD, n_sub=8, R_lo=R_LO, info=info,
        sumP=float(P.sum()), P=[float(x) for x in P[:op.sum()]],
        fit_a0=float(abs(a_f[0])), fit_b0_err=float(abs(b_f[0] - s[0])),
        flux_dev=float(np.max(np.abs(C - C[-1]))),
        closed_ratio_at_Rhi=float(np.max(np.abs(u[pick][-1, ~op]))
                                  / np.max(np.abs(u[pick][:, op]))),
        wall_s=round(time.time() - t0, 1))
    npz['conv_R'] = Rf
    npz['conv_u'] = u[pick]
    npz['conv_du'] = du[pick]
    npz['conv_k'] = pr.k_ch
    print(f'converged set n_ch=64: sumP={P.sum():.12f} a0={abs(a_f[0]):.6f} '
          f'b0err={abs(b_f[0] - s[0]):.2e} '
          f'fluxdev={np.max(np.abs(C - C[-1])):.2e} '
          f'closedratio={out["converged_wave"]["closed_ratio_at_Rhi"]:.2e} '
          f'({out["converged_wave"]["wall_s"]}s)', flush=True)

    (ROOT / 'results').mkdir(exist_ok=True)
    json.dump(out, open(ROOT / 'results' / 'wave_reconstruction.json', 'w'),
              indent=2, default=str)
    np.savez(ROOT / 'results' / '_wave_reconstruction.npz', **npz)
    print('波函数级重构验收完成 -> results/wave_reconstruction.json', flush=True)


if __name__ == '__main__':
    main()
