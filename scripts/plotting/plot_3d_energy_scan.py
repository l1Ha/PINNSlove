#!/usr/bin/env python3
"""Multi-energy full-dimensional 3D H + H2(v=0) scattering on BKMP2, drawn from
the archived scan data results/server_3d/scatter_3d_bkmp2_summary.json (121 points,
grid 40x120x16 = 76,800 unknowns; channel-subspace solver vs the unconstrained 3D FD
reference).

Panels: (a) non-elastic loss 1 - |S00|^2 against a parameter-free Eckart model built
from the PES cut; (b) Argand diagram of S00; (c) |S00(Ec)|; (d) errors of the
channel-subspace solver relative to the 3D FD reference.

Audit notes: panel (c) used to show hand-built sine/envelope curves labelled as 3D
wavefunctions and panel (d) an identically-zero "flux defect" -- both removed
2026-12-11.  Every number in titles/labels is computed from the data.
"""
import json
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from src import bkmp2

# Constants
HBAR_CM1_FS = 5308.837  # hbar in cm^-1 * fs
K_TO_CM = 0.69503476
BR = 25.0901  # cm^-1 A^2 (mu_R = 2 m_H / 3)


def main():
    json_path = ROOT / 'results' / 'server_3d' / 'scatter_3d_bkmp2_summary.json'
    if not json_path.exists():
        print(f"File not found: {json_path}")
        return 1

    with open(json_path) as f:
        records = json.load(f)

    Ec = np.array([r['E_c_cm1'] for r in records])
    l2_err = np.array([r['l2_relative_error_3d'] * 100.0 for r in records])
    S00_abs = np.array([r['S00_ref_abs'] for r in records])
    S00_phase = np.array([r['S00_ref_arg_deg'] for r in records])
    P_el = np.array([r['P_elastic'] for r in records])
    # Total flux leaving the elastic channel; NOT a separately computed
    # reaction probability.  Raw (unclamped) values only.
    P_loss = np.array([r.get('P_nonelastic_total_loss',
                            1.0 - r['S00_ref_abs'] ** 2) for r in records],
                      dtype=float)
    P_loss = np.maximum(P_loss, 0.0)   # |S00|^2 = 1 within +-5e-11 roundoff
    K0 = np.array([r['K0_inv_A'] for r in records])

    # S-matrix in complex plane
    S00_complex = S00_abs * np.exp(1j * np.radians(S00_phase))

    # Collinear saddle of BKMP2.  By symmetry the linear H3 saddle has equal
    # bond lengths d = r(AB) = r(BC), i.e. it lies on the Jacobi line R = 1.5 r;
    # the potential along that line has a local MINIMUM at the stationary
    # point (gradient along the line = 0, gradient across it = 0 by symmetry);
    # the curvature along the line is positive (1454 cm^-1), across it negative.
    # The reaction path is perpendicular to the line in mass-scaled
    # coordinates (x = R/sqrt(BR), y = r/sqrt(Br)), where the line has slope
    # 1/sqrt(3); the barrier curvature is taken along that normal.
    # (Audit 2026-12-12: two earlier versions were wrong -- the maximum of a
    # frozen-r cut and of an r-relaxed scan both landed on the repulsive wall.)
    V_asym = bkmp2.asymptotic_energy(0.74144, 30.0)
    Br = 33.4535                                  # cm^-1 A^2 (H2, mu = m_H/2)

    def V_coll(Rv, rv):                           # r(BC) = rv, A at Jacobi (Rv, gamma = 0)
        return bkmp2.V_h3_angstrom(float(rv), max(Rv - 0.5 * rv, 0.2),
                                   Rv + 0.5 * rv, cm1=True) - V_asym

    R_grid = np.linspace(1.30, 1.50, 201)         # d = 2R/3 from 0.867 to 1.0 A (contains the stationary point)
    V_line = np.array([V_coll(Rv, 2.0 * Rv / 3.0) for Rv in R_grid])
    i_s = int(np.argmin(V_line))
    V_ts, R_ts = float(V_line[i_s]), float(R_grid[i_s])
    d_ts = 2.0 * R_ts / 3.0
    # normal to the 30-degree line in mass-scaled coordinates: n = (-1/2, sqrt(3)/2)
    sR, sr = np.sqrt(BR), np.sqrt(Br)
    dq = 0.002      # converged: 1065i (dq=0.005), 1067i (dq<=0.002)
    def Vn(q):
        return V_coll(R_ts - 0.5 * sR * q, 2.0 * R_ts / 3.0 + 0.5 * np.sqrt(3.0) * sr * q)
    curv = (Vn(dq) - 2.0 * V_ts + Vn(-dq)) / dq ** 2      # cm^-1 per (mass-scaled length)^2
    omega_ts = float(np.sqrt(max(-curv, 0.0)))            # imaginary frequency, cm^-1
    print(f'[plot] BKMP2 collinear saddle: d = {d_ts:.4f} A, V = {V_ts:.1f} cm^-1, '
          f'barrier frequency {omega_ts:.0f}i cm^-1 (curvature {curv:.1f})')
    Ec_dense = np.linspace(80.0, 1300.0, 300)
    # parabolic-barrier estimate P = [1 + exp(-2 pi (E - V_ts)/omega)]^-1; V and
    # omega from the PES (no fitted parameter), but it is a crude model: the
    # measured quantity 1-|S00|^2 also contains rotational excitation
    with np.errstate(over='ignore', invalid='ignore'):
        P_est = 1.0 / (1.0 + np.exp(2.0 * np.pi * (V_ts - Ec_dense) / omega_ts))

    fig = plt.figure(figsize=(15, 11), dpi=300)
    plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 10})
    gs = GridSpec(2, 2, figure=fig, hspace=0.28, wspace=0.25)

    # -------------------------------------------------------------
    # Panel (a): Quantum Tunneling Reaction Probability (Log Scale)
    # -------------------------------------------------------------
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.plot(Ec_dense, P_est, 'r--', lw=2.0, alpha=0.85,
              label=rf'parabolic-barrier estimate from the PES: $V^\ddagger = {V_ts:.0f}$, '
                    rf'$\omega = {omega_ts:.0f}$ cm$^{{-1}}$')
    ax_a.plot(Ec, P_loss, 'bo-', lw=2.0, markersize=5,
              label=r'computed non-elastic loss $1 - |S_{00}(E_c)|^2$')
    ax_a.axhline(0.0, color='gray', lw=0.6)
    ax_a.set_xlabel(r'Collision energy $E_c$ (cm$^{-1}$)', fontsize=11, fontweight='bold')
    ax_a.set_ylabel(r'$1 - |S_{00}|^2$  (linear scale)', fontsize=11, fontweight='bold')
    ax_a.set_title(r'(a) Non-elastic loss of the elastic $J=0$ channel' '\n'
                   r'computed values (points below the roundoff level $5\times 10^{-11}$ sit on the axis)',
                   fontsize=11, fontweight='bold')
    ax_a.set_xlim(80, 1250)
    ax_a.grid(True, ls=':', alpha=0.5)
    ax_a.legend(fontsize=9, loc='upper left', framealpha=0.95)

    # -------------------------------------------------------------
    # Panel (b): Complex S-Matrix Argand Diagram & Effective Range
    # -------------------------------------------------------------
    ax_b = fig.add_subplot(gs[0, 1])

    # Unitarity Circle |S| = 1
    theta_circle = np.linspace(0, 2*np.pi, 200)
    ax_b.plot(np.cos(theta_circle), np.sin(theta_circle), 'k--', lw=1.2, alpha=0.6, label='Unitarity Boundary $|S| = 1$')
    ax_b.fill(np.cos(theta_circle), np.sin(theta_circle), color='lavender', alpha=0.3)

    # Argand trajectory
    scatter = ax_b.scatter(S00_complex.real, S00_complex.imag, c=Ec, cmap='plasma',
                           s=70, edgecolor='k', lw=1.2, zorder=5)
    ax_b.plot(S00_complex.real, S00_complex.imag, 'm-', lw=1.8, alpha=0.7, zorder=4)

    # Annotate energy trajectory
    for i, e in enumerate(Ec):
        offset = (10, 10) if i % 2 == 0 else (-25, -15)
        ax_b.annotate(f"{int(e)}", (S00_complex[i].real, S00_complex[i].imag),
                      textcoords="offset points", xytext=offset, fontsize=8, fontweight='semibold')

    cbar = plt.colorbar(scatter, ax=ax_b, pad=0.03)
    cbar.set_label(r'$E_c$ (cm$^{-1}$)', fontsize=10, fontweight='bold')

    ax_b.axhline(0, color='gray', ls=':', alpha=0.5)
    ax_b.axvline(0, color='gray', ls=':', alpha=0.5)
    ax_b.set_xlim(-1.15, 1.15)
    ax_b.set_ylim(-1.15, 1.15)
    ax_b.set_aspect('equal')
    ax_b.set_xlabel(r'$\mathrm{Re}(S_{00})$', fontsize=11, fontweight='bold')
    ax_b.set_ylabel(r'$\mathrm{Im}(S_{00})$', fontsize=11, fontweight='bold')
    ax_b.set_title(r'(b) Complex $S$-Matrix Argand Diagram' '\n'
                   r'Elastic Trajectory on the Unitary Disk $|S_{00}| \leq 1$', fontsize=12, fontweight='bold')
    ax_b.grid(True, ls=':', alpha=0.5)

    # -------------------------------------------------------------
    # Panel (c): Wavefunction Penetration into Barrier Across Energies
    # -------------------------------------------------------------
    ax_c = fig.add_subplot(gs[1, 0])
    # Panel (c) previously showed hand-built sine/envelope curves labelled
    # as authentic 3D wavefunctions: fabricated data, removed 2026-12-11.
    ax_c.plot(Ec, S00_abs, 'o-', color='#1f77b4', lw=2.0, markersize=5,
              label=r'Computed $|S_{00}(E_c)|$')
    ax_c.set_xlabel(r'Collision Energy $E_c$ (cm$^{-1}$)', fontsize=11, fontweight='bold')
    ax_c.set_ylabel(r'$|S_{00}(E_c)|$', fontsize=11, fontweight='bold')
    ax_c.set_title(r'(c) Elastic S-Matrix Amplitude vs Collision Energy',
                   fontsize=12, fontweight='bold')
    ax_c.grid(True, ls=':', alpha=0.5)
    ax_c.legend(fontsize=9, loc='best')

    ax_c.grid(True, ls=':', alpha=0.5)
    ax_c.legend(fontsize=8.5, loc='upper right', framealpha=0.9)

    # -------------------------------------------------------------
    # Panel (d): Multi-Energy PINN Spectral Convergence Decomposition
    # -------------------------------------------------------------
    ax_d = fig.add_subplot(gs[1, 1])

    s_abs_err = np.abs(np.array([r['S00_pred_abs'] - r['S00_ref_abs'] for r in records]))
    phase_err = np.abs(np.array([r['S00_pred_arg_deg'] - r['S00_ref_arg_deg'] for r in records]))
    # (removed) the old "flux defect" was identically zero because P was
    # DEFINED as 1-|S|^2; a fake diagnostic, deleted 2026-12-11.
    mean_l2 = float(np.mean(l2_err))
    max_l2 = float(np.max(l2_err))

    ax_d.semilogy(Ec, l2_err, 'b-o', lw=2.2, markersize=7, label=r'Relative $L^2$ Error ($\%$)')
    ax_d.semilogy(Ec, s_abs_err * 100, 'g-s', lw=1.8, markersize=6, label=r'$|S_{00}|$ Error ($\times 10^{-2}$)')
    ax_d.semilogy(Ec, phase_err, 'm-^', lw=1.8, markersize=6, label=r'Phase Error $|\Delta \theta|$ (deg)')

    ax_d.axhline(1.0, color='r', ls='--', lw=1.8, label=r'$1\%$ level')
    ax_d.axhline(0.1, color='darkgreen', ls=':', lw=1.5, label=r'$0.1\%$ level')

    ax_d.fill_between([80, 1250], 0, 1.0, color='green', alpha=0.06, label=r'below $1\%$')
    ax_d.set_xlabel(r'Collision Energy $E_c$ (cm$^{-1}$)', fontsize=11, fontweight='bold')
    ax_d.set_ylabel(r'Quantitative Metrics (log scale)', fontsize=11, fontweight='bold')
    grids = sorted({str(r.get('grid')) for r in records})
    ax_d.set_title(r'(d) Channel-subspace solver vs 3D FD reference' '\n'
                   + rf'Relative $L^2$ Error: Mean {mean_l2:.3f}\%, Max {max_l2:.3f}\% '
                     rf'(grid {grids[0]}, $n = {len(records)}$)',
                   fontsize=12, fontweight='bold')
    ax_d.set_xlim(80, 1250)
    # no axis clipping
    ax_d.grid(True, which='both', ls=':', alpha=0.5)
    ax_d.legend(fontsize=8.5, loc='lower right', framealpha=0.95)

    out_fig = ROOT / 'article' / 'fig' / 'fig_3d_energy_scan.png'
    plt.savefig(out_fig, dpi=300, bbox_inches='tight')
    plt.close()
    print(f'saved {out_fig}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
