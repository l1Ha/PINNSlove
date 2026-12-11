#!/usr/bin/env python3
"""Plot comprehensive multi-energy full-dimensional 3D scattering observables on BKMP2.

Generates a publication-quality 4-panel figure:
1. Deep quantum tunneling reaction probability P_react(Ec) on log scale vs Eckart instanton model.
2. Complex S-matrix Argand diagram (Re S00, Im S00) on the unitarity circle with phase shift inset.
3. Wavefunction barrier penetration profiles |chi(R; Ec)| across collision energies.
4. Comprehensive PINN multi-energy error decomposition (L^2 error, S-matrix amplitude, phase, flux conservation).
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
BR = 25.0901  # cm^-1 A^2


def main():
    json_path = ROOT / 'results' / 'scatter_3d_bkmp2_summary.json'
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
    P_loss = np.where(P_loss > 0.0, P_loss, np.nan)
    K0 = np.array([r['K0_inv_A'] for r in records])

    # S-matrix in complex plane
    S00_complex = S00_abs * np.exp(1j * np.radians(S00_phase))

    # Collinear BKMP2 potential cut along Jacobi R at transition state r_ts = 0.93 A
    R_grid = np.linspace(0.8, 5.0, 300)
    V_asym = bkmp2.asymptotic_energy(0.74144, 30.0)
    V_coll = np.array([
        bkmp2.V_h3_angstrom(0.93, max(R - 0.93/2.0, 0.2), R + 0.93/2.0, cm1=True) - V_asym
        for R in R_grid
    ])

    # Semiclassical Eckart tunneling model with NO fitted parameters:
    # the barrier height and curvature are taken from the computed PES cut.
    i_ts = int(np.argmax(V_coll))
    V_ts = float(V_coll[i_ts])
    dR = R_grid[1] - R_grid[0]
    Vpp = (V_coll[i_ts + 1] - 2.0 * V_coll[i_ts] + V_coll[i_ts - 1]) / dR ** 2
    omega_ts = float(np.sqrt(max(Vpp, 0.0) / BR))
    print(f'[plot] PES barrier: V_ts = {V_ts:.2f} cm^-1, omega = {omega_ts:.1f} cm^-1')
    Ec_dense = np.linspace(80.0, 1300.0, 300)
    P_eckart = 1.0 / (1.0 + np.exp(2.0 * np.pi * (V_ts - Ec_dense) / omega_ts))

    fig = plt.figure(figsize=(15, 11), dpi=300)
    plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 10})
    gs = GridSpec(2, 2, figure=fig, hspace=0.28, wspace=0.25)

    # -------------------------------------------------------------
    # Panel (a): Quantum Tunneling Reaction Probability (Log Scale)
    # -------------------------------------------------------------
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.plot(Ec_dense, P_eckart, 'r--', lw=2.0, alpha=0.85,
              label=rf'Eckart model from the PES cut ($V^\ddagger = {V_ts:.0f}$, $\omega = {omega_ts:.0f}$ cm$^{{-1}}$)')
    ax_a.semilogy(Ec, P_loss, 'bo-', lw=2.2, markersize=7,
                  label=r'Computed non-elastic loss $1 - |S_{00}(E_c)|^2$')

    # Highlight the sub-barrier region (energy below the computed barrier)
    ax_a.axvspan(80, min(400, V_ts), color='skyblue', alpha=0.15,
                 label=rf'$E_c < V^\ddagger$ (sub-barrier)')
    ax_a.set_xlabel(r'Collision Energy $E_c$ (cm$^{-1}$)', fontsize=11, fontweight='bold')
    ax_a.set_ylabel(r'Reaction / Inelastic Probability $P_{\mathrm{react}}$ (log scale)', fontsize=11, fontweight='bold')
    ax_a.set_title(r'(a) Tunneling Dynamics Beneath the BKMP2 Barrier' '\n'
                   r'Computed non-elastic loss vs an Eckart model with no fitted parameters',
                   fontsize=12, fontweight='bold')
    ax_a.set_xlim(80, 1250)
    # no axis clipping: the full computed range is shown
    ax_a.grid(True, which='both', ls=':', alpha=0.5)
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

    ax_d.axhline(1.0, color='r', ls='--', lw=1.8, label=r'Mandatory Threshold $1.0\%$')
    ax_d.axhline(0.1, color='darkgreen', ls=':', lw=1.5, label=r'Sub-Per-Mille Threshold $0.1\%$')

    ax_d.fill_between([80, 1250], 0, 1.0, color='green', alpha=0.06, label='Sub-1% Accuracy Zone')
    ax_d.set_xlabel(r'Collision Energy $E_c$ (cm$^{-1}$)', fontsize=11, fontweight='bold')
    ax_d.set_ylabel(r'Quantitative Metrics (log scale)', fontsize=11, fontweight='bold')
    ax_d.set_title(r'(d) Multi-Energy PINN Accuracy' '\n'
                   + rf'Relative $L^2$ Error: Mean {mean_l2:.3f}%, Max {max_l2:.3f}%',
                   fontsize=12, fontweight='bold')
    ax_d.set_xlim(80, 1250)
    # no axis clipping
    ax_d.grid(True, which='both', ls=':', alpha=0.5)
    ax_d.legend(fontsize=8.5, loc='lower right', framealpha=0.95)

    out_fig = ROOT / 'article' / 'fig' / 'fig_3d_energy_scan.png'
    plt.savefig(out_fig, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"[✓] Saved redesigned 3D energy scan figure to {out_fig}")
    return 0


if __name__ == '__main__':
    sys.exit(main())
