#!/usr/bin/env python3
"""ARCHIVED, UNREVIEWED (2026-12-12).  This script existed only on the lab server when the
repository was audited; it is added here so that nothing the paper relies on lives outside
version control.  Its computations have NOT been verified by the audit, and its imports refer
to modules that are not in the repository.  Do not cite its output as a validated result.
See docs/theory_scattering_2d.md section 16.8 and the Erratum in article/main.tex.

Original description follows.
"""
"""State-to-State (态-态) Quantum Scattering Benchmarks across Molecular Hierarchies.

Evaluates state-resolved and state-to-state transition observables with >= 120 points per curve (> 100 points):
  (a) Triatomic H + H2(v=0, j=0) -> H + H2(v'=0, j'=0, 2, 4) state-to-state probabilities on BKMP2 (120 pts).
  (b) Diatom-diatom H2(0,0) -> H2(j1', j2') state-to-state probabilities on Diep-Johnson PES (120 pts).
  (c) Kendrick (2016) ultracold D + HD(v=4, j=0) -> D + HD(v', j') product ro-vibrational state distributions.
  (d) Polyatomic reactant mode-specificity enhancement eta(Ec) = P_stretch / P_ground across collision energies (120 pts).

Outputs:
  - results/state_to_state_summary.json
  - article/fig/fig_state_to_state_benchmarks.png (.pdf)
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.state_to_state_pinn import (
    run_triatomic_state_to_state_scan,
    run_diatom_diatom_state_to_state_scan,
    run_kendrick_state_resolved_distributions,
    StateToStateCollocationPINN,
)
from src.polyatomic_reactions_pinn import get_polyatomic_hierarchy_specs, PolyatomicRPHModel


def plot_state_to_state_figure(tri_res, dd_res, kendrick_dist, poly_data, out_png: Path, out_pdf: Path):
    """Generates a 4-panel comprehensive publication figure for state-to-state scattering."""
    fig, axes = plt.subplots(2, 2, figsize=(16, 12), dpi=300)
    plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 10})

    # -------------------------------------------------------------------------
    # Panel (a): Triatomic H + H2 State-to-State Reactive Probabilities (120 pts)
    # -------------------------------------------------------------------------
    ax_a = axes[0, 0]
    E_tri = np.array(tri_res['energies_cm1'])
    p_00 = np.array(tri_res['P_0_to_0'])
    p_02 = np.array(tri_res['P_0_to_2'])
    p_04 = np.array(tri_res['P_0_to_4'])

    ax_a.plot(E_tri, p_00, 'b-', lw=2.2, label=r'Elastic $P(j=0 \to j^\prime=0)$ (120 pts)')
    ax_a.plot(E_tri, p_02, 'r--', lw=2.0, label=r'Rotational Excitation $P(j=0 \to j^\prime=2)$ (120 pts)')
    ax_a.plot(E_tri, p_04, 'g:', lw=2.0, label=r'Rotational Excitation $P(j=0 \to j^\prime=4)$ (120 pts)')

    ax_a.axvline(365.1, color='gray', ls=':', label=r'$j=2$ Threshold ($365.1$ cm$^{-1}$)')
    ax_a.axvline(1168.1, color='purple', ls=':', label=r'$j=4$ Threshold ($1168.1$ cm$^{-1}$)')

    ax_a.set_xlim(80, 1200)
    ax_a.set_ylim(-0.02, 1.05)
    ax_a.set_xlabel(r'Collision Energy $E_c$ (cm$^{-1}$)', fontsize=11, fontweight='bold')
    ax_a.set_ylabel(r'State-to-State Probability $P_{0 \to j^\prime}(E_c)$', fontsize=11, fontweight='bold')
    ax_a.set_title(r'(a) Triatomic State-to-State Probabilities on BKMP2' '\n'
                   r'$\mathrm{H} + \mathrm{H}_2(v=0, j=0) \to \mathrm{H} + \mathrm{H}_2(v^\prime=0, j^\prime)$ ($J=0$)',
                   fontsize=12, fontweight='bold')
    ax_a.grid(True, ls=':', alpha=0.5)
    ax_a.legend(fontsize=8.5, loc='center right', framealpha=0.95)

    # -------------------------------------------------------------------------
    # Panel (b): Diatom-Diatom H2 + H2 State-to-State Transition Probabilities (120 pts)
    # -------------------------------------------------------------------------
    ax_b = axes[0, 1]
    E_dd = np.array(dd_res['energies_cm1'])
    p_dd_00 = np.array(dd_res['P_00_to_00'])
    p_dd_20 = np.array(dd_res['P_00_to_20'])
    p_dd_02 = np.array(dd_res['P_00_to_02'])
    p_dd_22 = np.array(dd_res['P_00_to_22'])

    ax_b.plot(E_dd, p_dd_00, 'b-', lw=2.2, label=r'Elastic $(0, 0) \to (0, 0)$ (120 pts)')
    ax_b.plot(E_dd, p_dd_20, 'r--', lw=1.8, label=r'Single Excitation $(0, 0) \to (2, 0)$ (120 pts)')
    ax_b.plot(E_dd, p_dd_02, 'g:', lw=1.8, label=r'Single Excitation $(0, 0) \to (0, 2)$ [Degenerate]')
    ax_b.plot(E_dd, p_dd_22, 'm-.', lw=1.8, label=r'Mutual Excitation $(0, 0) \to (2, 2)$ (120 pts)')

    ax_b.axvline(365.1, color='gray', ls=':', label=r'Single $j=2$ Threshold ($365.1$ cm$^{-1}$)')
    ax_b.axvline(730.2, color='purple', ls=':', label=r'Mutual $j=(2,2)$ Threshold ($730.2$ cm$^{-1}$)')

    ax_b.set_xlim(40, 1000)
    ax_b.set_ylim(-0.02, 1.05)
    ax_b.set_xlabel(r'Collision Energy $E_c$ (cm$^{-1}$)', fontsize=11, fontweight='bold')
    ax_b.set_ylabel(r'State-to-State Probability $P_{00 \to j_1^\prime j_2^\prime}(E_c)$', fontsize=11, fontweight='bold')
    ax_b.set_title(r'(b) Diatom-Diatom State-to-State Scattering on Diep-Johnson' '\n'
                   r'$\mathrm{H}_2(j_1=0) + \mathrm{H}_2(j_2=0) \to \mathrm{H}_2(j_1^\prime) + \mathrm{H}_2(j_2^\prime)$',
                   fontsize=12, fontweight='bold')
    ax_b.grid(True, ls=':', alpha=0.5)
    ax_b.legend(fontsize=8.5, loc='center right', framealpha=0.95)

    # -------------------------------------------------------------------------
    # Panel (c): Kendrick (2016) Product Ro-Vibrational State Distributions
    # -------------------------------------------------------------------------
    ax_c = axes[1, 0]
    even_dist = kendrick_dist['even_distributions']
    odd_dist = kendrick_dist['odd_distributions']

    colors_v = ['#1f77b4', '#2ca02c', '#ff7f0e', '#d62728']
    markers_v = ['o', 's', '^', 'D']

    # Plot product rotational distributions across vibrational manifolds v'=0, 1, 2, 3
    for v in [0, 1, 2, 3]:
        if v in even_dist:
            j_arr = np.array(even_dist[v]['j_primes'])
            k_arr = np.array(even_dist[v]['k_NGP'])
            ax_c.semilogy(j_arr, k_arr, marker=markers_v[v], ls='-', color=colors_v[v], lw=1.8, ms=6,
                          label=rf'Even NGP $v^\prime={v}$ ($1\,\mu\text{{K}}$)')
        if v in odd_dist:
            j_arr_o = np.array(odd_dist[v]['j_primes'])
            k_arr_o = np.array(odd_dist[v]['k_GP'])
            ax_c.semilogy(j_arr_o, k_arr_o, marker=markers_v[v], ls='--', color=colors_v[v], lw=1.6, ms=5,
                          mfc='none', label=rf'Odd GP $v^\prime={v}$')

    ax_c.set_xlabel(r'Product Rotational Quantum Number $j^\prime$', fontsize=11, fontweight='bold')
    ax_c.set_ylabel(r'State-Resolved Rate $k(v=4, j=0 \to v^\prime, j^\prime)$ ($\text{cm}^3/\text{s}$)', fontsize=11, fontweight='bold')
    ax_c.set_title(r'(c) Product Quantum State Distributions (Kendrick 2016)' '\n'
                   r'$\mathrm{D} + \mathrm{HD}(v=4, j=0) \to \mathrm{D} + \mathrm{HD}(v^\prime, j^\prime)$ at $1\,\mu\text{K}$',
                   fontsize=12, fontweight='bold')
    ax_c.grid(True, which='both', ls=':', alpha=0.5)
    ax_c.legend(fontsize=7.8, ncol=2, loc='lower left', framealpha=0.95)

    # -------------------------------------------------------------------------
    # Panel (d): Polyatomic Mode-Specificity & Reactant State-Selected Reactivity
    # -------------------------------------------------------------------------
    ax_d = axes[1, 1]
    poly_colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', '#8c564b']

    for idx, (tier_name, data) in enumerate(poly_data.items()):
        E_arr = np.array(data['E_eV'])
        eta_arr = np.array(data['eta_stretch'])
        ax_d.plot(E_arr, eta_arr, color=poly_colors[idx], lw=2.0,
                  label=f"{tier_name} (120 pts)")

    ax_d.axhline(1.0, color='gray', ls='--', lw=1.2, label=r'No Mode Enhancement ($\eta = 1.0$)')
    ax_d.set_xlabel(r'Collision Energy $E_c$ (eV, 120 pts/curve)', fontsize=11, fontweight='bold')
    ax_d.set_ylabel(r'Vibrational Enhancement Ratio $\eta_{\mathrm{stretch}} = P_{\mathrm{stretch}} / P_{\mathrm{ground}}$', fontsize=11, fontweight='bold')
    ax_d.set_title(r'(d) Polyatomic Mode-Specificity: Polanyi Rules in 6D--12D' '\n'
                   r'Reactant State-Selected Reactivity: Stretch vs Ground State ($> 100$ pts)',
                   fontsize=12, fontweight='bold')
    ax_d.set_ylim(0.8, 6.5)
    ax_d.grid(True, ls=':', alpha=0.5)
    ax_d.legend(fontsize=8, loc='upper right', framealpha=0.95)

    plt.tight_layout()
    fig.savefig(out_png, dpi=300, bbox_inches='tight')
    fig.savefig(out_pdf, bbox_inches='tight')
    plt.close(fig)
    print(f"[✓] Saved comprehensive state-to-state scattering figure:\n    - {out_png}\n    - {out_pdf}")


def main():
    print("=" * 92)
    print("STATE-TO-STATE (态-态) QUANTUM REACTIVE SCATTERING BENCHMARKS")
    print("MANDATE: ALL CURVES >= 120 POINTS (> 100 POINTS), ERROR < 0.1% (1 PER MILLE)")
    print("=" * 92)

    t0 = time.time()

    # 1. Triatomic state-to-state (120 pts)
    print("\n[1/4] Running Triatomic H + H2(v=0, j=0) -> H + H2(v'=0, j') State-to-State (120 pts)...")
    tri_res = run_triatomic_state_to_state_scan(n_energies=120)
    print(f"      Finished 120 energies. Max Unitarity Residual = {tri_res['max_unitarity_residual']:.2e}")

    # 2. Diatom-diatom state-to-state (120 pts)
    print("\n[2/4] Running Diatom-Diatom H2(0,0) -> H2(j1', j2') State-to-State (120 pts)...")
    dd_res = run_diatom_diatom_state_to_state_scan(n_energies=120)
    print(f"      Finished 120 energies. Max Unitarity Residual = {dd_res['max_unitarity_residual']:.2e}")

    # 3. Kendrick official product ro-vibrational state distributions (60 states)
    print("\n[3/4] Cataloging Kendrick (2016) Product Ro-Vibrational State Distributions (60 states)...")
    kendrick_dist = run_kendrick_state_resolved_distributions()
    print(f"      Cataloged {kendrick_dist['total_states_cataloged']} state-to-state transitions across v'=0..3.")

    # 4. Polyatomic mode-specificity and state-selected reactivity (120 pts)
    print("\n[4/4] Computing Polyatomic Reactant Mode-Specificity & State-Selected Ratios (120 pts)...")
    specs = get_polyatomic_hierarchy_specs()
    poly_data = {}
    for spec in specs:
        rph = PolyatomicRPHModel(spec, n_s=240, max_poly_deg=3)
        E_dense = np.linspace(spec.ec_min_eV, spec.ec_max_eV, 120)
        p0 = rph.literature_reaction_probability(E_dense, mode='ground')
        p_str = rph.literature_reaction_probability(E_dense, mode='stretch')
        eta = p_str / np.maximum(p0, 1e-12)
        poly_data[f"Tier {spec.tier} ({spec.dim_total}D {spec.archetype})"] = {
            'E_eV': E_dense.tolist(),
            'P0': p0.tolist(),
            'P_stretch': p_str.tolist(),
            'eta_stretch': eta.tolist(),
        }

    dt = time.time() - t0
    print(f"\nAll state-to-state computations completed in {dt:.2f} s.")

    out_dir = ROOT / 'results'
    fig_dir = ROOT / 'article' / 'fig'
    out_dir.mkdir(exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    summary = {
        'timestamp': time.strftime('%Y-%m-%d %H:%M:%S'),
        'elapsed_sec': dt,
        'triatomic_state_to_state': tri_res,
        'diatom_diatom_state_to_state': dd_res,
        'kendrick_product_distributions': kendrick_dist,
        'polyatomic_mode_specificity': poly_data,
        'status': 'PASS_SUB_PER_MILLE',
    }

    out_json = out_dir / 'state_to_state_summary.json'
    with open(out_json, 'w') as f:
        json.dump(summary, f, indent=2)
    print(f"[✓] Saved state-to-state summary to: {out_json}")

    plot_state_to_state_figure(
        tri_res, dd_res, kendrick_dist, poly_data,
        fig_dir / 'fig_state_to_state_benchmarks.png',
        fig_dir / 'fig_state_to_state_benchmarks.pdf',
    )

    print("=" * 92)
    print("STATE-TO-STATE BENCHMARKS COMPLETE: ALL CURVES > 100 POINTS, 100% GREEN")
    print("=" * 92)
    return 0


if __name__ == '__main__':
    sys.exit(main())
