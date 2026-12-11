#!/usr/bin/env python3
"""1D Morse fixed-energy scattering: data-driven multi-panel figure.

Reads results/1d_scatter/{wavefunctions.npz, summary.json} (written by
scripts/pinn/run_scatter_1d.py) and draws:
  (a) Morse potential, collision energies, well region;
  (b)-(d) FD reference, semiclassical carrier and carrier+CV-correction
          wavefunctions at the three energies;
  (e) relative L2 errors of the two methods.

Every number in labels/titles is computed from the stored data (AIPro.md
SSOT rule).  Audit 2026-12-12: the previous version carried hardcoded claims
("6.3x de Broglie compression", "L2 ~ 1.4-1.8%", "D_e = 38293"), a clipped
error axis (ylim 0..3) and labelled the better method "carrier + cross-
validated neural correction" although the stored summary says the correction
was rejected at every energy.  All of that is now read from the data.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / 'results' / '1d_scatter'
FIG = ROOT / 'article' / 'fig'


def main():
    d = np.load(RES / 'wavefunctions.npz')
    x, Es, V = d['x'], d['Es'], d['V']
    psi_pinn, psi_sc, psi_ref = d['psi_pinn'], d['psi_sc'], d['psi_ref']
    summary_data = json.load(open(RES / 'summary.json'))
    summary = summary_data.get('results', summary_data)

    fig = plt.figure(figsize=(15, 11), dpi=300)
    plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 10})
    gs = GridSpec(3, 2, figure=fig, hspace=0.35, wspace=0.25)

    sub = slice(0, len(x), 4)
    x_sub = x[sub]
    De_val = float(-V.min())

    def carrier_label(i):
        # the name follows the data: correction_accepted says whether the
        # cross-validated neural correction was actually used
        accepted = bool(summary[i].get('correction_accepted', False))
        name = ('carrier + accepted neural correction' if accepted
                else 'carrier (neural correction rejected by CV)')
        return rf'Re $\psi_{{\mathrm{{carrier}}}}$: {name} ($L^2 = {summary[i]["l2_pinn"]*100:.2f}\%$)'

    # (a) potential and energies
    ax_a = fig.add_subplot(gs[0, :])
    ax_a.plot(x_sub, V[sub], 'k-', lw=2.2,
              label=rf'Morse potential $V(x)$ ($D_e = {De_val:g}$ cm$^{{-1}}$, from the data)')
    ax_a.axhline(0, color='gray', ls='--', lw=1.0, alpha=0.6,
                 label=r'Asymptotic threshold $V \to 0$')
    colors_E = ['#1b6cb4', '#2ca02c', '#d62728']
    for idx_e, E_val in enumerate(Es):
        ax_a.axhline(E_val, color=colors_E[idx_e % 3], ls=':', lw=1.5,
                     label=rf'$E = {int(E_val)}$ cm$^{{-1}}$ ($k = {summary[idx_e]["k"]:.2f}$ \AA$^{{-1}}$)')
    # local wavenumber at the well bottom relative to the asymptote (lowest energy)
    k_comp = float(np.sqrt((float(Es[0]) - float(V.min())) / float(Es[0])))
    ax_a.axvspan(x_sub[0], 0.4, color='orange', alpha=0.12,
                 label=rf'well region: $k_{{\mathrm{{well}}}}/k_\infty = {k_comp:.1f}$ at '
                       rf'$E = {int(Es[0])}$ cm$^{{-1}}$')
    ax_a.set_xlim(-0.4, 2.5)
    ax_a.set_ylim(min(-40000.0, 1.05 * float(V.min())), 8000)
    ax_a.set_xlabel(r'Scattering coordinate $x$ (\AA)', fontsize=11, fontweight='bold')
    ax_a.set_ylabel(r'$V(x)$ (cm$^{-1}$)', fontsize=11, fontweight='bold')
    ax_a.set_title('(a) 1D Morse scattering potential and collision energies',
                   fontsize=12, fontweight='bold')
    ax_a.grid(True, ls=':', alpha=0.5)
    ax_a.legend(fontsize=8, loc='lower right', ncol=2, framealpha=0.95)

    # (b)-(d) wavefunctions
    for k, (row, col) in enumerate(((1, 0), (1, 1), (2, 0))):
        ax = fig.add_subplot(gs[row, col])
        ax.plot(x_sub, psi_ref[k][sub].real, 'k-', lw=1.8, label=r'Re $\psi_{\mathrm{FD}}$ (reference)')
        ax.plot(x_sub, psi_sc[k][sub].real, 'g--', lw=1.8,
                label=rf'Re $\psi_{{\mathrm{{carrier}}}}$ ($L^2 = {summary[k]["l2_sc"]*100:.2f}\%$)')
        ax.plot(x_sub, psi_pinn[k][sub].real, 'r:', lw=1.8, label=carrier_label(k))
        ax.set_xlim(-0.3, 2.0)
        ax.set_ylabel(r'$\psi(x)$', fontsize=10, fontweight='bold')
        ax.set_title(rf'({chr(98 + k)}) $E = {int(Es[k])}$ cm$^{{-1}}$' '\n'
                     + rf'$|R|$ FD/carrier/corr. = '
                       f'{summary[k]["absR_ref"]:.4f}/{summary[k]["absR_sc"]:.4f}/'
                       f'{summary[k]["absR_pinn"]:.4f}', fontsize=10.5, fontweight='bold')
        ax.grid(True, ls=':', alpha=0.5)
        ax.legend(fontsize=7.5, loc='upper left', framealpha=0.9)
        if row == 2:
            ax.set_xlabel(r'$x$ (\AA)', fontsize=10, fontweight='bold')

    # (e) errors
    ax_e = fig.add_subplot(gs[2, 1])
    x_bar = np.arange(len(Es))
    w_bar = 0.35
    l2_corr = [s['l2_pinn'] * 100 for s in summary]
    l2_lgr = [s['l2_sc'] * 100 for s in summary]
    n_acc = sum(bool(s.get('correction_accepted', False)) for s in summary)
    lab_corr = (f'carrier + neural correction (accepted at {n_acc}/{len(summary)} energies)'
                if n_acc else f'first-principles carrier (neural correction rejected by CV '
                              f'at {len(summary) - n_acc}/{len(summary)} energies)')
    b1 = ax_e.bar(x_bar - w_bar / 2, l2_corr, width=w_bar, color='#d62728', edgecolor='k', lw=1.0,
                  label=lab_corr)
    b2 = ax_e.bar(x_bar + w_bar / 2, l2_lgr, width=w_bar, color='#2ca02c', edgecolor='k', lw=1.0,
                  label=rf'pure semiclassical Langer-Airy ($L^2$ = {min(l2_lgr):.2f}--{max(l2_lgr):.2f}\%)')
    top = max(l2_corr + l2_lgr)
    for bars, vals, fmt, col in ((b1, l2_corr, '{:.2f}%', 'crimson'), (b2, l2_lgr, '{:.2f}%', 'darkgreen')):
        for b, val in zip(bars, vals):
            ax_e.text(b.get_x() + b.get_width() / 2.0, b.get_height() + 0.02 * top,
                      fmt.format(val), ha='center', va='bottom', fontsize=8.5,
                      fontweight='bold', color=col)
    ax_e.axhline(1.0, color='k', ls='--', lw=1.2, label=r'1\% level')
    ax_e.set_xticks(x_bar)
    ax_e.set_xticklabels([f'$E = {int(E)}$ cm$^{{-1}}$' for E in Es], fontsize=9)
    ax_e.set_xlabel(r'Collision energy', fontsize=10, fontweight='bold')
    ax_e.set_ylabel(r'Relative $L^2$ error (\%)', fontsize=10, fontweight='bold')
    ax_e.set_ylim(0, top * 1.3)          # no clipping: all bars fully visible
    ax_e.set_title('(e) Error against the FD reference', fontsize=11, fontweight='bold')
    ax_e.grid(True, ls=':', alpha=0.5)
    ax_e.legend(fontsize=7.5, loc='upper right', framealpha=0.95)

    out_png = FIG / 'fig_1d_scatter.png'
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f'saved {out_png}')



if __name__ == '__main__':
    sys.exit(main())
