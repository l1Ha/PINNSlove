#!/usr/bin/env python3
"""Validation of the full-dimensional 3D reference solution -- DATA-DRIVEN.

Reads results/server_3d/check_3d_reference_validation.json, written by
scripts/plotting/make_reference_validation_figure.py from the saved reference
wavefunctions (results/3d_study/*.npz on the lab server), and draws three
panels: (a) asymptotic diatomic channel energies vs the literature H2
spectrum, (b) elastic |S_00| across grid/box configurations, (c) elastic
phase deviation from the baseline configuration.

Every number in the figure is computed from that JSON.

Audit 2026-12-12: the previous version of this script contained the whole
"data set" as literals (ZPE 2178.94, |S00| arrays, phase arrays) and labels
such as "spread <= 1e-5", "d(theta) <= 0.006 deg".  The saved wavefunctions
give different numbers (|S00| spread 1e-4 at E_c = 400, phase spread 0.2 deg
at E_c = 800, both dominated by the collision-box edge); the committed figure
overstated the validation quality by 5-40x and was replaced.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
FIG = ROOT / 'article' / 'fig'
DATA = ROOT / 'results' / 'server_3d' / 'check_3d_reference_validation.json'

# literature H2 (v=0) values, cm^-1 (same constants as
# scripts/plotting/make_reference_validation_figure.py)
LIT = {'ZPE': 2179.2, 'j=2': 354.33, 'j=4': 1168.1}
CONFIGS = ['baseline', 'nR240', 'nG20', 'nr60', 'Rbox10', 'rbox22']
LABELS = {'baseline': 'baseline\n40x120x16', 'nR240': '$n_R$=240',
          'nG20': '$n_G$=20', 'nr60': '$n_r$=60', 'Rbox10': '$R_{max}$=10 Å',
          'rbox22': '$r_{max}$=2.2 Å'}
GRID = ['nR240', 'nG20', 'nr60']
BOX = ['Rbox10', 'rbox22']


def main():
    if not DATA.exists():
        print(f'missing {DATA}: run scripts/plotting/make_reference_validation_figure.py '
              f'--json {DATA.relative_to(ROOT)} where results/3d_study/*.npz exist')
        return 1
    raw = json.load(open(DATA))
    data = {tuple(k.split('|')): v for k, v in raw.items()}
    energies = sorted({int(e) for e, _ in data}, key=int)
    if not energies:
        print(f'{DATA} is empty: no reference wavefunctions were found when it was written')
        return 1
    s_abs = {E: np.array([abs(complex(*data[(str(E), lab)]['S00'])) for lab in CONFIGS
                          if (str(E), lab) in data]) for E in energies}
    phase = {E: np.array([np.degrees(np.angle(complex(*data[(str(E), lab)]['S00'])))
                          for lab in CONFIGS if (str(E), lab) in data]) for E in energies}
    ref = data[(str(energies[0]), 'baseline')]
    meas = {'ZPE': ref['zpe'], 'j=2': ref['exc2'], 'j=4': ref['exc4']}

    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8), dpi=300)
    plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 10})

    # (a) channel energies vs literature
    ax = axes[0]
    names = list(LIT)
    errors = np.array([meas[n] - LIT[n] for n in names])
    bars = ax.bar(names, errors, width=0.45, color='#2ca02c', edgecolor='k', lw=1.2)
    for b, err in zip(bars, errors):
        ax.text(b.get_x() + b.get_width() / 2.0, err + (0.02 if err >= 0 else -0.02) * max(abs(errors)),
                f'{err:+.2f}', ha='center', va='bottom' if err >= 0 else 'top',
                fontsize=9, fontweight='bold')
    pad = 0.35 * max(float(np.max(np.abs(errors))), 1e-9)
    ax.set_ylim(float(errors.min()) - pad, float(errors.max()) + pad)     # no clipping
    ax.axhline(0, color='k', lw=1.0)
    ax.set_ylabel('channel energy error (cm$^{-1}$)')
    ax.set_title('(a) Asymptotic channel energies vs H$_2$ literature\n'
                 f'(baseline configuration, computed)', fontsize=11, fontweight='bold')
    ax.grid(True, ls=':', alpha=0.5)
    txt = '\n'.join(f'{n}: {meas[n]:.2f} (lit. {LIT[n]:.2f})' for n in names)
    ax.text(0.04, 0.96, txt, transform=ax.transAxes, fontsize=8.5, va='top',
            bbox=dict(boxstyle='round,pad=0.3', fc='white', ec='gray', alpha=0.85))

    # (b) |S00| across configurations
    ax = axes[1]
    x_idx = np.arange(len(CONFIGS))
    for E, col in zip(energies, ('#1f77b4', '#d62728', '#2ca02c', '#9467bd')):
        n = len(s_abs[E])
        ax.plot(x_idx[:n], s_abs[E], 'o-', color=col, lw=2.0, ms=6,
                label=rf'$E_c = {E}$ cm$^{{-1}}$ ($|S_{{00}}|$ = '
                      f'{s_abs[E].mean():.5f})')
    base = np.array([s_abs[E][0] for E in energies])
    def dev(labs):
        idx = [CONFIGS.index(l) for l in labs]
        return max(float(np.max(np.abs(s_abs[E][[i for i in idx if i < len(s_abs[E])]] - s_abs[E][0])))
                   for E in energies)
    ax.set_xticks(x_idx)
    ax.set_xticklabels([LABELS[c] for c in CONFIGS], fontsize=8.5)
    ax.set_ylabel(r'elastic $|S_{00}|$')
    ax.set_title('(b) Elastic S-matrix magnitude across grids/boxes\n'
                 f'max deviation from baseline: grids {dev(GRID):.1e}, '
                 f'box edges {dev(BOX):.1e} (computed)', fontsize=10.5, fontweight='bold')
    ax.grid(True, ls=':', alpha=0.5)
    ax.legend(fontsize=8.5, loc='center right')

    # (c) phase deviation from the baseline
    ax = axes[2]
    for E, col in zip(energies, ('#1f77b4', '#d62728', '#2ca02c', '#9467bd')):
        d = phase[E] - phase[E][0]
        ax.plot(x_idx[:len(d)], d, 'o--', color=col, lw=1.8, ms=6,
                label=rf'$E_c = {E}$ cm$^{{-1}}$ (max $|\Delta\theta|$ = '
                      f'{np.max(np.abs(d)):.3f}$^\\circ$)')
    ax.axhline(0, color='gray', ls=':', lw=1.0)
    ax.set_xticks(x_idx)
    ax.set_xticklabels([LABELS[c] for c in CONFIGS], fontsize=8.5)
    ax.set_ylabel(r'$\Delta \arg S_{00}$ (deg)')
    ax.set_title('(c) Elastic phase deviation from the baseline configuration\n'
                 'box-edge sensitivity included, no clipping', fontsize=10.5,
                 fontweight='bold')
    ax.grid(True, ls=':', alpha=0.5)
    ax.legend(fontsize=8.5, loc='best')

    fig.suptitle('Validation of the full-dimensional 3D reference solution '
                 '(all numbers computed from the archived reference wavefunctions)',
                 y=1.0, fontsize=12)
    fig.tight_layout()
    out_png = FIG / 'fig_3d_reference_validation.png'
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f'saved {out_png}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
