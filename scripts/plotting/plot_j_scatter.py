"""J = 1 (p = -1) reactive scattering on the AUTHENTIC BKMP2 PES: Body-Fixed
(BF) vs Space-Fixed (SF) representations, drawn from the production solver.

Every panel is computed here by
``src.conventional.bkmp2_j_coupled.solve_j_scattering_bkmp2`` (real BKMP2
potential-matrix quadrature); nothing is prescribed.

History (audit 2026-12-12): the previous version of this script solved a
hand-written toy problem -- V(R) = 800/cosh^2((R-1.8)/0.5) times a hand-written
channel coupling 1/(1+|j-j'|) -- while its figure was captioned as BKMP2.  The
toy version is gone; this file now uses the same solver as
``scripts/conventional/run_j_scatter_bkmp2.py``.

Panel (c) is a DISCRETE CONSISTENCY check: the same box BVP solved in the two
representations.  It is not an accuracy statement about the scattering state.
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from src.bkmp2_j_coupled import solve_j_scattering_bkmp2
from src.j_frames import JAngularCoupling


def generate_j1_scatter_figure(J=1, parity=-1, Ec=400.0, nR=800, j_max=2,
                               R_min=0.7, R_max=10.0, inc_col=0):
    res = solve_j_scattering_bkmp2(J=J, parity=parity, Ec=Ec, nR=nR, j_max=j_max,
                                   j_step=2, R_min=R_min, R_max=R_max)
    coupling = JAngularCoupling(J=J, j_max=j_max)
    U, sf_ch, bf_ch, l_evals = coupling.full_frame_transformation(parity=parity,
                                                                  j_step=2)
    n_ch = len(bf_ch)
    R = res['R']
    chi_sf = res['chi_sf'][:, :, inc_col]
    chi_bf = res['chi_bf'][:, :, inc_col]
    resid = np.abs(chi_sf - chi_bf @ U)
    scale = float(np.max(np.abs(chi_sf)))
    L2_bf = np.zeros((n_ch, n_ch))
    off = 0
    for j in range(0, j_max + 1, 2):
        blk, kl, _, _ = coupling.coriolis_matrix_j(j, parity)
        if len(kl):
            L2_bf[off:off + len(kl), off:off + len(kl)] = blk
            off += len(kl)
    S = res['S_matrix_sf'][:, inc_col]
    k = res['K_open']
    prob = k * np.abs(S) ** 2 / k[inc_col]
    open_sf = res['open_channels_sf']

    fig = plt.figure(figsize=(16, 11), dpi=250)
    plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 10})
    gs = fig.add_gridspec(2, 3, hspace=0.32, wspace=0.28)
    colors = plt.cm.tab10(np.linspace(0, 1, max(n_ch, 4)))

    ax = fig.add_subplot(gs[0, 0])
    for c in range(n_ch):
        ax.plot(R, np.abs(chi_sf[:, c]), color=colors[c], lw=1.6,
                label=rf'$|j={sf_ch[c][0]}, l={sf_ch[c][1]}\rangle$')
    ax.set_title('(a) Space-Fixed (SF) channel wavefunctions '
                 rf'$|\chi_{{\mathrm{{SF}}}}(R)|$  ($J={J}$, $p={parity:+d}$, '
                 rf'$E_c={Ec:.0f}$ cm$^{{-1}}$)', fontsize=11)
    ax.set_xlabel(r'$R$ (\AA)')
    ax.set_ylabel(r'$|\chi|$')
    ax.legend(fontsize=9)
    ax.grid(True, ls=':', alpha=0.6)
    ax.set_xlim(R[0], R[-1])

    ax = fig.add_subplot(gs[0, 1])
    for c in range(n_ch):
        ax.plot(R, np.abs(chi_bf[:, c]), color=colors[c], lw=1.6,
                label=rf'$|j={bf_ch[c][0]}, K={bf_ch[c][1]}\rangle$')
    ax.set_title('(b) Body-Fixed (BF) channel wavefunctions '
                 rf'$|\chi_{{\mathrm{{BF}}}}(R)|$', fontsize=11)
    ax.set_xlabel(r'$R$ (\AA)')
    ax.set_ylabel(r'$|\chi|$')
    ax.legend(fontsize=9)
    ax.grid(True, ls=':', alpha=0.6)
    ax.set_xlim(R[0], R[-1])

    ax = fig.add_subplot(gs[0, 2])
    for c in range(n_ch):
        ax.semilogy(R, np.maximum(resid[:, c], 1e-300), color=colors[c], lw=1.5,
                    label=rf'$|U^T \chi_{{\mathrm{{BF}}}} - \chi_{{\mathrm{{SF}}}}|$'
                          rf'$_{{(j={sf_ch[c][0]}, l={sf_ch[c][1]})}}$')
    worst = float(np.max(resid))
    rel = worst / max(scale, 1e-300)
    ax.set_title('(c) Frame-transformation residual (discrete consistency '
                 'of the same BVP)\n' + rf'max $= {worst:.2e}$, relative to '
                 rf'$\max|\chi|$: {rel:.2e}$', fontsize=11)
    ax.set_xlabel(r'$R$ (\AA)')
    ax.set_ylabel('pointwise absolute difference')
    ax.grid(True, ls=':', alpha=0.6)
    ax.legend(fontsize=8, loc='center right')
    ax.set_xlim(R[0], R[-1])

    ax = fig.add_subplot(gs[1, 0])
    im = ax.imshow(U, cmap='coolwarm', vmin=-1.0, vmax=1.0)
    ax.set_title(rf'(d) Unitary frame transformation $U$ ($J={J}$, $p={parity:+d}$)',
                 fontsize=11)
    ax.set_xticks(range(n_ch))
    ax.set_yticks(range(n_ch))
    ax.set_xticklabels([rf'$K={K}$' + '\n' + rf'$(j={j})$' for (j, K) in bf_ch],
                       fontsize=8)
    ax.set_yticklabels([rf'$l={l}$' + '\n' + rf'$(j={j})$' for (j, l) in sf_ch],
                       fontsize=8)
    for i in range(n_ch):
        for j in range(n_ch):
            if abs(U[i, j]) > 1e-4:
                ax.text(j, i, f'{U[i, j]:+.3f}', ha='center', va='center',
                        fontsize=8, fontweight='bold',
                        color='black' if abs(U[i, j]) < 0.65 else 'white')
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

    ax = fig.add_subplot(gs[1, 1])
    im = ax.imshow(L2_bf, cmap='viridis')
    ax.set_title(r'(e) Coriolis operator $\hat L^2 = (\mathbf{J}-\mathbf{j})^2$ in BF',
                 fontsize=11)
    ax.set_xticks(range(n_ch))
    ax.set_yticks(range(n_ch))
    ax.set_xticklabels([rf'$K={K}$' + '\n' + rf'$(j={j})$' for (j, K) in bf_ch],
                       fontsize=8)
    ax.set_yticklabels([rf'$K={K}$' + rf' $(j={j})$' for (j, K) in bf_ch], fontsize=8)
    for i in range(n_ch):
        for j in range(n_ch):
            if abs(L2_bf[i, j]) > 1e-4:
                ax.text(j, i, f'{L2_bf[i, j]:.2f}', ha='center', va='center',
                        fontsize=8, fontweight='bold',
                        color='white' if L2_bf[i, j] > 2.5 else 'black')
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

    ax = fig.add_subplot(gs[1, 2])
    bars = ax.bar(range(len(open_sf)), prob, color=colors[:len(open_sf)],
                  edgecolor='black', width=0.55)
    ax.set_title(rf'(f) Probabilities $k_j|S_{{j{i}}}|^2/k_{i}$ from the extracted '
                 r'$S$ (authentic BKMP2)' + '\n' + rf'$\sum_j P = {prob.sum():.6f}$ '
                 rf'(algebraic for $S = B A^{{-1}}$)', fontsize=11)
    ax.set_xticks(range(len(open_sf)))
    ax.set_xticklabels([rf'$(j={j}, l={l})$' for (j, l) in open_sf], rotation=20,
                       ha='right', fontsize=9)
    ax.set_ylabel('flux-weighted probability')
    ax.grid(True, axis='y', ls=':', alpha=0.6)
    top = max(float(prob.max()), 1e-12)
    ax.set_ylim(0, top * 1.18)
    for bar, val in zip(bars, prob):
        ax.text(bar.get_x() + bar.get_width() / 2.0, bar.get_height() + 0.02 * top,
                f'{val * 100:.2f}%', ha='center', va='bottom', fontsize=9,
                fontweight='bold')

    fig.suptitle(rf'Reactive scattering with $J = {J}$, $p = {parity:+d}$, '
                 rf'$E_c = {Ec:.0f}$ cm$^{{-1}}$ on the authentic BKMP2 PES '
                 rf'($n_R = {nR}$, $j_{{\max}} = {j_max}$, $R_{{\max}} = {R_max}$ \AA)',
                 fontsize=13, fontweight='bold', y=0.98)
    out_path = ROOT / 'article' / 'fig' / 'fig_j1_scattering_frames.png'
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches='tight')
    plt.close(fig)
    print(f'frame residual max = {worst:.3e} (relative {rel:.3e}); '
          f'probabilities = {np.round(prob, 6)}; saved {out_path}')
    return out_path


if __name__ == '__main__':
    generate_j1_scatter_figure()
