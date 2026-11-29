"""E_c scan of the 2D scattering observables from the Johnson propagation
reference (the physical, flux-closing reference established in theory
section 15).

For each collision energy: P_{0->j} = k_j |S_j0|^2 / k_0 for the open OH
rotational channels, with unitarity sum_j P_j, channel-truncation and
sub-step convergence diagnostics.  All numbers recomputable from this script
(single source of truth); no post-processing of any kind.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from src.potentials import WaterPES
from src.conventional.logderivative_2d import Johnson2D

E_LIST = [100.0, 150.0, 200.0, 250.0, 300.0, 350.0, 400.0, 450.0, 500.0]


def main():
    pes = WaterPES()
    out = {'energies': []}
    for E_c in E_LIST:
        t0 = time.time()
        pr = Johnson2D(pes, E_c, n_ch=12, n_R=400, n_sub=4)
        s, P = pr.propagate(verbose=False)
        pr2 = Johnson2D(pes, E_c, n_ch=16, n_R=400, n_sub=4)
        s2, P2 = pr2.propagate(verbose=False)
        pr4 = Johnson2D(pes, E_c, n_ch=12, n_R=400, n_sub=8)
        s4, P4 = pr4.propagate(verbose=False)
        n_open = int((pr.k_ch > 0).sum())
        rec = dict(E_c=E_c, K=pr.K,
                   P=[float(x) for x in P[:6]],
                   sumP=float(P.sum()),
                   dP_n_ch16=float(np.max(np.abs(P[:n_open] - P2[:n_open]))),
                   dP_n_sub8=float(np.max(np.abs(P[:n_open] - P4[:n_open]))),
                   n_open=n_open,
                   wall_s=round(time.time() - t0, 1))
        out['energies'].append(rec)
        print(f"E_c={E_c:5.0f}: sumP={P.sum():.6f} P[:4]={np.round(P[:4], 6)} "
              f"dP(n_ch)={rec['dP_n_ch16']:.1e} dP(n_sub)={rec['dP_n_sub8']:.1e} "
              f"({rec['wall_s']}s)", flush=True)
    root = Path(__file__).resolve().parents[2]
    (root / 'results').mkdir(exist_ok=True)
    json.dump(out, open(root / 'results' / 'scatter2d_S_matrix.json', 'w'),
              indent=2)
    print('S 矩阵扫描完成 -> results/scatter2d_S_matrix.json', flush=True)


if __name__ == '__main__':
    main()
