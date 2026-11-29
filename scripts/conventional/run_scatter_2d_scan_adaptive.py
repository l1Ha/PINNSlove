"""Adaptive-substep E_c scan of the 2D S-matrix observables + resonance
structure, all from the Johnson propagation reference.

At each collision energy the number of sub-steps is increased until the
flux-closure deviation |sumP - 1| and the successive-P change are both below
tolerance (capped at 64); the achieved tolerance is recorded honestly.
Output: results/scatter2d_S_matrix_scan.json
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from src.potentials import WaterPES
from src.conventional.logderivative_2d import Johnson2D

E_LIST = [80.0, 90.0, 100.0, 110.0, 120.0, 130.0, 140.0, 150.0, 160.0,
          180.0, 200.0, 225.0, 250.0, 275.0, 300.0, 350.0, 400.0, 450.0,
          500.0]


def solve_adaptive(pes, E_c, n_ch=12, n_R=400, tol=1e-4):
    prev = None
    for n_sub in (4, 8, 16, 32, 64):
        pr = Johnson2D(pes, E_c, n_ch=n_ch, n_R=n_R, n_sub=n_sub)
        s, P = pr.propagate(verbose=False)
        dev = abs(P.sum() - 1.0)
        if prev is not None:
            dP = float(np.max(np.abs(P[:n_open] - prev[:n_open])))
        else:
            dP = None
        n_open = int((pr.k_ch > 0).sum())
        prev = P
        if dev < tol and (dP is None or dP < 10 * tol):
            return pr, P, dict(n_sub=n_sub, dev=dev, dP=dP)
    return pr, P, dict(n_sub=n_sub, dev=dev, dP=dP)


def main():
    pes = WaterPES()
    out = {'energies': []}
    for E_c in E_LIST:
        t0 = time.time()
        pr, P, conv = solve_adaptive(pes, E_c)
        n_open = int((pr.k_ch > 0).sum())
        rec = dict(E_c=E_c, K=pr.K, n_sub=conv['n_sub'],
                   sumP_dev=conv['dev'], dP=conv['dP'],
                   P=[float(x) for x in P[:6]], n_open=n_open,
                   wall_s=round(time.time() - t0, 1))
        out['energies'].append(rec)
        print(f"E_c={E_c:5.0f}: n_sub={conv['n_sub']:2d} |sumP-1|={conv['dev']:.1e} "
              f"P00={P[0]:.6f} P01={P[1]:.2e} P02={P[2]:.2e} "
              f"({rec['wall_s']}s)", flush=True)
    root = Path(__file__).resolve().parents[2]
    (root / 'results').mkdir(exist_ok=True)
    json.dump(out, open(root / 'results' / 'scatter2d_S_matrix_scan.json', 'w'),
              indent=2)
    print('自适应扫描完成 -> results/scatter2d_S_matrix_scan.json', flush=True)


if __name__ == '__main__':
    main()
