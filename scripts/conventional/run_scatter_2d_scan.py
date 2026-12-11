"""Definitive E_c scan of the physical 2D scattering observables.

Configuration fixed by the convergence study (theory section 16.2,
results/scatter2d_cc_convergence.json):
  n_ch = 64 Legendre channels    (channel ladder: dP(64->72) = 2.1e-6)
  n_quad = 192 Gauss points      (quadrature ladder: dP(192->256) = 5.4e-5)
  n_sub = 16 fine sub-steps      (sub-step ladder: dP(16->32) = 1.4e-4)
  R_lo = 0.3 A                   (inner-cutoff ladder: dP(0.3->0.2) = 3.3e-6)
  R_hi = 12 A                    (box test: |dS| = 2.2e-5)
and the EXACT centrifugal (Riccati-Bessel) asymptotic matching at R_hi.
The immediate cause of the large n_ch requirement is the sharply anisotropic
short-range potential of this model (H near O at frozen r_e): intermediate
truncations (16..32) STAGNATE (dP 0.03-0.5) before converging; this is
recorded honestly in the convergence JSON, not hidden here.

For each collision energy: P_{0->j} = k_j |S_j0|^2 / k_0 for the open OH
rotational channels, exact unitarity sum_j P_j, and the Johnson S column.
No post-processing of any kind; every number recomputable from this script.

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
N_CH = 64
N_QUAD = 192
N_SUB = 16
R_LO = 0.3


def main():
    pes = WaterPES()
    out = {'energies': [],
           'config': dict(n_ch=N_CH, n_quad=N_QUAD, n_sub=N_SUB,
                          R_lo=R_LO, R_hi=12.0, n_R=400),
           'note': ('corrected sector map; channel/sub-step converged '
                    'configuration from scatter2d_cc_convergence.json')}
    for E_c in E_LIST:
        t0 = time.time()
        pr = Johnson2D(pes, E_c, n_ch=N_CH, n_R=400, n_sub=N_SUB,
                       n_quad=N_QUAD, R_lo=R_LO)
        s, P = pr.propagate(verbose=False)
        n_open = int((pr.k_ch > 0).sum())
        rec = dict(E_c=E_c, K=pr.K, n_open=n_open,
                   P=[float(x) for x in P[:n_open]],
                   sumP=float(P.sum()),
                   P_full=[float(x) for x in P[:8]],
                   S=[complex(x) for x in s[:n_open]],
                   wall_s=round(time.time() - t0, 1))
        out['energies'].append(rec)
        print(f'E_c={E_c:5.0f}: n_open={n_open} sumP={P.sum():.12f} '
              f'P[:6]={np.round(P[:6], 6)} ({rec["wall_s"]}s)', flush=True)
    root = Path(__file__).resolve().parents[2]
    json.dump(out, open(root / 'results' / 'scatter2d_S_matrix_scan.json',
                        'w'), indent=2, default=str)
    print('收敛配置扫描完成 -> results/scatter2d_S_matrix_scan.json',
          flush=True)


if __name__ == '__main__':
    main()
