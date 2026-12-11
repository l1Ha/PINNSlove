"""Convergence of the physical 2D S-matrix: channels, angular quadrature,
sub-steps, inner cutoff and box.

The Johnson propagation (theory section 15, corrected sector map) delivers
an exactly unitary S column for any fixed discretisation; what this script
establishes is the parameter set at which the S-matrix itself is converged.

Key honest findings (all recorded verbatim below):
  * the Legendre channel expansion STAGNATES at intermediate truncations
    (n_ch = 16..32, dP ~ 0.2-0.8) and only converges at n_ch >= 48, because
    the frozen-r_e water PES is sharply anisotropic at short R;
  * the inner cutoff R_lo = 0.6 (used by the first implementation) sits
    inside the classically allowed region at E_c >= 200 and shifts P by
    1-4%; the converged value needs R_lo <= 0.45 (use 0.3).

Per energy (E_c = 80/120/200/350/500):
  * n_ch ladder 16..72 at the reference setting;
  * sub-step ladder 8/16/32 (E_c = 80/200/500);
  * inner-cutoff ladder 0.6/0.45/0.3/0.2 (E_c = 200);
  * quadrature ladder 128/192/256 (E_c = 200);
  * box dependence R_hi = 12 vs 9 on the same fine spacing (E_c = 120/200/500;
    with the Riccati-Bessel matching ALL open channels are asymptotically
    free, so no near-threshold special case is needed);
  * exact unitarity sum P.

Output: results/scatter2d_cc_convergence.json
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from src.potentials import WaterPES
from src.conventional.logderivative_2d import Johnson2D

E_LIST = [80.0, 120.0, 200.0, 350.0, 500.0]
NCH_LIST = [16, 24, 32, 40, 48, 56, 64, 72]
REF = dict(n_ch=64, n_R=400, n_sub=16, n_quad=192, R_lo=0.3, R_hi=12.0)
LADDER = dict(REF, n_sub=8)   # channel ladder runs at n_sub=8 (cost)
NSUB_E = [80.0, 200.0, 500.0]
BOX_E = [120.0, 200.0, 500.0]


def run(pes, E_c, **kw):
    cfg = dict(REF)
    cfg.update(kw)
    pr = Johnson2D(pes, E_c, **cfg)
    s, P = pr.propagate(verbose=False)
    return pr, s, P


def main():
    pes = WaterPES()
    out = {'energies': [],
           'config_ref': dict(REF, note='reference ladder setting'),
           'note': ('corrected sector map; exact centrifugal asymptotic '
                    'matching; parameter convergence of the physical '
                    'S-matrix')}
    for E_c in E_LIST:
        t0 = time.time()
        rec = {'E_c': E_c, 'ladder_nch': []}
        prev = None
        for n_ch in NCH_LIST:
            pr, s, P = run(pes, E_c, **dict(LADDER, n_ch=n_ch))
            n_op = int((pr.k_ch > 0).sum())
            rch = dict(n_ch=n_ch, n_open=n_op, sumP=float(P.sum()),
                       P=[float(x) for x in P[:6]])
            rch['dP_vs_prev'] = (None if prev is None else float(
                np.max(np.abs(P[:n_op] - prev[:n_op])))
            )
            rec['ladder_nch'].append(rch)
            prev = P
        pr, s, P = run(pes, E_c)
        rec['ladder_nch_nsub'] = LADDER['n_sub']
        op = pr.k_ch > 0
        rec['n_open'] = int(op.sum())
        rec['P_ref'] = [float(x) for x in P[:int(op.sum())]]
        rec['quad_ladder'] = []
        if E_c == 200.0:
            for nq in (128, 192, 256):
                _, _, P2 = run(pes, E_c, n_quad=nq)
                rec['quad_ladder'].append(dict(n_quad=nq,
                                               dP_vs_192=float(np.max(np.abs(
                                                   P2[:rec['n_open']]
                                                   - P[:rec['n_open']])))))
        rec['ladder_nsub'] = []
        if E_c in NSUB_E:
            for ns in (8, 16, 32):
                _, _, P3 = run(pes, E_c, n_sub=ns)
                rec['ladder_nsub'].append(dict(
                    n_sub=ns, dP_vs_16=float(np.max(np.abs(
                        P3[:rec['n_open']] - P[:rec['n_open']])))))
        rec['ladder_Rlo'] = []
        if E_c == 200.0:
            for rlo in (0.6, 0.45, 0.3, 0.2):
                _, _, P4 = run(pes, E_c, R_lo=rlo)
                rec['ladder_Rlo'].append(dict(
                    R_lo=rlo, dP_vs_03=float(np.max(np.abs(
                        P4[:rec['n_open']] - P[:rec['n_open']])))))
        if E_c in BOX_E:
            rec['box_dep'] = pr.box_dependence(mask=op, n_R2=295)
        rec['wall_s'] = round(time.time() - t0, 1)
        out['energies'].append(rec)
        last = rec['ladder_nch'][-1]
        print(f"E_c={E_c:5.0f}: P_ref={np.round(P[:op.sum()], 6)} "
              f"dP(64->72)={last['dP_vs_prev']:.2e} "
              f"dP(nsub16->32)={rec['ladder_nsub'][-1]['dP_vs_16'] if rec['ladder_nsub'] else None} "
              f"box={rec.get('box_dep')} ({rec['wall_s']}s)", flush=True)
        root = Path(__file__).resolve().parents[2]
        json.dump(out, open(root / 'results'
                            / 'scatter2d_cc_convergence.json', 'w'),
                  indent=2, default=str)
    print('参数收敛研究完成 -> results/scatter2d_cc_convergence.json',
          flush=True)


if __name__ == '__main__':
    main()
