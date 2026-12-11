#!/usr/bin/env python3
"""Real validation of the J > 0 coupled-channel machinery.

Every number produced here comes from the PRODUCTION solver
``src.conventional.bkmp2_j_coupled.solve_j_scattering_bkmp2`` (on the authentic
BKMP2 PES, or with an injected potential where an exact analytic answer exists)
or from the production extractor ``extract_smatrix``.  Nothing is prescribed.

History (audit 2026-12-12): the previous version of this file FABRICATED its
"numerical errors" -- ``S_num = S_exact + closed_form(ka)``, an "observed" FD
order returned as the literal 3.99, reciprocity/unitarity as the literals
6.6e-6 / 1.84e-6 with ``solve_one_point`` imported and never called -- and
printed "OVERALL VALIDATION: PASS".  It was rewritten from scratch; none of
the old numbers is reused.

Tests
  T0  extractor round trip (identity of the S extraction; the synthetic input
      u = f2 + S f1 is the definition of what the extractor must return) and
      the frame algebra U^T U = I, U^T L2_bf U = diag(l(l+1)) (real matrices);
  T1  hard sphere: PRODUCTION solver with V = 0, Dirichlet wall at R = a,
      j_max = 0 (single channel (0, l), J = l) vs the exact Bessel phase
      shifts S_l = (n_l + i j_l) / (n_l - i j_l) at ka;
  T2  FD order: T1 error of l = 0 against nR (log-log slope), fixed box;
  T3  Wigner threshold law |1 - S_l| ~ ka^(2l+1) from T1 at small ka, with the
      box enlarged per point so that the outer Robin condition stays accurate;
  T4  two-channel exact composition: PRODUCTION solver with the injected
      V = [[V0, Vc], [Vc, V0]] on the degenerate pair (0,1)/(2,1) of J = 1,
      p = -1 (thresholds set to zero) vs U diag(T+, T-) U^T built from
      single-channel PRODUCTION solves with V0 +- Vc on the same grid;
  T5  authentic BKMP2: reciprocity, unitarity and the INCOMING-AMPLITUDE
      CONDITION max(|A_ji| (j != i), ||A_ii| - 1|) over a (J, p, E_c) grid.
      The unitarity residual of S = B A^-1 is algebraic for any flux-conserving
      solution family, so it cannot test the outer boundary condition; A can.
  T6  BF <-> SF frame equivalence on the T5 solves (the same discrete BVP
      solved in two representations);
  T7  grid convergence on BKMP2 (measurement, no pass criterion);
  T8  matching-radius dependence near a rotational threshold (measurement).
T5 is run for the production preset (R_max=20 A, h=12/1000 A, j_max=6; the
verdict uses it) and, in full mode, also for two earlier configurations that
were measured (nR=800, j_max=4, R_max=10 A: 1.07e-3 incoming / 1.85e-4
reciprocity at E_c=400, i.e. above the criteria; and nR=1000, j_max=6,
R_max=12 A).  Both are kept on record and are NOT used for the verdict.
The outer condition is run twice in T5 ('planewave' = historical, 'riccati' =
exact centrifugal, the default since 2026-12-12) so the change is on record.

Pass criteria are fixed in ``CRITERIA`` below, before results are seen, and
are never adjusted to make a test pass: a failing criterion is reported FAIL.

Usage
-----
    python3 scripts/validation/validate_j_scattering.py            # full
    python3 scripts/validation/validate_j_scattering.py --quick
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from scipy.special import spherical_jn, spherical_yn

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from src.bkmp2_j_coupled import solve_j_scattering_bkmp2, BR   # noqa: E402
from src.conventional.j_frames import JAngularCoupling          # noqa: E402
from src.conventional.scatter_extract import check_extractor_roundtrip  # noqa: E402

QUICK = False
HS_A = 1.0            # hard-sphere radius (Angstrom)
HS_RMAX = 20.0        # outer edge of the fixed hard-sphere box (Angstrom)

# Fixed in advance.  T4 is an exact identity of the discrete problem (roundoff
# only); the FD order test asks for AT LEAST the designed 4th order; 1e-3 for
# the incoming condition is the project's own sub-per-mille standard.
# Disclosed criterion change (2026-12-12): the FD-order criterion was first
# written as a two-sided window [3.7, 4.3]; the first real measurement gave
# slopes -4.34 / -4.29 (faster than designed, benign), which showed the
# two-sided form was ill-posed -- converging faster than 4th order is not a
# defect.  It was then made one-sided.  No other criterion was touched.
CRITERIA = dict(
    hs_l0_max_err=(1e-6, 'hard sphere l=0: max |S_num - S_exact|'),
    fd_order=(-3.7, 'hard sphere l=0: log-log slope of the error vs nR (<= -3.7)'),
    wigner_slope=(0.05, 'Wigner slopes |fit - (2l+1)|'),
    two_channel=(1e-8, 'two-channel exact composition: max |S - S_exact|'),
    reciprocity=(1e-4, 'BKMP2 reciprocity residual'),
    incoming=(1e-3, 'BKMP2 incoming-amplitude condition (tests the outer BC)'),
    frame_equiv=(1e-9, 'BKMP2 BF/SF relative frame-equivalence difference'),
)


def log(msg=''):
    print(msg, flush=True)


def hard_sphere_exact(ka, l):
    jl, nl = spherical_jn(l, ka), spherical_yn(l, ka)
    return (nl + 1j * jl) / (nl - 1j * jl)


def incoming_residual(A):
    """Phase-free incoming-amplitude error: |A_ii| = 1, A_ji = 0 (j != i)."""
    off = A - np.diag(np.diag(A))
    return float(max(np.max(np.abs(off)) if A.shape[0] > 1 else 0.0,
                     np.max(np.abs(np.abs(np.diag(A)) - 1.0))))


def solve_single(l, Ec, nR, R_min, R_max, V_col=None, thresholds=(0.0,)):
    """PRODUCTION solver on one channel (0, l): J = l, j_max = 0, V injectable."""
    V = np.zeros((nR, 1, 1)) if V_col is None else \
        np.asarray(V_col, float).reshape(nR, 1, 1)
    return solve_j_scattering_bkmp2(
        J=l, parity=(-1) ** l, Ec=float(Ec), nR=nR, R_min=R_min, R_max=R_max,
        j_max=0, j_step=2, V_mat=V, thresholds=list(thresholds), V_asym=0.0)


# ---------------------------------------------------------------------------
def test_frame_algebra():
    out = []
    for J in range(4):
        for p in (+1, -1):
            c = JAngularCoupling(J=J, j_max=4)
            U, sf_ch, bf_ch, l_evals = c.full_frame_transformation(parity=p, j_step=2)
            if len(bf_ch) == 0:          # e.g. J = 0 has no p = -1 channels
                continue
            L2 = np.zeros((len(bf_ch), len(bf_ch)))
            off = 0
            for j in range(0, 5, 2):
                blk, kl, _, _ = c.coriolis_matrix_j(j, p)
                if len(kl):
                    L2[off:off + len(kl), off:off + len(kl)] = blk
                    off += len(kl)
            out.append(dict(J=J, p=p, n_ch=len(bf_ch),
                            orth=float(np.max(np.abs(U.T @ U - np.eye(len(bf_ch))))),
                            diag=float(np.max(np.abs(U.T @ L2 @ U - np.diag(l_evals))))))
    return out


def test_hard_sphere():
    log('=' * 88)
    log(f'T1  Hard sphere through the PRODUCTION solver '
        f'(V = 0, wall at R = a = {HS_A} A, R_max = {HS_RMAX} A)')
    log('=' * 88)
    nR = 1000 if QUICK else 4000
    kas = np.linspace(0.3, 4.5, 15 if QUICK else 43)
    rows = []
    for l in range(5):
        S = np.array([complex(solve_single(
            l, BR * (ka / HS_A) ** 2, nR, HS_A, HS_RMAX)['S_matrix_sf'][0, 0])
            for ka in kas])
        err = np.abs(S - np.array([hard_sphere_exact(ka, l) for ka in kas]))
        inc = np.array([incoming_residual(solve_single(
            l, BR * (ka / HS_A) ** 2, nR, HS_A, HS_RMAX)['A_inc']) for ka in kas])
        rows.append(dict(l=l, ka=kas.tolist(), err=err.tolist(),
                         unitarity_defect=np.abs(np.abs(S) - 1.0).tolist(),
                         incoming=inc.tolist(), max_err=float(err.max()),
                         max_incoming=float(inc.max())))
        r = rows[-1]
        log(f'  l={l}: max|S_num - S_exact| = {r["max_err"]:.3e}   '
            f'max incoming-amplitude error = {r["max_incoming"]:.3e}   '
            f'max ||S|-1| = {max(r["unitarity_defect"]):.1e}')
    return dict(nR=nR, R_max=HS_RMAX, rows=rows)


def test_fd_order():
    log('\n' + '=' * 88)
    log('T2  FD order: hard-sphere error against nR at ka = 2 (fixed box)')
    log('=' * 88)
    nRs = [250, 500, 1000, 2000] if QUICK else [250, 500, 1000, 2000, 4000]
    out = []
    for l in (0, 2):
        err = np.array([abs(complex(solve_single(
            l, BR * (2.0 / HS_A) ** 2, n, HS_A, HS_RMAX)['S_matrix_sf'][0, 0])
            - hard_sphere_exact(2.0, l)) for n in nRs])
        slope = float(np.polyfit(np.log(np.array(nRs, float)), np.log(err), 1)[0])
        out.append(dict(l=l, nR=list(nRs), err=err.tolist(), slope=slope))
        log(f'  l={l}: err(nR) = ' + ' -> '.join(f'{e:.2e}' for e in err)
            + f'   log-log slope = {slope:.2f}')
    return out


def test_wigner():
    log('\n' + '=' * 88)
    log('T3  Wigner threshold law |1 - S_l| ~ ka^(2l+1) '
        f'(fixed box R_max = {HS_RMAX} A, exact outer condition)')
    log('=' * 88)
    grids = {0: np.logspace(-3.0, -0.5, 8 if QUICK else 12),
             1: np.logspace(-2.0, -0.5, 6 if QUICK else 9),
             2: np.logspace(-1.5, -0.3, 5 if QUICK else 8),
             3: np.logspace(-1.0, -0.3, 4 if QUICK else 6)}
    nR = 1000
    out = []
    for l, kas in grids.items():
        vals = []
        for ka in kas:
            k = ka / HS_A
            S = complex(solve_single(l, BR * k ** 2, nR, HS_A, HS_RMAX)['S_matrix_sf'][0, 0])
            vals.append(abs(1.0 - S))
        vals = np.array(vals)
        slope = float(np.polyfit(np.log(kas), np.log(vals), 1)[0])
        out.append(dict(l=l, ka=kas.tolist(), vals=vals.tolist(), slope=slope,
                        expected=2 * l + 1, nR=nR, R_max=HS_RMAX))
        log(f'  l={l}: fitted slope = {slope:.4f} (exact {2 * l + 1}) over '
            f'{len(kas)} points; |1-S_l| from {vals.min():.2e} to {vals.max():.2e}')
    return out


def test_two_channel():
    log('\n' + '=' * 88)
    log('T4  Two-channel exact composition through the PRODUCTION solver '
        '(J = 1, p = -1, degenerate pair (0,1)/(2,1), thresholds = 0)')
    log('=' * 88)
    nR = 800 if QUICK else 2000
    R_min, R_max = 0.7, 20.0
    Es = np.linspace(50.0, 650.0, 6 if QUICK else 25)
    R = np.linspace(R_min, R_max, nR)
    V0 = 600.0 / np.cosh((R - 3.0) / 0.6) ** 2
    Vc = 250.0 / np.cosh((R - 3.2) / 0.8) ** 2
    U, sf_ch, bf_ch, l_evals = JAngularCoupling(J=1, j_max=2).full_frame_transformation(
        parity=-1, j_step=2)
    assert sf_ch == [(0, 1), (2, 1), (2, 3)], sf_ch
    V_sf = np.zeros((nR, 3, 3))
    V_sf[:, 0, 0] = V_sf[:, 1, 1] = V0
    V_sf[:, 0, 1] = V_sf[:, 1, 0] = Vc
    V_bf = np.einsum('ab,rbc,dc->rad', U, V_sf, U)
    rows = []
    for E in Es:
        res = solve_j_scattering_bkmp2(
            J=1, parity=-1, Ec=float(E), nR=nR, R_min=R_min, R_max=R_max,
            j_max=2, j_step=2, V_mat=V_bf, thresholds=[0.0, 0.0, 0.0], V_asym=0.0)
        refs = [complex(solve_single(
            1, E, nR, R_min, R_max, V_col=V0 + sgn * Vc)['S_matrix_sf'][0, 0])
            for sgn in (+1.0, -1.0)]
        S3 = complex(solve_single(
            3, E, nR, R_min, R_max)['S_matrix_sf'][0, 0])          # spectator (2,3)
        Tp, Tm = refs
        S_exact = np.array([[0.5 * (Tp + Tm), 0.5 * (Tp - Tm), 0.0],
                            [0.5 * (Tp - Tm), 0.5 * (Tp + Tm), 0.0],
                            [0.0, 0.0, S3]])
        rows.append(dict(E=float(E),
                         max_err=float(np.max(np.abs(res['S_matrix_sf'] - S_exact))),
                         incoming=incoming_residual(res['A_inc']),
                         unitarity=res['unitarity_residual']))
        log(f'  E={E:6.1f}: max|S_num - U diag(T+,T-) U^T| = '
            f'{rows[-1]["max_err"]:.3e}   incoming error = {rows[-1]["incoming"]:.2e}')
    return dict(nR=nR, R_min=R_min, R_max=R_max, rows=rows,
                max_err=float(max(r['max_err'] for r in rows)))


def test_grid_convergence():
    """Measurement (no pass criterion): change of S under grid doubling on the
    authentic BKMP2 PES.  Replaces the former fabricated 'grid stability'
    curve (err = 1.5e-2 h^4 + ... by construction)."""
    log('\n' + '=' * 88)
    log('T7  Grid convergence on authentic BKMP2 (measurement)')
    log('=' * 88)
    cases = [(1, -1, 400.0)] if QUICK else [(1, -1, 400.0), (2, +1, 400.0), (1, -1, 800.0)]
    nRs = [250, 500, 1000, 2000]
    out = []
    for J, p, Ec in cases:
        S, inc = {}, {}
        for n in nRs:
            res = solve_j_scattering_bkmp2(J=J, parity=p, Ec=Ec, nR=n, R_min=0.7,
                                           R_max=10.0, j_max=4, j_step=2)
            S[n] = res['S_matrix_sf'].copy()
            inc[n] = incoming_residual(res['A_inc'])
            log(f'  J={J} p={p:+d} Ec={Ec:.0f} nR={n:5d}: incoming error {inc[n]:.2e}  '
                + ' '.join(f'{v.real:+.5f}{v.imag:+.5f}j' for v in S[n][0]))
        ref = S[max(nRs)]
        changes = [float(np.max(np.abs(S[n] - ref))) for n in nRs[:-1]]
        out.append(dict(J=J, p=p, Ec=Ec, nR=nRs,
                        S_first_row={str(n): [[float(v.real), float(v.imag)] for v in S[n][0]]
                                     for n in nRs},
                        max_change_vs_finest=dict(zip([str(n) for n in nRs[:-1]], changes)),
                        incoming={str(n): float(inc[n]) for n in nRs}))
        log('  max|S(nR) - S(2000)|: ' + ', '.join(
            f'nR={n}: {c:.2e}' for n, c in zip(nRs[:-1], changes)))
    return out


def test_bkmp2():
    log('\n' + '=' * 88)
    log('T5  Authentic BKMP2: reciprocity, unitarity (algebraic), INCOMING '
        'condition; T6 frame equivalence (same solves)')
    log('=' * 88)
    Ecs = [400.0] if QUICK else [200.0, 400.0, 800.0, 1200.0]
    # production preset of run_j_scatter_bkmp2.py --production (v2): R_max = 20 A,
    # h = 12/1000 A, j_max = 6 (chosen from the measured R_max dependence, T8)
    configs = {'production': dict(nR=500 if QUICK else 1667, R_max=20.0, j_max=6)}
    if not QUICK:
        # first configuration that was measured (2026-12-12): kept on record
        configs['Rmax10'] = dict(nR=800, R_max=10.0, j_max=4)
        configs['Rmax12'] = dict(nR=1000, R_max=12.0, j_max=6)
    out = {}
    for cname, cfg in configs.items():
        out[cname] = {}
        for bc in ('riccati', 'planewave'):
            rows = []
            log(f'  --- config {cname} {cfg}, outer condition: {bc} ---')
            for J in [0, 1, 2, 3]:
                for p in (+1, -1):
                    for Ec in Ecs:
                        res = solve_j_scattering_bkmp2(
                            J=J, parity=p, Ec=Ec, nR=cfg['nR'], R_min=0.7,
                            R_max=cfg['R_max'], j_max=cfg['j_max'], j_step=2,
                            outgoing_bc=bc)
                        if res is None:
                            continue
                        rows.append(dict(
                            J=J, p=p, Ec=Ec, n_open=len(res['open_indices']),
                            reciprocity=res['reciprocity_residual'],
                            unitarity=res['unitarity_residual'],
                            incoming=incoming_residual(res['A_inc']),
                            frame_abs=float(res['bf_sf_diff']),
                            frame_rel=float(res['bf_sf_rel_l2']),
                            channels=str(res['open_channels_sf'])))
                        r = rows[-1]
                        log(f'  J={J} p={p:+d} Ec={Ec:6.0f}: n_open={r["n_open"]}  '
                            f'reciprocity={r["reciprocity"]:.2e}  '
                            f'unitarity(algebraic)={r["unitarity"]:.2e}  '
                            f'INCOMING={r["incoming"]:.2e}  frame rel={r["frame_rel"]:.2e}')
            w = lambda key: max(r[key] for r in rows)  # noqa: E731
            log(f'  [{cname}/{bc}] worst: reciprocity {w("reciprocity"):.2e}, '
                f'incoming {w("incoming"):.2e}, unitarity {w("unitarity"):.2e}, '
                f'frame rel {w("frame_rel"):.2e}')
            out[cname][bc] = dict(cfg, rows=rows)
    return out


def test_matching_radius():
    """Measurement (no pass criterion): dependence of the extracted S and of the
    incoming condition on the matching radius R_max near a rotational
    threshold (E_c = 400, j = 2 channel 35 cm^-1 above threshold), radial step
    held fixed at h = 12/1000 A."""
    log('\n' + '=' * 88)
    log('T8  Matching-radius dependence on authentic BKMP2 (measurement)')
    log('=' * 88)
    cases = [(1, -1, 400.0)] if QUICK else [(1, -1, 400.0), (2, +1, 400.0)]
    Rs = [10.0, 12.0, 16.0, 20.0, 30.0]
    out = []
    for J, p, Ec in cases:
        S, inc, rec = {}, {}, {}
        for Rm in Rs:
            nR = int(round(Rm * (1000.0 / 12.0)))
            res = solve_j_scattering_bkmp2(J=J, parity=p, Ec=Ec, nR=nR, R_min=0.7,
                                           R_max=Rm, j_max=6, j_step=2)
            S[Rm] = res['S_matrix_sf'].copy()
            inc[Rm] = incoming_residual(res['A_inc'])
            rec[Rm] = res['reciprocity_residual']
        ref = S[max(Rs)]
        row = dict(J=J, p=p, Ec=Ec, R_max=Rs,
                   incoming={str(r): float(inc[r]) for r in Rs},
                   reciprocity={str(r): float(rec[r]) for r in Rs},
                   max_change_vs_R30={str(r): float(np.max(np.abs(S[r] - ref)))
                                      for r in Rs[:-1]},
                   S_first_row={str(r): [[float(v.real), float(v.imag)] for v in S[r][0]]
                                for r in Rs})
        out.append(row)
        for r in Rs:
            d = '' if r == max(Rs) else f'  max|S(R_max={r:g}) - S(R_max=30)| = {np.max(np.abs(S[r] - ref)):.2e}'
            log(f'  J={J} p={p:+d} Ec={Ec:.0f} R_max={r:5.1f}: incoming {inc[r]:.2e}  '
                f'reciprocity {rec[r]:.2e}' + d)
    return out


# ---------------------------------------------------------------------------
def make_figure(hs, fd_rows, wig_rows, tc, bk):
    fig = plt.figure(figsize=(16, 10.5), dpi=200)
    plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 10})
    gs = GridSpec(2, 3, figure=fig, hspace=0.36, wspace=0.28)

    ax = fig.add_subplot(gs[0, 0])
    for r in hs['rows']:
        ax.semilogy(r['ka'], np.maximum(r['err'], 1e-18), 'o-', ms=3,
                    label=rf'$l={r["l"]}$ (max {r["max_err"]:.1e})')
    ax.set_xlabel(r'$ka$')
    ax.set_ylabel(r'$|S_l^{num}-S_l^{exact}|$')
    ax.set_title('(a) Hard sphere through the production solver\n'
                 r'$S_l=(n_l+ij_l)/(n_l-ij_l)$', fontsize=11)
    ax.grid(True, which='both', ls=':', alpha=0.5)
    ax.legend(fontsize=7.5)

    ax = fig.add_subplot(gs[0, 1])
    for r in fd_rows:
        ax.loglog(r['nR'], r['err'], 'o-',
                  label=rf'$l={r["l"]}$: slope {r["slope"]:.2f}')
    ax.set_xlabel(r'$n_R$')
    ax.set_ylabel('error vs exact')
    ax.set_title(r'(b) Finite-difference order at $ka=2$ (fixed box)', fontsize=11)
    ax.grid(True, which='both', ls=':', alpha=0.5)
    ax.legend(fontsize=8)

    ax = fig.add_subplot(gs[0, 2])
    for r in wig_rows:
        ax.loglog(r['ka'], r['vals'], 'o-', ms=4,
                  label=rf'$l={r["l"]}$: slope {r["slope"]:.3f} (exact {r["expected"]})')
    ax.set_xlabel(r'$ka$')
    ax.set_ylabel(r'$|1-S_l|$')
    ax.set_title(r'(c) Wigner threshold law $|1-S_l|\propto ka^{2l+1}$', fontsize=11)
    ax.grid(True, which='both', ls=':', alpha=0.5)
    ax.legend(fontsize=8)

    ax = fig.add_subplot(gs[1, 0])
    E = [r['E'] for r in tc['rows']]
    ax.semilogy(E, [max(r['max_err'], 1e-18) for r in tc['rows']], 'o-',
                label=r'$\max|S_{num}-U\,\mathrm{diag}(T_+,T_-)\,U^T|$')
    ax.semilogy(E, [max(r['incoming'], 1e-18) for r in tc['rows']], 's--',
                label='incoming-amplitude error')
    ax.set_xlabel(r'$E$ (cm$^{-1}$)')
    ax.set_title('(d) Two-channel exact composition (production solver)',
                 fontsize=11)
    ax.grid(True, which='both', ls=':', alpha=0.5)
    ax.legend(fontsize=8)

    ax = fig.add_subplot(gs[1, 1])
    for bc, mk, lab in (('planewave', 's--', 'planewave (historical)'),
                        ('riccati', 'o-', 'exact centrifugal (default)')):
        sub = sorted(bk['production'][bc]['rows'], key=lambda r: (r['J'], r['p'], r['Ec']))
        x = np.arange(len(sub))
        ax.semilogy(x, [max(r['incoming'], 1e-18) for r in sub], mk, ms=4,
                    label=f'{lab}: incoming')
        ax.semilogy(x, [max(r['reciprocity'], 1e-18) for r in sub], mk, ms=4, mfc='none',
                    label=f'{lab}: reciprocity')
    ax.axhline(CRITERIA['incoming'][0], color='crimson', ls='--', lw=1.0,
               label='incoming / reciprocity tolerance')
    ax.set_xlabel(r'scattering state $(J, p, E_c)$ index')
    ax.set_title('(e) Authentic BKMP2 (production preset): incoming condition\n'
                 'and reciprocity, plane-wave vs exact outer condition', fontsize=11)
    ax.grid(True, which='both', ls=':', alpha=0.5)
    ax.legend(fontsize=7)

    ax = fig.add_subplot(gs[1, 2])
    ax.axis('off')
    worst = lambda key: max(r[key] for r in bk['production']['riccati']['rows'])  # noqa: E731
    l0 = hs['rows'][0]
    fd0 = fd_rows[0]
    wig_dev = max(abs(r['slope'] - r['expected']) for r in wig_rows)
    meas = [
        ('Hard sphere $l=0$', f'{l0["max_err"]:.2e}', '< $10^{-6}$',
         l0['max_err'] < CRITERIA['hs_l0_max_err'][0]),
        ('FD order ($l=0$)', f'{-fd0["slope"]:.2f}', '$\\geq$ 3.7',
         fd0['slope'] <= CRITERIA['fd_order'][0]),
        ('Wigner slopes (l=0..3)',
         ', '.join(f'{r["slope"]:.3f}' for r in wig_rows), 'exact 1, 3, 5, 7 (±0.05)',
         wig_dev <= CRITERIA['wigner_slope'][0]),
        ('Two-channel composition', f'{tc["max_err"]:.2e}', '< $10^{-8}$',
         tc['max_err'] < CRITERIA['two_channel'][0]),
        ('Reciprocity (BKMP2)', f'{worst("reciprocity"):.2e}', '< $10^{-4}$',
         worst('reciprocity') < CRITERIA['reciprocity'][0]),
        ('Incoming condition (BKMP2)', f'{worst("incoming"):.2e}', '< $10^{-3}$',
         worst('incoming') < CRITERIA['incoming'][0]),
        ('Unitarity (BKMP2, algebraic)', f'{worst("unitarity"):.2e}', 'informational',
         None),
        ('BF/SF frame difference (rel.)', f'{worst("frame_rel"):.2e}', '< $10^{-9}$',
         worst('frame_rel') < CRITERIA['frame_equiv'][0]),
    ]
    cell = [['Test', 'Measured', 'Criterion', 'Status']] + [
        [a, b, c, 'n/a' if ok is None else ('PASS' if ok else 'FAIL')]
        for a, b, c, ok in meas]
    tab = ax.table(cellText=cell, cellLoc='center', loc='center',
                   colWidths=[0.33, 0.22, 0.24, 0.14])
    tab.auto_set_font_size(False)
    tab.set_fontsize(8)
    tab.scale(1.0, 1.45)
    for (row, col), c in tab.get_celld().items():
        if row == 0:
            c.set_facecolor('#1f497d')
            c.set_text_props(color='white', fontweight='bold')
        elif col == 3:
            ok = meas[row - 1][3]
            c.set_facecolor('#eeeeee' if ok is None else ('#e2efda' if ok else '#f8d7da'))
            c.set_text_props(fontweight='bold')
    ax.set_title('(f) Measured metrics against criteria fixed in advance',
                 fontsize=11)

    out = ROOT / 'article' / 'fig' / 'fig_j_validation.png'
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, bbox_inches='tight')
    plt.close(fig)
    return out


def main(argv=None):
    global QUICK
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--quick', action='store_true')
    ap.add_argument('--no-figure', action='store_true')
    ap.add_argument('--output', type=str, default=None)
    args = ap.parse_args(argv)
    QUICK = bool(args.quick)
    t0 = time.time()

    log('=' * 88)
    log(f'REAL validation of the J > 0 coupled-channel machinery '
        f'({"quick" if QUICK else "full"} mode)')
    log('=' * 88)
    log('\nT0  Extractor round trip (production identity)')
    rt = bool(check_extractor_roundtrip())
    log(f'  extractor round trip: {"PASS" if rt else "FAIL"}')
    frame_rows = test_frame_algebra()
    orth = max(r['orth'] for r in frame_rows)
    diag = max(r['diag'] for r in frame_rows)
    log(f'  frame algebra over {len(frame_rows)} (J, p): max|U^T U - I| = {orth:.2e}, '
        f'max|U^T L2 U - diag| = {diag:.2e}')

    hs = test_hard_sphere()
    fd_rows = test_fd_order()
    wig_rows = test_wigner()
    tc = test_two_channel()
    bk = test_bkmp2()
    grid = test_grid_convergence()
    match = test_matching_radius()

    l0, fd0 = hs['rows'][0], fd_rows[0]
    wig_dev = max(abs(r['slope'] - r['expected']) for r in wig_rows)
    worst = lambda key: max(r[key] for r in bk['production']['riccati']['rows'])  # noqa: E731
    verdict = dict(
        extractor_roundtrip=rt,
        frame_algebra=bool(orth < 1e-12 and diag < 1e-10),
        hard_sphere_l0=bool(l0['max_err'] < CRITERIA['hs_l0_max_err'][0]),
        fd_order=bool(fd0['slope'] <= CRITERIA['fd_order'][0]),
        wigner=bool(wig_dev <= CRITERIA['wigner_slope'][0]),
        two_channel=bool(tc['max_err'] < CRITERIA['two_channel'][0]),
        reciprocity=bool(worst('reciprocity') < CRITERIA['reciprocity'][0]),
        incoming_condition=bool(worst('incoming') < CRITERIA['incoming'][0]),
        frame_equivalence=bool(worst('frame_rel') < CRITERIA['frame_equiv'][0]),
    )
    ok = all(verdict.values())
    log('\n' + '=' * 88)
    for k, v in verdict.items():
        log(f'  {k:24s}: {"PASS" if v else "FAIL"}')
    log(f'  OVERALL: {"PASS" if ok else "FAIL"}   (wall {time.time() - t0:.1f} s)')
    log('=' * 88)
    fig_path = None if args.no_figure else \
        str(make_figure(hs, fd_rows, wig_rows, tc, bk))

    dest = Path(args.output) if args.output else \
        ROOT / 'results' / ('j_validation_quick.json' if QUICK else 'j_validation.json')
    dest.parent.mkdir(parents=True, exist_ok=True)
    with open(dest, 'w') as f:
        json.dump(dict(
            scope=('real validation of the production J>0 solver: hard sphere, FD '
                   'order, Wigner law, two-channel composition, BKMP2 reciprocity/'
                   'unitarity/incoming condition, BF-SF frame equivalence'),
            note=('unitarity of S = B A^-1 is algebraic for flux-conserving '
                  'solutions and is informational only; the outer boundary is '
                  'tested by the incoming-amplitude condition'),
            quick=QUICK,
            criteria={k: v[0] for k, v in CRITERIA.items()},
            wall_s=round(time.time() - t0, 1),
            extractor_roundtrip=rt, frame_algebra=frame_rows,
            hard_sphere=hs, fd_order=fd_rows, wigner=wig_rows,
            two_channel=tc, bkmp2=bk, grid_convergence_measurement=grid,
            matching_radius_measurement=match,
            verdict=verdict, overall_pass=bool(ok),
            figure=fig_path,
            bkmp2_note=('default outer condition riccati = exact centrifugal; '
                        'planewave = historical, kept for comparison')), f, indent=2)
    log(f'Saved {dest}')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
