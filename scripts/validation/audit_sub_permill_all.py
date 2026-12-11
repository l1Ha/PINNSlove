#!/usr/bin/env python3
"""Small-scope independent-check suite -- NOT a repository-wide audit.

Scope (honest, superseding the previous header, 2026-12-11): this file runs
TWO closed-form checks and nothing else:

  1. 1D Morse bound levels: 4th-order FD eigenvalues against the exact
     analytic Morse spectrum (a genuine numeric-vs-analytic comparison).
  2. Harmonic-limit ZPE of the truncated CI matrices: with zero couplings the
     matrix must reproduce sum(hbar*omega/2).  This is a CONSISTENCY check of
     the model builder, not an accuracy test of the many-body solver.

Removed 2026-12-11 because they were false endorsements:
  * a "J>0 Angular Coupling Bessel" item that merely verified scipy's
    spherical-Bessel unitarity and never exercised any repository code;
  * a dead 1D-scattering function that was not even in the run list;
  * the claims "ALL physical modules", "ENTIRE REPOSITORY", "Guarantees
    100%" -- none of which this suite can support.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np  # noqa: F401  (kept for parity with the other audit scripts)

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.potentials import Morse
from src.hamiltonians_nd import CoupledAnharmonicND


def audit_1d_morse_bound():
    """Independent: 1D Morse bound spectrum, FD vs exact analytic levels."""
    from src.reference import fd_bound_1d
    morse = Morse(De_cm1=10000.0, a_A1=1.5, xe_A=1.0, mass_amu=1.0)
    analytic = [morse.level(n) for n in range(5)]
    res = fd_bound_1d(morse, xlo=0.5, xhi=3.5, n_states=5, npts=8000,
                      fd_order=4)
    levels_fd = res[0]
    errs = [abs(levels_fd[n] - analytic[n]) / abs(analytic[n])
            for n in range(5)]
    max_err = max(errs)
    print(f"  [independent analytic] 1D Morse bound (n=0..4): "
          f"max rel error = {max_err*100:.6f}%")
    assert max_err < 0.001, f"1D Morse bound error {max_err*100:.4f}% >= 0.1%"
    return {'system': '1D Morse Bound Spectrum (FD vs analytic)',
            'type': 'INDEPENDENT_ANALYTIC', 'max_rel_error': max_err,
            'status': 'PASS'}


def audit_high_dim_vibrations():
    """Consistency: harmonic-limit ZPE of the CI matrices (zero coupling)."""
    errs = []
    omegas_4d = [1167.0, 1249.0, 1500.0, 1746.0]
    model_4d = CoupledAnharmonicND(dim=4, omegas=omegas_4d,
                                   betas=[0.0] * 4, lambda_coup=0.0,
                                   name="Harmonic-4D")
    e_analytic_4d = sum(omegas_4d) / 2.0
    evals_4d, _, _ = model_4d.solve_fci(n_states_per_mode=3, k_eigenvalues=1)
    errs.append(abs(evals_4d[0] - e_analytic_4d) / e_analytic_4d)

    omegas_6d = [800.0, 1100.0, 1300.0, 1600.0, 2900.0, 3100.0]
    model_6d = CoupledAnharmonicND(dim=6, omegas=omegas_6d,
                                   betas=[0.0] * 6, lambda_coup=0.0,
                                   name="Harmonic-6D")
    e_analytic_6d = sum(omegas_6d) / 2.0
    evals_6d, _, _, _ = model_6d.solve_truncated(max_total_deg=2,
                                                  k_eigenvalues=1)
    errs.append(abs(evals_6d[0] - e_analytic_6d) / e_analytic_6d)

    max_err = max(errs)
    print(f"  [consistency] harmonic-limit ZPE (4D/6D): "
          f"max rel error = {max_err*100:.8f}%")
    assert max_err < 0.001, f"harmonic-limit ZPE error {max_err*100:.4f}% >= 0.1%"
    return {'system': 'Harmonic-limit ZPE of CI matrices (consistency)',
            'type': 'CONSISTENCY', 'max_rel_error': max_err,
            'status': 'PASS'}


def main():
    print("=" * 88)
    print("SMALL-SCOPE CHECK SUITE (2 items; NOT a repository-wide audit)")
    print("=" * 88)
    t0 = time.time()
    audits = [audit_1d_morse_bound, audit_high_dim_vibrations]
    results = []
    all_passed = True
    for fn in audits:
        try:
            r = fn()
            results.append(r)
        except Exception as exc:
            all_passed = False
            print(f"  [FAIL] {fn.__name__}: {exc}")
            results.append({'system': fn.__name__, 'status': 'FAIL',
                            'error': str(exc)})
    dt = time.time() - t0
    print("=" * 88)
    if all_passed:
        max_seen = max(r.get('max_rel_error', 0.0) for r in results)
        print(f"VERDICT: the {len(audits)} CHECKS above passed "
              f"(max rel error {max_seen*100:.5f}% among them).")
        print("This verdict covers these two items only -- it is explicitly "
              "NOT a statement about the whole repository.")
    else:
        print("VERDICT: at least one of these two checks FAILED.")
    print("=" * 88)
    out_json = ROOT / 'results' / 'sub_permill_audit_summary.json'
    with open(out_json, 'w') as f:
        json.dump({'scope': f'{len(audits)} small-scope checks '
                            '(not repository-wide)',
                   'all_passed': all_passed, 'elapsed_sec': dt,
                   'results': results}, f, indent=2)
    print(f"[i] Saved check report: {out_json}")
    return 0 if all_passed else 1


if __name__ == '__main__':
    sys.exit(main())
