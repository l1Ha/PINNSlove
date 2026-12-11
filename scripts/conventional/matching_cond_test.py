"""Two-side matching condition-number study (wave-level reference feasibility).

Forward-stabilized fundamental from the wall and backward-stabilized
fundamental from R_hi are matched at interior points; the condition number of
the 2n x 2n matching matrix decides whether a wavefunction-level reference is
numerically feasible (theory section 16).  Diagnostics only.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from src.potentials import WaterPES
from src.conventional.legendre_cc_2d import legendre_potential_matrix


def main():
    pes = WaterPES()
    E_c = 200.0
    n_ch, n_R, n_sub = 12, 400, 4
    E_tot = E_c - pes.De
    R = np.linspace(0.6, 12.0, n_R)
    j = np.arange(n_ch)
    B_rot = pes.Br / pes.re ** 2
    k_ch = np.sqrt(np.maximum((E_c - B_rot * j * (j + 1)) / pes.BR, 0.0))
    Kdiag = np.diag(np.where(k_ch > 0, k_ch, 0) + 0j)

    def W_of(Rg):
        Vm = legendre_potential_matrix(pes, Rg, n_ch)
        C = pes.BR / Rg ** 2 + B_rot
        H = (C[:, None] * (j * (j + 1))[None, :])[:, :, None] \
            * np.eye(n_ch)[None] + Vm - pes.De * np.eye(n_ch)[None]
        return (H - E_tot * np.eye(n_ch)[None]) / pes.BR

    Rs = np.linspace(R[0], R[-1], (n_R - 1) * n_sub + 1)
    Wf = W_of(Rs)

    def sector(ist):
        Wm = 0.5 * (Wf[ist] + Wf[ist + 1])
        lam, V = np.linalg.eigh(Wm)
        sq = np.sqrt(lam.astype(complex)) * dt
        dtl = Rs[1] - Rs[0]
        cs = V @ np.diag(np.cosh(sq)) @ V.conj().T
        safe = np.abs(sq) > 1e-14
        snr = np.where(safe, np.sinh(sq) / np.where(safe, sq, 1.0), 1.0)
        Wsh = V @ np.diag(snr * dt) @ V.conj().T   # W^{-1/2} sinh(S)
        sh = V @ np.diag(np.sqrt(lam.astype(complex))
                         * np.sinh(sq)) @ V.conj().T
        return cs, Wsh, sh

    Rs = np.linspace(R[0], R[-1], (n_R - 1) * n_sub + 1)
    dt = Rs[1] - Rs[0]
    Wf = W_of(Rs)

    X = np.zeros((2 * n_ch, n_ch), dtype=complex)
    X[n_ch:, :] = np.eye(n_ch)
    XL = {}
    for ist in range(len(Rs) - 1):
        cs, Wsh, sh = sector(ist)
        Xu = cs @ X[:n_ch] + Wsh @ X[n_ch:]
        Xd = sh @ X[:n_ch] + cs @ X[n_ch:]
        Q, Rup = np.linalg.qr(Xu)
        sgn = np.diagonal(Rup).copy()
        sgn[sgn == 0] = 1.0
        sgn = sgn / np.abs(sgn)
        Q = Q * sgn[None, :]
        Rup = sgn[:, None] * Rup
        X = np.vstack([Q, Xd @ np.linalg.inv(Rup)])
        if ist % n_sub == 0:
            XL[ist] = X.copy()

    Xb = np.vstack([np.eye(n_ch), -1j * Kdiag])
    XR = {}
    for ist in range(len(Rs) - 1, 0, -1):
        cs, Wsh, sh = sector(ist - 1)
        Xu = cs @ Xb[:n_ch] - Wsh @ Xb[n_ch:]
        Xd = -sh @ Xb[:n_ch] + cs @ Xb[n_ch:]
        Q, Rup = np.linalg.qr(Xu)
        sgn = np.diagonal(Rup).copy()
        sgn[sgn == 0] = 1.0
        sgn = sgn / np.abs(sgn)
        Q = Q * sgn[None, :]
        Rup = sgn[:, None] * Rup
        Xb = np.vstack([Q, Xd @ np.linalg.inv(Rup)])
        if (ist - 1) % n_sub == 0:
            XR[ist - 1] = Xb.copy()

    print('matching-matrix condition number by R:')
    for Rm in (2.0, 3.0, 4.0, 5.0, 6.0, 8.0):
        i = int(np.argmin(np.abs(Rs - Rm)))
        if i not in XL or i not in XR:
            continue
        XLX, XRX = XL[i], XR[i]
        A = np.vstack([np.hstack([XLX[:n_ch], -XRX[:n_ch]]),
                       np.hstack([XLX[n_ch:], -XRX[n_ch:]])])
        print('  R=%.0f: cond = %.3e' % (Rm, np.linalg.cond(A)), flush=True)


if __name__ == '__main__':
    main()
