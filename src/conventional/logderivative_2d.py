"""Johnson log-derivative propagation for the 2D scattered wave (Legendre
close-coupling basis) -- the non-box physical reference.

Theory: docs/theory_scattering_2d.md section 15.

Why (evidence, server xb002, 2026-11-28/29): BOTH box formulations fail the
flux-closure test on the deep water well --
  * full wave + multichannel outgoing Robin: |S| ~ 5e4, box dependence ~1e5
    (the global (H - E) matrix is near-singular at the dense well
    quasi-levels);
  * scattered wave + CAP + Dirichlet: grid-converged but carries ZERO
    outgoing flux (sum P = 6e-4) -- a box-resonance-dominated standing
    response, not the Lippmann-Schwinger state;
  * a raw fundamental-matrix propagation from the wall grows like e^{kappa R}
    (~1e17 across the core) and destroys the O(1) solution by cancellation.
The Johnson log-derivative form Y = u' u^{-1} stays O(k) everywhere, never
forms a global matrix, and delivers the S-matrix directly from the boundary
condition -- no source term, no inhomogeneous solve, no CAP.  The acceptance
criterion is exact flux closure: sum_j |S_j0|^2 k_j / k_0 = 1.

Method (frozen-coefficient sectors):
    u'' = W(R) u,   W = (H_ch(R) - E_tot)/B_R   (real symmetric here),
    sector of width dt with frozen W:  S_sec = sqrt(W) dt,
        u2  =  cosh(S_sec) u1 + W^{-1/2} sinh(S_sec) u1'
        u2' = W^{1/2} sinh(S_sec) u1 + cosh(S_sec) u1'
    log-derivative map (from u2' = Y2 u2 with u1' = Y1 u1):
        Y2 = [cosh(S) Y1 + sinh(S)] [W^{-1/2} sinh(S) Y1 + cosh(S)]^{-1}.
    Start at R_lo (regular solution, Y = +infinity limit of the first
    sector):  Y = W^{1/2} coth(S) on the first sub-step.
    At R_hi the physical state is
        u_j = delta_{j0} e^{+i k_j R_hi} + S_{j0} e^{-i k_j R_hi}
    (unit incoming VALUE amplitude, time convention e^{+iEt}: incoming =
    e^{+ikR} moving toward -R), and u' = Y u gives
        s = e^{+i k R_hi} (iK + Y)^{-1} (iK - Y) e_0,
    with s = S_{:,0}, K = diag(k_j) (closed channels: k_j = i kappa_j).
    Probabilities P_{0->j} = k_j |S_j0|^2 / k_0.
"""
from __future__ import annotations

import numpy as np
import scipy.linalg as sla

from src.conventional.legendre_cc_2d import legendre_potential_matrix


class Johnson2D:
    """Log-derivative propagation delivering the S-matrix column for the
    incoming channel j=0."""

    def __init__(self, pes, E_c, n_ch=12, n_R=400, R_lo=0.6, R_hi=12.0,
                 n_sub=4):
        self.pes = pes
        self.E_c = float(E_c)
        self.E_tot = E_c + float(pes.V_valence(pes.re, pes.re, pes.theta_e)) + pes.De
        self.n_ch, self.n_R = int(n_ch), int(n_R)
        self.R = np.linspace(R_lo, R_hi, n_R)
        self.h = self.R[1] - self.R[0]
        self.K = float(np.sqrt(E_c / pes.BR))
        self.j = np.arange(self.n_ch)
        self.B_rot = pes.Br / pes.re ** 2
        jj = self.j * (self.j + 1)
        self.k_ch = np.sqrt(np.maximum((E_c - self.B_rot * jj) / pes.BR, 0.0))
        closed = self.k_ch == 0.0
        self.kappa = np.where(closed, np.sqrt(
            np.maximum((self.B_rot * jj - E_c) / pes.BR, 0.0)), 0.0)
        self.K_diag = np.diag(np.where(closed, 1j * self.kappa, self.k_ch))
        self.Vmat = legendre_potential_matrix(pes, self.R, self.n_ch)
        self.n_sub = int(n_sub)
        self.Y_end = None
        self.S_col = None
        self.P = None

    # ------------------------------------------------------------------
    def _W_nodes(self):
        C = self.pes.BR / self.R ** 2 + self.B_rot
        rot = (C[:, None] * (self.j * (self.j + 1))[None, :])
        H = rot[:, :, None] * np.eye(self.n_ch)[None, :, :] \
            + self.Vmat - self.pes.De * np.eye(self.n_ch)[None, :, :]
        return (H - self.E_tot * np.eye(self.n_ch)[None, :, :]) / self.pes.BR

    # ------------------------------------------------------------------
    def propagate(self, verbose=True):
        """Stabilized fundamental-solution propagation with the exact
        multichannel Robin condition pinning the unit incoming amplitude.

        The naive Y = u'u^{-1} form is numerically unstable here: the deep
        closed channels pump its off-diagonal elements to ~1e10 through the
        strongly-coupled core (measured).  The cure is the standard
        stabilized-fundamental form: propagate [u; u'] with QR
        re-orthonormalization (the span is propagated EXACTLY by the
        symplectic sector maps, so flux conservation is preserved to
        roundoff), and impose the physical Robin condition
            u'(R_hi) + iK u(R_hi) = 2 iK e^{+iK R_hi} e_0
        -- identical in convention to the validated 1D Morse solver -- as an
        n x n solve on the final (actual-unit) fundamental.  No global matrix
        is ever formed; no CAP is needed.
        """
        n = self.n_ch
        # fine grid with W evaluated DIRECTLY on it (no node interpolation)
        Rs = np.linspace(self.R[0], self.R[-1],
                         (self.n_R - 1) * self.n_sub + 1)
        Vf = legendre_potential_matrix(self.pes, Rs, self.n_ch)
        C = self.pes.BR / Rs ** 2 + self.B_rot
        rot = (C[:, None] * (self.j * (self.j + 1))[None, :])
        H = rot[:, :, None] * np.eye(self.n_ch)[None, :, :] \
            + Vf - self.pes.De * np.eye(self.n_ch)[None, :, :]
        Wf = (H - self.E_tot * np.eye(self.n_ch)[None, :, :]) / self.pes.BR
        dt = Rs[1] - Rs[0]

        X = np.zeros((2 * n, n), dtype=complex)   # stored fundamental
        X[n:, :] = np.eye(n)                      # u(R_lo)=0, u'(R_lo)=I
        for ist in range(len(Rs) - 1):
            Wm = 0.5 * (Wf[ist] + Wf[ist + 1])
            lam, V = np.linalg.eigh(Wm)
            sq = np.sqrt(lam.astype(complex)) * dt
            cs = V @ np.diag(np.cosh(sq)) @ V.conj().T
            snr = np.where(np.abs(sq) > 1e-14,
                           np.sinh(sq) / np.where(np.abs(sq) > 1e-14, sq, 1.0),
                           1.0)
            Wsh = V @ np.diag(snr) @ V.conj().T   # W^{-1/2} sinh(S)
            sh = V @ np.diag(np.sqrt(lam.astype(complex))
                             * np.sinh(sq)) @ V.conj().T   # W^{1/2} sinh(S)
            Xraw_u = cs @ X[:n] + Wsh @ X[n:]
            Xraw_d = sh @ X[:n] + cs @ X[n:]
            Q, Rup = np.linalg.qr(Xraw_u)
            sgn = np.diagonal(Rup).copy()
            sgn[sgn == 0] = 1.0
            sgn = sgn / np.abs(sgn)
            Q = Q * sgn[None, :]
            Rup = sgn[:, None] * Rup
            X = np.vstack([Q, Xraw_d @ np.linalg.inv(Rup)])

        # Robin BC at R_hi solved DIRECTLY in the stored (orthonormal) basis:
        # any solution of the ODE with u(R_lo)=0 is X_s @ y; the accumulated
        # M (condition ~1e17 for n_ch>1) is never formed.  The n x n system
        #   (X'_s + iK X_s) y = 2 iK e^{+iK R_hi} e_0
        # is then conditioning of an orthonormal basis only.
        e0 = np.zeros(n, dtype=complex)
        e0[0] = np.exp(1j * self.K * self.R[-1])
        Bbc = X[n:] + 1j * self.K_diag @ X[:n]
        y, *_ = np.linalg.lstsq(Bbc, 2j * self.K_diag @ e0, rcond=None)
        u_hi = X[:n] @ y
        du_hi = X[n:] @ y
        # outgoing amplitudes for OPEN channels (closed: k=0, undefined -> 0)
        S = np.zeros(n, dtype=complex)
        op = self.k_ch > 0
        S[op] = np.exp(1j * self.k_ch[op] * self.R[-1]) \
            * (u_hi[op] - du_hi[op] / (1j * self.k_ch[op])) / 2.0
        self.S_col = S
        self.P = np.where(op, self.k_ch * np.abs(S) ** 2 / self.K, 0.0)
        self.y_ = y
        self.X_end = X
        self.Rs = Rs
        if verbose:
            n_open = int((self.k_ch > 0).sum())
            print(f'  propagation: {len(Rs)} sub-steps; '
                  f'unitarity sum P_j (open) = {self.P.sum():.8f}; '
                  f'P[:6] = {np.round(self.P[:6], 5)}', flush=True)
        return self.S_col, self.P

    # ------------------------------------------------------------------
    def reconstruct_wave(self, verbose=True):
        """Full wave on the fine grid by LEFTWARD propagation of the single
        boundary state from R_hi (exact inverse sector map; a single state
        vector, so no fundamental-matrix growth):

            [u; u'](R_hi) = [e_plus + E^- s ; iK (e_plus - E^- s)]
            backward step: [u; u'](R1) = [[c, -Wsh],[-sh, c]] [u; u'](R2)

        (Phi^{-1} = [[c,-Wsh],[-sh,c]] exactly, since cosh^2 - sinh^2 = 1 and
        all three matrices are functions of the same W.)  Returns
        (Rs_fine, u_full_fine)."""
        n = self.n_ch
        self.propagate(verbose=False)
        Rs = self.Rs
        dt = Rs[1] - Rs[0]
        # recompute W on the fine grid (same as propagate)
        Vf = legendre_potential_matrix(self.pes, Rs, self.n_ch)
        C = self.pes.BR / Rs ** 2 + self.B_rot
        rot = (C[:, None] * (self.j * (self.j + 1))[None, :])
        H = rot[:, :, None] * np.eye(self.n_ch)[None, :, :] \
            + Vf - self.pes.De * np.eye(self.n_ch)[None, :, :]
        Wf = (H - self.E_tot * np.eye(self.n_ch)[None, :, :]) / self.pes.BR

        e_plus = np.zeros(n, dtype=complex)
        e_plus[0] = np.exp(1j * self.K * self.R[-1])
        Em = np.diag(np.exp(-1j * self.k_ch * self.R[-1]))
        state = np.concatenate([e_plus + Em @ self.S_col,
                                1j * self.K_diag @ (e_plus - Em @ self.S_col)])
        u_shape = np.empty((len(Rs), n), dtype=complex)
        u_shape[-1] = state[:n]
        log_scale = 0.0
        for ist in range(len(Rs) - 1, 0, -1):
            Wm = 0.5 * (Wf[ist] + Wf[ist - 1])
            lam, V = np.linalg.eigh(Wm)
            sq = np.sqrt(lam.astype(complex)) * dt
            cs = V @ np.diag(np.cosh(sq)) @ V.conj().T
            snr = np.where(np.abs(sq) > 1e-14,
                           np.sinh(sq) / np.where(np.abs(sq) > 1e-14, sq, 1.0),
                           1.0)
            Wsh = V @ np.diag(snr) @ V.conj().T
            sh = V @ np.diag(np.sqrt(lam.astype(complex))
                             * np.sinh(sq)) @ V.conj().T
            state = np.concatenate([cs @ state[:n] - Wsh @ state[n:],
                                    -sh @ state[:n] + cs @ state[n:]])
            # renormalize: marching leftward through the forbidden core, the
            # roundoff-seeded growing mode overflows; the SHAPE is what we
            # need (the absolute scale is fixed at R_hi by the S-matrix)
            nrm = np.max(np.abs(state))
            if not np.isfinite(nrm):
                u_shape[:ist] = np.nan
                break
            if nrm > 1e100:
                state = state / nrm
                log_scale += np.log(nrm)
            u_shape[ist - 1] = state[:n]
        self.u_shape_fine = u_shape
        self.wave_log_scale = log_scale
        pick = np.linspace(0, len(Rs) - 1, self.n_R).round().astype(int)
        self.u_shape_nodes = u_shape[pick]
        if verbose:
            finite = np.isfinite(u_shape[:, 0])
            print(f'  wave reconstruction: shape stored down to R = '
                  f'{Rs[finite][0] if finite.any() else float("nan"):.2f}; '
                  f'log_scale = {log_scale:.1f}', flush=True)
        return Rs, u_shape

    # ------------------------------------------------------------------
    def box_dependence(self, R_hi2=9.0, n_R2=300, verbose=False):
        """max |S(R_hi) - S(R_hi')| over the open channels -- the physical
        radiation condition must be box-independent (unlike the Robin and CAP
        box formulations, which moved by 1e5)."""
        alt = Johnson2D(self.pes, self.E_c, n_ch=self.n_ch, n_R=n_R2,
                        R_lo=self.R[0], R_hi=R_hi2, n_sub=self.n_sub)
        s2, P2 = alt.propagate(verbose=verbose)
        n_open = int((self.k_ch > 0).sum())
        return float(np.max(np.abs(self.S_col[:n_open] - s2[:n_open])))

    # ------------------------------------------------------------------
    def grid_convergence(self, n_sub2=None, n_R2=None):
        """max |S - S_ref| with a finer sub-step grid."""
        n_sub2 = n_sub2 or self.n_sub * 2
        n_R2 = n_R2 or self.n_R
        alt = Johnson2D(self.pes, self.E_c, n_ch=self.n_ch, n_R=n_R2,
                        R_lo=self.R[0], R_hi=self.R[-1], n_sub=n_sub2)
        s2, P2 = alt.propagate(verbose=False)
        n_open = int((self.k_ch > 0).sum())
        return float(np.max(np.abs(self.S_col[:n_open] - s2[:n_open])))
