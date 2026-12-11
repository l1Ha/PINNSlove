"""Johnson-style stabilized propagation for the 2D scattered wave (Legendre
close-coupling basis) -- the non-box physical reference, plus the
wavefunction-level reconstruction from the same propagation.

Theory: docs/theory_scattering_2d.md sections 15 (S-matrix reference) and
16 (correction, parameter convergence, asymptotic matching, wavefunction
reconstruction).

Why propagation (evidence, server xb002, 2026-11-28/29): BOTH box
formulations fail the flux-closure test on the deep water well --
  * full wave + multichannel outgoing Robin: |S| ~ 5e4, box dependence ~1e5
    (the global (H - E) matrix is near-singular at the dense well
    quasi-levels);
  * scattered wave + CAP + Dirichlet: grid-converged but carries ZERO
    outgoing flux (sum P = 6e-4) -- a box-resonance-dominated standing
    response, not the Lippmann-Schwinger state;
  * a raw fundamental-matrix propagation from the wall grows like e^{kappa R}
    and destroys the O(1) solution by cancellation.
The stabilized propagation never forms a global matrix, no CAP, no source
term; it delivers an exactly flux-conserving S column for any fixed
discretisation.  Parameter convergence (n_ch >= 48 for this sharply
anisotropic model, R_lo = 0.3, n_quad = 192, n_sub = 16, R_hi = 12) is a
separate, measured question -- see section 16.2.

Method (frozen-coefficient sectors):
    u'' = W(R) u,   W = (H_ch(R) - E_tot)/B_R   (real symmetric here),
    sector of width dt with frozen W:  S_sec = sqrt(W) dt,
        u2  =  cosh(S) u1 + W^{-1/2} sinh(S) u1'
        u2' = W^{1/2} sinh(S) u1 + cosh(S) u1'
    (sector_blocks; exact for constant W, symplectic for any symmetric W;
    W^{-1/2} sinh(S) = dt sinh(S)/S -- the dt is NOT optional, see 16.1).
    The fundamental F (all solutions with u(R_lo)=0, u'(R_lo)=1) is
    propagated with a QR re-orthonormalisation per sector; the stored
    factors are the exact span update.

Asymptotic matching at R_hi (asymptotic_rows): per open channel the exact
centrifugal reference (Riccati-Bessel F = x j_j(x), G = -x y_j(x)):
        u_j = a_j I_j(R) + b_j O_j(R),
        I = (F - iG)/(-i) -> e^{+i(kR - j pi/2)}   (incoming, unit amplitude)
        O = (F + iG)/i    -> e^{-i(kR - j pi/2)}   (outgoing)
    closed channels: kappa_j u + u' = 0 (decaying branch).  The physical
    state has a = e_0; b = S column; P_{0->j} = k_j |b_j|^2 / K.

Wavefunction-level reconstruction (reconstruct_wave_stable): the stored
local factors Rup_k (F_{k+1} = X_{k+1} Rup_k M_k) give the physical
coefficients backwards, z_k = Rup_k^{-1} z_{k+1}, with u(R_k) = X_k[:n] z_k
-- the D^{-1} idea of Johnson's renormalised propagation, no particular
solution, no two-side matching, exact to roundoff.
"""
from __future__ import annotations

import numpy as np
import scipy.linalg as sla

from src.conventional.legendre_cc_2d import legendre_potential_matrix


def sector_blocks(W, h):
    """Exact propagator blocks for one sector of width h with frozen W:

        u2  = cosh(S) u1 + W^{-1/2} sinh(S) u1'
        u2' = W^{1/2} sinh(S) u1 + cosh(S) u1'        (S = sqrt(W) h)

    returned as (cs, Wsh, sh) = (cosh S, W^{-1/2} sinh S, W^{1/2} sinh S).
    Symplectic for any symmetric W: cs^2 - Wsh*sh = I.  The W^{-1/2} factor
    is sinh(S)/sqrt(W) = h * sinh(S)/S -- the h is not optional."""
    lam, V = np.linalg.eigh(W)
    sq = np.sqrt(lam.astype(complex)) * h
    cs = V @ np.diag(np.cosh(sq)) @ V.conj().T
    safe = np.abs(sq) > 1e-14
    snr = np.where(safe, np.sinh(sq) / np.where(safe, sq, 1.0), 1.0)
    Wsh = V @ np.diag(snr * h) @ V.conj().T
    sh = V @ np.diag(np.sqrt(lam.astype(complex)) * np.sinh(sq)) @ V.conj().T
    return cs, Wsh, sh


def riccati_bessel(k, lam_j, R):
    """Riccati-Bessel reference for an open channel at radius R:

        F = x j_j(x),  G = -x y_j(x),  x = kR,    with F', G' d/dR.
    Both solve u'' = (j(j+1)/R^2 - k^2) u exactly."""
    from scipy.special import spherical_jn, spherical_yn

    x = k * R
    F = x * spherical_jn(lam_j, x)
    G = -x * spherical_yn(lam_j, x)
    if lam_j >= 1:
        xj = x * spherical_jn(lam_j - 1, x)
        xy = x * spherical_yn(lam_j - 1, x)
    else:
        xj = np.cos(x)
        xy = np.sin(x)
    Fp = k * (xj - lam_j * spherical_jn(lam_j, x))
    Gp = -k * (xy - lam_j * spherical_yn(lam_j, x))
    return F, G, Fp, Gp


def reference_basis(k, lam_j, R):
    """Incoming/outgoing reference VALUES (I, O) with unit amplitude:
        I = (F - iG)/(-i) -> e^{+i(kR - j pi/2)},  O -> e^{-i(...)}."""
    F, G, _, _ = riccati_bessel(k, lam_j, R)
    return (F - 1j * G) / (-1j), (F + 1j * G) / 1j


def asymptotic_rows(k_ch, kappa, R, j_ord):
    """Per-channel incoming/outgoing decomposition at radius R.

    For an OPEN channel the exact asymptotic reference is the centrifugal
    one, u'' = (j(j+1)/R^2 - k^2) u (theory section 16.4): the incoming
    amplitude is a = alpha u + beta u' and the outgoing amplitude
    b = gamma u + delta u' in the Riccati-Bessel basis.  For a CLOSED
    channel the a = 0 condition is the decaying e^{-kappa R} branch:
    kappa u + u' = 0.

    Returns (alpha, beta, gamma, delta), all length n_ch complex."""
    n = len(k_ch)
    alpha = np.zeros(n, dtype=complex)
    beta = np.zeros(n, dtype=complex)
    gamma = np.zeros(n, dtype=complex)
    delta = np.zeros(n, dtype=complex)
    for jj in range(n):
        if k_ch[jj] > 0:
            F, G, Fp, Gp = riccati_bessel(k_ch[jj], int(j_ord[jj]), R)
            In = (F - 1j * G) / (-1j)
            Out = (F + 1j * G) / 1j
            Inp = (Fp - 1j * Gp) / (-1j)
            Outp = (Fp + 1j * Gp) / 1j
            Wr = In * Outp - Inp * Out
            alpha[jj] = Outp / Wr
            beta[jj] = -Out / Wr
            gamma[jj] = -Inp / Wr
            delta[jj] = In / Wr
        else:
            alpha[jj] = kappa[jj]
            beta[jj] = 1.0
    return alpha, beta, gamma, delta


class Johnson2D:
    """Log-derivative propagation delivering the S-matrix column for the
    incoming channel j=0."""

    def __init__(self, pes, E_c, n_ch=12, n_R=400, R_lo=0.6, R_hi=12.0,
                 n_sub=4, n_quad=64):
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
        self.Vmat = legendre_potential_matrix(pes, self.R, self.n_ch,
                                              n_quad=n_quad)
        self.n_sub = int(n_sub)
        self.n_quad = int(n_quad)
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
    def propagate(self, verbose=True, store_basis=False):
        """Stabilized fundamental-solution propagation with the exact
        centrifugal asymptotic condition pinning the incoming amplitude.

        The naive Y = u'u^{-1} form is numerically unstable here: the deep
        closed channels pump its off-diagonal elements to ~1e10 through the
        strongly-coupled core (measured).  The cure is the standard
        stabilized-fundamental form: propagate [u; u'] with QR
        re-orthonormalization (the span is propagated EXACTLY by the
        symplectic sector maps, so flux conservation is preserved to
        roundoff).  The physical state has incoming amplitude e_0; that
        condition is imposed per channel via asymptotic_rows() in the stored
        orthonormal basis (open: exact Riccati-Bessel centrifugal reference;
        closed: decaying branch kappa u + u' = 0).  No global matrix is ever
        formed; no CAP is needed.

        store_basis=True retains the sector triangular factors Rup_k and the
        re-orthonormalized bases X_k at every fine node (plus Wf/Rs), which
        is what the exact coefficient-recurrence reconstruction in
        reconstruct_wave_stable() needs.  Memory ~4n^2N bytes (12 MB at
        n_ch=12, 1597 fine nodes).
        """
        n = self.n_ch
        n_quad = getattr(self, 'n_quad', 64)
        # fine grid with W evaluated DIRECTLY on it (no node interpolation)
        Rs = np.linspace(self.R[0], self.R[-1],
                         (self.n_R - 1) * self.n_sub + 1)
        Vf = legendre_potential_matrix(self.pes, Rs, self.n_ch,
                                       n_quad=n_quad)
        C = self.pes.BR / Rs ** 2 + self.B_rot
        rot = (C[:, None] * (self.j * (self.j + 1))[None, :])
        H = rot[:, :, None] * np.eye(self.n_ch)[None, :, :] \
            + Vf - self.pes.De * np.eye(self.n_ch)[None, :, :]
        Wf = (H - self.E_tot * np.eye(self.n_ch)[None, :, :]) / self.pes.BR
        dt = Rs[1] - Rs[0]

        X = np.zeros((2 * n, n), dtype=complex)   # stored fundamental
        X[n:, :] = np.eye(n)                      # u(R_lo)=0, u'(R_lo)=I
        Rup_list, X_list = [], []
        for ist in range(len(Rs) - 1):
            Wm = 0.5 * (Wf[ist] + Wf[ist + 1])
            cs, Wsh, sh = sector_blocks(Wm, dt)
            Xraw_u = cs @ X[:n] + Wsh @ X[n:]
            Xraw_d = sh @ X[:n] + cs @ X[n:]
            Q, Rup = np.linalg.qr(Xraw_u)
            sgn = np.diagonal(Rup).copy()
            sgn[sgn == 0] = 1.0
            sgn = sgn / np.abs(sgn)
            Q = Q * sgn[None, :]
            Rup = sgn[:, None] * Rup
            X = np.vstack([Q, Xraw_d @ np.linalg.inv(Rup)])
            if store_basis:
                Rup_list.append(Rup)
                X_list.append(X)

        # Physical asymptotic condition at R_hi solved DIRECTLY in the
        # stored (orthonormal) basis: any solution of the ODE with u(R_lo)=0
        # is X_s @ y; the accumulated M (condition ~1e17 for n_ch>1) is
        # never formed.  Per channel the incoming amplitude is
        #     a_j = alpha_j u_j + beta_j u_j'
        # with the EXACT centrifugal reference (Riccati-Bessel, open) or the
        # decaying branch (closed, a_j = 0 <=> kappa_j u + u' = 0).  The
        # physical state has a = e_0, so the n x n system is
        #     (alpha X_u + beta X_d) y = e_0.
        op = self.k_ch > 0
        alpha, beta, gamma, delta = asymptotic_rows(
            self.k_ch, self.kappa, self.R[-1], self.j)
        rows_a = alpha[:, None] * X[:n] + beta[:, None] * X[n:]
        norms = np.linalg.norm(rows_a, axis=1)
        norms[norms == 0] = 1.0
        rows_a = rows_a / norms[:, None]
        e0 = np.zeros(n, dtype=complex)
        e0[0] = 1.0 / norms[0]
        y, *_ = np.linalg.lstsq(rows_a, e0, rcond=None)
        u_hi = X[:n] @ y
        du_hi = X[n:] @ y
        rows_b = gamma[:, None] * X[:n] + delta[:, None] * X[n:]
        S = rows_b @ y
        S[~op] = 0.0
        self.S_col = S
        self.P = np.where(op, self.k_ch * np.abs(S) ** 2 / self.K, 0.0)
        self.y_ = y
        self.X_end = X
        self.Rs = Rs
        if store_basis:
            self.Rup_list = Rup_list
            self.X_list = X_list
            self.W_fine = Wf
            self.dt_fine = dt
        if verbose:
            n_open = int((self.k_ch > 0).sum())
            print(f'  propagation: {len(Rs)} sub-steps; '
                  f'unitarity sum P_j (open) = {self.P.sum():.8f}; '
                  f'P[:6] = {np.round(self.P[:6], 5)}', flush=True)
        return self.S_col, self.P

    # ------------------------------------------------------------------
    def reconstruct_wave_stable(self, verbose=True):
        """Exact coefficient-recurrence reconstruction of the physical wave
        on the fine propagation grid (theory section 16).

        Algebra.  The stabilized propagation maintains

            F(R_k) = X_k M_k,    M_0 = I,    M_{k+1} = Rup_k M_k,

        where F(R_k) is the true 2n x n fundamental matrix of all solutions
        with u(R_lo) = 0, u'(R_lo) = 1, and X_k is the orthonormalized
        basis produced by the QR step.  The asymptotic condition at R_hi
        (asymptotic_rows) returns the coefficient vector y with
        u(R_hi) = X_{N-1} y, hence the coefficients in the LOCAL basis obey

            z_{N-1} = y,     z_k = Rup_k^{-1} z_{k+1},
            u(R_k) = X_k[:n] z_k,     u'(R_k) = X_k[n:] z_k.

        This is Johnson's renormalized-propagation idea: instead of forming
        M (whose entries span the e^{int kappa dR} growth) or its inverse,
        the physical coefficients are carried backwards one triangular
        solve at a time.  The stored upper block is exactly orthonormal
        (Q from QR), so |z_k| = |u(R_k)| pointwise -- the coefficient
        vector lives at the physical wave scale and no actual-unit
        fundamental matrix or particular solution is ever formed.

        A per-step rescaling (mantissa/exponent bookkeeping) is retained as
        a guard against any residual growth; the counters in the returned
        info dict state honestly how often it triggered.  The reconstruction
        is reported as TRUSTWORTHY only if
            (a) no triangular factor was singular,
            (b) the open-channel invariant flux is constant along the grid,
            (c) the far-field fit reproduces the incoming unit amplitude
                and the Johnson S column (checked by the caller).

        Returns (Rs, u, du, info); u, du are (N, n_ch) complex arrays on the
        fine grid (N = (n_R-1)*n_sub+1 points)."""
        n = self.n_ch
        if getattr(self, 'Rup_list', None) is None:
            self.propagate(verbose=False, store_basis=True)
        Rs = self.Rs
        N = len(Rs)
        z = self.y_.copy()
        u = np.zeros((N, n), dtype=complex)
        du = np.zeros((N, n), dtype=complex)
        # node N-1 is exact in the stored final basis
        u[-1] = self.X_end[:n] @ z
        du[-1] = self.X_end[n:] @ z
        scale = 0.0
        n_sing = n_rescale = 0
        max_abs_z = float(np.max(np.abs(z)))
        for k in range(N - 2, -1, -1):
            Rk = self.Rup_list[k]
            try:
                z = sla.solve_triangular(Rk, z, lower=False,
                                         check_finite=False)
            except Exception:
                # a truly singular sector factor would already have broken
                # the forward QR step (inv(Rup)); count it honestly anyway
                n_sing += 1
                z = np.linalg.lstsq(Rk, z, rcond=None)[0]
            mz = float(np.max(np.abs(z)))
            max_abs_z = max(max_abs_z, mz)
            if mz > 1e100 or 0.0 < mz < 1e-100:
                z = z / mz
                scale += np.log10(mz)
                n_rescale += 1
            fac = 10.0 ** scale
            if k == 0:
                # X_0 = [0; I]:  u(R_lo) = 0 exactly, u'(R_lo) = z_0
                du[0] = z * fac
            else:
                Xk = self.X_list[k - 1]
                u[k] = (Xk[:n] @ z) * fac
                du[k] = (Xk[n:] @ z) * fac
        self.u_fine = u
        self.du_fine = du
        info = dict(n_nodes=int(N), n_singular=int(n_sing),
                    n_rescale=int(n_rescale), max_abs_z=float(max_abs_z),
                    max_abs_u=float(np.nanmax(np.abs(u))),
                    finite=bool(np.all(np.isfinite(u))
                                and np.all(np.isfinite(du))))
        if verbose:
            print(f'  stable reconstruction: {N} nodes, |u|max = '
                  f'{info["max_abs_u"]:.3e}, |z|max = {max_abs_z:.3e}, '
                  f'singular solves = {n_sing}, rescale events = '
                  f'{n_rescale}, finite = {info["finite"]}', flush=True)
        return Rs, u, du, info

    # ------------------------------------------------------------------
    def box_dependence(self, R_hi2=9.0, n_R2=300, mask=None, verbose=False):
        """max |S(R_hi) - S(R_hi')| over the open channels (or over a caller
        supplied channel mask) -- the physical radiation condition must be
        box-independent.  The extremes are compared on the SAME fine-grid
        spacing, so this isolates the box size from the sub-step error."""
        alt = Johnson2D(self.pes, self.E_c, n_ch=self.n_ch, n_R=n_R2,
                        R_lo=self.R[0], R_hi=R_hi2, n_sub=self.n_sub,
                        n_quad=getattr(self, 'n_quad', 64))
        s2, P2 = alt.propagate(verbose=verbose)
        if mask is None:
            mask = self.k_ch > 0
        mask = np.asarray(mask, dtype=bool)
        return float(np.max(np.abs(self.S_col[mask] - s2[mask])))

    # ------------------------------------------------------------------
    def grid_convergence(self, n_sub2=None, n_R2=None):
        """max |S - S_ref| with a finer sub-step grid."""
        n_sub2 = n_sub2 or self.n_sub * 2
        n_R2 = n_R2 or self.n_R
        alt = Johnson2D(self.pes, self.E_c, n_ch=self.n_ch, n_R=n_R2,
                        R_lo=self.R[0], R_hi=self.R[-1], n_sub=n_sub2,
                        n_quad=getattr(self, 'n_quad', 64))
        s2, P2 = alt.propagate(verbose=False)
        n_open = int((self.k_ch > 0).sum())
        return float(np.max(np.abs(self.S_col[:n_open] - s2[:n_open])))
