"""Legendre close-coupling representation of the 2D A+BC scattered wave.

Theory: docs/theory_scattering_2d.md section 14.  Fixed (R-independent)
angular basis phi_j(gamma) = sqrt((2j+1)/2) P_j(cos gamma) -- orthonormal
under dx = sin(gamma) d(gamma) -- so derivative couplings vanish identically
and all coupling lives in the multiplicative potential matrix

    V_jk(R) = int phi_j V(R, gamma) phi_k dx        (Gauss-Legendre, Eq. 36)

The scattered wave (time convention e^{+iEt}) solves

    -B_R u'' + [C(R) j(j+1) + Vmat - De I - i eta s^2] u = src,
    src_j(R) = -sqrt(2) e^{+iKR} Vrel_j0(R),        (Eqs. 37-38)

with the SAME radial 4th-order FD operator and CAP/Dirichlet treatment as the
DVR box reference -- the only difference is the angular discretisation
(global Legendre spectral basis with exact quadrature vs local DVR nodes with
a diagonal potential), which is exactly what makes the comparison an
independent validation of the reference.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.special import eval_legendre

from src.conventional.reference import _fd_second


def legendre_norm(n_ch):
    return np.sqrt((2.0 * np.arange(n_ch) + 1.0) / 2.0)


def legendre_potential_matrix(pes, R, n_ch, n_quad=64):
    """Vmat_jk(R) = <phi_j | V + D_e | phi_k> on Gauss-Legendre nodes.

    Returns (n_R, n_ch, n_ch) complex-free real array."""
    from numpy.polynomial.legendre import leggauss
    x, w = leggauss(n_quad)
    gam = np.arccos(x)
    norm = legendre_norm(n_ch)
    P = norm[:, None] * eval_legendre(np.arange(n_ch)[:, None], x[None, :])
    RR, GG = np.meshgrid(R, gam, indexing='ij')
    Vrel = pes.V_jacobi(pes.re, RR, GG) + pes.De      # (n_R, n_quad)
    return np.einsum('jq,rq,kq,q->rjk', P, Vrel, P, w)


class LegendreCC2D:
    """Scattered-wave close-coupling solve in the Legendre channel basis."""

    def __init__(self, pes, E_c, n_ch=12, n_R=400, R_lo=0.6, R_hi=12.0,
                 cap_start=5.0, cap_eta=100.0, cap_width=2.0):
        self.pes = pes
        self.E_c = float(E_c)
        self.E_tot = E_c + float(pes.V_valence(pes.re, pes.re, pes.theta_e)) + pes.De
        self.n_ch, self.n_R = int(n_ch), int(n_R)
        self.R = np.linspace(R_lo, R_hi, n_R)
        self.h = self.R[1] - self.R[0]
        self.K = float(np.sqrt(E_c / pes.BR))
        self.cap_start, self.cap_eta, self.cap_width = cap_start, cap_eta, cap_width
        self.j = np.arange(self.n_ch)
        self.B_rot = pes.Br / pes.re ** 2
        self.k_ch = np.sqrt(np.maximum(
            (E_c - self.B_rot * self.j * (self.j + 1)) / pes.BR, 0.0))

        Vmat = legendre_potential_matrix(pes, self.R, self.n_ch)
        C = pes.BR / self.R ** 2 + self.B_rot
        s = np.clip((self.R - cap_start) / cap_width, 0.0, None)
        cap = -1j * cap_eta * s ** 2

        D2 = _fd_second(self.n_R, self.h, 4)
        H = sp.kron(-pes.BR * D2, sp.identity(self.n_ch), format='csr')
        rot = (C[:, None] * (self.j * (self.j + 1))[None, :]).reshape(-1)
        H = H + sp.diags(rot)
        pots = (Vmat - pes.De * np.eye(self.n_ch)[None, :, :]
                + cap[:, None, None] * np.eye(self.n_ch)[None, :, :])
        H = H + sp.block_diag([pots[i] for i in range(self.n_R)], format='csr')
        A = (H - self.E_tot * sp.identity(H.shape[0])).astype(complex).tolil()

        # source: -sqrt(2) e^{iKR} Vrel_j0 (theory Eq. 38)
        src = (-np.sqrt(2.0)
               * np.exp(1j * self.K * self.R)[:, None] * Vmat[:, :, 0])
        b = src.reshape(-1)

        # Dirichlet chi_sc = 0 at both walls (all channels)
        for p in list(range(self.n_ch)) + list(range((self.n_R - 1) * self.n_ch,
                                                     self.n_R * self.n_ch)):
            A[p, :] = 0.0
            A[p, p] = 1.0
            b[p] = 0.0
        self.A = A.tocsc()
        self.b = b
        self.u = None

    # ------------------------------------------------------------------
    def solve(self):
        self.u = spla.spsolve(self.A, self.b).reshape(self.n_R, self.n_ch)
        return self.u

    def reconstruct(self, gamma_grid):
        """chi_sc(R_i, gamma) = sum_j u_j(R_i) phi_j(cos gamma)."""
        x = np.cos(np.asarray(gamma_grid, float))
        norm = legendre_norm(self.n_ch)
        P = norm[:, None] * eval_legendre(self.j[:, None], x[None, :])
        return self.u @ P                        # (n_R, n_gamma)

    # ------------------------------------------------------------------
    def transition_probabilities(self, win=(3.5, 4.8)):
        """P_{0->j} = k_j |c_j|^2 / K from the outgoing amplitudes fitted in
        a window before the CAP (theory Eq. 39).  Both directions are fitted;
        the spurious back-reflection level is returned honestly."""
        m = (self.R >= win[0]) & (self.R <= win[1])
        Rw = self.R[m]
        P = np.zeros(self.n_ch)
        back = np.zeros(self.n_ch)
        for jj in range(self.n_ch):
            if self.k_ch[jj] == 0.0:
                continue
            q = fit_q(self.k_ch[jj], self.h)
            M = np.column_stack([np.exp(-1j * q * Rw), np.exp(1j * q * Rw)])
            c, *_ = np.linalg.lstsq(M, self.u[m, jj], rcond=None)
            P[jj] = self.k_ch[jj] * abs(c[0]) ** 2 / self.K
            back[jj] = self.k_ch[jj] * abs(c[1]) ** 2 / self.K
        return P, back


def fit_q(k, h):
    """FD-consistent wavenumber (4th-order): cos(qh) = 4 - sqrt(9 + 3(kh)^2).
    Same closed form as scatter_extract.fit_wavevector."""
    x = k * h
    c = 4.0 - np.sqrt(9.0 + 3.0 * x ** 2)
    return float(np.arccos(np.clip(c, -1.0, 1.0)) / h)
