"""2-D finite-difference frequency-domain (FDFD) solver for the TE (Hz) W1 problem, with an adjoint gradient (Phase 8, pure NumPy/SciPy).

Physics and conventions (identical to MEEP/MPB and ``extract.MEEP_SIGN = +1``)
    Time dependence exp(-i omega t), a = c = 1, omega = 2 pi f.  For TE polarization (Hz out of plane) Maxwell's equations reduce to
        d/dx( eta d Hz/dx ) + d/dy( eta d Hz/dy ) + omega^2 Hz = -s(x, y),      eta = 1 / eps,
    with Ey = -i (d Hz/dx) / (omega eps).  A right-going wave is Hz ~ exp(+i k x), so a delay tau multiplies a field by exp(+i omega tau).

Discretization
    Hz lives on pixel centers x_i = x_min + i/res, y_j = y_min + (j + 1/2)/res.  x_min is an integer multiple of the lattice constant,
    so integer x fall on pixel centers (as in ``w1fdtd``): the reference planes see the same periodic Bloch profile in every run.
    eta on the x- and y-edges is the arithmetic mean of the cell-center eta values (harmonic mean of eps; selected in Phase 8A
    by agreement with MPB, see docs/phase8_report.md).  Cell-center eps of the fixed holes is the supersampled area average.
    Boundaries: stretched-coordinate PML in x (s_x = 1 + i sigma(x)/omega, quadratic grading; the crystal continues inside it,
    as in the MEEP runs) and Dirichlet walls in y outside the last hole row.  In y no PML is needed: the operating band lies in the
    TE band gap, so nothing propagates transversely; the guided mode decays by orders of magnitude over J = 6 rows.

Two-port extraction (modal, as in Phases 2-4)
    The plain-W1 reference run supplies the forward guided-mode fields (Ey, Hz) on the input plane x = -d_mon and the output plane
    x = L_d + d_mon (Ey from a central difference of Hz).  On each plane the total field of a device run is split into forward and
    backward amplitudes with the Lorentz-reciprocity overlap of ``guided.project`` (forward mode and its time-reversed partner).
    S21 = a_f(out)/a_f(in) and S11 = a_b(in)/a_f(in); both are relative to the plain W1 of the same length (the reference has
    a_f = 1 on both planes).  Taking the ratio to the *measured* incident amplitude makes S21 independent of anything that re-reflects
    on the source side (Phase 8 Revision 3: a single-plane normalization to the reference incident wave allowed |t| > 1).

Adjoint
    For an objective J(x_1..x_F) of the solutions of A_f x_f = b_f, with g_f = dJ/dx_f (holomorphic Wirtinger derivative, J real):
        dJ = -2 Re sum_f lambda_f^T (dA_f) x_f,   A_f^T lambda_f = g_f.
    A_f depends on the design only through eta on the edges, and the x term of A_f is L diag(eta_x) R, so
        dJ/d eta_x = -2 Re sum_f (L^T lambda_f) * (R x_f)   (elementwise), and likewise in y.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

SQRT3 = math.sqrt(3.0)


# ---------------------------------------------------------------------------------------------------------------- grid / geometry
@dataclass(frozen=True)
class Layout:
    """W1 device layout along x (lattice units).  The device section is 0 <= x <= L_d; plain W1 everywhere else."""
    L_d: int = 6                 # device-section length (periods)
    d_mon: int = 3               # reference planes at x = -d_mon and x = L_d + d_mon
    d_src: int = 6               # line source at x = -d_src
    lead_pad: int = 2            # plain W1 between the outermost plane / the source and the PML
    dpml: int = 10               # x-PML thickness (periods)
    J: int = 6                   # hole rows on each side of the defect
    r: float = 0.30
    eps: float = 12.0
    res: int = 20
    y_wall: float = 0.55         # Dirichlet wall this far beyond the center of the last row

    @property
    def x_min(self):
        return -(self.d_src + self.lead_pad + self.dpml)

    @property
    def x_max(self):
        return self.L_d + self.d_mon + self.lead_pad + self.dpml

    @property
    def nx(self):
        return int(round((self.x_max - self.x_min) * self.res))

    @property
    def y_half(self):
        return self.J * SQRT3 / 2.0 + self.y_wall

    @property
    def ny(self):
        n = int(math.ceil(2 * self.y_half * self.res - 1e-9))
        return n + (n % 2)                      # even: y = 0 is a pixel edge; mirror-symmetric pixels

    def xs(self):
        return self.x_min + np.arange(self.nx) / self.res

    def ys(self):
        h = self.ny / (2.0 * self.res)
        return -h + (np.arange(self.ny) + 0.5) / self.res

    def ix(self, x):
        i = int(round((x - self.x_min) * self.res))
        if abs(self.xs()[i] - x) > 1e-9:
            raise ValueError(f"x = {x} is not a pixel center")
        return i


def hole_list(lay: Layout, J_extra: int = 1):
    """(x, y, r) of every air hole of the plain W1 covering the cell (rows j = +-1..+-J, row j offset (j mod 2)/2, as in w1fdtd)."""
    holes = []
    for j in list(range(-lay.J - J_extra, 0)) + list(range(1, lay.J + J_extra + 1)):
        y0 = j * SQRT3 / 2.0
        if abs(y0) - lay.r > lay.ny / (2.0 * lay.res):
            continue
        off = 0.5 * (j % 2)
        for p in range(int(math.floor(lay.x_min)) - 2, int(math.ceil(lay.x_max)) + 3):
            holes.append((p + off, y0, lay.r))
    return holes


def fill_fraction(xs, ys, holes, res, ss=8):
    """Air-area fraction of every pixel (supersampled ss x ss), shape [nx, ny]."""
    dx = 1.0 / res
    off = (np.arange(ss) + 0.5) / ss - 0.5
    frac = np.zeros((len(xs), len(ys)))
    for hx, hy, hr in holes:
        i0 = max(0, int(np.searchsorted(xs, hx - hr - dx))); i1 = min(len(xs), int(np.searchsorted(xs, hx + hr + dx)) + 1)
        j0 = max(0, int(np.searchsorted(ys, hy - hr - dx))); j1 = min(len(ys), int(np.searchsorted(ys, hy + hr + dx)) + 1)
        if i0 >= i1 or j0 >= j1:
            continue
        X = xs[i0:i1, None, None, None] + off[None, None, :, None] * dx
        Y = ys[None, j0:j1, None, None] + off[None, None, None, :] * dx
        inside = ((X - hx) ** 2 + (Y - hy) ** 2 <= hr * hr).mean(axis=(2, 3))
        frac[i0:i1, j0:j1] = np.maximum(frac[i0:i1, j0:j1], inside)
    return frac


def plain_eps(lay: Layout, ss=8):
    frac = fill_fraction(lay.xs(), lay.ys(), hole_list(lay), lay.res, ss)
    return lay.eps * (1.0 - frac) + 1.0 * frac


# ---------------------------------------------------------------------------------------------------------------- operators
def _d_forward(n, h):
    """Forward difference from centers to the n right edges (Dirichlet ghost beyond the last center)."""
    return sp.diags([-np.ones(n), np.ones(n - 1)], [0, 1], shape=(n, n), format="csr") / h


def _avg_forward(n):
    """Edge value = mean of the two neighbouring centers (last edge: half of the last center plus half of the zero ghost -> use
    the last center alone, so a uniform medium stays uniform)."""
    M = sp.diags([0.5 * np.ones(n), 0.5 * np.ones(n - 1)], [0, 1], shape=(n, n), format="lil")
    M[n - 1, n - 1] = 1.0
    return M.tocsr()


def pml_sigma(lay: Layout, R0=1e-10, m=3):
    """sigma at pixel centers (cs) and at right x-edges (es)."""
    L = lay.dpml
    smax = -(m + 1) * math.log(R0) / (2.0 * L)
    x_c = lay.xs()
    x_e = x_c + 0.5 / lay.res
    lo, hi = lay.x_min + L, lay.x_max - L

    def s(x):
        d = np.clip(np.maximum(lo - x, x - hi), 0, None) / L
        return smax * d ** m
    return s(x_c), s(x_e)


class Operators:
    """Frequency-independent pieces; ``A(eta_c, f)`` assembles the system matrix for cell-center eta (flattened, x-major)."""

    def __init__(self, lay: Layout):
        self.lay = lay
        nx, ny, h = lay.nx, lay.ny, 1.0 / lay.res
        self.nx, self.ny = nx, ny
        Ix, Iy = sp.identity(nx, format="csr"), sp.identity(ny, format="csr")
        dxf, dyf = _d_forward(nx, h), _d_forward(ny, h)
        self.Dxf = sp.kron(dxf, Iy, format="csr")
        self.Dxb = -self.Dxf.T.tocsr()
        self.Dyf = sp.kron(Ix, dyf, format="csr")
        self.Dyb = -self.Dyf.T.tocsr()
        self.Mx = sp.kron(_avg_forward(nx), Iy, format="csr")
        self.My = sp.kron(Ix, _avg_forward(ny), format="csr")
        self.sig_c, self.sig_e = (np.repeat(s, ny) for s in pml_sigma(lay))

    def LR(self, f):
        w = 2 * np.pi * f
        sc = 1.0 + 1j * self.sig_c / w
        se = 1.0 + 1j * self.sig_e / w
        Lx = sp.diags(1.0 / sc) @ self.Dxb
        Rx = sp.diags(1.0 / se) @ self.Dxf
        return Lx, Rx, self.Dyb, self.Dyf

    def edge_eta(self, eta_c):
        return self.Mx @ eta_c, self.My @ eta_c

    def A(self, eta_c, f):
        Lx, Rx, Ly, Ry = self.LR(f)
        ex, ey = self.edge_eta(eta_c)
        w = 2 * np.pi * f
        return (Lx @ sp.diags(ex) @ Rx + Ly @ sp.diags(ey) @ Ry + (w * w) * sp.identity(len(eta_c))).tocsc()


def line_source(lay: Layout, width=0.3):
    """Hz line source at x = -d_src, uniform over |y| < width (the w1fdtd default profile)."""
    b = np.zeros((lay.nx, lay.ny), complex)
    b[lay.ix(-lay.d_src), np.abs(lay.ys()) < width] = 1.0 * lay.res
    return -b.reshape(-1)


# ---------------------------------------------------------------------------------------------------------------- two-port solver
class TwoPort:
    """Plain-W1 reference + device runs on one layout and frequency list."""

    def __init__(self, lay: Layout, freqs):
        self.lay = lay
        self.freqs = np.asarray(freqs, float)
        self.ops = Operators(lay)
        self.eps0 = plain_eps(lay)
        self.b = line_source(lay)
        self.i_in, self.i_out = lay.ix(-lay.d_mon), lay.ix(lay.L_d + lay.d_mon)
        self.ref = [self._solve(self.eps0, f)[0] for f in self.freqs]
        # forward-mode profiles (Ey, Hz) on the two planes, taken from the plain-W1 reference run
        self.mode = {i: [self.plane_EH(x, i, f) for x, f in zip(self.ref, self.freqs)] for i in (self.i_in, self.i_out)}
        self.c = [{i: self._functionals(i, k) for i in (self.i_in, self.i_out)} for k in range(len(self.freqs))]

    def _solve(self, eps, f):
        A = self.ops.A(1.0 / eps.reshape(-1), f)
        lu = spla.splu(A, permc_spec="COLAMD")
        return lu.solve(self.b), lu

    def plane(self, x, i):
        return x.reshape(self.lay.nx, self.lay.ny)[i]

    def plane_EH(self, x, i, f):
        """(Ey, Hz) on plane i (a plain-W1 lead plane): Ey = -i dHz/dx / (omega eps), central difference."""
        X = x.reshape(self.lay.nx, self.lay.ny)
        e = self.eps0.reshape(self.lay.nx, self.lay.ny)[i]
        Ey = -1j * (X[i + 1] - X[i - 1]) * (self.lay.res / 2.0) / (2 * np.pi * f * e)
        return Ey, X[i]

    def _functionals(self, i, k):
        """Sparse row vectors (c_f, c_b) with a_f = c_f . x and a_b = c_b . x on plane i at frequency k: the Lorentz-reciprocity overlap
        of ``guided.project`` with the forward mode phi_f = (Ey_m, Hz_m) and its time-reversed partner phi_b = (conj Ey_m, -conj Hz_m)."""
        lay, f = self.lay, self.freqs[k]
        Eym, Hzm = self.mode[i][k]
        e = self.eps0.reshape(lay.nx, lay.ny)[i]
        dEy = -1j * (lay.res / 2.0) / (2 * np.pi * f * e)          # Ey_j = dEy_j (x[i+1, j] - x[i-1, j])
        jj = np.arange(lay.ny)
        out = []
        for mE, mH in ((Eym, Hzm), (np.conj(Eym), -np.conj(Hzm))):
            N = np.sum(np.conj(mE) * mH + mE * np.conj(mH))
            cols = np.concatenate([i * lay.ny + jj, (i + 1) * lay.ny + jj, (i - 1) * lay.ny + jj])
            vals = np.concatenate([np.conj(mE), np.conj(mH) * dEy, -np.conj(mH) * dEy]) / N
            out.append(sp.csr_matrix((vals, (np.zeros(len(cols), int), cols)), shape=(1, lay.nx * lay.ny)))
        return out

    def amps(self, x, k):
        ci, co = self.c[k][self.i_in], self.c[k][self.i_out]
        return (ci[0] @ x)[0], (ci[1] @ x)[0], (co[0] @ x)[0], (co[1] @ x)[0]

    def sparams(self, eps, keep=False):
        """Modal S21 = a_f(out)/a_f(in), S11 = a_b(in)/a_f(in) of the device, each relative to the plain W1 of the same length (the
        reference run has a_f = 1 on both planes by construction), plus the backward amplitude at the output plane (spurious return)."""
        t, r, ab_out, xs, lus = [], [], [], [], []
        for k, f in enumerate(self.freqs):
            x, lu = self._solve(eps, f)
            afi, abi, afo, abo = self.amps(x, k)
            t.append(afo / afi); r.append(abi / afi); ab_out.append(abo / afi)
            if keep:
                xs.append(x); lus.append(lu)
        out = dict(t=np.array(t), r=np.array(r), res_out=np.abs(np.array(ab_out)))
        if keep:
            out["x"], out["lu"] = xs, lus
        return out

    def bloch_kappa(self, x, x0):
        """Bloch wavenumber kappa = k a / (2 pi) in [0, 1/2] from the plane fields at x0, x0 + 1, x0 + 2 of a plain-W1 region.
        Any superposition of the forward and backward Bloch modes obeys u0 + u2 = 2 cos(k) u1 on every row of pixels, so this is
        unaffected by reflections (least squares over y)."""
        u = [self.plane(x, self.lay.ix(x0 + n)) for n in range(3)]
        c = np.vdot(u[1], u[0] + u[2]) / (2 * np.vdot(u[1], u[1]))
        return float(np.arccos(np.clip(c.real, -1, 1)) / (2 * np.pi)), float(abs(c.imag))

    def t_coeff(self, k, x):
        """Linearized functional g with dt = g . dx at the solution x (t = a_f(out)/a_f(in) is a ratio of two linear functionals)."""
        afi, _, afo, _ = self.amps(x, k)
        ci, co = self.c[k][self.i_in][0], self.c[k][self.i_out][0]
        return np.asarray(((co - (afo / afi) * ci) / afi).todense()).ravel()

    def sparams_sens(self, eps):
        """t(f), r(f) and the holomorphic sensitivities dt_f/d eta_x, dt_f/d eta_y (edge vectors), one factorization alive at a time.
        dt_f = g_f . dx_f = -mu_f^T (dA_f) x_f with A_f^T mu_f = g_f; any objective of t then needs no further solve."""
        t, r, sx, sy = [], [], [], []
        for k, f in enumerate(self.freqs):
            x, lu = self._solve(eps, f)
            mu = lu.solve(self.t_coeff(k, x), trans="T")
            del lu
            Lx, Rx, Ly, Ry = self.ops.LR(f)
            sx.append(-(Lx.T @ mu) * (Rx @ x)); sy.append(-(Ly.T @ mu) * (Ry @ x))
            afi, abi, afo, _ = self.amps(x, k)
            t.append(afo / afi); r.append(abi / afi)
        return dict(t=np.array(t), r=np.array(r), sx=sx, sy=sy)

    def grad_eps_from_sens(self, eps, dJdt, run):
        """dJ/d eps for a real J(t): dJ = 2 Re sum_f dJ/dt_f dt_f."""
        g_ex = sum(2.0 * np.real(dJdt[k] * run["sx"][k]) for k in range(len(self.freqs)))
        g_ey = sum(2.0 * np.real(dJdt[k] * run["sy"][k]) for k in range(len(self.freqs)))
        g_eta = self.ops.Mx.T @ g_ex + self.ops.My.T @ g_ey
        return g_eta * (-1.0 / eps.reshape(-1) ** 2)

    def grad_eps(self, eps, dJdt, run):
        """dJ/d eps (cell centers, flattened) for a real objective J(t) given dJdt[k] = dJ/dt_k (holomorphic Wirtinger)."""
        eps = eps.reshape(-1)
        g_ex = np.zeros(self.ops.Mx.shape[0]); g_ey = np.zeros(self.ops.My.shape[0])
        for k, f in enumerate(self.freqs):
            x = run["x"][k]
            g = dJdt[k] * self.t_coeff(k, x)
            lam = run["lu"][k].solve(g, trans="T")
            Lx, Rx, Ly, Ry = self.ops.LR(f)
            g_ex += -2.0 * np.real((Lx.T @ lam) * (Rx @ x))
            g_ey += -2.0 * np.real((Ly.T @ lam) * (Ry @ x))
        g_eta = self.ops.Mx.T @ g_ex + self.ops.My.T @ g_ey
        return g_eta * (-1.0 / eps ** 2)
