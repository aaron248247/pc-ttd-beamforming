"""Density-based inverse design of W1 delay sections (Phase 8): parametrization, objective, adjoint gradient, optimizer loop.

Parametrization (standard density topology optimization)
    rho (free variables, upper half of the design region; the lower half is its mirror image, y -> -y)
      -> cone filter of radius R (row-normalized sparse matrix W)                         rho_f = W rho
      -> tanh projection with sharpness beta and threshold eta_t                          rho_p = P(rho_f)
      -> eps = eps_air + (eps_host - eps_air) rho_p   inside the design region, plain W1 elsewhere.
Objective for a target delay dtau (relative to the plain W1 of the same length, see ``fdfd.TwoPort``):
    F = | sum_f t_f exp(-i 2 pi f dtau) |^2 / N^2,    E = 1 - F  (minimized).
    F = 1 iff |t| = 1 and arg t = 2 pi f dtau + const on the design frequencies.
"""
from __future__ import annotations

import time
from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp

from . import fdfd as FD


@dataclass(frozen=True)
class Region:
    x0: float = 0.0
    x1: float = 6.0
    y_half: float = 2.2
    filter_radius: float = 0.15


class Design:
    def __init__(self, tp: FD.TwoPort, reg: Region = Region()):
        self.tp, self.reg = tp, reg
        lay = tp.lay
        xs, ys = lay.xs(), lay.ys()
        self.ii = np.where((xs >= reg.x0 - 1e-9) & (xs <= reg.x1 + 1e-9))[0]
        self.jj = np.where(np.abs(ys) <= reg.y_half)[0]
        self.nxd, self.nyd = len(self.ii), len(self.jj)
        if self.nyd % 2:
            raise ValueError("design region must have an even number of y pixels (mirror symmetry)")
        self.nh = self.nyd // 2
        # flat indices into the full grid (x-major) for the design pixels, shape [nxd, nyd]
        self.flat = (self.ii[:, None] * lay.ny + self.jj[None, :]).reshape(-1)
        # mirror: full[:, j] = half[:, j] for the upper half (j >= nh), full[:, nyd-1-j] = half[:, j]
        rows, cols = [], []
        for i in range(self.nxd):
            for jh in range(self.nh):
                c = i * self.nh + jh
                for j in (self.nh + jh, self.nh - 1 - jh):
                    rows.append(i * self.nyd + j); cols.append(c)
        self.Pm = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(self.nxd * self.nyd, self.nxd * self.nh))
        self.W = self._cone_filter(lay.res, reg.filter_radius)
        self.eps_air, self.eps_host = 1.0, lay.eps

    def _cone_filter(self, res, R):
        h = 1.0 / res
        n = int(np.ceil(R / h))
        offs = [(di, dj, R - h * np.hypot(di, dj)) for di in range(-n, n + 1) for dj in range(-n, n + 1)
                if R - h * np.hypot(di, dj) > 0]
        rows, cols, vals = [], [], []
        for i in range(self.nxd):
            for j in range(self.nyd):
                for di, dj, w in offs:
                    a, b = i + di, j + dj
                    if 0 <= a < self.nxd and 0 <= b < self.nyd:
                        rows.append(i * self.nyd + j); cols.append(a * self.nyd + b); vals.append(w)
        W = sp.csr_matrix((vals, (rows, cols)), shape=(self.nxd * self.nyd,) * 2)
        s = np.asarray(W.sum(axis=1)).ravel()
        return (sp.diags(1.0 / s) @ W).tocsr()

    # ------------------------------------------------------------------ parametrization
    def plain_rho(self):
        """Dielectric fraction of the plain W1 on the upper half of the design region (the starting point)."""
        e = self.tp.eps0.reshape(-1)[self.flat].reshape(self.nxd, self.nyd)
        rho = (e - self.eps_air) / (self.eps_host - self.eps_air)
        return rho[:, self.nh:].reshape(-1)

    @staticmethod
    def project(x, beta, eta):
        if np.isinf(beta):
            return (x > eta).astype(float), np.zeros_like(x)
        a, b = np.tanh(beta * eta), np.tanh(beta * (1 - eta))
        t = np.tanh(beta * (x - eta))
        return (a + t) / (a + b), beta * (1 - t * t) / (a + b)

    def filtered(self, rho_half):
        return self.W @ (self.Pm @ rho_half)

    def eps_of(self, rho_half, beta, eta=0.5):
        rf = self.filtered(rho_half)
        rp, drp = self.project(rf, beta, eta)
        eps = self.tp.eps0.reshape(-1).copy()
        eps[self.flat] = self.eps_air + (self.eps_host - self.eps_air) * rp
        return eps, rp, drp

    def chain_back(self, g_eps_full, drp):
        """dE/d rho_half from dE/d eps on the full grid."""
        g = g_eps_full[self.flat] * (self.eps_host - self.eps_air) * drp
        return self.Pm.T @ (self.W.T @ g)

    # ------------------------------------------------------------------ objective
    def objective(self, rho_half, beta, dtau, eta=0.5, want_grad=True):
        eps, rp, drp = self.eps_of(rho_half, beta, eta)
        run = self.tp.sparams_sens(eps) if want_grad else self.tp.sparams(eps)
        f = self.tp.freqs
        ph = np.exp(-1j * 2 * np.pi * f * dtau)
        N = len(f)
        S = np.sum(run["t"] * ph)
        F = float(np.abs(S) ** 2 / N ** 2)
        out = dict(E=1.0 - F, F=F, t=run["t"], r=run["r"])
        if want_grad:
            dFdt = np.conj(S) * ph / N ** 2                    # holomorphic Wirtinger derivative of F w.r.t. t_f
            g_eps = self.tp.grad_eps_from_sens(eps, -dFdt, run)          # dE/d eps (memory-light path; equals grad_eps)
            out["grad"] = self.chain_back(g_eps, drp)
        return out


def render(des: Design, rho_half, tp_target: FD.TwoPort, eta=0.5, ss=4):
    """Binary geometry of a design on any grid: the level set {rho_f = eta} of the bilinear interpolant of the filtered density
    (``des`` is the grid the design was optimized on), area-averaged with ss x ss subpixels per target pixel, inside the design
    region; plain W1 elsewhere.  eta > 0.5 erodes the dielectric (larger voids), eta < 0.5 dilates it."""
    from scipy.interpolate import RegularGridInterpolator
    lay0, lay = des.tp.lay, tp_target.lay
    rf = des.filtered(rho_half).reshape(des.nxd, des.nyd)
    xg, yg = lay0.xs()[des.ii], lay0.ys()[des.jj]
    itp = RegularGridInterpolator((xg, yg), rf, bounds_error=False, fill_value=None)
    xs, ys = lay.xs(), lay.ys()
    reg = des.reg
    ii = np.where((xs >= reg.x0 - 1e-9) & (xs <= reg.x1 + 1e-9))[0]
    jj = np.where(np.abs(ys) <= reg.y_half)[0]
    h = 1.0 / lay.res
    off = (np.arange(ss) + 0.5) / ss - 0.5
    X = xs[ii][:, None, None, None] + off[None, None, :, None] * h
    Y = ys[jj][None, :, None, None] + off[None, None, None, :] * h
    X, Y = np.broadcast_arrays(X, Y)
    val = itp(np.stack([X.ravel(), Y.ravel()], -1)).reshape(X.shape)
    frac = (val > eta).mean(axis=(2, 3))
    eps = tp_target.eps0.reshape(lay.nx, lay.ny).copy()
    eps[np.ix_(ii, jj)] = des.eps_air + (des.eps_host - des.eps_air) * frac
    return eps.reshape(-1)


def phase_metrics(f, t, dtau):
    """Fitted delay (slope of unwrapped arg t), and the phase error after removing the best line with the target slope."""
    ph = np.unwrap(np.angle(t))
    w = 2 * np.pi * np.asarray(f)
    slope, icpt = np.polyfit(w, ph, 1)
    resid = ph - w * dtau
    resid = resid - resid.mean()
    return dict(tau_fit=float(slope), err_rms=float(np.sqrt(np.mean(resid ** 2))), err_max=float(np.abs(resid).max()),
                T_min=float((np.abs(t) ** 2).min()), phase_err=resid)


def optimize(des: Design, dtau, betas=(4, 8, 16, 32, 64), evals=(40, 30, 25, 20, 20), rho0=None, log=print):
    """MMA (Svanberg; nlopt LD_MMA) with beta continuation.  Each stage restarts MMA from the best point of the previous stage
    and keeps its own best point (MMA is not monotone).  Returns (rho_half, history)."""
    import nlopt
    rho = des.plain_rho() if rho0 is None else rho0.copy()
    hist = []
    for beta, ne in zip(betas, evals):
        t0 = time.time()
        best = dict(E=np.inf, x=rho.copy())

        def fun(x, g):
            o = des.objective(x, beta, dtau)
            if g.size:
                g[:] = o["grad"]
            hist.append(dict(beta=beta, E=o["E"], Tmin=float((np.abs(o["t"]) ** 2).min())))
            if o["E"] < best["E"]:
                best.update(E=o["E"], x=x.copy())
            return o["E"]

        opt = nlopt.opt(nlopt.LD_MMA, len(rho))
        opt.set_lower_bounds(0.0); opt.set_upper_bounds(1.0)
        opt.set_min_objective(fun); opt.set_maxeval(int(ne))
        try:
            opt.optimize(rho)
        except nlopt.RoundoffLimited:
            pass
        rho = best["x"]
        log(f"  beta {beta:>3}: best E = {best['E']:.3e}  ({ne} evals, {time.time() - t0:.0f} s)")
    return rho, hist
