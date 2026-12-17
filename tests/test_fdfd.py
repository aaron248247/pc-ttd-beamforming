"""Phase 8 FDFD / adjoint tests (small grids; the production checks are in experiments/phase8/8a_solver_checks.py)."""
import numpy as np
import pytest

from pcttd import fdfd as FD
from pcttd import invdes as ID

SMALL = FD.Layout(L_d=2, d_mon=2, d_src=4, lead_pad=1, dpml=8, J=4, res=8)
FREQS = [0.250, 0.260]


@pytest.fixture(scope="module")
def design():
    tp = FD.TwoPort(SMALL, FREQS)
    return ID.Design(tp, ID.Region(x0=0.0, x1=2.0, y_half=1.3, filter_radius=0.2))


def test_plain_device_is_identity(design):
    s = design.tp.sparams(design.tp.eps0)
    assert np.allclose(s["t"], 1.0, atol=1e-12)
    assert np.allclose(s["r"], 0.0, atol=1e-12)


def test_mirror_symmetry_of_eps(design):
    rng = np.random.default_rng(0)
    eps, _, _ = design.eps_of(rng.random(design.Pm.shape[1]), beta=8)
    E = eps.reshape(design.tp.lay.nx, design.tp.lay.ny)
    assert np.allclose(E, E[:, ::-1])


def test_projection_derivative():
    x = np.linspace(0.01, 0.99, 50)
    h = 1e-6
    p, dp = ID.Design.project(x, 8.0, 0.5)
    fd = (ID.Design.project(x + h, 8.0, 0.5)[0] - ID.Design.project(x - h, 8.0, 0.5)[0]) / (2 * h)
    assert np.allclose(dp, fd, rtol=1e-6, atol=1e-9)
    assert np.isclose(ID.Design.project(np.array([0.0]), 8.0, 0.5)[0][0], 0.0)
    assert np.isclose(ID.Design.project(np.array([1.0]), 8.0, 0.5)[0][0], 1.0)


def test_adjoint_gradient_matches_finite_difference(design):
    rng = np.random.default_rng(1)
    rho = 0.3 + 0.4 * rng.random(design.Pm.shape[1])
    dtau = 0.7
    o = design.objective(rho, 4.0, dtau)
    g = o["grad"]
    for k in rng.choice(len(rho), 6, replace=False):
        h = 1e-5
        rp, rm = rho.copy(), rho.copy()
        rp[k] += h; rm[k] -= h
        fd = (design.objective(rp, 4.0, dtau, want_grad=False)["E"] - design.objective(rm, 4.0, dtau, want_grad=False)["E"]) / (2 * h)
        assert abs(g[k] - fd) <= 1e-3 * max(abs(fd), 1e-3 * np.abs(g).max()), (k, g[k], fd)


def test_power_balance_of_a_random_device(design):
    """|t|^2 + |r|^2 = 1 for a weakly perturbed (W1-like) lossless device, up to the device-PML multiple reflections of this
    deliberately tiny grid (res 8).  Strongly resonant random densities violate it on any grid because their near field
    reaches the reference planes; the production-grid balance is checked in 8a_solver_checks.py."""
    rng = np.random.default_rng(2)
    rho = np.clip(design.plain_rho() + 0.3 * rng.standard_normal(design.Pm.shape[1]), 0, 1)
    o = design.objective(rho, 8.0, 0.0, want_grad=False)
    bal = np.abs(o["t"]) ** 2 + np.abs(o["r"]) ** 2
    assert np.all(np.abs(bal - 1) < 0.02), bal
    assert 0.0 <= o["F"] <= 1.02


def test_phase_metrics_exact_line():
    f = np.linspace(0.231, 0.268, 38)
    t = 0.99 * np.exp(1j * (2 * np.pi * f * 1.5 + 0.3))
    m = ID.phase_metrics(f, t, 1.5)
    assert abs(m["tau_fit"] - 1.5) < 1e-9 and m["err_rms"] < 1e-12 and abs(m["T_min"] - 0.9801) < 1e-12


def test_sensitivity_path_equals_retained_factorization_path(design):
    rng = np.random.default_rng(3)
    rho = 0.3 + 0.4 * rng.random(design.Pm.shape[1])
    eps, _, drp = design.eps_of(rho, 4.0)
    a = design.tp.sparams(eps, keep=True)
    b = design.tp.sparams_sens(eps)
    assert np.allclose(a["t"], b["t"]) and np.allclose(a["r"], b["r"])
    dJdt = rng.standard_normal(len(design.tp.freqs)) + 1j * rng.standard_normal(len(design.tp.freqs))
    assert np.allclose(design.tp.grad_eps(eps, dJdt, a), design.tp.grad_eps_from_sens(eps, dJdt, b), rtol=1e-10, atol=1e-14)


def test_render_reproduces_threshold_on_the_same_grid(design):
    """Rendering on the optimization grid with ss = 1 equals the hard threshold of the filtered density."""
    rng = np.random.default_rng(4)
    rho = rng.random(design.Pm.shape[1])
    eps_r = ID.render(design, rho, design.tp, eta=0.5, ss=1)
    eps_h, _, _ = design.eps_of(rho, np.inf, 0.5)
    assert np.allclose(eps_r, eps_h)
