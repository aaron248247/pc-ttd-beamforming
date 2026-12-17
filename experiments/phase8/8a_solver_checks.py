"""Phase 8A: solver gate G1 at the production resolution (res 20).
(a) Bloch kappa vs MPB (results/phase2/2c_base_res30.npz) from three consecutive plain-W1 planes in the output lead;
(b) adjoint gradient vs central finite difference on a perturbed W1 density (a few components, beta = 8);
(c) PML length 10 a -> 14 a: change of t for the same perturbed device; power balance |t|^2 + |r|^2.
usage: python 8a_solver_checks.py   -> results/phase8/8a_solver_checks.json
"""
from _common import *
import time

d2 = np.load(ROOT / "results" / "phase2" / "2c_base_res30.npz")
out = {}

# (a)
f = np.round(np.arange(0.229, 0.2701, 0.0015), 5)
lay = FD.Layout(res=RES_OPT)
t0 = time.time()
tp = FD.TwoPort(lay, f)
kap = np.array([tp.bloch_kappa(x, lay.L_d + 2)[0] for x in tp.ref])
km = np.interp(f, d2["f"], d2["kappa_mpb"])
ngm = np.interp(f, d2["f"], d2["ng_mpb"])
ng = -np.gradient(kap, f)
band = (f >= BAND[0]) & (f <= BAND[1])
out["a_kappa"] = dict(res=RES_OPT, f=f, kappa_fdfd=kap, kappa_mpb=km, ng_fdfd=ng, ng_mpb=ngm,
                      max_abs_dkappa=float(np.abs(kap - km)[band].max()),
                      ng_rel_err_mean=float(np.mean(np.abs(ng / ngm - 1)[band])), ng_rel_err_max=float(np.abs(ng / ngm - 1)[band].max()),
                      gate_pass=bool(np.abs(kap - km)[band].max() <= 0.003), wall_s=time.time() - t0)
print("G1a", out["a_kappa"]["max_abs_dkappa"], out["a_kappa"]["ng_rel_err_mean"])

# (b)
tp9 = FD.TwoPort(lay, F_OPT)
des = ID.Design(tp9, REGION)
rng = np.random.default_rng(8)
rho = np.clip(des.plain_rho() + 0.2 * rng.standard_normal(des.Pm.shape[1]), 0, 1)
o = des.objective(rho, 8.0, DTAU[3])
idx = rng.choice(np.where((rho > 0.05) & (rho < 0.95))[0], 5, replace=False)
steps = (1e-3, 3e-4, 1e-4)                                  # criteria Revision 1: step study per component
fd = np.zeros((len(idx), len(steps)))
for a, k in enumerate(idx):
    for b, h in enumerate(steps):
        rp, rm = rho.copy(), rho.copy(); rp[k] += h; rm[k] -= h
        fd[a, b] = (des.objective(rp, 8.0, DTAU[3], want_grad=False)["E"] - des.objective(rm, 8.0, DTAU[3], want_grad=False)["E"]) / (2 * h)
ad = o["grad"][idx]
rel_all = np.abs(ad[:, None] - fd) / np.abs(fd)
rel = rel_all.min(axis=1)
out["b_gradient"] = dict(idx=idx, steps=steps, adjoint=ad, finite_difference=fd, rel_err_all=rel_all, rel_err=rel,
                         gate_pass=bool(rel.max() <= 1e-3))
print("G1b", rel)

# (c)
eps_dev, _, _ = des.eps_of(rho, 8.0)
s10 = tp9.sparams(eps_dev)
lay14 = FD.Layout(res=RES_OPT, dpml=14)
tp14 = FD.TwoPort(lay14, F_OPT)
des14 = ID.Design(tp14, REGION)
eps14, _, _ = des14.eps_of(rho, 8.0)
s14 = tp14.sparams(eps14)
dmag = np.abs(np.abs(s14["t"]) - np.abs(s10["t"])); dph = np.abs(np.angle(s14["t"] / s10["t"]))
bal = np.abs(s10["t"]) ** 2 + np.abs(s10["r"]) ** 2
out["c_pml"] = dict(max_dmag=float(dmag.max()), max_dphase=float(dph.max()), power_balance=bal,
                    max_balance_err=float(np.abs(bal - 1).max()), T=np.abs(s10["t"]) ** 2,
                    gate_pass=bool(dmag.max() < 0.01 and dph.max() < 0.01))
print("G1c", dmag.max(), dph.max(), np.abs(bal - 1).max())
out["G1_pass"] = bool(out["a_kappa"]["gate_pass"] and out["b_gradient"]["gate_pass"] and out["c_pml"]["gate_pass"])
save_json("8a_solver_checks.json", out)
print("G1", out["G1_pass"])
