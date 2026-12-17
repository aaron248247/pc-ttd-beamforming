"""Phase 8G (criteria Revision 4): robust re-optimization of section k: minimize mean_eta E(eta), eta in {0.45, 0.50, 0.55}, beta = 64,
warm start from results/phase8/8b_section<k>.npz, 40 MMA evaluations.
usage: python 8g_robust.py <k>   -> results/phase8/8g_section<k>.npz / .json
"""
from _common import *
import nlopt, time

k = int(sys.argv[1])
ETAS, BETA, NEVAL = (0.45, 0.50, 0.55), 64.0, 40
tp = FD.TwoPort(FD.Layout(res=RES_OPT), F_OPT)
des = ID.Design(tp, REGION)
rho0 = np.load(RES / f"8b_section{k}.npz")["rho"]
hist, best = [], dict(E=np.inf)
t0 = time.time()


def robust(x, want_grad=True):
    os_ = [des.objective(x, BETA, DTAU[k], eta=e, want_grad=want_grad) for e in ETAS]
    E = float(np.mean([o["E"] for o in os_]))
    g = np.mean([o["grad"] for o in os_], axis=0) if want_grad else None
    return E, g, [o["E"] for o in os_]


E0, _, parts0 = robust(rho0, False)
print(f"section {k}: start robust E = {E0:.3e} (eroded/nominal/dilated {parts0})", flush=True)


def fun(x, g):
    E, gr, parts = robust(x)
    if g.size:
        g[:] = gr
    hist.append(dict(E=E, parts=parts))
    if E < best["E"]:
        best.update(E=E, x=x.copy(), parts=parts)
    return E


opt = nlopt.opt(nlopt.LD_MMA, len(rho0)); opt.set_lower_bounds(0.0); opt.set_upper_bounds(1.0)
opt.set_min_objective(fun); opt.set_maxeval(NEVAL)
try:
    opt.optimize(rho0)
except nlopt.RoundoffLimited:
    pass
rho = best["x"]
np.savez_compressed(RES / f"8g_section{k}.npz", rho=rho, E_hist=np.array([h["E"] for h in hist]), parts_hist=np.array([h["parts"] for h in hist]))
save_json(f"8g_section{k}.json", dict(k=k, dtau=DTAU[k], etas=ETAS, beta=BETA, n_evals=len(hist), E_start=E0, parts_start=parts0,
                                      E_best=best["E"], parts_best=best["parts"], wall_s=time.time() - t0, warm_start=f"8b_section{k}.npz"))
print(f"done: robust E {E0:.3e} -> {best['E']:.3e}  parts {best['parts']}  ({time.time() - t0:.0f} s)", flush=True)
