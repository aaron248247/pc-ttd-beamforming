"""Phase 8B: inverse design of delay section k (target DTAU[k]) at res 20 with beta continuation.
usage: python 8b_optimize.py <k>   -> results/phase8/8b_section<k>.npz / .json
"""
from _common import *
import time

k = int(sys.argv[1])
lay = FD.Layout(res=RES_OPT)
tp = FD.TwoPort(lay, F_OPT)
des = ID.Design(tp, REGION)
t0 = time.time()
print(f"section {k}: target dtau = {DTAU[k]:+.5f} a/c, {des.Pm.shape[1]} free variables", flush=True)
E0 = des.objective(des.plain_rho(), BETAS[0], DTAU[k], want_grad=False)["E"]
print(f"  start (plain W1 density, beta {BETAS[0]}): E = {E0:.3e}", flush=True)
rho, hist = ID.optimize(des, DTAU[k], BETAS, EVALS, log=lambda s: print(s, flush=True))
o = des.objective(rho, BETAS[-1], DTAU[k], want_grad=False)
ob = des.objective(rho, np.inf, DTAU[k], want_grad=False)           # hard threshold of the filtered field
rf = des.filtered(rho)
binarization = float(np.mean(np.abs(2 * des.project(rf, BETAS[-1], 0.5)[0] - 1)))
np.savez_compressed(RES / f"8b_section{k}.npz", rho=rho, f=F_OPT, t_beta=o["t"], t_bin=ob["t"], r_bin=ob["r"],
                    E_hist=np.array([h["E"] for h in hist]), beta_hist=np.array([h["beta"] for h in hist]))
save_json(f"8b_section{k}.json", dict(k=k, dtau=DTAU[k], evals_per_beta=EVALS, optimizer="nlopt LD_MMA", betas=BETAS, E_start=E0, E_final_beta=o["E"],
                                      E_binarized=ob["E"], binarization=binarization, n_evals=len(hist), wall_s=time.time() - t0))
print(f"done: E(beta={BETAS[-1]}) = {o['E']:.3e}, E(binarized) = {ob['E']:.3e}, binarization {binarization:.3f}, {time.time() - t0:.0f} s", flush=True)
