"""Phase 8C: gates G2/G3 and the G5 variants for every optimized section.
Geometry = level set {rho_f = 0.5} of the filtered density (``invdes.render``), area-averaged on the target grid.
Variants: nominal at res 20 (G2), nominal re-rendered at res 30 (G3), eroded (eta 0.55) and dilated (eta 0.45) at res 20 (G5).
Design set: environment variable PHASE8_SET = nominal (default) or robust (criteria Revision 4); outputs carry the suffix _robust.
usage: python 8c_evaluate.py [variant ... | summary]   (default: res20 res30 eroded dilated; "summary" only recomputes the metrics)
       -> results/phase8/8c_<variant>.npz with t[k, f], r[k, f] on F_FINE, and 8c_evaluate.json with the gate metrics
"""
from _common import *

VARIANTS = {"res20": (20, 0.5), "res30": (30, 0.5), "eroded": (20, 0.55), "dilated": (20, 0.45)}
which = [] if sys.argv[1:] == ["summary"] else (sys.argv[1:] or list(VARIANTS))

tp_opt = FD.TwoPort(FD.Layout(res=RES_OPT), F_OPT[:1])         # optimization grid (only its geometry is used)
des = ID.Design(tp_opt, REGION)
rhos = set_rhos()                                              # design set from PHASE8_SET (default nominal)

for v in which:
    res, eta = VARIANTS[v]
    tp = FD.TwoPort(FD.Layout(res=res), F_FINE)
    T, R, RO, EPS = [], [], [], []
    for k in range(4):
        eps = ID.render(des, rhos[k], tp, eta=eta)
        s = tp.sparams(eps)
        T.append(s["t"]); R.append(s["r"]); RO.append(s["res_out"])
        EPS.append(eps.reshape(tp.lay.nx, tp.lay.ny)[np.ix_(np.where((tp.lay.xs() >= -0.5) & (tp.lay.xs() <= 6.5))[0],
                                                             np.where(np.abs(tp.lay.ys()) <= 2.6)[0])])
        print(v, k, "T_min %.4f" % (np.abs(s["t"]) ** 2).min(), flush=True)
    np.savez_compressed(RES / f"8c_{v}{SFX}.npz", f=F_FINE, t=np.array(T), r=np.array(R), res_out=np.array(RO), eps_window=np.array(EPS),
                        res=res, eta=eta)

# metrics + gates for whatever variants exist
summary = {}
for v in VARIANTS:
    p = RES / f"8c_{v}{SFX}.npz"
    if not p.exists():
        continue
    d = np.load(p)
    rows = []
    for k in range(4):
        m = ID.phase_metrics(d["f"], d["t"][k], DTAU[k])
        R2 = float((np.abs(d["r"][k]) ** 2).max())
        rows.append(dict(k=k, dtau_target=DTAU[k], tau_fit=m["tau_fit"], tau_err=m["tau_fit"] - DTAU[k], err_rms=m["err_rms"],
                         err_max=m["err_max"], T_min=m["T_min"], R_max=R2,
                         balance_max_err=float(np.abs(np.abs(d["t"][k]) ** 2 + np.abs(d["r"][k]) ** 2 - 1).max())))
    summary[v] = rows
g2 = all(r["T_min"] >= 0.95 and abs(r["tau_err"]) <= 0.05 and r["err_rms"] <= 0.05 and r["err_max"] <= 0.10 and r["R_max"] <= 0.05
         for r in summary.get("res20", [])) if "res20" in summary else None
g3 = None
if "res20" in summary and "res30" in summary:
    d20, d30 = np.load(RES / f"8c_res20{SFX}.npz"), np.load(RES / f"8c_res30{SFX}.npz")
    dph = []
    for k in range(4):
        e20 = ID.phase_metrics(F_FINE, d20["t"][k], DTAU[k])["phase_err"]; e30 = ID.phase_metrics(F_FINE, d30["t"][k], DTAU[k])["phase_err"]
        dph.append(float(np.sqrt(np.mean((e30 - e20) ** 2))))
    summary["res30_vs_res20_phase_err_rms_change"] = dph
    g3 = all(r["T_min"] >= 0.93 for r in summary["res30"]) and max(dph) <= 0.05
summary["G2_pass"], summary["G3_pass"] = g2, g3
summary["design_set"] = SET
save_json(f"8c_evaluate{SFX}.json", summary)
for v in VARIANTS:
    for r in summary.get(v, []):
        print(f"{v:8s} k={r['k']} tau_fit {r['tau_fit']:+.4f} (err {r['tau_err']:+.4f})  phase rms {r['err_rms']:.4f} max {r['err_max']:.4f}  "
              f"T_min {r['T_min']:.4f}  R_max {r['R_max']:.4f}")
print("G2", g2, "G3", g3)
