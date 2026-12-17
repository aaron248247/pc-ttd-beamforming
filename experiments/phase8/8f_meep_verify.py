"""Phase 8F: MEEP FDTD confirmation of the inverse-designed sections (docs/phase8_criteria.md, Section 6).

Design set: PHASE8_SET = nominal (default) or robust; files carry the suffix _robust.  The plain reference (k = -1) is the same
for both sets but is stored per set for simplicity.
Three steps; only ``run`` needs MEEP (run it in the MEEP environment of Phases 1-7):
    python 8f_meep_verify.py export          # (no MEEP) binary sections on a fine grid -> results/phase8/8f_meep_weights.npz
    python 8f_meep_verify.py run [k ...]     # (MEEP)    plain reference (k = -1) and sections k -> results/phase8/raw/8f[_robust]_k<k>_res30.npz
    python 8f_meep_verify.py analyze         # (no MEEP) S21 by the Phase 4 MPB mode projection; t = S21_k / S21_plain; compare with FDFD

Setup = Phase 4 production (``pcttd.w1fdtd``): res 30, J = 6 (+2 PML rows), d_src = 10, d_mon = 3, decay_tol 1e-7, min_after 3500,
MPB-shaped source, frequency grid 0.220-0.275 step 5e-4 (the grid of the cached Phase 2 mode profiles).  The device section is a
plain W1 of N = 6 periods (planes at x = -3 and x = 9, exactly as in the FDFD layout) with the design region 0 <= x <= 6, |y| <= 2.2
overwritten by a MaterialGrid block (later geometry objects take precedence in MEEP).
"""
from _common import *

FREQS = tuple(np.round(np.arange(0.220, 0.275 + 1e-9, 0.0005), 6))
P2 = ROOT / "results" / "phase2"
RAW = RES / "raw"
RES_W = 80                                   # MaterialGrid sampling (points per a); >> res 30 so the grid alignment does not matter


def export():
    tp_opt = FD.TwoPort(FD.Layout(res=RES_OPT), F_OPT[:1])
    des = ID.Design(tp_opt, REGION)
    from scipy.interpolate import RegularGridInterpolator
    nx, ny = int(round((REGION.x1 - REGION.x0) * RES_W)), int(round(2 * REGION.y_half * RES_W))
    xs = REGION.x0 + (np.arange(nx) + 0.5) / RES_W
    ys = -REGION.y_half + (np.arange(ny) + 0.5) / RES_W
    W = []
    for k in range(4):
        rho = set_rhos()[k]
        rf = des.filtered(rho).reshape(des.nxd, des.nyd)
        itp = RegularGridInterpolator((tp_opt.lay.xs()[des.ii], tp_opt.lay.ys()[des.jj]), rf, bounds_error=False, fill_value=None)
        X, Y = np.meshgrid(xs, ys, indexing="ij")
        W.append((itp(np.stack([X.ravel(), Y.ravel()], -1)).reshape(nx, ny) > 0.5).astype(float))
    np.savez_compressed(RES / f"8f_meep_weights{SFX}.npz", weights=np.array(W), x=xs, y=ys, res=RES_W,
                        region=np.array([REGION.x0, REGION.x1, REGION.y_half]))
    print("exported", np.array(W).shape)


def run(ks):
    import meep as mp
    from pcttd import w1fdtd as Wm, w1modes as WM
    RAW.mkdir(exist_ok=True)
    z = np.load(RES / f"8f_meep_weights{SFX}.npz")
    bands = dict(np.load(P2 / "2a_mpb_plain.npz"))
    kap = WM.kappa_of_f(bands, 8, [0.2475])
    P = WM.forward_profiles(kap, 8, M=6)
    hz = P["Hz"][0]; hz = hz * np.exp(-1j * np.angle(hz[np.argmax(np.abs(hz))]))
    src = (P["y"], np.real(hz))
    build0 = Wm.build
    for k in ks:
        cfg = Wm.W1Cfg(N=6, res=30, f1=1.0, s=0.0, freqs=FREQS, fcen=0.2475, fwidth=0.25, d_src=10, decay_tol=1e-7, min_after=3500.0)

        def build(c, sp=None, k=k):
            sim = build0(c, sp)
            if k >= 0:
                x0, x1, yh = z["region"]
                grid = mp.MaterialGrid(mp.Vector3(len(z["x"]), len(z["y"])), mp.Medium(epsilon=1.0), mp.Medium(epsilon=c.eps),
                                       weights=z["weights"][k], do_averaging=False)
                sim.geometry.append(mp.Block(center=mp.Vector3(0.5 * (x0 + x1), 0), size=mp.Vector3(x1 - x0, 2 * yh), material=grid))
            return sim
        Wm.build = build
        try:
            r = Wm.run_w1(cfg, src)
        finally:
            Wm.build = build0
        np.savez_compressed(RAW / f"8f{SFX}_k{k}_res30.npz", **r)
        print("section", k, "t_end", r["t_end"], "hit_max", r["hit_max_time"], flush=True)


def analyze():
    from pcttd import w1analysis as WA
    zp = np.load(P2 / "2c_mode_profiles.npz")
    f = np.array(FREQS)
    assert np.array_equal(zp["f"], f), "Phase 2 mode-profile grid differs"
    S = {k: WA.modal_sparams(dict(np.load(RAW / f"8f{SFX}_k{k}_res30.npz")), zp["y"], zp["Ey"], zp["Hz"], float(zp["H"])) for k in range(-1, 4)}
    sel = np.isin(np.round(f, 6), F_FINE)
    fdfd = np.load(RES / f"8c_res30{SFX}.npz")
    out, tm = {}, []
    for k in range(4):
        t = (S[k]["S21"] / S[-1]["S21"])[sel]
        tf = fdfd["t"][k]
        c = np.vdot(tf, t) / abs(np.vdot(tf, t))                       # common constant phase
        dT = float(np.abs(np.abs(t) ** 2 - np.abs(tf) ** 2).max())
        dph = float(np.sqrt(np.mean(np.angle(t / (tf * c)) ** 2)))
        m = ID.phase_metrics(F_FINE, t, DTAU[k])
        out[f"section{k}"] = dict(max_dT=dT, phase_rms_diff=dph, tau_fit=m["tau_fit"], err_rms=m["err_rms"], T_min=m["T_min"],
                                  pass_=bool(dT <= 0.02 and dph <= 0.05))
        tm.append(t)
    np.savez_compressed(RES / f"8f_meep_t{SFX}.npz", f=F_FINE, t=np.array(tm))
    save_json(f"8f_meep_verify{SFX}.json", out)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "export":
        export()
    elif cmd == "run":
        run([int(a) for a in sys.argv[2:]] or [-1, 0, 1, 2, 3])
    elif cmd == "analyze":
        analyze()
