"""Phase 8D: gate G4 (and the G5 array check): four lambda0/2 elements steered to 30 deg, channel k = section k.
The leads are common to all channels and cancel in the relative weights, so H_k(f) = t_k(f).  Cases (pcttd.array conventions):
fixed phase (set at f0), ideal TTD, inverse-designed raw, inverse-designed trimmed (one constant per channel at f0; "TTD slope plus one
constant phase trim per channel", D17).  Reference numbers from Phases 5 and 6 are read from results/final/final_results.json.
usage: [PHASE8_SET=robust] python 8d_array.py   -> results/phase8/8d_array[_robust].json / .npz
"""
from _common import *
from pcttd import array as A, beam as B

THETA0 = 30.0
D = 1.0 / (2 * F0)                                    # lambda0/2 pitch
NQ = 4
tau = A.target_delays(NQ, D, THETA0)                  # = k * TAU_Q
assert np.allclose(np.diff(tau), TAU_Q)
fr = json.loads((ROOT / "results" / "final" / "final_results.json").read_text())
ref = {k: fr[k]["value"] for k in ("F_phase5_max_pointing_error_trim", "G_phase5_strongest_other_lobe_db", "I_msub4_trim_max_pointing_error",
                                    "L_msub4_trim_strongest_replica_lobe_db", "F_phase5_pitch_over_lambda0")}


def case_metrics(H, f, name):
    th, gain, w = A.pointing_angle(H, f, D, THETA0)
    an = B.analyze_case(H, f, D, THETA0, w)
    gl = [len(x) for x in B.grating_lobe_angles(th, f, D)]
    return dict(name=name, theta=th, gain=gain, max_err=float(np.abs(th - THETA0).max()),
                rms_err=float(np.sqrt(np.mean((th - THETA0) ** 2))), strongest_db=an["strongest_db"], hpbw=an["hpbw"],
                n_3db=an["n_3db"], n_grating_visible=np.array(gl))


out, arrays = {}, {}
for v in ("res20", "res30", "eroded", "dilated"):
    p = RES / f"8c_{v}{SFX}.npz"
    if not p.exists():
        continue
    d = np.load(p); f = d["f"]
    H = d["t"]
    Ht, delta = A.trim_phase(H, f, tau, F0)
    cases = {"fixed": A.fixed_phase_weights(f, tau, F0), "ideal": A.ideal_ttd_weights(f, tau), "raw": H, "trim": Ht}
    res = {n: case_metrics(Hc, f, n) for n, Hc in cases.items()}
    loss_db = 10 * np.log10(res["trim"]["gain"] / res["ideal"]["gain"])
    res["trim"]["gain_loss_vs_ideal_db_max"] = float(-loss_db.min())
    res["trim"]["trim_delta"] = delta
    res["R_squint_trim"] = A.r_squint(res["trim"]["theta"], res["fixed"]["theta"], THETA0)
    res["R_squint_raw"] = A.r_squint(res["raw"]["theta"], res["fixed"]["theta"], THETA0)
    out[v] = {n: (dict((kk, vv) for kk, vv in m.items() if kk not in ("theta", "gain", "hpbw", "n_3db", "strongest_db", "n_grating_visible"))
                  | dict(strongest_db_max=float(np.max(m["strongest_db"])), grating_visible_max=int(np.max(m["n_grating_visible"])),
                         hpbw_low_f0_high=[float(m["hpbw"][0]), float(np.interp(F0, f, m["hpbw"])), float(m["hpbw"][-1])])
                  if isinstance(m, dict) else m) for n, m in res.items()}
    for n in cases:
        arrays[f"{v}_{n}_theta"] = res[n]["theta"]; arrays[f"{v}_{n}_gain"] = res[n]["gain"]
    arrays[f"{v}_f"] = f
    # full pattern at f0 and the band edges for the figure
    for fi in (f[0], F0, f[-1]):
        Hf = np.array([np.interp(fi, f, Ht[k].real) + 1j * np.interp(fi, f, Ht[k].imag) for k in range(NQ)])
        s, pw = B.full_power(Hf, fi, D)
        arrays[f"{v}_pattern_{fi:.4f}"] = np.stack([np.rad2deg(np.arcsin(s)), 10 * np.log10(np.maximum(pw, 1e-12))])
nom = out.get("res20")
if nom:
    t = nom["trim"]
    out["G4_pass"] = bool(t["max_err"] <= 0.5 and t["grating_visible_max"] == 0 and t["gain_loss_vs_ideal_db_max"] <= 0.5)
if "eroded" in out and "dilated" in out:
    out["G5_soft_pass"] = bool(out["eroded"]["trim"]["max_err"] <= 1.0 and out["dilated"]["trim"]["max_err"] <= 1.0)
out["pitch_over_lambda0"] = 0.5
out["reference_phase5_phase6"] = ref
out["design_set"] = SET
np.savez_compressed(RES / f"8d_array{SFX}.npz", **arrays)
save_json(f"8d_array{SFX}.json", out)
for v in ("res20", "res30", "eroded", "dilated"):
    if v in out:
        o = out[v]
        print(f"{v:8s} max pointing err: fixed {o['fixed']['max_err']:.3f}  ideal {o['ideal']['max_err']:.4f}  raw {o['raw']['max_err']:.3f}  "
              f"trim {o['trim']['max_err']:.3f} deg | R_squint trim {o['R_squint_trim']:.3f} | strongest lobe {o['trim']['strongest_db_max']:.1f} dB | "
              f"visible grating {o['trim']['grating_visible_max']} | gain loss {o['trim']['gain_loss_vs_ideal_db_max']:.3f} dB")
print("G4", out.get("G4_pass"), "G5(soft)", out.get("G5_soft_pass"))
