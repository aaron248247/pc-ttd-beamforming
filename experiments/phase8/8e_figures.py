"""Phase 8E: figures from stored Phase 8 results only (no simulation).  Output: figures/phase8/8_0x_*[_robust].png/.pdf
(PHASE8_SET = nominal | robust)"""
from _common import *
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

C = dict(fixed="#D55E00", ideal="#000000", trim="#0072B2", raw="#E69F00", p5="#CC79A7", p6="#009E73", meep="#7F7F7F")
CH = ["#0072B2", "#009E73", "#E69F00", "#CC79A7"]
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 7.5, "xtick.labelsize": 8, "ytick.labelsize": 8,
                     "lines.linewidth": 1.4, "axes.grid": True, "grid.alpha": 0.25, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 150, "savefig.dpi": 300, "font.family": "DejaVu Sans"})
LBL = [f"k = {k}: Δτ = {DTAU[k]:+.2f} a/c" for k in range(4)]


def save(fig, name):
    fig.tight_layout()
    fig.savefig(FIG / f"{name}{SFX}.png"); fig.savefig(FIG / f"{name}{SFX}.pdf"); plt.close(fig)


ev = np.load(RES / f"8c_res20{SFX}.npz")
e30 = np.load(RES / f"8c_res30{SFX}.npz") if (RES / f"8c_res30{SFX}.npz").exists() else None
meep = np.load(RES / f"8f_meep_t{SFX}.npz") if (RES / f"8f_meep_t{SFX}.npz").exists() else None

# ---------------- 8_01 geometry -------------------------------------------------------------------------------------------------
lay = FD.Layout(res=20)
xs, ys = lay.xs(), lay.ys()
xi = np.where((xs >= -0.5) & (xs <= 6.5))[0]; yj = np.where(np.abs(ys) <= 2.6)[0]
ext = [xs[xi][0] - 0.025, xs[xi][-1] + 0.025, ys[yj][0] - 0.025, ys[yj][-1] + 0.025]
plain = FD.plain_eps(lay).reshape(lay.nx, lay.ny)[np.ix_(xi, yj)]
fig, axs = plt.subplots(3, 2, figsize=(7.2, 6.6))
axs = axs.ravel()
axs[-1].axis("off")
axs[-1].text(0.02, 0.5, "dark: ε = 12   white: air\ndashed: design region 6 a × 4.4 a\n(mirror-symmetric in y)\nΔτ relative to plain W1 of equal length\nτ_q = 1/(4 f0) = 1.002 a/c", va="center", fontsize=8.5)
for ax, img, title in zip(axs[:5], [plain] + list(ev["eps_window"]), ["plain W1 (reference, Δτ = 0)"] + LBL):
    ax.imshow(img.T, origin="lower", extent=ext, cmap="Greys", vmin=1, vmax=12, interpolation="nearest")
    ax.add_patch(plt.Rectangle((REGION.x0, -REGION.y_half), REGION.x1 - REGION.x0, 2 * REGION.y_half, fill=False, ec="#D55E00", lw=0.8, ls="--"))
    ax.set_title(title); ax.set_aspect("equal"); ax.grid(False); ax.set_ylabel("y (a)")
for ax in axs[:5]:
    ax.set_xlabel("x (a)")
save(fig, "8_01_designs")

# ---------------- 8_02 transmission and phase error ------------------------------------------------------------------------------
fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.0))
for k in range(4):
    m = ID.phase_metrics(ev["f"], ev["t"][k], DTAU[k])
    axs[0].plot(ev["f"], np.abs(ev["t"][k]) ** 2, color=CH[k], label=LBL[k])
    axs[1].plot(ev["f"], m["phase_err"], color=CH[k])
    if e30 is not None:
        axs[1].plot(e30["f"], ID.phase_metrics(e30["f"], e30["t"][k], DTAU[k])["phase_err"], color=CH[k], ls="--", lw=1)
    if meep is not None:
        axs[1].plot(meep["f"], ID.phase_metrics(meep["f"], meep["t"][k], DTAU[k])["phase_err"], color=CH[k], ls=":", lw=1)
axs[0].set_xlabel("f (c/a)"); axs[0].set_ylabel("|t|² (relative to plain W1)"); axs[0].legend(loc="lower right")
axs[1].set_xlabel("f (c/a)"); axs[1].set_ylabel("phase error vs ideal TTD (rad)")
axs[1].set_title("solid res 20, dashed res 30" + (", dotted MEEP" if meep is not None else "") + "\n(one constant removed per section)")
for ax in axs:
    ax.axvline(F0, color="#999", lw=0.6)
save(fig, "8_02_sections")

# ---------------- 8_03 array: pointing and pattern vs Phase 5 --------------------------------------------------------------------
ar = np.load(RES / f"8d_array{SFX}.npz")
p5 = np.load(ROOT / "results" / "phase5" / "phase5_handoff.npz")
p6 = np.load(ROOT / "results" / "phase6" / "phase6_handoff.npz")
fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.1))
f = ar["res20_f"]
for n, lab in (("fixed", "fixed phase (set at f0)"), ("ideal", "ideal TTD"), ("trim", "inverse-designed (trimmed)")):
    axs[0].plot(f, ar[f"res20_{n}_theta"] - 30, color=C[n], label=lab, ls="--" if n == "ideal" else "-")
m5 = p5["mask_common"]
axs[0].plot(p5["f"][m5], p5["res30_trim_pointing_error"][m5], color=C["p5"], lw=1, label="Phase 5 (1.96 λ0 pitch, trimmed)")
axs[0].set_xlabel("f (c/a)"); axs[0].set_ylabel("pointing error θ − 30° (deg)"); axs[0].legend(fontsize=7)
axs[0].set_title("4 elements, λ0/2 pitch, θ0 = 30°")
pat = ar[f"res20_pattern_{F0:.4f}"]
axs[1].plot(pat[0], pat[1], color=C["trim"], label="Phase 8: λ0/2, designed sections")
cases = list(p5["pattern_cases"]); i5 = cases.index("trim") if "trim" in cases else 0
i0 = int(np.argmin(np.abs(p5["pattern_freqs"] - F0)))
axs[1].plot(p5["theta_grid"], 10 * np.log10(np.maximum(p5["patterns_res30"][i5, i0], 1e-12)), color=C["p5"], lw=1,
            label="Phase 5: 1.96 λ0, one period per step")
axs[1].set_ylim(-35, 2); axs[1].set_xlim(-90, 90); axs[1].set_xlabel("θ (deg)"); axs[1].set_ylabel("|AF|²/N² (dB)")
axs[1].set_title(f"pattern at f0 = {F0}"); axs[1].legend(fontsize=7, loc="lower left")
save(fig, "8_03_array")

# ---------------- 8_04 optimization history -------------------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(5.0, 3.0))
for k in range(4):
    z = np.load(RES / f"8b_section{k}.npz")
    ax.semilogy(z["E_hist"], color=CH[k], label=LBL[k])
    for b in np.where(np.diff(z["beta_hist"]) != 0)[0]:
        ax.axvline(b + 0.5, color=CH[k], lw=0.4, alpha=0.4)
    if SET == "robust" and k in (0, 3):
        g = np.load(RES / f"8g_section{k}.npz")
        ax.semilogy(len(z["E_hist"]) + np.arange(len(g["E_hist"])), g["E_hist"], color=CH[k], ls=":", lw=1.2)
ax.set_xlabel("objective evaluation"); ax.set_ylabel("E = 1 − F"); ax.legend(fontsize=7)
ax.set_title("MMA with β continuation 4 → 64 (thin lines: β steps)" + ("\ndotted: robust re-optimization (mean over η = 0.45/0.5/0.55)" if SET == "robust" else ""))
save(fig, "8_04_history")

# ---------------- 8_05 robustness -------------------------------------------------------------------------------------------------
if (RES / f"8c_eroded{SFX}.npz").exists() and "eroded_trim_theta" in ar.files:
    fig, ax = plt.subplots(figsize=(5.0, 3.0))
    for v, ls, lab in (("res20", "-", "nominal"), ("eroded", "--", "eroded (η = 0.55)"), ("dilated", ":", "dilated (η = 0.45)"),
                       ("res30", "-.", "nominal re-rendered at res 30")):
        if f"{v}_trim_theta" in ar.files:
            ax.plot(ar[f"{v}_f"], ar[f"{v}_trim_theta"] - 30, ls=ls, color=C["trim"], label=lab)
    ax.plot(f, ar["res20_fixed_theta"] - 30, color=C["fixed"], lw=1, label="fixed phase")
    ax.set_xlabel("f (c/a)"); ax.set_ylabel("θ − 30° (deg)"); ax.legend(fontsize=7)
    ax.set_title("Pointing error: geometry variants (each re-trimmed at f0)")
    save(fig, "8_05_robustness")
print("figures written to", FIG)
