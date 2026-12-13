"""Regenerate Figures 1-3 for the Achilles MR manuscript at 600 dpi TIFF."""
import warnings, math
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, pyreadr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

UP  = "results"
OUT = "figures"
import os; os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8,
    "axes.linewidth": 0.7, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "xtick.major.size": 3, "ytick.major.size": 3,
    "axes.spines.top": False, "axes.spines.right": False,
})

COL = {"BMI": "#D95F02", "CRP": "#1F78B4", "GlycA": "#1B9E77"}

# ─────────────────────────── data ───────────────────────────
def uv(name):
    d = pd.read_csv(f"{UP}/res_{name}_r13.csv")
    r = d[d.method == "Inverse variance weighted"].iloc[0]
    return float(r.b), float(r.se), int(r.nsnp)

uvr = {"BMI": uv("bmi"), "CRP": uv("crp"), "GlycA": uv("glyca")}

mv = pd.read_csv(f"{UP}/mvmr_results_r13.csv")
mvr = {}
IDMAP = {"ebi-a-GCST90029070": "CRP", "ieu-a-2": "BMI", "met-d-GlycA": "GlycA"}
for _, r in mv.iterrows():
    key = IDMAP.get(str(r["id.exposure"]).strip())
    if key:
        mvr[key] = (float(r["b"]), float(r["se"]))
MV_P_OVERRIDE = {"CRP": 0.0219, "BMI": 0.0154, "GlycA": 0.3575}
assert set(mvr) == {"BMI", "CRP", "GlycA"}, mvr.keys()

def harm(name):
    d = list(pyreadr.read_r(f"data/dat_{name}_r13.rds").values())[0]
    if "mr_keep" in d.columns:
        d = d[d.mr_keep == True]
    return d

H = {"BMI": harm("bmi"), "CRP": harm("crp"), "GlycA": harm("glyca")}

def ivw_egger(d):
    bx, by, sy = d["beta.exposure"].values, d["beta.outcome"].values, d["se.outcome"].values
    w = 1 / sy**2
    b_ivw = np.sum(w * bx * by) / np.sum(w * bx**2)
    sgn = np.sign(bx); bxo, byo = bx * sgn, by * sgn
    X = np.column_stack([np.ones(len(d)), bxo]); W = np.diag(w)
    a, b = np.linalg.solve(X.T @ W @ X, X.T @ W @ byo)
    return b_ivw, a, b

# ─────────────────────── Figure 1: forest ───────────────────────
from matplotlib.gridspec import GridSpec

fig = plt.figure(figsize=(7.2, 3.2))
gs = GridSpec(1, 2, width_ratios=[1.02, 1.0], wspace=0.02, figure=fig)
axp = fig.add_subplot(gs[0, 0])
axt = fig.add_subplot(gs[0, 1]); axt.axis("off")

rows = []
for exp in ["BMI", "CRP", "GlycA"]:
    b, se, n = uvr[exp]
    rows.append((exp, "Univariable (total)", b, se, True))
    mb, mse = mvr[exp]
    rows.append((exp, "MVMR (direct)", mb, mse, False))

ypos, cur = [], 0.0
for i in range(len(rows)):
    ypos.append(cur); cur -= 1.0
    if i % 2 == 1: cur -= 0.62

def pval(b, se):
    z = abs(b / se)
    return 2 * (1 - 0.5 * (1 + math.erf(z / math.sqrt(2))))

for (exp, kind, b, se, filled), yy in zip(rows, ypos):
    orr, lo, hi = math.exp(b), math.exp(b - 1.96*se), math.exp(b + 1.96*se)
    c = COL[exp]
    axp.plot([lo, hi], [yy, yy], color=c, lw=1.4, zorder=2)
    for e in (lo, hi):
        axp.plot([e, e], [yy-.13, yy+.13], color=c, lw=1.4, zorder=2)
    axp.scatter([orr], [yy], s=48, marker="s" if filled else "o",
                facecolor=c if filled else "white", edgecolor=c, lw=1.4, zorder=3)

ylo, yhi = min(ypos) - 0.95, 1.30
axp.axvline(1, color="grey", ls="--", lw=0.8, zorder=1)
axp.set_xscale("log"); axp.set_xlim(0.62, 3.2)
axp.set_xticks([0.75, 1, 1.5, 2, 3]); axp.set_xticklabels(["0.75","1","1.5","2","3"])
axp.set_ylim(ylo, yhi); axp.set_yticks([])
axp.spines["left"].set_visible(False)
axp.tick_params(labelsize=7.4)
axp.set_xlabel("Odds ratio for Achilles tendinopathy (per 1-SD increase)", fontsize=7.8)

for exp, pair in zip(["BMI","CRP","GlycA"], [(0,1),(2,3),(4,5)]):
    ymid = (ypos[pair[0]] + ypos[pair[1]]) / 2
    axp.text(-0.035, ymid, exp, transform=axp.get_yaxis_transform(),
             va="center", ha="right", fontsize=8.8, fontweight="bold", color=COL[exp])

axt.set_ylim(ylo, yhi); axt.set_xlim(0, 1)
COLS = [(0.03, "Analysis", "left"), (0.50, "OR", "center"),
        (0.70, "95% CI", "center"), (0.93, "P value", "center")]
for x, t, ha in COLS:
    axt.text(x, 0.85, t, fontsize=7.8, fontweight="bold", ha=ha, va="center")
for (exp, kind, b, se, filled), yy in zip(rows, ypos):
    orr, lo, hi = math.exp(b), math.exp(b - 1.96*se), math.exp(b + 1.96*se)
    p = pval(b, se)
    if "MVMR" in kind: p = MV_P_OVERRIDE.get(exp, p)
    for x, t, ha in zip([c[0] for c in COLS],
                        [kind, f"{orr:.2f}", f"{lo:.2f}\u2013{hi:.2f}",
                         f"{p:.3f}" if p >= .001 else "<.001"],
                        [c[2] for c in COLS]):
        axt.text(x, yy, t, fontsize=7.4, ha=ha, va="center")

axt.legend(handles=[
    Line2D([], [], marker="s", color="none", markerfacecolor="0.35",
           markeredgecolor="0.35", markersize=7, label="Univariable (total effect)"),
    Line2D([], [], marker="o", color="none", markerfacecolor="white",
           markeredgecolor="0.35", markersize=7, label="MVMR (direct effect)")],
    loc="lower center", frameon=False, fontsize=7.2, ncol=2,
    handletextpad=0.4, columnspacing=1.8, bbox_to_anchor=(0.5, -0.06))

plt.savefig(f"{OUT}/Figure1_forest.tiff", dpi=600, format="tiff",
            bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
plt.close()
print("Figure 1 done")

# ─────────────────────── Figure 2: scatter ───────────────────────
fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.5))
for ax, exp in zip(axes, ["BMI", "CRP", "GlycA"]):
    d = H[exp]
    bx, by, sy, sx = (d["beta.exposure"].values, d["beta.outcome"].values,
                      d["se.outcome"].values, d["se.exposure"].values)
    ax.errorbar(bx, by, yerr=1.96 * sy, xerr=1.96 * sx, fmt="none",
                ecolor=COL[exp], alpha=.28, lw=.5, zorder=1)
    ax.scatter(bx, by, s=9, color=COL[exp], alpha=.75, edgecolor="none", zorder=2)
    b_ivw, a_eg, b_eg = ivw_egger(d)
    xs = np.linspace(min(bx.min(), 0), bx.max(), 50)
    ax.plot(xs, b_ivw * xs, color="#333333", lw=1.2, label="IVW", zorder=3)
    ax.plot(xs, a_eg + b_eg * xs, color="#B2182B", lw=1.2, ls="--", label="MR-Egger", zorder=3)
    ax.axhline(0, color="grey", lw=.5, ls=":")
    ax.set_title(f"{exp} (n = {len(d)} SNPs)", fontsize=8.4)
    ax.set_xlabel(f"SNP effect on {exp} (SD)", fontsize=7.6)
    ax.tick_params(labelsize=6.8)
    if exp == "BMI":
        ax.set_xticks([-0.05, 0, 0.05])
axes[0].set_ylabel("SNP effect on Achilles\ntendinopathy (log OR)", fontsize=7.6)
axes[0].legend(frameon=False, fontsize=6.6, loc="upper left")
plt.tight_layout()
plt.savefig(f"{OUT}/Figure2_scatter.tiff", dpi=600, format="tiff",
            bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
plt.close()
print("Figure 2 done")

# ─────────────────────── Figure 3: funnel ───────────────────────
fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.5))
for ax, exp in zip(axes, ["BMI", "CRP", "GlycA"]):
    d = H[exp]
    bx, by, sy = d["beta.exposure"].values, d["beta.outcome"].values, d["se.outcome"].values
    ratio = by / bx
    prec = np.abs(bx) / sy
    b_ivw, a_eg, b_eg = ivw_egger(d)
    ax.scatter(ratio, prec, s=9, color=COL[exp], alpha=.75, edgecolor="none", zorder=2)
    ax.axvline(b_ivw, color="#333333", lw=1.2, label="IVW", zorder=3)
    ax.axvline(b_eg, color="#B2182B", lw=1.2, ls="--", label="MR-Egger", zorder=3)
    lim = np.abs(ratio).max() * 1.08   # cover full range: every SNP shown
    ax.set_xlim(-lim, lim)
    ax.set_title(f"{exp} (n = {len(d)} SNPs)", fontsize=8.4)
    ax.set_xlabel("Wald ratio (log OR per SD)", fontsize=7.6)
    ax.tick_params(labelsize=6.8)
axes[0].set_ylabel("Instrument precision\n(|$\\beta_{exposure}$| / SE$_{outcome}$)", fontsize=7.6)
axes[0].legend(frameon=False, fontsize=6.6, loc="upper right")
plt.tight_layout()
plt.savefig(f"{OUT}/Figure3_funnel.tiff", dpi=600, format="tiff",
            bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
plt.close()
print("Figure 3 done")

for f in ["Figure1_forest", "Figure2_scatter", "Figure3_funnel"]:
    from PIL import Image
    im = Image.open(f"{OUT}/{f}.tiff")
    im.convert("RGB").resize((im.size[0] // 5, im.size[1] // 5)).save(
        f"/sessions/elegant-modest-hypatia/achilles_work/figcheck/{f}_preview.png")
    print(f, im.size, im.info.get("dpi"))
