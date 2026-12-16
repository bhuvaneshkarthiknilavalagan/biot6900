"""Portfolio Deliverable 3 - figures and extra metrics.

Re-runs the graded Lab 9, 11 and 12 notebook code (unchanged, same seeds) so the
numbers match the labs, then adds what the labs did not plot: out-of-fold ROC,
calibration, subgroup AUCs with bootstrap CIs, and subgroup Kaplan-Meier views.
The Lab 10 Grad-CAM panels are taken from the executed notebook's saved output
(retraining DenseNet121 is not needed to show them).

Run from the repo root with the biot6900 environment:
    python modules/portfolio3/build_figures.py
"""
import base64, io, json, os, sys, contextlib
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from sklearn.metrics import roc_auc_score, roc_curve, brier_score_loss
from sklearn.calibration import calibration_curve

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.join(ROOT, "modules", "portfolio3", "figures")
os.makedirs(OUT, exist_ok=True)
plt.show = lambda *a, **k: None          # notebook cells call plt.show()

INK, MUTED, GRID = "#1F2933", "#6B7280", "#E5E7EB"
C_LOW, C_MID, C_HIGH = "#2B6CB0", "#9AA5B1", "#C53030"
C_FUSE, C_SINGLE, C_LATE = "#C53030", "#9AA5B1", "#D69E9E"
plt.rcParams.update({"font.family": ["Helvetica", "DejaVu Sans"], "font.size": 9, "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left"})
metrics = {}


def run_cells(path, idxs, cwd):
    """Execute selected code cells of a notebook in one namespace, quietly."""
    nb = json.load(open(path))
    ns = {"__name__": "__nb__"}
    here = os.getcwd(); os.chdir(cwd)
    try:
        for i in idxs:
            src = "".join(nb["cells"][i]["source"])
            src = "\n".join(l for l in src.splitlines() if not l.strip().startswith(("%", "!")))
            with contextlib.redirect_stdout(io.StringIO()):
                exec(src, ns)
    finally:
        os.chdir(here)
    plt.close("all")
    return ns


def boot_auc(y, p, n=2000, seed=0):
    r = np.random.default_rng(seed); vals = []
    for _ in range(n):
        i = r.integers(0, len(y), len(y))
        if len(set(y[i])) < 2: continue
        vals.append(roc_auc_score(y[i], p[i]))
    return np.percentile(vals, [2.5, 97.5])


# --------------------------------------------------------------------------- Lab 9
m9 = os.path.join(ROOT, "modules", "module9")
ns9 = run_cells(os.path.join(m9, "BIOT6900_Module9_Notebook3_Graded.ipynb"), [2, 4, 6, 10, 15], m9)
df9 = ns9["df"]; all_cols = ns9["all_cols"]; final_leak = ns9["final_leak"]
honest_cols = [c for c in all_cols if c not in final_leak]
struct_only = ["age", "sex_F", "lactate", "creatinine"]
from sklearn.model_selection import cross_val_predict, StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression

def oof(cols):
    pipe = make_pipeline(SimpleImputer(strategy="median"), StandardScaler(), LogisticRegression(max_iter=1000))
    return cross_val_predict(pipe, df9[cols].values, df9["died"].values,
                             cv=StratifiedKFold(5, shuffle=True, random_state=0), method="predict_proba")[:, 1]

y9 = df9["died"].values
p9_all, p9_honest, p9_struct = oof(all_cols), oof(honest_cols), oof(struct_only)
metrics["lab9"] = {
    "cv_auc_all": ns9["m_all"], "cv_auc_honest": ns9["m_honest"],
    "oof_auc_all": roc_auc_score(y9, p9_all), "oof_auc_honest": roc_auc_score(y9, p9_honest),
    "oof_auc_struct_only": roc_auc_score(y9, p9_struct),
    "honest_ci": boot_auc(y9, p9_honest).tolist(),
    "brier_honest": brier_score_loss(y9, p9_honest), "prevalence": y9.mean(),
}
sub9 = {}
for name, mask in [("female", df9.sex_F == 1), ("male", df9.sex_F == 0),
                   ("age < 65", df9.age < 65), ("age ≥ 65", df9.age >= 65)]:
    m = mask.values
    sub9[name] = (int(m.sum()), int(y9[m].sum()), roc_auc_score(y9[m], p9_honest[m]), *boot_auc(y9[m], p9_honest[m]))
metrics["lab9"]["subgroups"] = sub9
imp_all = ns9["perm_importance"](df9, all_cols)
imp_honest = ns9["honest_imp"]

# --------------------------------------------------------------------------- Lab 11
m11 = os.path.join(ROOT, "modules", "module11")
ns11 = run_cells(os.path.join(m11, "module11_assignment.ipynb"), [1, 2, 3, 5, 6, 7, 9, 11, 14, 16], m11)
s11 = ns11["scores"]; yte = ns11["yy"][ns11["te"]]
p_early, p_joint = ns11["p_early"], ns11["p_joint"]
probs = ns11["probs"]; p_late = np.mean(list(probs.values()), axis=0)
sub = ns11["clin_match"].iloc[ns11["te"]]["subtype"].values
stage = ns11["clin_match"].iloc[ns11["te"]]["stage"].values
metrics["lab11"] = {k: float(v) for k, v in s11.items()}
metrics["lab11"]["early_ci"] = boot_auc(yte, p_early).tolist()
metrics["lab11"]["brier_early"] = brier_score_loss(yte, p_early)
metrics["lab11"]["auc_late_noimg"] = ns11["auc_late_noimg"]; metrics["lab11"]["auc_early_imp"] = ns11["auc_early_imp"]
sub11 = {}
for g in ["LumA", "LumB", "Her2", "Basal"]:
    m = sub == g
    sub11[g] = (int(m.sum()), roc_auc_score(yte[m], p_early[m]), *boot_auc(yte[m], p_early[m]))
for name, m in [("stage I–II", stage <= 2), ("stage III–IV", stage >= 3)]:
    sub11[name] = (int(m.sum()), roc_auc_score(yte[m], p_early[m]), *boot_auc(yte[m], p_early[m]))
metrics["lab11"]["subgroups"] = sub11

# --------------------------------------------------------------------------- Lab 12
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import multivariate_logrank_test
from lifelines.utils import concordance_index
m12 = os.path.join(ROOT, "modules", "module12")
df12 = pd.read_csv(os.path.join(m12, "data", "cohort.csv"))
def z(col):
    v = df12[col].fillna(df12[col].median()); return (v - v.mean()) / v.std()
df12["signature"] = z("ph.ecog") + z("wt.loss") + 0.5 * z("age") - z("ph.karno")
df12["risk_group"] = pd.qcut(df12["signature"], 3, labels=["low", "intermediate", "high"])
mv = multivariate_logrank_test(df12["time"], df12["risk_group"], df12["event"])
kmf = KaplanMeierFitter(); med = {}
for g in ["low", "intermediate", "high"]:
    r = df12.risk_group == g
    kmf.fit(df12.time[r], df12.event[r]); med[g] = (int(r.sum()), int(df12.event[r].sum()), float(kmf.median_survival_time_),
                                                    float(kmf.predict(365)))
cph = CoxPHFitter().fit(df12[["time", "event", "signature"]], "time", "event")
cidx = concordance_index(df12.time, -df12.signature, df12.event)
sub12 = {}
for name, r in [("male", df12.sex == 1), ("female", df12.sex == 2), ("age < 65", df12.age < 65), ("age ≥ 65", df12.age >= 65)]:
    d = df12[r]
    lr = multivariate_logrank_test(d.time, d.risk_group, d.event)
    sub12[name] = (int(r.sum()), int(d.event.sum()), concordance_index(d.time, -d.signature, d.event), float(lr.p_value))
hi = (df12.risk_group == "high").astype(int)
cph_bin = CoxPHFitter().fit(pd.DataFrame({"time": df12.time, "event": df12.event, "high": hi}), "time", "event")
metrics["lab12"] = {"logrank_p": float(mv.p_value), "median": med, "hr_per_sd": float(np.exp(cph.params_["signature"])),
                    "hr_per_sd_ci": np.exp(cph.confidence_intervals_.values[0]).tolist(), "c_index": cidx,
                    "hr_high_vs_rest": float(np.exp(cph_bin.params_["high"])),
                    "hr_high_ci": np.exp(cph_bin.confidence_intervals_.values[0]).tolist(),
                    "subgroups": sub12, "missing_wt_loss": int(df12["wt.loss"].isna().sum()),
                    "missing_karno": int(df12["ph.karno"].isna().sum()), "missing_ecog": int(df12["ph.ecog"].isna().sum())}

# =========================================================================== FIGURE 1: simple flowchart
fig, ax = plt.subplots(figsize=(7.0, 4.3)); ax.set_xlim(0, 100); ax.set_ylim(0, 62); ax.axis("off")
def node(x, y, w, h, text, fc="#FFFFFF", ec=INK, bold=False, size=8.2, lw=1.1):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.3,rounding_size=1.6", fc=fc, ec=ec, lw=lw))
    ax.text(x, y, text, ha="center", va="center", fontsize=size, color=INK, fontweight="bold" if bold else "normal", linespacing=1.3)
def link(x1, y1, x2, y2, c=MUTED):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=10, color=c, lw=1.1))
node(50, 57, 52, 6, "Patient with advanced lung adenocarcinoma\nat trial enrolment", fc="#F3F4F6", bold=True)
srcs = [(17, "Clinical notes + records\n(effusion, weight loss,\nhypoxia, lactate, age)", "#EBF4FF", C_LOW),
        (50, "Tumour tissue slide\n(H&E: gland shape,\nnuclear crowding)", "#F3F4F6", MUTED),
        (83, "Tumour genes\n(expression profile;\nFGFR2, EGFR ...)", "#F3F4F6", MUTED)]
for x, t, fc, ec in srcs:
    link(50, 53.6, x, 46.6); node(x, 41.5, 27, 9, t, fc=fc, ec=ec, size=7.4)
    link(x, 36.6, 50, 31.3)
node(50, 27.5, 34, 6.2, "Combine all three into one model\n(early fusion)", fc="#FFF5F5", ec=C_FUSE, bold=True, lw=1.4)
link(50, 24.0, 50, 20.6)
node(50, 17.5, 30, 5.2, "Predicted risk of death", bold=True)
for x, lab, c in [(22, "Low risk", C_LOW), (50, "Intermediate", C_MID), (78, "High risk", C_HIGH)]:
    link(50, 14.6, x, 11.0, c); node(x, 8.2, 20, 4.6, lab, ec=c, size=7.8, lw=1.4)
ax.text(50, 1.6, "Decision: randomise patients within each risk group, so both trial arms get the same mix of sick and well patients",
        ha="center", fontsize=7.4, color=INK, style="italic")
fig.savefig(os.path.join(OUT, "fig1_schematic.png"), dpi=300, bbox_inches="tight"); plt.close(fig)

# =========================================================================== FIGURE 2: performance
fig = plt.figure(figsize=(7.2, 5.0)); gs = fig.add_gridspec(2, 3, hspace=0.62, wspace=0.42)
ax = fig.add_subplot(gs[0, 0])
for lab, p, c, ls in [("all features", p9_all, MUTED, ":"), ("leakage removed", p9_honest, C_LOW, "-"), ("structured only", p9_struct, "#A0AEC0", "--")]:
    f, t, _ = roc_curve(y9, p); ax.plot(f, t, color=c, ls=ls, lw=1.4, label=f"{lab} {roc_auc_score(y9, p):.2f}")
ax.plot([0, 1], [0, 1], color=GRID, lw=0.8); ax.set_xlabel("1 − specificity"); ax.set_ylabel("sensitivity")
ax.set_title("A  EHR model (Lab 9)"); ax.legend(fontsize=6.2, frameon=False, loc="lower right")
ax = fig.add_subplot(gs[0, 1])
for lab, p, c in [("genomics", probs["genomics"], C_SINGLE), ("late", p_late, C_LATE), ("early", p_early, C_FUSE)]:
    f, t, _ = roc_curve(yte, p); ax.plot(f, t, color=c, lw=1.4, label=f"{lab} {roc_auc_score(yte, p):.2f}")
ax.plot([0, 1], [0, 1], color=GRID, lw=0.8); ax.set_xlabel("1 − specificity")
ax.set_title("B  Fusion (Lab 11)"); ax.legend(fontsize=6.2, frameon=False, loc="lower right")
ax = fig.add_subplot(gs[0, 2])
for lab, y_, p, c in [("EHR honest", y9, p9_honest, C_LOW), ("early fusion", yte, p_early, C_FUSE)]:
    fp, mp = calibration_curve(y_, p, n_bins=8, strategy="quantile"); ax.plot(mp, fp, "o-", ms=3, color=c, lw=1.2, label=lab)
ax.plot([0, 1], [0, 1], color=GRID, lw=0.8); ax.set_xlabel("predicted risk"); ax.set_ylabel("observed rate")
ax.set_title("C  Calibration"); ax.legend(fontsize=6.2, frameon=False, loc="upper left")
ax = fig.add_subplot(gs[1, :2])
labels, vals, lo, hi_, cols = [], [], [], [], []
for k, v in sub9.items():
    labels.append(f"EHR · {k} (n={v[0]})"); vals.append(v[2]); lo.append(v[3]); hi_.append(v[4]); cols.append(C_LOW)
for k, v in sub11.items():
    labels.append(f"Fusion · {k} (n={v[0]})"); vals.append(v[1]); lo.append(v[2]); hi_.append(v[3]); cols.append(C_FUSE)
yy_ = np.arange(len(labels))[::-1]
ax.errorbar(vals, yy_, xerr=[np.array(vals) - lo, np.array(hi_) - vals], fmt="none", ecolor=GRID, elinewidth=2.2)
ax.scatter(vals, yy_, c=cols, s=16, zorder=3)
ax.axvline(metrics["lab9"]["oof_auc_honest"], color=C_LOW, ls=":", lw=0.8)
ax.axvline(s11["early"], color=C_FUSE, ls=":", lw=0.8); ax.axvline(0.5, color=MUTED, lw=0.6)
ax.set_yticks(yy_); ax.set_yticklabels(labels, fontsize=6.4); ax.set_xlim(0.4, 1.0); ax.set_xlabel("AUROC (95% bootstrap CI)")
ax.set_title("D  Subgroup discrimination  (dotted = pooled)")
ax = fig.add_subplot(gs[1, 2]); ax.axis("off")
txt = (f"Brier score\n  EHR honest  {metrics['lab9']['brier_honest']:.3f}\n  (prevalence {y9.mean():.2f})\n"
       f"  early fusion {metrics['lab11']['brier_early']:.3f}\n\nNo imaging at test time\n"
       f"  late   {s11['late']:.3f} → {ns11['auc_late_noimg']:.3f}\n  early  {s11['early']:.3f} → {ns11['auc_early_imp']:.3f}")
pass
fig.savefig(os.path.join(OUT, "fig2_performance.png"), dpi=300, bbox_inches="tight"); plt.close(fig)

# =========================================================================== FIGURE 3: explainability
nb10 = json.load(open(os.path.join(ROOT, "modules", "module10", "BIOT6900_Module10_Notebook3_Graded.ipynb")))
def nb_img(cell, k=0):
    outs = [o for o in nb10["cells"][cell]["outputs"] if "image/png" in o.get("data", {})]
    return plt.imread(io.BytesIO(base64.b64decode(outs[k]["data"]["image/png"])), format="png")
cam_clean, cam_conf = nb_img(18), nb_img(33)
fig = plt.figure(figsize=(7.2, 6.4)); gs = fig.add_gridspec(3, 2, height_ratios=[1.45, 0.95, 1.2], hspace=0.32, wspace=0.45)
ax = fig.add_subplot(gs[0, :]); ax.imshow(cam_clean); ax.axis("off")
ax.set_title("A  Grad-CAM, clean DenseNet121 (Lab 10, real H&E tiles)", fontsize=8.6)
ax = fig.add_subplot(gs[1, :]); ax.imshow(cam_conf); ax.axis("off")
ax.set_title("B  Confounded model, stain-cast tumour tile", fontsize=8.6)
for j, (imp, title) in enumerate([(imp_all, "C  EHR importance, all features"), (imp_honest, "D  EHR importance, leakage removed")]):
    ax = fig.add_subplot(gs[2, j]); o = imp.sort_values()
    c = [C_HIGH if k in final_leak else C_LOW for k in o.index]
    ax.barh(o.index, o.values, color=c, height=0.65); ax.axvline(0, color=MUTED, lw=0.6)
    ax.set_title(title, fontsize=8.4); ax.tick_params(axis="y", labelsize=6.4); ax.set_xlabel("Δ AUROC when shuffled", fontsize=7)
fig.text(0.5, 0.005, "Red bars = leakage (consequences of deterioration: intubation, thoracentesis, comfort care, dialysis). Blue = signal.",
         ha="center", fontsize=6.6, color=MUTED)
fig.savefig(os.path.join(OUT, "fig3_explainability.png"), dpi=300, bbox_inches="tight"); plt.close(fig)

# =========================================================================== FIGURE 4: survival
fig = plt.figure(figsize=(7.4, 3.3)); gs = fig.add_gridspec(1, 3, width_ratios=[1.5, 1, 1], wspace=0.3)
ax = fig.add_subplot(gs[0, 0]); colors = {"low": C_LOW, "intermediate": C_MID, "high": C_HIGH}
for g in ["low", "intermediate", "high"]:
    r = df12.risk_group == g
    kmf.fit(df12.time[r], df12.event[r], label=f"{g} (n={r.sum()}, median {med[g][2]:.0f} d)")
    kmf.plot_survival_function(ax=ax, ci_show=True, ci_alpha=0.08, color=colors[g], lw=1.5, show_censors=True,
                               censor_styles={"ms": 3, "marker": "|"})
ax.set_xlabel("days from enrolment"); ax.set_ylabel("overall survival"); ax.set_ylim(0, 1.02)
ax.set_title("A  All patients (n=228)"); ax.legend(fontsize=6.4, frameon=False, loc="upper right")
ax.text(0.02, 0.04, f"log-rank p = {mv.p_value:.5f}", transform=ax.transAxes, fontsize=7, color=INK)
for j, (name, r) in enumerate([("age < 65", df12.age < 65), ("age \u2265 65", df12.age >= 65)]):
    ax = fig.add_subplot(gs[0, j + 1]); d = df12[r]
    for g in ["low", "intermediate", "high"]:
        rr = d.risk_group == g
        kmf.fit(d.time[rr], d.event[rr], label=f"{g} ({rr.sum()})")
        kmf.plot_survival_function(ax=ax, ci_show=False, color=colors[g], lw=1.3)
    v = sub12[name]
    ax.set_title(f"{'B' if j == 0 else 'C'}  {name} (n={v[0]})"); ax.set_xlabel("days"); ax.set_ylim(0, 1.02)
    ax.legend(fontsize=6, frameon=False, loc="upper right")
    ax.text(0.03, 0.04, (f"log-rank p = {v[3]:.3f}" if v[3] >= 0.001 else "log-rank p < 0.001") + f"\nC-index {v[2]:.2f}", transform=ax.transAxes, fontsize=6.6)
fig.savefig(os.path.join(OUT, "fig4_survival.png"), dpi=300, bbox_inches="tight"); plt.close(fig)


def clean(o):
    if isinstance(o, dict): return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)): return o.item()
    return o
json.dump(clean(metrics), open(os.path.join(OUT, "metrics.json"), "w"), indent=2)
print(json.dumps(clean(metrics), indent=2))


# =========================================================================== SIMPLE, ONE-POINT FIGURES
# One clean chart per question, used in the Word report (figures/simple/).
SIMPLE = os.path.join(OUT, "simple"); os.makedirs(SIMPLE, exist_ok=True)
BLUE, GREY, RED = "#2B6CB0", "#A0AEC0", "#C53030"
def clean_ax(ax, grid_x=False):
    for s in ["top", "right"]: ax.spines[s].set_visible(False)
    ax.spines["left"].set_color("#CBD2D9"); ax.spines["bottom"].set_color("#CBD2D9")
    ax.tick_params(colors="#52606D", length=0, labelsize=8.5)
    if grid_x: ax.xaxis.grid(True, color="#EEF0F2", lw=0.8); ax.set_axisbelow(True)
def save(fig, name):
    fig.savefig(os.path.join(SIMPLE, name), dpi=300, bbox_inches="tight", facecolor="white"); plt.close(fig)
def hbars(labels, vals, colors, xlabel, xlim, fmt="{:.2f}", ref=None, size=(5.2, 2.3), name="x.png", ref_label=None):
    fig, ax = plt.subplots(figsize=size); y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=colors, height=0.58)
    for yi, v in zip(y, vals): ax.text(v + (xlim[1] - xlim[0]) * 0.012, yi, fmt.format(v), va="center", fontsize=8.5, color="#1F2933")
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=8.8, color="#1F2933"); ax.set_xlim(*xlim)
    ax.set_xlabel(xlabel, fontsize=8.8, color="#52606D"); clean_ax(ax, grid_x=True); ax.spines["left"].set_visible(False)
    if ref is not None:
        ax.axvline(ref, color="#52606D", lw=0.8, ls="--")
        if ref_label: ax.text(ref, y[0] + 0.62, ref_label, fontsize=7.5, color="#52606D", ha="center")
    save(fig, name)

# Fig 2 - how much of the Lab 9 score was leakage
hbars(["All features", "Planted leaks removed", "All leaks removed", "Structured fields only"],
      [metrics["lab9"]["cv_auc_all"], 0.802, metrics["lab9"]["cv_auc_honest"], metrics["lab9"]["oof_auc_struct_only"]],
      [GREY, GREY, BLUE, "#90CDF4"], "AUROC (predicting death)", (0.5, 1.0), ref=0.5, name="fig2_leakage_auroc.png")

# Fig 3 - which features drove the Lab 9 model (all features, leaks in red)
o = imp_all.sort_values(); nice = lambda s: s.replace("_", " ").replace("sex F", "sex (female)")
fig, ax = plt.subplots(figsize=(5.2, 3.0))
ax.barh([nice(k) for k in o.index], o.values, color=[RED if k in final_leak else BLUE for k in o.index], height=0.62)
ax.axvline(0, color="#9AA5B1", lw=0.6); ax.set_xlabel("Drop in AUROC when the feature is shuffled", fontsize=8.8, color="#52606D")
clean_ax(ax, grid_x=True); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", labelsize=8.3)
ax.text(0.98, 0.06, "red = leakage\nblue = genuine signal", transform=ax.transAxes, ha="right", fontsize=7.8, color="#52606D")
save(fig, "fig3_feature_importance.png")

# Fig 4 - Grad-CAM, clean model (from the executed Lab 10 notebook)
fig, ax = plt.subplots(figsize=(6.4, 2.2)); ax.imshow(cam_clean); ax.axis("off"); save(fig, "fig4_gradcam.png")

# Fig 5 - the stain-tint test: normal tiles called tumour
hbars(["Clean model", "Model trained on tinted tumours"], [7.3, 81.0], [BLUE, RED],
      "Normal tiles called tumour after adding the tint (%)", (0, 100), fmt="{:.0f}%", size=(5.2, 1.5), name="fig5_tint_test.png")

# Fig 6 - fusion comparison (Lab 11)
hbars(["Clinical only", "Imaging only", "Genes only", "Late fusion", "Early fusion"],
      [s11["clinical-only"], s11["imaging-only"], s11["genomics-only"], s11["late"], s11["early"]],
      [GREY, GREY, GREY, "#D69E9E", RED], "AUROC (predicting 5-year death)", (0.5, 0.9), ref=0.5, name="fig6_fusion.png")

# Fig 7 - early fusion by subtype, with 95% intervals
fig, ax = plt.subplots(figsize=(5.2, 1.9)); order = ["LumA", "LumB", "Her2", "Basal"]; y = np.arange(len(order))[::-1]
for yi, g in zip(y, order):
    n, a, lo, hi_ = sub11[g]
    ax.plot([lo, hi_], [yi, yi], color="#CBD2D9", lw=3, solid_capstyle="round"); ax.plot(a, yi, "o", color=RED, ms=6)
    ax.text(1.005, yi, f"{a:.2f}  (n={n})", va="center", fontsize=8.2, color="#1F2933")
ax.axvline(s11["early"], color="#52606D", ls="--", lw=0.8); ax.text(s11["early"] + 0.005, y[0] + 0.45, "all patients", ha="left", fontsize=7.5, color="#52606D")
ax.set_yticks(y); ax.set_yticklabels(order, fontsize=8.8); ax.set_xlim(0.6, 1.0); ax.set_ylim(-0.6, len(order) - 0.2)
ax.set_xlabel("AUROC with 95% interval", fontsize=8.8, color="#52606D"); clean_ax(ax, grid_x=True); ax.spines["left"].set_visible(False)
save(fig, "fig7_subtypes.png")

# Fig 8 - Kaplan-Meier, all NCCTG patients
fig, ax = plt.subplots(figsize=(5.2, 2.9))
for g, c in [("low", BLUE), ("intermediate", GREY), ("high", RED)]:
    r = df12.risk_group == g; kmf.fit(df12.time[r], df12.event[r])
    kmf.plot_survival_function(ax=ax, ci_show=False, color=c, lw=1.8, legend=False)
ax.legend(handles=[plt.Line2D([], [], color=c, lw=1.8, label=f"{l} risk") for l, c in [("low", BLUE), ("intermediate", GREY), ("high", RED)]],
          fontsize=7.8, frameon=False, loc="upper right")
ax.set_xlim(0, 1050); ax.set_ylim(0, 1.02); ax.set_xlabel("Days since enrolment", fontsize=8.8, color="#52606D")
ax.set_ylabel("Proportion alive", fontsize=8.8, color="#52606D"); clean_ax(ax)
ax.text(0.97, 0.66, "log-rank p = 0.0001", transform=ax.transAxes, ha="right", fontsize=8, color="#52606D")
save(fig, "fig8_km_all.png")

# Fig 9 - Kaplan-Meier by age group (same question, two ages)
fig, axes = plt.subplots(1, 2, figsize=(6.2, 2.5), sharey=True)
for ax, (name, r) in zip(axes, [("Under 65", df12.age < 65), ("65 and over", df12.age >= 65)]):
    d = df12[r]
    for g, c in [("low", BLUE), ("intermediate", GREY), ("high", RED)]:
        rr = d.risk_group == g; kmf.fit(d.time[rr], d.event[rr]); kmf.plot_survival_function(ax=ax, ci_show=False, color=c, lw=1.6, legend=False)
    v = sub12["age < 65" if name == "Under 65" else "age ≥ 65"]
    ax.set_title(f"{name} (n={v[0]})", fontsize=9.2, loc="left", color="#1F2933", fontweight="bold")
    ax.text(0.97, 0.9, "separates" if v[3] < 0.05 else "no separation", transform=ax.transAxes, ha="right", fontsize=8,
            color=BLUE if v[3] < 0.05 else RED)
    ax.set_xlabel("Days", fontsize=8.8, color="#52606D"); ax.set_ylim(0, 1.02); clean_ax(ax)
axes[0].set_ylabel("Proportion alive", fontsize=8.8, color="#52606D")
axes[1].legend(handles=[plt.Line2D([], [], color=c, lw=1.8, label=l) for l, c in [("low", BLUE), ("intermediate", GREY), ("high", RED)]],
               fontsize=7.6, frameon=False, loc="center right")
save(fig, "fig9_km_age.png")

# Fig 10 - calibration
fig, ax = plt.subplots(figsize=(3.6, 3.0))
ax.plot([0, 1], [0, 1], color="#CBD2D9", lw=1, ls="--")
for lab, y_, p, c in [("Clinical model (Lab 9)", y9, p9_honest, BLUE), ("Early fusion (Lab 11)", yte, p_early, RED)]:
    fp, mp = calibration_curve(y_, p, n_bins=6, strategy="quantile"); ax.plot(mp, fp, "o-", color=c, lw=1.5, ms=4, label=lab)
ax.set_xlabel("Predicted risk", fontsize=8.8, color="#52606D"); ax.set_ylabel("Observed rate", fontsize=8.8, color="#52606D")
ax.set_xlim(0, 1); ax.set_ylim(0, 1); clean_ax(ax); ax.legend(fontsize=7.6, frameon=False, loc="upper left")
ax.text(0.62, 0.08, "perfect\ncalibration", fontsize=7.2, color="#9AA5B1", rotation=0)
save(fig, "fig10_calibration.png")
print("simple figures written to", SIMPLE)
