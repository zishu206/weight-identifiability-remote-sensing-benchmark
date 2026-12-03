# -*- coding: utf-8 -*-
"""Final figures at a legible 160-mm manuscript width."""
from pathlib import Path
import json, shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
ANALYSIS = HERE.parent
ROOT = ANALYSIS.parent
EXTENDED = ANALYSIS / 'extended'
FULL = ROOT / "analysis/baseline"
W = HERE
OUT = ROOT / "figures/final"
OUT.mkdir(parents=True, exist_ok=True)
CFG = json.loads((FULL / "baseline_config.json").read_text(encoding="utf-8"))
CH = CFG["channels"]
new = pd.read_csv(EXTENDED / "recovery_results.csv")
core = pd.read_csv(FULL / "baseline_core_results.csv")
vectors = pd.read_csv(FULL / "baseline_core_vectors.csv")
pert = pd.read_csv(FULL / "baseline_perturbation_results.csv")
shift = pd.read_csv(EXTENDED / "shift_matched_prediction_delta.csv")
discrete = pd.read_csv(EXTENDED / "discrete_multistart.csv")
buf = pd.read_csv(W / "all_buffer_results.csv")
LABELS = ["Ridge", "ElasticNet", "GAM", "BP", "RandomForest", "Constrained"]
LABEL = {"Ridge":"Ridge", "ElasticNet":"Elastic Net", "GAM":"GAM", "BP":"MLP", "RandomForest":"Random forest", "Constrained":"Oracle"}
MECH = {"linear":"Linear", "monotonic_logistic":"Monotonic link", "nonlinear_additive":"Nonlinear additive", "interaction":"Interactions", "noncompensatory_min":"Hybrid minimum"}
PROT = {"random_pixel":"Random", "tile_group":"Tile", "spatial_block":"Blocks", "covariate_shift":"Shift"}
PRIMARY = {"Ridge":"raw_linear_coefficient", "ElasticNet":"raw_linear_coefficient", "GAM":"additive_component_sd", "BP":"mean_abs_gradient", "RandomForest":"permutation_rmse_increase", "Constrained":"explicit_structured_weight"}
COL = dict(zip(LABELS, ["#3B6FB6", "#2A9D8F", "#54A24B", "#D45050", "#E89222", "#9467A8"]))
MARK = dict(zip(LABELS, ["o", "s", "^", "D", "v", "P"]))
PCOL = {"random_pixel":"#3B6FB6", "tile_group":"#2A9D8F", "spatial_block":"#E89222", "covariate_shift":"#D45050"}
plt.rcParams.update({"font.size":9.5, "axes.titlesize":10.5, "axes.labelsize":9.5,
                     "xtick.labelsize":8.5, "ytick.labelsize":8.5, "legend.fontsize":8,
                     "font.family":"DejaVu Sans", "axes.spines.top":False, "axes.spines.right":False,
                     "pdf.fonttype":42, "ps.fonttype":42})
manifest = []
def save(fig, name, caption, source):
    fig.savefig(OUT / name, dpi=400, bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / name.replace(".png", ".pdf"), bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / name.replace(".png", ".svg"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    manifest.append({"file":name, "vector_file":name.replace(".png", ".pdf"), "svg_file":name.replace(".png", ".svg"), "caption":caption, "source":source})
def med_range(values):
    a = np.asarray(values, dtype=float)
    return np.nanmedian(a), np.nanmin(a), np.nanmax(a)
def point_range(ax, x, values, color, marker, label=None, offset=0):
    med, lo, hi = med_range(values)
    ax.errorbar(x + offset, med, yerr=[[med-lo], [hi-med]], fmt=marker, color=color,
                ms=5.5, capsize=2.2, lw=1.0, label=label, zorder=3)
    xx = np.full(len(values), x + offset) + np.linspace(-0.018, 0.018, len(values))
    ax.scatter(xx, values, s=8, color=color, alpha=.38, edgecolors="none", zorder=2)

def unique_legend(ax):
    h, l = ax.get_legend_handles_labels()
    u = {label: handle for handle, label in zip(h, l)}
    return list(u.values()), list(u.keys())

# Preserve the approved empirical-design figure under the new numbering.
for ext in ["png", "pdf"]:
    shutil.copy2(ROOT / f"figures/extended/fig1_data_and_spatial_design.{ext}", OUT / f"fig1.{ext}")
manifest.append({"file":"fig1.png", "vector_file":"fig1.pdf", "caption":"Empirical channel dependence and tile-disjoint spatial blocking.", "source":"extended/fig1_data_and_spatial_design"})

# Figure 2: normalized direct error and prediction, five independent replicates.
fig, axes = plt.subplots(2, 3, figsize=(7.25, 5.25))
mechs = ["linear", "monotonic_logistic", "nonlinear_additive"]
for j, mech in enumerate(mechs):
    models = ["Ridge", "ElasticNet", "Constrained"] if mech == "linear" else ["Constrained"]
    offsets = np.linspace(-.08, .08, len(models))
    for model, off in zip(models, offsets):
        g = new[(new.mechanism == mech) & (new.model == model) & (new.diagnostic == PRIMARY[model])]
        for i, p in enumerate(PROT):
            vals = g[g.protocol == p].direct_coefficient_rmse.to_numpy(float) / 0.03538461538461538
            point_range(axes[0,j], i, vals, COL[model], MARK[model], LABEL[model], off)
    for k, model in enumerate(LABELS):
        g = new[(new.mechanism == mech) & (new.model == model)].drop_duplicates(["repeat","protocol","model"])
        off = np.linspace(-.14, .14, len(LABELS))[k]
        for i, p in enumerate(PROT):
            point_range(axes[1,j], i, g[g.protocol == p].r2.to_numpy(float), COL[model], MARK[model], LABEL[model], off)
    axes[0,j].axhline(1, color="black", ls="--", lw=.9)
    axes[0,j].set_yscale("log"); axes[0,j].set_ylim(.015, 1.25)
    axes[0,j].set_title(chr(65+j) + "  " + MECH[mech])
    axes[0,j].set_ylabel("Direct NRMSE (uniform = 1)" if j == 0 else "")
    axes[1,j].set_ylabel("Test R²" if j == 0 else "")
    for i in [0,1]:
        axes[i,j].set_xticks(range(4), list(PROT.values()))
        axes[i,j].grid(alpha=.16)
h, l = unique_legend(axes[1,0])
fig.legend(h, l, loc="lower center", ncol=6, frameon=False, columnspacing=.8, handletextpad=.3)
fig.tight_layout(rect=[0,.09,1,1])
save(fig, "fig2.png", "Direct RMSE normalized by the uniform-weight baseline and test prediction across five independent replicates.", "extended/recovery_results.csv; final/recovery_per_fit_relative_metrics.csv")

# Figure 3: uncluttered heatmaps; full numerical values remain in Table S6.
fig, axes = plt.subplots(1, 3, figsize=(7.25, 2.85))
spec = [("linear","Ridge",["raw_linear_coefficient"]), ("interaction","BP",["input_connection_strength","mean_abs_gradient","permutation_rmse_increase"]), ("noncompensatory_min","RandomForest",["impurity_decrease","permutation_rmse_increase"])]
for ax, (mech, model, diags) in zip(axes, spec):
    g = vectors[(vectors.mechanism == mech) & (vectors.protocol == "random_pixel") & (vectors.seed == 101) & (vectors.model == model) & (vectors.diagnostic.isin(diags))]
    mat = np.array([g[g.diagnostic == d].set_index("channel").loc[CH].normalized_value.to_numpy(float) for d in diags])
    mat = np.vstack([np.asarray(CFG["true_weights"]), mat])
    labs = ["Target"] + [{"input_connection_strength":"Connection", "mean_abs_gradient":"Gradient", "permutation_rmse_increase":"Permutation", "impurity_decrease":"Impurity", "raw_linear_coefficient":"Coefficient"}[d] for d in diags]
    im = ax.imshow(mat, vmin=0, vmax=1, cmap="cividis", aspect="auto")
    ax.set_xticks(range(13), CH, rotation=55, ha="right")
    ax.set_yticks(range(len(labs)), labs)
    ax.set_title(MECH[mech] + " | " + LABEL[model], pad=6)
cax = fig.add_axes([.925,.27,.018,.52])
fig.colorbar(im, cax=cax, label="Positive-normalized value")
fig.subplots_adjust(left=.10, right=.90, bottom=.28, top=.86, wspace=.48)
save(fig, "fig3.png", "Within-model diagnostic vectors on a common 0–1 scale; values omitted in-panel for legibility.", "baseline/baseline_core_vectors.csv")

# Figure 4: two mechanisms by three explicitly separated outcomes.
fig, axes = plt.subplots(2, 3, figsize=(7.25, 4.9))
plot_models = ["GAM", "BP", "RandomForest", "Constrained"]
for row, mech in enumerate(["interaction", "noncompensatory_min"]):
    for col, metric in enumerate(["r2", "positive_normalized_cosine", "alignment_rmse"]):
        ax = axes[row,col]
        for k, model in enumerate(plot_models):
            g = new[(new.mechanism == mech) & (new.model == model) & (new.diagnostic == PRIMARY[model])]
            off = np.linspace(-.14, .14, len(plot_models))[k]
            for i, p in enumerate(PROT):
                point_range(ax, i, g[g.protocol == p][metric].to_numpy(float), COL[model], MARK[model], LABEL[model] if row == 0 and col == 0 else None, off)
        ax.set_xticks(range(4), list(PROT.values()), rotation=20)
        ax.grid(alpha=.16)
        ax.set_ylabel(["Test R²", "Positive-normalized cosine", "Positive-normalized RMSE"][col] if row == 0 else "")
        if row == 0: ax.set_title(chr(65+col) + "  " + ["Prediction", "Directional alignment", "Diagnostic-to-target RMSE"][col])
        if col == 1: ax.set_ylim(0,1.03)
        if row == 1: ax.set_xlabel("Protocol")
    axes[row,0].text(-.42,.5,MECH[mech],transform=axes[row,0].transAxes,rotation=90,va="center",ha="center",fontweight="bold")
h,l = unique_legend(axes[0,0])
fig.legend(h,l,loc="lower center",ncol=4,frameon=False)
fig.tight_layout(rect=[.025,.09,1,1])
save(fig, "fig4.png", "Prediction, directional alignment and L1-positive-normalized diagnostic-to-target RMSE for interactions and the hybrid minimum branch; the third column is not a native-scale parameter error.", "extended/recovery_results.csv")

# Figure 5: original spatial replication and shift plus the completed buffer experiment.
fig, axes = plt.subplots(2, 2, figsize=(7.25, 5.0))
sp = pert[pert.experiment == "spatial_fold"]
for model in ["Ridge", "Constrained"]:
    g = sp[(sp.mechanism == "linear") & (sp.model == model) & (sp.diagnostic == PRIMARY[model])]
    axes[0,0].plot(g.factor_level.astype(int)+1, g.direct_coefficient_rmse, MARK[model], color=COL[model], label=LABEL[model], ms=5)
axes[0,0].set_xticks(range(1,6)); axes[0,0].set_xlabel("Spatial partition")
axes[0,0].set_ylabel("Direct RMSE"); axes[0,0].set_ylim(bottom=0); axes[0,0].set_title("A  Five tile-disjoint partitions")
axes[0,0].legend(frameon=False); axes[0,0].grid(alpha=.16)
mechanism_order = list(MECH)
fit = core.drop_duplicates(["mechanism","protocol","seed","model"])
rmse = fit.groupby(["mechanism","protocol","model"]).rmse.mean().unstack("protocol")
dr = (rmse["covariate_shift"] - rmse["spatial_block"]).rename("delta").reset_index()
for ax, data, title, ylabel in [(axes[0,1],shift,"B  NLI shift: ΔR²","ΔR²"), (axes[1,0],dr,"C  NLI shift: ΔRMSE","ΔRMSE")]:
    vals_all = []
    for i, mech in enumerate(mechanism_order):
        vals = data[data.mechanism == mech].delta_r2_covariate_vs_spatial_block.to_numpy(float) if data is shift else data[data.mechanism == mech].delta.to_numpy(float)
        point_range(ax, i, vals, "#3B6FB6", "o")
    ax.axhline(0,color="black",lw=.8)
    ax.set_xticks(range(5),["Linear","Link","Additive","Interact","Hybrid"],rotation=25)
    ax.set_ylabel(ylabel); ax.set_title(title); ax.grid(alpha=.16)
ax = axes[1,1]
for model in ["Ridge","ElasticNet","Constrained"]:
    g = buf[(buf.mechanism == "linear") & (buf.model == model) & (buf.diagnostic == PRIMARY[model])]
    for i, b in enumerate([0,1,2,4]):
        point_range(ax, i, g[g.buffer_tiles == b].direct_coefficient_rmse.to_numpy(float), COL[model], MARK[model], LABEL[model])
ax.set_xticks(range(4),["0","1","2","4"]); ax.set_xlabel("Buffer width (tiles)"); ax.set_ylabel("Direct RMSE")
ax.set_title("D  Buffered spatial blocks"); ax.grid(alpha=.16)
h,l = unique_legend(ax); ax.legend(h,l,frameon=False,ncol=3,fontsize=7.3)
fig.tight_layout()
save(fig, "fig5.png", "Spatial replication, NLI-selected shift and buffered spatial-block sensitivity.", "baseline/baseline_perturbation_results.csv; extended/shift_matched_prediction_delta.csv; final/all_buffer_results.csv")

# Figure 6: same stress results at publication-scale typography.
fig, axes = plt.subplots(2, 2, figsize=(7.25, 5.2))
factors = [("noise","Noise ratio",[.05,.2,1.,2.]), ("sample_size","Training sample size",[250,1000,4000,12000]), ("discretization","Response discretization",[0,3,5]), ("collinearity","Joint-distribution stress",["empirical","independent_columns"])]
for ax,(factor,xlabel,levels) in zip(axes.ravel(),factors):
    categorical = factor in ["discretization","collinearity"]
    for model in ["Ridge","BP","Constrained"]:
        protocols = ["random_pixel"] if factor == "collinearity" else ["random_pixel","spatial_block"]
        for protocol in protocols:
            off = 0.0
            is_random = protocol == "random_pixel"
            linestyle = "solid" if is_random else "dashed"
            fill = COL[model] if is_random else "none"
            meds,los,his = [],[],[]
            for level in levels:
                g = pert[(pert.experiment == factor) & (pert.factor_level.astype(str) == str(level)) & (pert.mechanism == "linear") & (pert.protocol == protocol) & (pert.model == model) & (pert.diagnostic == PRIMARY[model])]
                m,lo,hi = med_range(g.alignment_cosine); meds.append(m); los.append(lo); his.append(hi)
            xx = np.arange(len(levels)) + off
            label = f'{LABEL[model]}, {"random" if protocol == "random_pixel" else "blocks"}'
            ax.errorbar(xx,meds,yerr=[np.array(meds)-los,np.array(his)-meds],fmt=MARK[model],color=COL[model],markerfacecolor=fill,markeredgecolor=COL[model],capsize=2,lw=1.15,ls="none" if categorical else linestyle,ms=5.0,label=label)
    if factor == "discretization":
        g = discrete[discrete.protocol == "random_pixel"]
        m,lo,hi = med_range(g.multistart_cosine)
        ax.errorbar(1+.14,m,yerr=[[m-lo],[hi-m]],fmt="x",color="black",capsize=2,label="Oracle multistart")
    labels = ["Continuous","3-level","5-level"] if factor == "discretization" else (["Empirical","Independent"] if factor == "collinearity" else [str(v) for v in levels])
    ax.set_xticks(np.arange(len(levels)),labels)
    ax.set_xlabel(xlabel); ax.set_ylabel("Positive-normalized cosine"); ax.set_ylim(0,1.02); ax.grid(alpha=.16); ax.set_title(xlabel)
h,l = axes[0,0].get_legend_handles_labels()
he,le = axes[1,0].get_legend_handles_labels()
for a,b in zip(he,le):
    if b not in l: h.append(a); l.append(b)
u = {b:a for a,b in zip(h,l)}
fig.legend(list(u.values()),list(u.keys()),loc="lower center",ncol=4,frameon=False,fontsize=7.5)
fig.tight_layout(rect=[0,.10,1,1])
save(fig,"fig6.png","Noise, sample size, discretization and joint-distribution stress with five-replicate ranges and a multistart check.","baseline/baseline_perturbation_results.csv; extended/discrete_multistart.csv")

# Figure 7: target-matched diagnostics and controlled gradients.
tr_path = HERE / "teacher_review" / "target_matched_and_controlled_records.csv"
if tr_path.exists():
    tr = pd.read_csv(tr_path)
    fig, axes = plt.subplots(1, 3, figsize=(7.25, 2.65))
    original = tr[tr.design == "original_target_matched"].copy()
    original["setting"] = original["mechanism"].map({"interaction": "Int.", "noncompensatory_min": "Hyb."}) + "\n" + original["model"].map({"RandomForest": "RF", "BP": "MLP"})
    positions = np.arange(original["setting"].nunique())
    settings = list(dict.fromkeys(original["setting"]))
    for col, (field, label, marker) in enumerate([("r2", "Test R²", "o"), ("permutation_weight_cosine", "Cosine to w (same permutation)", "s"), ("target_cosine", "Same-diagnostic target cosine", "D")]):
        vals = [original.loc[original.setting == s, field].median() for s in settings]
        axes[0].plot(positions + (col-1)*0.09, vals, marker=marker, ls="none", ms=5.5, label=label, color=["#0072B2", "#E69F00", "#009E73"][col])
    axes[0].set_xticks(positions, settings, fontsize=7)
    axes[0].set_ylim(-.02, 1.05)
    axes[0].set_ylabel("Median score")
    axes[0].legend(fontsize=5.6, loc="lower left")
    for field, label, marker, color in [("target_cosine", "Same-diagnostic target", "D", "#009E73"), ("generating_weight_cosine", "Generating w", "s", "#E69F00")]:
        for group, ax, xfield in [("interaction_strength", axes[1], "interaction_strength"), ("minimum_branch_balance", axes[2], "desired_nli_active")]:
            sub = tr[tr.design == group]
            vals = sub.groupby(xfield)[field].median().reindex(sorted(sub[xfield].unique()))
            ax.plot(vals.index, vals.values, marker=marker, ms=4.5, lw=1.2, label=label, color=color)
    axes[1].set_title("B  Interaction strength", fontsize=9)
    axes[1].set_xlabel("Cross-product multiplier")
    axes[1].set_xticks([0.0, 0.5, 1.0, 2.0], ["0", "0.5", "1", "2"])
    axes[2].set_title("C  Branch balance", fontsize=9)
    axes[2].set_xticks([0.25, 0.5, 0.75], ["0.25", "0.50", "0.75"])
    axes[2].set_xlabel("Target NLI-active fraction")
    for ax in axes[1:]:
        ax.set_ylim(-.02, 1.05)
        ax.legend(fontsize=6)
    axes[0].set_title("A  Target-matched fit", fontsize=9)
    fig.tight_layout()
    save(fig, "fig7.png", "Target-matched diagnostic agreement and controlled mechanism gradients. Same-diagnostic target cosine compares fitted-model permutation importance with the true response function under identical samples and perturbation seeds; it is distinct from cosine to the generating coefficient vector.", "teacher_review/target_matched_and_controlled_records.csv")

# Supplementary Figure S2: support-matched buffer analysis in metric coordinates.
sm_path = HERE / "teacher_review" / "support_matched_results.csv"
if sm_path.exists():
    sm = pd.read_csv(sm_path)
    smc = pd.read_csv(HERE / "teacher_review" / "support_matched_coverage_metric.csv")
    fig, axes = plt.subplots(1, 3, figsize=(7.25, 2.55))
    for model, color, marker in [("Ridge", COL["Ridge"], "o"), ("Constrained", COL["Constrained"], "s")]:
        sub = sm[sm.model == model]
        axes[0].plot(sorted(sub.buffer_tiles.unique()), sub.groupby("buffer_tiles")["direct_coefficient_rmse"].median(), marker=marker, color=color, label=LABEL[model])
    axes[0].set_title("A  Recovery", fontsize=9)
    axes[0].set_xlabel("Tile buffer")
    axes[0].set_ylabel("Direct RMSE (median)")
    axes[0].legend()
    for model, color, marker in [("Ridge", COL["Ridge"], "o"), ("Constrained", COL["Constrained"], "s"), ("RandomForest", COL["RandomForest"], "^")]:
        sub = sm[sm.model == model]
        axes[1].plot(sorted(sub.buffer_tiles.unique()), sub.groupby("buffer_tiles")["r2"].median(), marker=marker, color=color, label=LABEL[model])
    axes[1].set_title("B  Prediction", fontsize=9)
    axes[1].set_xlabel("Tile buffer")
    axes[1].set_ylabel("Test R² (median)")
    for subset, marker, color in [("validation", "o", "#0072B2"), ("test", "^", "#D55E00")]:
        sub = smc[smc["subset"] == subset]
        axes[2].plot(sorted(sub.buffer_tiles.unique()), sub.groupby("buffer_tiles")["median_nearest_m"].median(), marker=marker, color=color, label=subset)
    axes[2].set_title("C  Distance", fontsize=9)
    axes[2].set_xlabel("Tile buffer")
    axes[2].set_ylabel("Median nearest distance (m)")
    axes[2].legend()
    fig.tight_layout()
    save(fig, "figS2_support_matched_metric.png", "Support-matched buffer analysis. Tile count and training-pixel count are fixed within each repeat; distances are calculated after transformation from EPSG:4326 to EPSG:32651.", "teacher_review/support_matched_results.csv and support_matched_coverage_metric.csv")

# Supplementary Figure S1: distance-decay diagnostics.
corr = pd.read_csv(W / "spatial_distance_correlation.csv")
fig,axes = plt.subplots(1,2,figsize=(7.25,2.75))
p = corr[corr.variable == "PC1"]
axes[0].plot(p.chebyshev_tile_distance,p.pair_pearson_r,"o-",color="#3B6FB6")
axes[0].set_title("S1A  PC1 distance decay"); axes[0].set_ylabel("Tile-pair Pearson r")
for v in CH:
    q = corr[corr.variable == v]
    axes[1].plot(q.chebyshev_tile_distance,q.pair_pearson_r,"-",color="#9AA5B1",alpha=.55,lw=.8)
ch = corr[corr.variable != "PC1"].groupby("chebyshev_tile_distance").pair_pearson_r.median().reset_index()
axes[1].plot(ch.chebyshev_tile_distance,ch.pair_pearson_r,"o-",color="black",label="13-channel median",ms=4)
axes[1].set_title("S1B  All channels"); axes[1].legend(frameon=False)
for ax in axes:
    ax.set_xticks(range(1,9)); ax.set_xlabel("Chebyshev distance (tiles)"); ax.grid(alpha=.16); ax.set_ylim(-.15,1)
fig.tight_layout()
save(fig,"figS1_spatial_distance_correlation.png","Descriptive PC1 and channel pair correlations at 1–8 tile distances.","final/spatial_distance_correlation.csv")

(OUT / "figure_manifest.json").write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding="utf-8")
print(json.dumps({"figures":len(manifest),"output":str(OUT)},ensure_ascii=False))
