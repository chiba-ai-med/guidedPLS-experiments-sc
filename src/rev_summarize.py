#!/usr/bin/env python3
# =============================================================================
# [Revision BIOINF-2026-2613] Collect metrics -> report/revision/{tables,figures}
# =============================================================================
# Usage: rev_summarize.py --root output/revision --out report/revision
#          --pbmc-guide g5 --bmmc-guide g6 --seed 42 --bmmc-classes "scenario=class:rna:atac;..."
# Tables (CSV, version-controlled):
#   all_metrics.csv        one row per (scenario, guide, method): metrics, time, memory, seed
#   dims_sweep.csv         accuracy / FOSCTTM vs number of latent components
#   rank_spectrum.csv      singular values, rank, effective rank, split-half reproducibility
#   scenarios.csv          cell numbers, donors, composition divergence per scenario
#   A_donor_summary.csv    BMMC: mean / SD / range per scenario class x method
#   A_method_vs_metadata_only.csv  BMMC: each method minus the guide-only majority baseline, per scenario class
#   A_aggpca_vs_gpls.csv   BMMC: Metadata-aggregated PCA minus guided-PLS, per scenario class
#   A_donor_paired_diff.csv  BMMC: paired differences vs same-donor split on identical query cells
#   B_pbmc_methods.csv     PBMC main benchmark incl. metadata-only / PCA / CCA / Pamona
#   D_granularity.csv      guide granularity x method (+ rank statistics)
#   D_imbalance.csv        natural / balanced / mismatched composition x class normalisation
# =============================================================================
import argparse, glob, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--pbmc-guide", default="g5"); ap.add_argument("--bmmc-guide", default="g6")
ap.add_argument("--seed", type=int, default=42); ap.add_argument("--bmmc-classes", default="")
a = ap.parse_args()
T, F = os.path.join(a.out, "tables"), os.path.join(a.out, "figures")
os.makedirs(T, exist_ok=True); os.makedirs(F, exist_ok=True)
rng = np.random.default_rng(a.seed)

met = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f"{a.root}/runs/*/*/*/metrics.csv"))], ignore_index=True)
dims = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f"{a.root}/runs/*/*/*/metrics_dims.csv"))], ignore_index=True)
rank = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f"{a.root}/rank/*.csv"))], ignore_index=True)

cls = {}
for item in filter(None, a.bmmc_classes.split(";")):
    s, v = item.split("="); c, r, t = v.split(":"); cls[s] = (c, r, t)
met["scenario_class"] = met["scenario"].map(lambda s: cls[s][0] if s in cls else "PBMC")
met["rna_batch"] = met["scenario"].map(lambda s: cls[s][1] if s in cls else "PBMC")
met["atac_batch"] = met["scenario"].map(lambda s: cls[s][2] if s in cls else "PBMC")
# Archived methods (dropped from the comparison on 2026-12-09; no longer workflow targets). Their existing
# runs are written to tables/archive/ only and are filtered out of every active table and figure.
# The filter is applied when a table is written, not before the bootstrap loops, so that the shared random
# stream -- and therefore every confidence interval of the active methods -- stays identical to the tables
# produced while those runs were still part of the comparison.
ARCHIVED = ("gcca",)
def active(df):
    return df[~df["method"].str.split("@").str[0].isin(ARCHIVED)]
_arch_m, _arch_d = met[~met.index.isin(active(met).index)], dims[~dims.index.isin(active(dims).index)]
if len(_arch_m):
    os.makedirs(f"{T}/archive", exist_ok=True)
    _arch_m.to_csv(f"{T}/archive/gcca_all_metrics.csv", index=False)
    _arch_d.to_csv(f"{T}/archive/gcca_dims_sweep.csv", index=False)
active(met).to_csv(f"{T}/all_metrics.csv", index=False)
active(dims).to_csv(f"{T}/dims_sweep.csv", index=False)
rank.to_csv(f"{T}/rank_spectrum.csv", index=False)

# ---------------- scenarios ----------------
rows = []
for d in sorted(glob.glob(f"{a.root}/scenarios/*")):
    s = os.path.basename(d)
    if not os.path.exists(f"{d}/rna_meta.csv"): continue
    m1, m2 = pd.read_csv(f"{d}/rna_meta.csv"), pd.read_csv(f"{d}/atac_meta.csv")
    p = pd.concat([m1.celltype.value_counts(normalize=True), m2.celltype.value_counts(normalize=True)], axis=1).fillna(0)
    rows.append({"scenario": s, "scenario_class": cls[s][0] if s in cls else "PBMC",
                 "rna_batch": cls[s][1] if s in cls else "PBMC", "atac_batch": cls[s][2] if s in cls else "PBMC",
                 "rna_donor": ";".join(sorted(m1["donor"].astype(str).unique())) if "donor" in m1 else "single 10x donor",
                 "atac_donor": ";".join(sorted(m2["donor"].astype(str).unique())) if "donor" in m2 else "single 10x donor",
                 "n_rna": len(m1), "n_atac": len(m2),
                 "n_celltypes_rna": m1.celltype.nunique(), "n_celltypes_atac": m2.celltype.nunique(),
                 "n_celltypes_shared": len(set(m1.celltype) & set(m2.celltype)),
                 "celltype_total_variation": 0.5 * np.abs(p.iloc[:, 0] - p.iloc[:, 1]).sum(),
                 "frac_atac_cells_with_type_in_rna": m2.celltype.isin(set(m1.celltype)).mean()})
scen = pd.DataFrame(rows); scen.to_csv(f"{T}/scenarios.csv", index=False)

KEY = ["rna2atac_acc", "atac2rna_acc", "mean_acc", "rna2atac_bal_acc", "rna2atac_macro_f1",
       "rna2atac_acc_shared_types", "rna2atac_guide_level_acc", "foscttm", "wall_seconds", "max_rss_mb"]
CLASS_ORDER = ["same_cells", "same_donor_same_site", "same_donor_cross_site",
               "cross_donor_same_site", "cross_donor_cross_site"]

# ---------------- A: donor analysis ----------------
A = met[(met.scenario_class != "PBMC") & (met.guide == a.bmmc_guide) & met.scenario.isin(cls)]
A = A[A.scenario.str.startswith("BMMC_")]
agg = (A.groupby(["scenario_class", "method"])[[k for k in KEY if k in A]]
         .agg(["mean", "std", "min", "max", "count"]))
agg.columns = ["_".join(c) for c in agg.columns]
agg = agg.reset_index()
agg["scenario_class"] = pd.Categorical(agg["scenario_class"], CLASS_ORDER, ordered=True)
active(agg).sort_values(["scenario_class", "method"]).to_csv(f"{T}/A_donor_summary.csv", index=False)

# paired differences: same query cells S2(b); reference = other batch vs the batch itself
base = A[A.scenario_class == "same_donor_same_site"].set_index(["atac_batch", "method"])
pd_rows = []
for c in CLASS_ORDER[2:]:
    sub = A[A.scenario_class == c]
    for m, g in sub.groupby("method"):
        for metric in ("rna2atac_acc", "atac2rna_acc", "rna2atac_acc_shared_types"):
            d = np.array([getattr(r, metric) - base.loc[(r.atac_batch, m), metric] for r in g.itertuples(index=False)
                          if (r.atac_batch, m) in base.index], dtype=float)
            if len(d) == 0: continue
            bs = np.array([rng.choice(d, len(d)).mean() for _ in range(2000)])
            pd_rows.append({"scenario_class": c, "method": m, "metric": metric, "n_pairs": len(d),
                            "mean_diff_vs_same_donor_split": d.mean(), "sd_diff": d.std(ddof=1) if len(d) > 1 else np.nan,
                            "boot_ci_lo": np.quantile(bs, .025), "boot_ci_hi": np.quantile(bs, .975),
                            "n_pairs_worse": int((d < 0).sum())})
# same cells vs split (same RNA cells, different ATAC cells of the same batch)
sc = A[A.scenario_class == "same_cells"].set_index(["atac_batch", "method"])
for m in sorted(A.method.unique()):
    for metric in ("rna2atac_acc", "atac2rna_acc"):
        d = np.array([base.loc[(b, m), metric] - sc.loc[(b, m), metric] for b in sorted(set(A.atac_batch))
                      if (b, m) in base.index and (b, m) in sc.index], dtype=float)
        if len(d) == 0: continue
        bs = np.array([rng.choice(d, len(d)).mean() for _ in range(2000)])
        pd_rows.append({"scenario_class": "same_donor_same_site_minus_same_cells", "method": m, "metric": metric,
                        "n_pairs": len(d), "mean_diff_vs_same_donor_split": d.mean(), "sd_diff": d.std(ddof=1),
                        "boot_ci_lo": np.quantile(bs, .025), "boot_ci_hi": np.quantile(bs, .975),
                        "n_pairs_worse": int((d < 0).sum())})
active(pd.DataFrame(pd_rows)).to_csv(f"{T}/A_donor_paired_diff.csv", index=False)

# each method minus the metadata-only baseline (meta_majority) on the same scenario
piv = A.pivot(index=["scenario_class", "scenario"], columns="method", values="rna2atac_acc")
mv = []
for c in CLASS_ORDER:
    if c not in piv.index.get_level_values(0): continue
    P = piv.loc[c]
    for m in P.columns:
        if m == "meta_majority": continue
        d = (P[m] - P["meta_majority"]).dropna().values
        if len(d) < 2: continue
        bs = np.array([rng.choice(d, len(d)).mean() for _ in range(2000)])
        mv.append({"scenario_class": c, "method": m, "n_scenarios": len(d), "mean_diff_vs_meta_majority": d.mean(),
                   "boot_ci_lo": np.quantile(bs, .025), "boot_ci_hi": np.quantile(bs, .975),
                   "n_scenarios_better": int((d > 0).sum())})
active(pd.DataFrame(mv)).to_csv(f"{T}/A_method_vs_metadata_only.csv", index=False)
# Metadata-aggregated PCA minus guided-PLS on the same scenario (both directions)
av = []
for metric in ("rna2atac_acc", "atac2rna_acc", "rna2atac_bal_acc"):
    pv = A.pivot(index=["scenario_class", "scenario"], columns="method", values=metric)
    for c in CLASS_ORDER:
        if c not in pv.index.get_level_values(0): continue
        P = pv.loc[c]
        for m in [x for x in ("aggpca", "aggpca_ls", "aggpca_z", "aggpca_ls_z") if x in P]:
            for ref in ("gpls", "gpls_rank", "gpls_raw"):
                d = (P[m] - P[ref]).dropna().values
                if len(d) < 2: continue
                bs = np.array([rng.choice(d, len(d)).mean() for _ in range(2000)])
                av.append({"scenario_class": c, "metric": metric, "method": m, "reference": ref, "n_scenarios": len(d),
                           "mean_diff": d.mean(), "boot_ci_lo": np.quantile(bs, .025), "boot_ci_hi": np.quantile(bs, .975),
                           "n_scenarios_better": int((d > 0).sum())})
pd.DataFrame(av).to_csv(f"{T}/A_aggpca_vs_gpls.csv", index=False)

# ---------------- B: PBMC methods ----------------
B = active(met[(met.scenario == "PBMC_paired") & (met.guide == a.pbmc_guide)]).copy()
B["cell_subset"] = np.where(B.method.str.contains("@pamonacells") | B.method.str.startswith("pamona"),
                            "pamona_subset", "all_cells")
cols = ["method", "cell_subset", "dims", "n_rna", "n_atac"] + [c for c in B.columns if c.startswith(("rna2atac_acc", "atac2rna_acc"))
        and not c.endswith("types")] + ["mean_acc", "rna2atac_bal_acc", "rna2atac_macro_f1", "rna2atac_ARI", "rna2atac_NMI",
        "rna2atac_guide_level_acc", "embknn_rna2atac_acc", "foscttm", "wall_seconds", "max_rss_mb", "seed"]
B[[c for c in cols if c in B]].sort_values(["cell_subset", "rna2atac_acc"], ascending=[True, False]).to_csv(
    f"{T}/B_pbmc_methods.csv", index=False)

# ---------------- D: granularity / imbalance ----------------
rk = (rank[rank.class_norm == "sum"].groupby(["scenario", "guide"])
      .agg(numerical_rank=("numerical_rank", "first"), effective_rank=("effective_rank", "first"),
           n_informative=("n_informative", "first"), class_min=("class_min_rna", "first"),
           class_max=("class_max_rna", "first"), imbalance_ratio=("imbalance_ratio_rna", "first"),
           norm_entropy=("norm_entropy_rna", "first"),
           rel_singular_values=("rel_singular_value", lambda v: ";".join(f"{x:.3g}" for x in v))).reset_index())
gran_sc = ["PBMC_paired"] + sorted(s for s in met.scenario.unique() if s in ("BMMC_paired_s1d1", "BMMC_split_s1d1"))
D = met[met.scenario.isin(gran_sc) & ~met.method.str.contains("@")]
D = D[D.method.isin(["gpls", "gpls_rank", "gpls_classmean", "gpls_classsqrt", "centroid", "pca_procrustes", "meta_majority",
                     "aggpca", "aggpca_ls", "aggpca_z", "aggpca_ls_z", "gpls_raw"])]
D = D.merge(rk, on=["scenario", "guide"], how="left")
D[["scenario", "guide", "n_guide_categories", "method", "dims", "rna2atac_acc", "rna2atac_acc_lo", "rna2atac_acc_hi",
   "atac2rna_acc", "rna2atac_bal_acc", "rna2atac_guide_level_acc", "foscttm", "numerical_rank", "effective_rank",
   "n_informative", "class_min", "class_max", "imbalance_ratio", "norm_entropy", "rel_singular_values"]] \
  .sort_values(["scenario", "n_guide_categories", "method"]).to_csv(f"{T}/D_granularity.csv", index=False)
I = met[met.scenario.isin(["PBMC_paired", "PBMC_balanced", "PBMC_mismatchT"]) & (met.guide == a.pbmc_guide)
        & met.method.isin(["gpls", "gpls_rank", "gpls_classmean", "gpls_classsqrt", "meta_majority",
                           "aggpca", "aggpca_ls", "aggpca_z", "aggpca_ls_z", "gpls_raw"])]
rk3 = rank.groupby(["scenario", "guide", "class_norm"]).agg(
    effective_rank=("effective_rank", "first"), n_informative=("n_informative", "first"),
    rel_singular_values=("rel_singular_value", lambda v: ";".join(f"{x:.3g}" for x in v)),
    class_sizes_rna=("class_sizes_rna", "first"), class_sizes_atac=("class_sizes_atac", "first")).reset_index()
I = I.assign(class_norm=I.method.map({"gpls": "sum", "gpls_rank": "sum", "gpls_classmean": "mean",
                                      "gpls_classsqrt": "sqrt"})).merge(rk3, on=["scenario", "guide", "class_norm"], how="left")
I[["scenario", "method", "class_norm", "n_rna", "n_atac", "rna2atac_acc", "rna2atac_acc_lo", "rna2atac_acc_hi", "atac2rna_acc",
   "rna2atac_bal_acc", "rna2atac_macro_f1", "foscttm", "effective_rank", "n_informative", "rel_singular_values",
   "class_sizes_rna", "class_sizes_atac"]].sort_values(["scenario", "method"]).to_csv(f"{T}/D_imbalance.csv", index=False)

# =============================== figures ===============================
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": .6, "axes.axisbelow": True,
                     "axes.edgecolor": "#9c9c9c", "savefig.dpi": 200, "savefig.bbox": "tight"})
C = {"guided": "#257de0", "agg": "#6a4ce2", "meta": "#f47230", "linked": "#00b894", "other": "#9c9c9c"}
FAM = {"gpls": "guided", "gpls_rank": "guided", "gpls_raw": "guided", "gpls_gam": "linked", "meta_majority": "meta", "centroid": "meta",
       "pca_procrustes": "meta", "pamona": "meta", "aggpca": "agg", "aggpca_ls": "agg", "pamona_noprior": "other", "pca": "other",
       "seurat": "linked", "harmony": "linked", "scanorama": "linked"}
FAMLAB = {"guided": "guided-PLS", "agg": "metadata-aggregated PCA", "meta": "other metadata-guided / metadata-only", "linked": "uses gene-activity link",
          "other": "no guide, no link"}
def legend(ax, fams):
    h = [plt.Rectangle((0, 0), 1, 1, color=C[f]) for f in fams]
    ax.legend(h, [FAMLAB[f] for f in fams], frameon=False, fontsize=8, loc="lower right")

# Fig B: PBMC methods
b = B[(B.cell_subset == "all_cells") & B.method.isin(FAM)].sort_values("rna2atac_acc")
fig, ax = plt.subplots(figsize=(6.4, 4.3))
ax.barh(b.method, b.rna2atac_acc, color=[C[FAM[m]] for m in b.method], height=.62)
ax.errorbar(b.rna2atac_acc, b.method, xerr=[b.rna2atac_acc - b.rna2atac_acc_lo, b.rna2atac_acc_hi - b.rna2atac_acc],
            fmt="none", ecolor="#333333", lw=1)
for y, v in zip(b.method, b.rna2atac_acc): ax.text(v + .012, y, f"{v:.3f}", va="center", fontsize=8)
mj = float(b.loc[b.method == "meta_majority", "rna2atac_acc"].iloc[0])
ax.axvline(mj, color="#f47230", lw=1, ls="--"); ax.set_xlim(0, 1)
ax.set_xlabel("kNN label-transfer accuracy, RNA → ATAC (k = 11); bars: bootstrap 95% CI")
ax.set_title("PBMC (one donor, same nuclei), guide = broad lineage (5 classes)\ndashed: guide-only majority baseline", fontsize=9, loc="left")
ax.grid(axis="y", visible=False); legend(ax, ["guided", "agg", "meta", "linked", "other"])
fig.savefig(f"{F}/B_pbmc_methods.png"); plt.close(fig)

# Fig A: donor classes
MA = ["gpls_rank", "gpls_raw", "aggpca_ls", "aggpca", "meta_majority", "centroid", "pca_procrustes", "pamona", "gpls", "seurat", "harmony", "scanorama"]
MA = [m for m in MA if m in set(A.method)]
fig, axes = plt.subplots(3, 4, figsize=(12.5, 8.6), sharey=True)
for ax, m in zip(axes.ravel(), MA):
    for i, c in enumerate(CLASS_ORDER):
        v = A[(A.method == m) & (A.scenario_class == c)].rna2atac_acc.values
        ax.scatter(i + rng.uniform(-.16, .16, len(v)), v, s=11, color=C[FAM[m]], alpha=.55, lw=0)
        if len(v): ax.hlines(v.mean(), i - .3, i + .3, color="#222222", lw=1.6)
    ax.set_title(m, fontsize=9, loc="left"); ax.set_xticks(range(5)); ax.set_ylim(0, 1)
    ax.set_xticklabels(["same\ncells", "same\ndonor,\nother\ncells", "same\ndonor,\nother\nsite", "other\ndonor,\nsame\nsite", "other\ndonor,\nother\nsite"],
                       fontsize=7, rotation=0); ax.grid(axis="x", visible=False)
for ax in axes.ravel()[len(MA):]: ax.axis("off")
for ax in axes[:, 0]: ax.set_ylabel("accuracy RNA → ATAC")
fig.suptitle("BMMC multiome (11 libraries, 8 donors, 4 sites): each dot = one scenario (2,000 + 2,000 nuclei); bar = mean. Guide = 6 lineages.",
             fontsize=9, x=.01, ha="left")
fig.tight_layout(rect=(0, 0, 1, .97)); fig.savefig(f"{F}/A_donor_scenarios.png"); plt.close(fig)

# Fig D1: granularity
g = D[D.scenario == "PBMC_paired"]
fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.3))
for m, col, lab in (("gpls_rank", "#257de0", "guided-PLS (non-null comps)"), ("gpls", "#84b9f3", "guided-PLS (all I comps)"),
                    ("meta_majority", "#f47230", "guide-only majority"), ("centroid", "#f2a600", "centroid scoring (no SVD)"),
                    ("aggpca_ls", "#6a4ce2", "metadata-aggregated PCA (LS)")):
    s = g[g.method == m].sort_values("n_guide_categories")
    axes[0].plot(s.n_guide_categories, s.rna2atac_acc, "-o", color=col, ms=4, lw=1.6, label=lab)
    if m != "meta_majority": axes[1].plot(s.n_guide_categories, s.foscttm, "-o", color=col, ms=4, lw=1.6, label=lab)
axes[0].set_ylabel("accuracy RNA → ATAC (11 cell types)"); axes[0].set_ylim(0, 1.02); axes[0].legend(frameon=False, fontsize=7)
axes[1].set_ylabel("FOSCTTM (lower = better; 0.5 = random)"); axes[1].set_ylim(0, .5)
r = rank[(rank.scenario == "PBMC_paired") & (rank.class_norm == "sum")]
for (gd, n), s in r.groupby(["guide", "n_categories"]):
    s = s[s.rel_singular_value > 1e-8]
    axes[2].plot(s.component, s.rel_singular_value, "-o", ms=3, lw=1.3, color=plt.cm.Blues(.35 + .6 * np.log(n) / np.log(17)))
    axes[2].text(s.component.iloc[-1] + .2, s.rel_singular_value.iloc[-1], f"I={n}", fontsize=7, va="center")
axes[2].set_yscale("log"); axes[2].set_xlabel("component"); axes[2].set_ylabel("singular value / largest (non-null only)")
for ax in axes[:2]: ax.set_xlabel("number of guide categories I"); ax.set_xticks([2, 3, 5, 7, 11, 17])
fig.suptitle("PBMC: guide granularity (I = 11 is the evaluation label itself; I = 17 its parent clusters)", fontsize=9, x=.01, ha="left")
fig.tight_layout(rect=(0, 0, 1, .95)); fig.savefig(f"{F}/D_granularity_pbmc.png"); plt.close(fig)

# Fig D2: accuracy vs number of components (PBMC, gpls)
s = dims[(dims.scenario == "PBMC_paired") & (dims.method == "gpls")]
fig, ax = plt.subplots(figsize=(5.2, 3.3))
for gd, t in s.groupby("guide"):
    n = int(t.r.max()); ax.plot(t.r, t.rna2atac_acc, "-o", ms=3, lw=1.4, color=plt.cm.Blues(.35 + .6 * np.log(n) / np.log(17)))
    ax.text(t.r.iloc[-1] + .2, t.rna2atac_acc.iloc[-1], f"I={n}", fontsize=7, va="center")
ax.set_xlabel("guided-PLS components used (the last one is the null component)"); ax.set_ylabel("accuracy RNA → ATAC"); ax.set_ylim(0, 1.02)
fig.savefig(f"{F}/D_components_sweep_pbmc.png"); plt.close(fig)
print("tables:", sorted(os.listdir(T))); print("figures:", sorted(os.listdir(F)))
