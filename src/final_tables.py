#!/usr/bin/env python3
# =============================================================================
# [Final revision, guidedPLS 1.3.1] source tables of Fig. 4 (PBMC), Fig. S6
# (Organogenesis) and Fig. S7 (BMMC). guided-PLS = valid components only.
# Nothing is typed in: every number is read from a prediction / metrics / timing
# file, and rows are matched by explicit keys (cell set, direction, method key,
# scenario ID). Reference values of the task description are NOT used here; they
# are compared in tests/check_final_results.py.
# Usage: python3 src/final_tables.py   -> report/final_v131/tables/*.csv
# =============================================================================
import os, json, subprocess, sys, numpy as np, pandas as pd
OUT = "report/final_v131/tables"; os.makedirs(OUT, exist_ok=True)
REV = "report/v1.3.1/revision/tables"; F = "output/final_v131"
K = 11

def one(df, **kw):
    for k, v in kw.items(): df = df[df[k] == v]
    assert len(df) == 1, (kw, len(df)); return df.iloc[0]

# ----------------------------------------------------------------------------- PBMC (Fig. 4)
A = pd.read_csv(f"{REV}/all_metrics.csv"); B = pd.read_csv(f"{REV}/B_pbmc_methods.csv")
sel = json.load(open(f"{F}/PBMC/guidedpls/germlayer/selection.json"))
# guided-PLS (valid components) scored with the existing evaluator on the main-analysis predictions
ev = f"{F}/PBMC/guidedpls/germlayer/metrics_rev_evaluate.csv"
subprocess.run([sys.executable, "src/rev_evaluate.py", "--scenario-dir", "output/revision/scenarios/PBMC_paired", "--guide", "g5", "--method", "gpls_rank_main",
                "--pred-labels", f"{F}/PBMC/guidedpls/germlayer/predicted_labels.csv", "--k", str(K), "--seed", "42", "--out", ev], check=True, stdout=subprocess.DEVNULL)
g = pd.read_csv(ev).iloc[0]
tm = pd.read_csv(f"{F}/timing/gpls_rank_job_times.csv")
def gp_cost(ds):
    t = tm[tm.dataset == ds]; assert len(t) >= 3 and t.labels_identical_to_production.all()
    return float(t.wall_s.median()), float(t.max_rss_mb.median()) / 1024, len(t)
pm = {n: pd.read_csv(f"report/revision/pamona_full/{n}_metrics.csv").iloc[0] for n in ("pamona", "pamona_noprior")}
pt = {n: [float(x) for x in open(f"output/pamona_full/PBMC_paired/g5/logs/{n}.time").read().split()] for n in pm}
rows = []
w, m, nrep = gp_cost("PBMC")
rows.append(dict(method="gPLS", method_key="guided-PLS, valid components (4 of 5)", n_components=len(sel["columns_used"]),
    prediction="kNN (k = 11, Euclidean) in the standardised guided-PLS scores; RNA reference, ATAC query",
    accuracy=g.rna2atac_acc, acc_lo=g.rna2atac_acc_lo, acc_hi=g.rna2atac_acc_hi, balanced_accuracy=g.rna2atac_bal_acc, macro_f1=g.rna2atac_macro_f1,
    n_rna=sel["n_rna"], n_atac=int(g.rna2atac_n_query), accuracy_source=f"{F}/PBMC/guidedpls/germlayer/predicted_labels.csv",
    wall_s=w, peak_memory_gb=m, cost_scope="whole job: read .mtx, fit, select, kNN, write; 1 thread; median of %d sequential runs (/usr/bin/time)" % nrep, cost_scope_code="full_job",
    cost_source=f"{F}/timing/gpls_rank_job_times.csv"))
pred = {"seurat": "Seurat TransferData (anchor-based label transfer; src/run_seurat_transfer.R)",
        "harmony": "kNN (k = 11) in the Harmony embedding (src/run_harmony_knn.R)",
        "scanorama": "kNN (k = 11) in the Scanorama embedding (src/run_scanorama.py)"}
for key, lab in (("seurat", "Seurat"), ("harmony", "Harmony"), ("scanorama", "Scanorama")):
    r = one(A, scenario="PBMC_paired", guide="g5", method=key); b = one(B, method=key, cell_subset="all_cells")
    assert r.rna2atac_n_query == 10000 and abs(r.rna2atac_acc - b.rna2atac_acc) < 1e-12
    bt = pd.read_csv(f"output/PBMC/benchmark/{key}.tsv", sep="\t").iloc[0]
    rows.append(dict(method=lab, method_key=key, n_components=int(r.dims), prediction=pred[key], accuracy=r.rna2atac_acc, acc_lo=r.rna2atac_acc_lo, acc_hi=r.rna2atac_acc_hi,
        balanced_accuracy=r.rna2atac_bal_acc, macro_f1=r.rna2atac_macro_f1, n_rna=int(r.n_rna), n_atac=int(r.rna2atac_n_query),
        accuracy_source=f"output/PBMC/comparison/{key}/predicted_labels.csv (= {REV}/all_metrics.csv)",
        wall_s=float(bt["s"]), peak_memory_gb=float(bt["max_rss"]) / 1024, cost_scope="whole job (load, integrate, label transfer, write); Snakemake benchmark, one run, measured 2026-05/06, not re-measured",
        cost_scope_code="full_job", cost_source=f"output/PBMC/benchmark/{key}.tsv"))
p = pm["pamona"]; assert p.rna2atac_n_query == 10000 and p.n_rna == 10000
rows.append(dict(method="Pamona", method_key="pamona (guide as prior, gamma = 0.5), all 10,000 + 10,000 nuclei", n_components=int(p.dims),
    prediction="kNN (k = 11, Euclidean) in the Pamona embedding (src/rev_evaluate.py); RNA reference, ATAC query",
    accuracy=p.rna2atac_acc, acc_lo=p.rna2atac_acc_lo, acc_hi=p.rna2atac_acc_hi, balanced_accuracy=p.rna2atac_bal_acc, macro_f1=p.rna2atac_macro_f1,
    n_rna=int(p.n_rna), n_atac=int(p.rna2atac_n_query), accuracy_source="report/revision/pamona_full/pamona_metrics.csv",
    wall_s=pt["pamona"][0], peak_memory_gb=pt["pamona"][1] / 1024**2,
    cost_scope="embedding step only (read 30 PCs, Pamona, write); PCA and label transfer not included; 4 threads; one run, concurrent with the no-prior run",
    cost_scope_code="embedding_only", cost_source="output/pamona_full/PBMC_paired/g5/logs/pamona.time"))
fig4 = pd.DataFrame(rows); fig4.insert(0, "order", range(1, 6)); fig4.insert(0, "direction", "RNA->ATAC")
assert (fig4.n_atac == 10000).all() and (fig4.n_rna == 10000).all()
fig4.to_csv(f"{OUT}/fig4b_pbmc_methods.csv", index=False)

# additional comparisons (same 10,000 nuclei, RNA->ATAC), not in the figure
add = []
def addrow(label, key, acc, lo, hi, dims, src, note=""): add.append(dict(comparison=label, method_key=key, n_components=dims, accuracy=acc, acc_lo=lo, acc_hi=hi, n_atac=10000, direction="RNA->ATAC", source=src, note=note))
for label, key in (("Guide only (majority cell type per guide category, no features)", "meta_majority"), ("aggrPCA, unit projection", "aggpca"), ("aggrPCA, LS projection", "aggpca_ls"),
                   ("guided-PLS, valid components (revision run, same inputs)", "gpls_rank"), ("guided-PLS, all 5 components (1.3.1 QR, container; not used)", "gpls")):
    r = one(A, scenario="PBMC_paired", guide="g5", method=key); assert r.rna2atac_n_query == 10000
    addrow(label, key, r.rna2atac_acc, r.rna2atac_acc_lo, r.rna2atac_acc_hi, int(r.dims), f"{REV}/all_metrics.csv")
q = pm["pamona_noprior"]; assert q.rna2atac_n_query == 10000
addrow("Pamona without prior, all 10,000 + 10,000 nuclei", "pamona_noprior", q.rna2atac_acc, q.rna2atac_acc_lo, q.rna2atac_acc_hi, int(q.dims), "report/revision/pamona_full/pamona_noprior_metrics.csv")
s = one(A, scenario="PBMC_paired", guide="g5", method="seurat")
addrow("Seurat, kNN (k = 11) in its CCA embedding instead of TransferData", "seurat (embknn)", s.embknn_rna2atac_acc, s.embknn_rna2atac_acc_lo, s.embknn_rna2atac_acc_hi, int(s.dims), f"{REV}/all_metrics.csv",
       "kept as a separate result; the figure shows TransferData")
ds = pd.read_csv(f"{REV}/dims_sweep.csv"); gg = ds[(ds.scenario == "PBMC_paired") & (ds.guide == "g5") & (ds.method == "gpls_gam")]
gam_info = json.load(open("output/v1.3.1/revision/runs/PBMC_paired/g5/gpls_gam/info.json"))
dg = np.array(gam_info["singular_values"], float); r_gam = int((dg / dg[0] > 1e-8).sum())
addrow("guided-PLS on the ATAC gene activity matrix, valid components", f"gpls_gam, r = {r_gam}", float(one(gg, r=r_gam).rna2atac_acc), np.nan, np.nan, r_gam, f"{REV}/dims_sweep.csv",
       "first r components of the dims sweep, r = number with d_i/d_1 > 1e-8; no CI computed for this truncation")
pd.DataFrame(add).to_csv(f"{OUT}/fig4_pbmc_additional_comparisons.csv", index=False)
# the earlier 3,000 + 3,000 nuclei subset (kept separately; never mixed with the rows above)
sub = B[B.cell_subset == "pamona_subset"][["method", "cell_subset", "dims", "n_rna", "n_atac", "rna2atac_acc", "rna2atac_acc_lo", "rna2atac_acc_hi"]]
assert (sub.n_atac == 3000).all(); sub.to_csv(f"{OUT}/pbmc_pamona_subset_3000.csv", index=False)

# Pamona predictions (the evaluator does not store them): same kNN as src/rev_evaluate.py, written with the embedding for the figures
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import f1_score
m1 = pd.read_csv("output/revision/scenarios/PBMC_paired/rna_meta.csv"); m2 = pd.read_csv("output/revision/scenarios/PBMC_paired/atac_meta.csv")
Z1 = pd.read_csv("output/pamona_full/PBMC_paired/g5/pamona/Z1.csv").values; Z2 = pd.read_csv("output/pamona_full/PBMC_paired/g5/pamona/Z2.csv").values
assert len(Z1) == len(m1) == 10000 and len(Z2) == len(m2) == 10000 and not np.isnan(Z1).any() and not np.isnan(Z2).any()
idx = NearestNeighbors(n_neighbors=K).fit(Z1).kneighbors(Z2, return_distance=False)
labs = np.array(sorted(set(m1.celltype))); code = np.searchsorted(labs, m1.celltype.values); cnt = np.zeros((len(Z2), len(labs)), int)
for j in range(K): np.add.at(cnt, (np.arange(len(Z2)), code[idx[:, j]]), 1)
ppam = labs[cnt.argmax(1)]; assert abs((ppam == m2.celltype.values).mean() - p.rna2atac_acc) < 1e-12
os.makedirs(f"{F}/PBMC/pamona_full_prior", exist_ok=True)
pd.DataFrame({"predicted_celltype": ppam, "prediction_score": cnt.max(1) / K}).to_csv(f"{F}/PBMC/pamona_full_prior/predicted_labels.csv", index=False)
emb = pd.DataFrame(np.vstack([Z1, Z2]), columns=[f"Pamona_{i+1}" for i in range(Z1.shape[1])])
emb.insert(0, "celltype", list(m1.celltype) + list(m2.celltype)); emb.insert(0, "modality", ["RNA"] * len(m1) + ["ATAC"] * len(m2)); emb.insert(0, "cell_id", list(m1.cell_id) + list(m2.cell_id))
emb.to_csv(f"{F}/PBMC/pamona_full_prior/embeddings.csv", index=False)
# per-cell-type F1 of the five plotted prediction sets (same definition as src/evaluate.py)
predfiles = {"gPLS": f"{F}/PBMC/guidedpls/germlayer/predicted_labels.csv", "Seurat": "output/PBMC/comparison/seurat/predicted_labels.csv", "Harmony": "output/PBMC/comparison/harmony/predicted_labels.csv",
             "Scanorama": "output/PBMC/comparison/scanorama/predicted_labels.csv", "Pamona": f"{F}/PBMC/pamona_full_prior/predicted_labels.csv"}
ytrue = m2.celltype.astype(str).values; cts = sorted(set(ytrue)); pc = []
for lab, f in predfiles.items():
    yp = pd.read_csv(f).predicted_celltype.astype(str).values; assert len(yp) == len(ytrue)
    assert abs((yp == ytrue).mean() - float(fig4.loc[fig4.method == lab, "accuracy"].iloc[0])) < 1e-12, lab      # the plotted accuracy and the F1 use the same labels
    for ct, v in zip(cts, f1_score(ytrue, yp, labels=cts, average=None, zero_division=0)): pc.append(dict(method=lab, celltype=ct, f1=v, n_true=int((ytrue == ct).sum())))
pd.DataFrame(pc).to_csv(f"{OUT}/figS5_pbmc_per_celltype_f1.csv", index=False)

# ----------------------------------------------------------------------------- Organogenesis (Fig. S6)
rna = pd.read_csv("output/Organogenesis/preprocess/rna_metadata.csv"); atac = pd.read_csv("output/Organogenesis/preprocess/atac_metadata.csv")
# RNA cell type -> its most frequent germ layer (ties -> alphabetically first, as names(sort(table(v), decreasing = TRUE))[1] in R)
ct2gl = rna.groupby("celltype").germ_layer.agg(lambda v: v.value_counts().sort_index().sort_values(ascending=False, kind="stable").index[0])
true = atac["Germ.layer"]; n_missing_truth = int(true.isna().sum())
selo = json.load(open(f"{F}/Organogenesis/guidedpls/stage/selection.json"))
paths = {"gPLS": f"{F}/Organogenesis/guidedpls/stage/predicted_labels.csv", "Seurat": "output/Organogenesis/comparison/seurat/predicted_labels.csv",
         "Harmony": "output/Organogenesis/comparison/harmony/predicted_labels.csv", "Scanorama": "output/Organogenesis/comparison/scanorama/predicted_labels.csv"}
rows, pcs = [], []
wO, mO, nrepO = gp_cost("Organogenesis")
for i, (lab, f) in enumerate(paths.items(), 1):
    pr = pd.read_csv(f).predicted_celltype; assert len(pr) == len(atac)
    pg = pr.map(ct2gl); ok = pg.notna() & true.notna()
    acc = float((pg[ok] == true[ok]).mean())
    if lab == "gPLS": w_, m_, scope, src = wO, mO, "whole job: read .mtx, fit, select, kNN, write; 1 thread; median of %d sequential runs (/usr/bin/time)" % nrepO, f"{F}/timing/gpls_rank_job_times.csv"
    else:
        bt = pd.read_csv(f"output/Organogenesis/benchmark/{lab.lower()}.tsv", sep="\t").iloc[0]
        w_, m_, scope, src = float(bt["s"]), float(bt["max_rss"]) / 1024, "whole job; Snakemake benchmark, one run, not re-measured", f"output/Organogenesis/benchmark/{lab.lower()}.tsv"
    rows.append(dict(order=i, method=lab, guide="stage (3 categories)" if lab == "gPLS" else "none", n_components=len(selo["columns_used"]) if lab == "gPLS" else np.nan,
        germ_layer_accuracy=acc, n_correct=int((pg[ok] == true[ok]).sum()), denominator=int(ok.sum()), n_atac=len(atac), n_excluded_missing_truth=n_missing_truth,
        n_excluded_unmapped_prediction=int(pg.isna().sum()), n_predicted_germ_layer_Unknown=int((pg == "Unknown").sum()),
        celltype_accuracy=float((pr == atac.celltype).mean()), prediction_source=f, wall_s=w_, peak_memory_gb=m_, cost_scope=scope, cost_source=src))
    for gl in sorted(true.dropna().unique()):
        tp = int(((pg == gl) & (true == gl) & ok).sum()); fp = int(((pg == gl) & (true != gl) & ok).sum()); fn = int(((pg != gl) & (true == gl) & ok).sum())
        prc = tp / (tp + fp) if tp + fp else 0.0; rec = tp / (tp + fn) if tp + fn else 0.0
        pcs.append(dict(method=lab, germ_layer=gl, f1=2 * prc * rec / (prc + rec) if prc + rec else 0.0, n_true=int((true == gl).sum())))
pd.DataFrame(rows).to_csv(f"{OUT}/figS6_organogenesis_methods.csv", index=False)
pd.DataFrame(pcs).to_csv(f"{OUT}/figS6_organogenesis_per_germ_layer_f1.csv", index=False)
ct2gl.rename("germ_layer").reset_index().to_csv(f"{OUT}/figS6_celltype_to_germ_layer_map.csv", index=False)

# ----------------------------------------------------------------------------- BMMC (Fig. S7)
S = pd.read_csv(f"{REV}/scenarios.csv"); S = S[S.scenario.str.startswith("BMMC")]
CLASSES = ["same_cells", "same_donor_same_site", "same_donor_cross_site", "cross_donor_same_site", "cross_donor_cross_site"]
LABEL = dict(zip(CLASSES, ["Same cells", "Same donor, same site", "Same donor, other site", "Other donor, same site", "Other donor, other site"]))
METH = [("gpls_rank", "gPLS"), ("aggpca", "aggrPCA (unit)"), ("aggpca_ls", "aggrPCA (LS)"), ("meta_majority", "Guide only"), ("seurat", "Seurat"),
        ("harmony", "Harmony"), ("scanorama", "Scanorama"), ("pamona", "Pamona")]
Bm = A[A.scenario.isin(S.scenario) & (A.guide == "g6") & A.method.isin([k for k, _ in METH])].copy()
assert not Bm.duplicated(["scenario", "method"]).any()
Bm = Bm.merge(S[["scenario", "scenario_class", "rna_batch", "atac_batch", "rna_donor", "atac_donor"]], on="scenario", how="left", suffixes=("", "_sc"), validate="many_to_one")
assert (Bm.scenario_class == Bm.scenario_class_sc).all()
pts = Bm[["scenario", "scenario_class", "rna_batch", "atac_batch", "rna_donor", "atac_donor", "method", "dims", "rna2atac_acc", "rna2atac_n_query", "wall_seconds", "max_rss_mb"]].copy()
pts["method_label"] = pts.method.map(dict(METH)); pts["class_label"] = pts.scenario_class.map(LABEL)
pts.to_csv(f"{OUT}/figS7_bmmc_scenario_points.csv", index=False)
n_exp = S.scenario_class.value_counts()
sm = []
for c in CLASSES:
    ids = set(S.scenario[S.scenario_class == c])
    for key, lab in METH:
        x = pts[(pts.scenario_class == c) & (pts.method == key)]
        sm.append(dict(scenario_class=c, class_label=LABEL[c], method=key, method_label=lab, n_scenarios_expected=int(n_exp[c]), n_scenarios=len(x), n_missing=int(n_exp[c]) - len(x),
            missing_reason="" if set(x.scenario) == ids else "no run for: " + ";".join(sorted(ids - set(x.scenario))),
            mean_accuracy=x.rna2atac_acc.mean(), sd=x.rna2atac_acc.std(ddof=1), min=x.rna2atac_acc.min(), max=x.rna2atac_acc.max(),
            median_wall_s=x.wall_seconds.median(), median_peak_memory_gb=x.max_rss_mb.median() / 1024, n_with_cost=int(x.wall_seconds.notna().sum())))
sm = pd.DataFrame(sm); sm.to_csv(f"{OUT}/figS7_bmmc_class_means.csv", index=False)
# paired differences against guided-PLS (valid components), matched by scenario ID; descriptive only (scenarios share donors and sites)
wide = pts.pivot(index=["scenario_class", "scenario"], columns="method", values="rna2atac_acc")
df = []
for c in CLASSES:
    wv = wide.loc[c]
    for key, lab in METH:
        if key == "gpls_rank": continue
        j = wv[["gpls_rank", key]].dropna(); dlt = j[key] - j["gpls_rank"]
        df.append(dict(scenario_class=c, class_label=LABEL[c], method=key, method_label=lab, reference="gpls_rank", n_matched_scenarios=len(j),
                       mean_difference=dlt.mean(), min_difference=dlt.min(), max_difference=dlt.max(), n_scenarios_method_higher=int((dlt > 0).sum()), n_scenarios_method_lower=int((dlt < 0).sum())))
pd.DataFrame(df).to_csv(f"{OUT}/figS7_bmmc_differences_vs_gpls.csv", index=False)

pd.set_option("display.width", 220); pd.set_option("display.max_columns", 30)
print(fig4[["method", "n_components", "accuracy", "acc_lo", "acc_hi", "wall_s", "peak_memory_gb", "cost_scope_code"]].round(4).to_string(index=False))
print(pd.DataFrame(add)[["comparison", "accuracy"]].round(4).to_string(index=False))
print(pd.DataFrame(rows)[["method", "n_components", "germ_layer_accuracy", "denominator", "n_predicted_germ_layer_Unknown", "celltype_accuracy", "wall_s", "peak_memory_gb"]].round(4).to_string(index=False))
print(sm.pivot(index="class_label", columns="method_label", values="mean_accuracy").loc[[LABEL[c] for c in CLASSES], [l for _, l in METH]].round(5).to_string())
print(sm.groupby("scenario_class").n_scenarios.agg(["min", "max"]).loc[CLASSES].T.to_string(), "| missing:", int(sm.n_missing.sum()))
