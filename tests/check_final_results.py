#!/usr/bin/env python3
# Independent re-computation of the numbers in report/final_v131/tables from the
# primary files (predicted labels, embeddings, per-run metrics), with code that
# does not share the implementation used to produce them (brute-force numpy kNN
# instead of RANN / sklearn trees; explicit loops for votes and class means).
# The reference values of the task description are compared at the end (they are
# never used to build a table). Run: python3 tests/check_final_results.py
import json, glob, os, sys, collections, numpy as np, pandas as pd
T = "report/final_v131/tables"; F = "output/final_v131"; res = []
def check(name, ok, detail=""):
    res.append(dict(check=name, result="PASS" if ok else "FAIL", detail=str(detail))); print(f"{'PASS' if ok else 'FAIL'}  {name}  {detail}")
def zs(x): return (x - x.mean(0)) / x.std(0, ddof=1)
def knn_vote(zref, zq, labels, k=11):
    labels = np.asarray(labels); out = np.empty(len(zq), dtype=object); idxs = np.empty((len(zq), k), dtype=int)
    r2 = (zref ** 2).sum(1)
    for s in range(0, len(zq), 2000):
        d = (zq[s:s+2000] ** 2).sum(1)[:, None] - 2 * zq[s:s+2000] @ zref.T + r2[None, :]
        idx = np.argpartition(d, k - 1, axis=1)[:, :k]; idxs[s:s+2000] = idx
        for i, row in enumerate(idx):
            c = collections.Counter(labels[row]); m = max(c.values()); out[s + i] = min(l for l, v in c.items() if v == m)   # ties -> alphabetical
    return out, idxs

# ---------------------------------------------------------------- PBMC guided-PLS
fig4 = pd.read_csv(f"{T}/fig4b_pbmc_methods.csv").set_index("method")
rna = pd.read_csv("output/PBMC/preprocess/rna_metadata.csv"); atac = pd.read_csv("output/PBMC/preprocess/atac_metadata.csv")
sel = json.load(open(f"{F}/PBMC/guidedpls/germlayer/selection.json"))
d = np.array(sel["singular_values"]); keep = [i + 1 for i in range(len(d)) if d[i] / d[0] > 1e-8]
check("PBMC: used columns = components with d_i/d_1 > 1e-8", keep == sel["columns_used"], f"used {sel['columns_used']} of {len(d)}; d/d1 = {np.round(d / d[0], 6).tolist()}")
check("PBMC: guidedPLS 1.3.1, solver qr, separate library", sel["guidedPLS_version"] == "1.3.1" and sel["solver"] == "qr" and "Rlib-guidedPLS-1.3.1" in sel["guidedPLS_path"], sel["guidedPLS_path"])
e = pd.read_csv(f"{F}/PBMC/guidedpls/germlayer/embeddings.csv")
cols = [c for c in e.columns if c.startswith("gPLS_")]
check("PBMC: embedding file holds exactly the used columns", cols == [f"gPLS_{i}" for i in keep], cols)
er, ea = e[e.modality == "RNA"], e[e.modality == "ATAC"]
check("PBMC: embedding rows are in metadata order (RNA, ATAC)", (er.cell_id.values == rna.cell_id.values).all() and (ea.cell_id.values == atac.cell_id.values).all())
pred_r = pd.read_csv(f"{F}/PBMC/guidedpls/germlayer/predicted_labels.csv").predicted_celltype.values
pred_i, idx_i = knn_vote(zs(er[cols].values), zs(ea[cols].values), rna.celltype.values)
nm = int((pred_i != pred_r).sum()); acc = float((pred_r == atac.celltype.values).mean())
check("PBMC: independent kNN on the embedding file reproduces the R labels", nm == 0, f"{nm} of {len(pred_r)} labels differ")
check("PBMC: figure accuracy = accuracy of those labels", abs(acc - fig4.loc["gPLS", "accuracy"]) < 1e-12, acc)
# against the revision gpls_rank run (separate fit in the container, separate evaluator)
z1 = pd.read_csv("output/v1.3.1/revision/runs/PBMC_paired/g5/gpls_rank/Z1.csv").values; z2 = pd.read_csv("output/v1.3.1/revision/runs/PBMC_paired/g5/gpls_rank/Z2.csv").values
sm_ = pd.read_csv("output/revision/scenarios/PBMC_paired/rna_meta.csv"); sa_ = pd.read_csv("output/revision/scenarios/PBMC_paired/atac_meta.csv")
check("PBMC: revision scenario has the same cells, order and labels as the main analysis", (sm_.cell_id.values == rna.cell_id.values).all() and (sa_.cell_id.values == atac.cell_id.values).all()
      and (sm_.celltype.values == rna.celltype.values).all() and (sa_.celltype.values == atac.celltype.values).all())
pred_rev, _ = knn_vote(z1, z2, sm_.celltype.values)
nrev = int((pred_rev != pred_r).sum())
check("PBMC: labels identical to the revision gpls_rank run (label by label)", nrev == 0, f"{nrev} of 10000 differ")
cm_a = pd.crosstab(atac.celltype.values, pred_r); cm_b = pd.crosstab(atac.celltype.values, pred_rev)
check("PBMC: confusion matrix identical to the revision gpls_rank run", cm_a.equals(cm_b), f"trace {int(np.trace(cm_a.reindex(columns=cm_a.index, fill_value=0).values))}")
allc = pd.read_csv(f"{F}/PBMC/guidedpls/germlayer/predicted_labels_all_components.csv").predicted_celltype.values
check("PBMC: the all-component labels are a different result (not what is plotted)", (allc != pred_r).sum() > 0, f"{int((allc != pred_r).sum())} labels differ, accuracy {float((allc == atac.celltype.values).mean()):.4f}")
# ---------------------------------------------------------------- PBMC baselines
for key, lab in (("seurat", "Seurat"), ("harmony", "Harmony"), ("scanorama", "Scanorama")):
    p = pd.read_csv(f"output/PBMC/comparison/{key}/predicted_labels.csv").predicted_celltype.astype(str).values
    check(f"PBMC {lab}: accuracy of its own predicted labels = figure value", len(p) == 10000 and abs((p == atac.celltype.values).mean() - fig4.loc[lab, "accuracy"]) < 1e-12, float((p == atac.celltype.values).mean()))
    f2 = f"output/revision/runs/PBMC_paired/g5/{key}/predicted_labels.csv"
    if os.path.exists(f2): check(f"PBMC {lab}: revision run used the same labels", (pd.read_csv(f2).predicted_celltype.astype(str).values == p).all())
# ---------------------------------------------------------------- Pamona, all cells
for n, lab in (("pamona", "Pamona"),):
    Z1 = pd.read_csv(f"output/pamona_full/PBMC_paired/g5/{n}/Z1.csv").values; Z2 = pd.read_csv(f"output/pamona_full/PBMC_paired/g5/{n}/Z2.csv").values
    cells = pd.read_csv(f"output/pamona_full/PBMC_paired/g5/{n}/cells.csv")
    check("Pamona: all 10,000 + 10,000 nuclei, no missing rows", len(cells) == 10000 and not np.isnan(Z1).any() and not np.isnan(Z2).any() and (cells.rna_idx.values == np.arange(10000)).all())
    pp, _ = knn_vote(Z1, Z2, sm_.celltype.values); a_ = float((pp == sa_.celltype.values).mean())
    check("Pamona: independent kNN accuracy = figure value", abs(a_ - fig4.loc[lab, "accuracy"]) < 2e-4, f"{a_:.4f} vs {fig4.loc[lab, 'accuracy']:.4f}")
    info = json.load(open(f"output/pamona_full/PBMC_paired/g5/{n}/info.json")); check("Pamona: guide prior, not subsampled", info["guide"] == "g5" and info["subsampled"] is False, info["gamma"])
check("Fig. 4b: five methods in the order gPLS, Seurat, Harmony, Scanorama, Pamona", list(pd.read_csv(f"{T}/fig4b_pbmc_methods.csv").method) == ["gPLS", "Seurat", "Harmony", "Scanorama", "Pamona"])
check("Fig. 4b: only the Pamona cost is embedding-only and is flagged", list(pd.read_csv(f"{T}/fig4b_pbmc_methods.csv").cost_scope_code) == ["full_job"] * 4 + ["embedding_only"])
sub = pd.read_csv(f"{T}/pbmc_pamona_subset_3000.csv"); check("3,000-nuclei subset kept in a separate table only", (sub.n_atac == 3000).all() and (pd.read_csv(f"{T}/fig4b_pbmc_methods.csv").n_atac == 10000).all())

# ---------------------------------------------------------------- Organogenesis
s6 = pd.read_csv(f"{T}/figS6_organogenesis_methods.csv").set_index("method")
orna = pd.read_csv("output/Organogenesis/preprocess/rna_metadata.csv"); oatac = pd.read_csv("output/Organogenesis/preprocess/atac_metadata.csv")
ct2gl = {}
for ct, g in orna.groupby("celltype"):
    c = collections.Counter(g.germ_layer); m = max(c.values()); ct2gl[ct] = min(l for l, v in c.items() if v == m)
def germ_acc(f):
    p = pd.read_csv(f).predicted_celltype.values; t = oatac["Germ.layer"].values; n = ok = 0
    for a_, b_ in zip(p, t):
        if a_ in ct2gl and isinstance(b_, str): n += 1; ok += ct2gl[a_] == b_
    return ok / n, n
selo = json.load(open(f"{F}/Organogenesis/guidedpls/stage/selection.json")); do = np.array(selo["singular_values"])
check("Organogenesis: 2 of 3 components used (d_i/d_1 > 1e-8)", selo["columns_used"] == [1, 2] and len(do) == 3, np.round(do / do[0], 6).tolist())
a2, n2 = germ_acc(f"{F}/Organogenesis/guidedpls/stage/predicted_labels.csv")
check("Organogenesis gPLS: germ-layer accuracy re-computed = table", abs(a2 - s6.loc["gPLS", "germ_layer_accuracy"]) < 1e-12 and n2 == s6.loc["gPLS", "denominator"], f"{a2:.4f}, denominator {n2}")
a3, _ = germ_acc("output/v1.3.1/main/Organogenesis/guidedpls/stage/predicted_labels.csv"); a_old, _ = germ_acc("output/Organogenesis/guidedpls/stage/predicted_labels.csv")
check("Organogenesis: the scoring rule reproduces the earlier all-component values (0.2801, 0.2706)", abs(a3 - 0.2801) < 5e-5 and abs(a_old - 0.2706) < 5e-5, f"{a3:.4f}, {a_old:.4f}")
check("Organogenesis: the 2-component germ-layer value is not one of the values it must not be confused with", all(abs(a2 - v) > 1e-3 for v in (0.2801, 0.0278, a_old)), f"{a2:.4f}")
for lab in ("Seurat", "Harmony", "Scanorama"):
    av, nv = germ_acc(f"output/Organogenesis/comparison/{lab.lower()}/predicted_labels.csv")
    check(f"Organogenesis {lab}: germ-layer accuracy re-computed = table", abs(av - s6.loc[lab, "germ_layer_accuracy"]) < 1e-12 and nv == 9977, f"{av:.4f}")
eo = pd.read_csv(f"{F}/Organogenesis/guidedpls/stage/embeddings.csv"); co = [c for c in eo.columns if c.startswith("gPLS_")]
po, _ = knn_vote(zs(eo[eo.modality == "RNA"][co].values), zs(eo[eo.modality == "ATAC"][co].values), orna.celltype.values)
pr_o = pd.read_csv(f"{F}/Organogenesis/guidedpls/stage/predicted_labels.csv").predicted_celltype.values
check("Organogenesis: embedding file (UMAP input) has the 2 used columns and gives the same labels", co == ["gPLS_1", "gPLS_2"] and (po != pr_o).mean() < 0.002, f"{int((po != pr_o).sum())} of {len(po)} labels differ (near-ties in 2 dimensions)")

# ---------------------------------------------------------------- BMMC
cm = pd.read_csv(f"{T}/figS7_bmmc_class_means.csv"); sc = pd.read_csv("report/v1.3.1/revision/tables/scenarios.csv"); sc = sc[sc.scenario.str.startswith("BMMC")]
order = ["same_cells", "same_donor_same_site", "same_donor_cross_site", "cross_donor_same_site", "cross_donor_cross_site"]
check("BMMC: classes in the required order with 11, 11, 8, 20, 20 scenarios", list(dict.fromkeys(cm.scenario_class)) == order and [int(cm[cm.scenario_class == c].n_scenarios.iloc[0]) for c in order] == [11, 11, 8, 20, 20])
check("BMMC: no method has a missing scenario", int(cm.n_missing.sum()) == 0)
worst = 0.0
for key in ("gpls_rank", "aggpca", "aggpca_ls", "meta_majority", "seurat", "harmony", "scanorama", "pamona"):
    root = "output/v1.3.1/revision/runs" if key in ("gpls_rank", "aggpca", "aggpca_ls") else "output/revision/runs"
    for c in order:
        vals = [pd.read_csv(f"{root}/{s}/g6/{key}/metrics.csv").rna2atac_acc.iloc[0] for s in sc.scenario[sc.scenario_class == c]]
        worst = max(worst, abs(sum(vals) / len(vals) - cm[(cm.scenario_class == c) & (cm.method == key)].mean_accuracy.iloc[0]))
check("BMMC: class means re-computed from the 560 per-run metrics files", worst < 1e-12, f"max abs diff {worst:.1e}")
# guided-PLS valid components re-predicted from the scores for every scenario
bad = 0; nsc = 0
for s in sc.scenario:
    dd = f"output/v1.3.1/revision/runs/{s}/g6/gpls_rank"; inf = json.load(open(f"{dd}/info.json")); full = json.load(open(f"output/v1.3.1/revision/runs/{s}/g6/gpls/info.json"))
    dv = np.array(full["singular_values"], float); assert inf["dims"] == int((dv / dv[0] > 1e-8).sum())
    m1 = pd.read_csv(f"output/revision/scenarios/{s}/rna_meta.csv"); m2 = pd.read_csv(f"output/revision/scenarios/{s}/atac_meta.csv")
    pp, _ = knn_vote(pd.read_csv(f"{dd}/Z1.csv").values, pd.read_csv(f"{dd}/Z2.csv").values, m1.celltype.astype(str).values)
    bad += abs((pp == m2.celltype.astype(str).values).mean() - pd.read_csv(f"{dd}/metrics.csv").rna2atac_acc.iloc[0]) > 2.5e-3; nsc += 1
check("BMMC: guided-PLS accuracy re-predicted from the valid-component scores (70 scenarios)", bad == 0, f"{nsc - bad} of {nsc} within 0.0025 (5 cells of 2,000)")
dfv = pd.read_csv(f"{T}/figS7_bmmc_differences_vs_gpls.csv"); check("BMMC: differences are against gpls_rank with all scenarios matched", (dfv.reference == "gpls_rank").all() and list(dfv.groupby("scenario_class", sort=False).n_matched_scenarios.first()) == [11, 11, 8, 20, 20])

# ---------------------------------------------------------------- reference values of the task description (comparison only)
ad = pd.read_csv(f"{T}/fig4_pbmc_additional_comparisons.csv").set_index("method_key").accuracy
g = cm[cm.method == "gpls_rank"].set_index("scenario_class").mean_accuracy; last = cm[cm.scenario_class == "cross_donor_cross_site"].set_index("method").mean_accuracy
ref = [("gPLS", fig4.loc["gPLS", "accuracy"], 0.6439), ("Seurat", fig4.loc["Seurat", "accuracy"], 0.8666), ("Harmony", fig4.loc["Harmony", "accuracy"], 0.3167), ("Scanorama", fig4.loc["Scanorama", "accuracy"], 0.4763),
       ("Pamona prior", fig4.loc["Pamona", "accuracy"], 0.6790), ("Pamona no prior", ad["pamona_noprior"], 0.6002), ("guide only", ad["meta_majority"], 0.5660), ("aggrPCA unit", ad["aggpca"], 0.6114),
       ("aggrPCA LS", ad["aggpca_ls"], 0.6334), ("Seurat embedding kNN", ad["seurat (embknn)"], 0.8515), ("gene activity r=4", ad["gpls_gam, r = 4"], 0.5459)] + \
      [(f"BMMC gPLS {c}", g[c], v) for c, v in zip(order, (0.64859, 0.64964, 0.47750, 0.47850, 0.39693))] + [("BMMC last class guide only", last["meta_majority"], 0.49128), ("BMMC last class aggrPCA LS", last["aggpca_ls"], 0.51678)]
for name, got, want in ref: check(f"reference value: {name}", abs(got - want) < 6e-5, f"{got:.5f} vs {want}")
bs = pd.read_csv("report/v1.3.1/benchmark/bench_summary.csv"); q = lambda s, m: float(bs[(bs.scenario == s) & (bs.label == "container") & (bs["mode"] == m)].fit_median.iloc[0])
check("QR benchmark medians (separate from Fig. 4b)", abs(q("PBMC_paired", "gpls_svd") - 32.836) < 1e-3 and abs(q("PBMC_paired", "gpls_qr") - 1.213) < 1e-3 and abs(q("BMMC_paired_s1d1", "gpls_svd") - 26.656) < 1e-3 and abs(q("BMMC_paired_s1d1", "gpls_qr") - 0.228) < 1e-3)
pd.DataFrame(res).to_csv("report/final_v131/verification.csv", index=False)
nf = sum(r["result"] == "FAIL" for r in res); print(f"\n{len(res) - nf} passed, {nf} failed"); sys.exit(1 if nf else 0)
