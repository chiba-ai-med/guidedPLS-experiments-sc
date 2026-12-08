#!/usr/bin/env python3
# =============================================================================
# [Revision BIOINF-2026-2613] Evaluation of one (scenario, guide, method) run
# =============================================================================
# Label transfer (the manuscript's protocol): for each query cell take the k = 11
# nearest reference cells of the OTHER modality in the latent space (Euclidean),
# majority vote on the reference `celltype` (ties -> alphabetically first label,
# identical to which.max(table()) in src/run_guidedpls.R).
#   rna2atac : reference RNA, query ATAC  (direction used in the manuscript)
#   atac2rna : reference ATAC, query RNA
# The query cells' own `celltype` is used ONLY to score predictions.
#
# Modes
#   --z1/--z2        per-modality embeddings (rows in scenario order)
#   --joint-emb      embeddings.csv of the existing baseline scripts (cell_id, modality, ...)
#   --pred-labels    predicted_labels.csv of the existing scripts (rna2atac only)
#   --majority       metadata-only baseline: most frequent reference celltype
#                    within the query cell's guide category (no features at all)
#   --dims-sweep     also evaluate the first r = 1..d dimensions (rna2atac accuracy, FOSCTTM)
# Paired scenarios (identical paired_barcode order) additionally get FOSCTTM.
# 95% CIs: non-parametric bootstrap over query cells (B resamples, seeded).
# =============================================================================
import argparse, json, os
import numpy as np, pandas as pd
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import (balanced_accuracy_score, f1_score,
                             adjusted_rand_score, normalized_mutual_info_score)

ap = argparse.ArgumentParser()
ap.add_argument("--scenario-dir", required=True); ap.add_argument("--guide", required=True)
ap.add_argument("--method", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--z1"); ap.add_argument("--z2"); ap.add_argument("--joint-emb")
ap.add_argument("--pred-labels"); ap.add_argument("--majority", action="store_true")
ap.add_argument("--cells", help="evaluate only these row indices (csv with columns rna_idx, atac_idx)")
ap.add_argument("--k", type=int, default=11); ap.add_argument("--seed", type=int, default=42)
ap.add_argument("--n-boot", type=int, default=1000); ap.add_argument("--dims-sweep", action="store_true")
ap.add_argument("--info"); ap.add_argument("--benchmark")
a = ap.parse_args()

m1 = pd.read_csv(os.path.join(a.scenario_dir, "rna_meta.csv"))
m2 = pd.read_csv(os.path.join(a.scenario_dir, "atac_meta.csv"))
if a.cells:
    sel = pd.read_csv(a.cells)
    i1, i2 = sel["rna_idx"].dropna().astype(int).values, sel["atac_idx"].dropna().astype(int).values
    m1, m2 = m1.iloc[i1].reset_index(drop=True), m2.iloc[i2].reset_index(drop=True)
gcol = "guide_" + a.guide
y1, y2 = m1["celltype"].astype(str).values, m2["celltype"].astype(str).values
g1, g2 = m1[gcol].astype(str).values, m2[gcol].astype(str).values
rng = np.random.default_rng(a.seed)

def vote(ref_labels, idx):
    labs = np.array(sorted(set(ref_labels))); code = np.searchsorted(labs, ref_labels)
    cnt = np.zeros((idx.shape[0], len(labs)), dtype=int)
    for j in range(idx.shape[1]):
        np.add.at(cnt, (np.arange(idx.shape[0]), code[idx[:, j]]), 1)
    return labs[cnt.argmax(1)]

def knn_predict(zref, zq, ref_labels, k):
    idx = NearestNeighbors(n_neighbors=min(k, len(zref))).fit(zref).kneighbors(zq, return_distance=False)
    return vote(ref_labels, idx)

def majority_predict(gref, yref, gq):
    tab = pd.crosstab(pd.Series(gref, name="g"), pd.Series(yref, name="y"))
    best = tab.idxmax(axis=1)                       # ties -> alphabetically first
    overall = pd.Series(yref).value_counts().sort_index().idxmax()
    return np.array([best.get(g, overall) for g in gq])

def boot_ci(correct):
    n = len(correct)
    b = correct[rng.integers(0, n, size=(a.n_boot, n))].mean(1)
    return float(np.quantile(b, 0.025)), float(np.quantile(b, 0.975))

def score(prefix, ytrue, ypred, yref, gtrue, gmap):
    ok = (ytrue == ypred)
    lo, hi = boot_ci(ok.astype(float))
    shared = np.isin(ytrue, np.unique(yref))        # query types that exist in the reference
    gp = np.array([gmap.get(p, "NA") for p in ypred])
    return {
        f"{prefix}_acc": ok.mean(), f"{prefix}_acc_lo": lo, f"{prefix}_acc_hi": hi,
        f"{prefix}_bal_acc": balanced_accuracy_score(ytrue, ypred),
        f"{prefix}_macro_f1": f1_score(ytrue, ypred, average="macro", zero_division=0),
        f"{prefix}_ARI": adjusted_rand_score(ytrue, ypred),
        f"{prefix}_NMI": normalized_mutual_info_score(ytrue, ypred),
        f"{prefix}_acc_shared_types": ok[shared].mean() if shared.any() else np.nan,
        f"{prefix}_frac_query_type_in_ref": shared.mean(),
        f"{prefix}_guide_level_acc": (gp == gtrue).mean(),   # prediction falls in the right guide category
        f"{prefix}_n_query": len(ytrue),
    }

def foscttm(z1, z2):
    # fraction of samples closer than the true match (0 = perfect, 0.5 = random); mean of both directions
    n = len(z1); out = []
    for A, B in ((z1, z2), (z2, z1)):
        fr = np.empty(n)
        for s in range(0, n, 1000):
            d = ((A[s:s+1000, None, :] - B[None, :, :]) ** 2).sum(-1) if A.shape[1] <= 8 else \
                (A[s:s+1000] ** 2).sum(1)[:, None] - 2 * A[s:s+1000] @ B.T + (B ** 2).sum(1)[None, :]
            true = d[np.arange(d.shape[0]), np.arange(s, s + d.shape[0])]
            fr[s:s+1000] = (d < true[:, None]).sum(1) / (n - 1)
        out.append(fr.mean())
    return float(np.mean(out))

def _pb(m, suffix):   # pairing key: explicit column (BMMC) or cell_id without the modality suffix (PBMC)
    return (m["paired_barcode"] if "paired_barcode" in m else m["cell_id"].str.replace(suffix + "$", "", regex=True)).values
paired = len(m1) == len(m2) and (_pb(m1, "_R") == _pb(m2, "_A")).all()
gmap = {**dict(zip(y1, g1)), **dict(zip(y2, g2))}    # celltype -> guide category (guides are coarsenings)
res = {"scenario": os.path.basename(os.path.normpath(a.scenario_dir)), "guide": a.guide,
       "method": a.method, "k": a.k, "n_rna": len(y1), "n_atac": len(y2),
       "n_guide_categories": len(set(g1) | set(g2)), "n_celltypes_rna": len(set(y1)),
       "n_celltypes_atac": len(set(y2)), "paired": bool(paired), "seed": a.seed}
sweep = []

if a.majority:
    res.update(score("rna2atac", y2, majority_predict(g1, y1, g2), y1, g2, gmap))
    res.update(score("atac2rna", y1, majority_predict(g2, y2, g1), y2, g1, gmap))
    res["dims"] = 0
elif a.pred_labels and not a.joint_emb:
    p = pd.read_csv(a.pred_labels)["predicted_celltype"].astype(str).values
    res.update(score("rna2atac", y2, p, y1, g2, gmap))
else:
    if a.joint_emb:
        e = pd.read_csv(a.joint_emb).set_index("cell_id")
        dims = [c for c in e.columns if c not in ("modality", "celltype")]
        z1, z2 = e.loc[m1["cell_id"], dims].values, e.loc[m2["cell_id"], dims].values
    else:
        z1, z2 = pd.read_csv(a.z1).values, pd.read_csv(a.z2).values
        if a.cells: z1, z2 = z1[i1], z2[i2]
    z1, z2 = np.real(z1).astype(float), np.real(z2).astype(float)
    res["dims"] = z1.shape[1]
    if a.pred_labels:   # the method's own label transfer (e.g. Seurat TransferData)
        p = pd.read_csv(a.pred_labels)["predicted_celltype"].astype(str).values
        res.update(score("rna2atac", y2, p, y1, g2, gmap))
        res.update({"embknn_" + k_: v for k_, v in
                    score("rna2atac", y2, knn_predict(z1, z2, y1, a.k), y1, g2, gmap).items()})
    else:
        res.update(score("rna2atac", y2, knn_predict(z1, z2, y1, a.k), y1, g2, gmap))
    res.update(score("atac2rna", y1, knn_predict(z2, z1, y2, a.k), y2, g1, gmap))
    if paired: res["foscttm"] = foscttm(z1, z2)
    if a.dims_sweep:
        for r in range(1, z1.shape[1] + 1):
            row = {"scenario": res["scenario"], "guide": a.guide, "method": a.method, "r": r,
                   "rna2atac_acc": (knn_predict(z1[:, :r], z2[:, :r], y1, a.k) == y2).mean(),
                   "atac2rna_acc": (knn_predict(z2[:, :r], z1[:, :r], y2, a.k) == y1).mean()}
            if paired: row["foscttm"] = foscttm(z1[:, :r], z2[:, :r])
            sweep.append(row)

if "rna2atac_acc" in res and "atac2rna_acc" in res:
    res["mean_acc"] = (res["rna2atac_acc"] + res["atac2rna_acc"]) / 2
if a.info and os.path.exists(a.info):
    info = json.load(open(a.info))
    res["method_seconds"] = info.get("seconds")
    sv = info.get("singular_values")
    if sv is not None: res["singular_values"] = ";".join(f"{v:.6g}" for v in np.atleast_1d(sv))
if a.benchmark and os.path.exists(a.benchmark):
    b = pd.read_csv(a.benchmark, sep="\t").iloc[0]
    res["wall_seconds"], res["max_rss_mb"] = float(b["s"]), float(b["max_rss"])
os.makedirs(os.path.dirname(a.out), exist_ok=True)
pd.DataFrame([res]).to_csv(a.out, index=False)
if sweep: pd.DataFrame(sweep).to_csv(a.out.replace(".csv", "_dims.csv"), index=False)
print({k_: (round(v, 4) if isinstance(v, float) else v) for k_, v in res.items()
       if k_ in ("scenario", "guide", "method", "dims", "rna2atac_acc", "atac2rna_acc", "foscttm")})
