#!/usr/bin/env python3
# =============================================================================
# [guidedPLS 1.3.1 re-computation] old (guidedPLS 1.2.0 / local aggregated PCA)
# vs new (guidedPLS 1.3.1) for every recomputed (scenario, guide, method) key
# =============================================================================
# Usage: v131_compare.py --old output/revision --new output/v1.3.1/revision \
#                        --targets report/v1.3.1/targets.csv --out report/v1.3.1/revision
#
# For each key, in this order:
#   scores      Z1/Z2 as stored (CSV, 15 significant digits): exact equality, then equality after a
#               per-component sign that is COMMON to RNA and ATAC; tolerance
#               |new - old| <= 1e-10 + 1e-8 * max(|new|, |old|). Components whose OLD singular value is
#               numerically null (d_i / d_1 <= 1e-8) are reported separately (their direction is not
#               defined by the problem) and do not enter the tolerance test.
#   predictions kNN label transfer of src/rev_evaluate.py (same code path: sklearn NearestNeighbors,
#               k, alphabetical tie rule) recomputed from the stored OLD and NEW scores, both directions;
#               for all-component conditions also restricted to the non-null components of both.
#   metrics     stored metrics.csv / metrics_dims.csv of both runs, column by column.
# Alignment is diagnostic only; predictions and metrics always use the outputs as they are.
# Classification per key:
#   exact            scores identical as stored, predictions and metrics identical
#   within_tolerance non-null scores within tolerance after the common sign, predictions and
#                    metrics identical
#   differs          any prediction or metric differs (column `cause` says why, or `unexplained`)
#   not_verified     something needed for the comparison is missing
# =============================================================================
import argparse, json, os
import numpy as np, pandas as pd
from sklearn.neighbors import NearestNeighbors

ap = argparse.ArgumentParser()
ap.add_argument("--old", required=True); ap.add_argument("--new", required=True)
ap.add_argument("--targets", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--k", type=int, default=11)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

def vote(ref_labels, idx):                      # identical to src/rev_evaluate.py
    labs = np.array(sorted(set(ref_labels))); code = np.searchsorted(labs, ref_labels)
    cnt = np.zeros((idx.shape[0], len(labs)), dtype=int)
    for j in range(idx.shape[1]):
        np.add.at(cnt, (np.arange(idx.shape[0]), code[idx[:, j]]), 1)
    return labs[cnt.argmax(1)]
def knn_predict(zref, zq, ref_labels, k):
    idx = NearestNeighbors(n_neighbors=min(k, len(zref))).fit(zref).kneighbors(zq, return_distance=False)
    return vote(ref_labels, idx)

METRICS = ["rna2atac_acc", "rna2atac_acc_lo", "rna2atac_acc_hi", "rna2atac_bal_acc", "rna2atac_macro_f1", "rna2atac_ARI",
           "rna2atac_NMI", "rna2atac_acc_shared_types", "rna2atac_guide_level_acc", "atac2rna_acc", "atac2rna_acc_lo",
           "atac2rna_acc_hi", "atac2rna_bal_acc", "atac2rna_macro_f1", "atac2rna_ARI", "atac2rna_NMI", "mean_acc", "foscttm"]
ALLCOMP = {"gpls", "gpls_gam"}                  # conditions that keep the numerically null component(s)
meta_cache = {}
def meta(s):
    if s not in meta_cache:
        d = os.path.join(a.old, "scenarios", s)
        meta_cache[s] = (pd.read_csv(os.path.join(d, "rna_meta.csv"))["celltype"].astype(str).values,
                         pd.read_csv(os.path.join(d, "atac_meta.csv"))["celltype"].astype(str).values)
    return meta_cache[s]

T = pd.read_csv(a.targets); T = T[T.block == "revision"]
rows, mrows, drows = [], [], []
for t in T.itertuples(index=False):
    s, g, m = t.scenario, t.guide, t.method
    base = m.split("@")[0]; sub = "@" in m
    od, nd = (os.path.join(r, "runs", s, g, base) for r in (a.old, a.new))
    r = {"scenario": s, "guide": g, "method": m, "fit_family": t.fit_family}
    try:
        z1o, z2o = pd.read_csv(od + "/Z1.csv").values, pd.read_csv(od + "/Z2.csv").values
        z1n, z2n = pd.read_csv(nd + "/Z1.csv").values, pd.read_csv(nd + "/Z2.csv").values
        io, inew = json.load(open(od + "/info.json")), json.load(open(nd + "/info.json"))
        mo = pd.read_csv(os.path.join(a.old, "runs", s, g, m, "metrics.csv")).iloc[0]
        mn = pd.read_csv(os.path.join(a.new, "runs", s, g, m, "metrics.csv")).iloc[0]
    except Exception as e:
        r.update(status="not_verified", cause=f"missing input: {e}"); rows.append(r); continue
    y1, y2 = meta(s)
    if sub:
        sel = pd.read_csv(os.path.join(a.old, "runs", s, g, "pamona", "cells.csv"))
        i1, i2 = sel["rna_idx"].dropna().astype(int).values, sel["atac_idx"].dropna().astype(int).values
        z1o, z2o, z1n, z2n, y1, y2 = z1o[i1], z2o[i2], z1n[i1], z2n[i2], y1[i1], y2[i2]
    r.update(dims_old=z1o.shape[1], dims_new=z1n.shape[1], n_rna=len(z1o), n_atac=len(z2o))
    if z1o.shape != z1n.shape or z2o.shape != z2n.shape:
        r.update(status="differs", cause="number of components or cells differs"); rows.append(r); continue
    do = np.atleast_1d(np.array(io.get("singular_values"), dtype=float)); dn = np.atleast_1d(np.array(inew.get("singular_values"), dtype=float))
    d = z1o.shape[1]
    nonnull = np.arange(d)[(do[:d] / do[0] > 1e-8)] if base in ALLCOMP else np.arange(d)
    null = np.setdiff1d(np.arange(d), nonnull)
    kk = len(nonnull)
    r.update(n_nonnull=kk, n_null=len(null),
             sv_max_rel_diff_nonnull=float(np.max(np.abs(dn[:kk] - do[:kk]) / do[:kk])),          # old stored with 10 digits
             null_sv_old=";".join(f"{v:.3g}" for v in do[kk:d]) if base in ALLCOMP else "",
             null_sv_new=";".join(f"{v:.3g}" for v in dn[kk:d]) if base in ALLCOMP else "",
             exact_scores=bool(np.array_equal(z1o, z1n) and np.array_equal(z2o, z2n)))
    sg = np.sign((z1o * z1n).sum(0) + (z2o * z2n).sum(0)); sg[sg == 0] = 1
    a1, a2 = z1n * sg, z2n * sg
    def stats(A, B):
        if A.size == 0: return 0.0, 0.0, True
        diff = np.abs(A - B)
        return float(diff.max()), float(np.linalg.norm(A - B) / max(np.linalg.norm(B), 1e-300)), \
               bool((diff <= 1e-10 + 1e-8 * np.maximum(np.abs(A), np.abs(B))).all())
    mx1, fr1, ok1 = stats(a1[:, nonnull], z1o[:, nonnull]); mx2, fr2, ok2 = stats(a2[:, nonnull], z2o[:, nonnull])
    r.update(n_sign_flips=int((sg[nonnull] < 0).sum()), max_abs_diff_nonnull=max(mx1, mx2), rel_frobenius_nonnull=max(fr1, fr2),
             within_tol_nonnull=ok1 and ok2)
    if len(null):
        c = [abs(np.corrcoef(z1o[:, j], z1n[:, j])[0, 1]) for j in null] + [abs(np.corrcoef(z2o[:, j], z2n[:, j])[0, 1]) for j in null]
        r.update(null_comp_abs_cor_min=float(np.nanmin(c)), null_comp_abs_cor_max=float(np.nanmax(c)))
    # predictions from the stored scores, as they are
    po, pn = knn_predict(z1o, z2o, y1, a.k), knn_predict(z1n, z2n, y1, a.k)
    qo, qn = knn_predict(z2o, z1o, y2, a.k), knn_predict(z2n, z1n, y2, a.k)
    r.update(pred_mismatch_rna2atac=int((po != pn).sum()), pred_mismatch_rate_rna2atac=float((po != pn).mean()),
             pred_mismatch_atac2rna=int((qo != qn).sum()), pred_mismatch_rate_atac2rna=float((qo != qn).mean()),
             acc_old_recomputed=float((po == y2).mean()), acc_new_recomputed=float((pn == y2).mean()))
    if len(null):                                # same non-null components in both versions
        po2, pn2 = knn_predict(z1o[:, nonnull], z2o[:, nonnull], y1, a.k), knn_predict(z1n[:, nonnull], z2n[:, nonnull], y1, a.k)
        qo2, qn2 = knn_predict(z2o[:, nonnull], z1o[:, nonnull], y2, a.k), knn_predict(z2n[:, nonnull], z1n[:, nonnull], y2, a.k)
        r.update(pred_mismatch_rna2atac_nonnull_only=int((po2 != pn2).sum()), pred_mismatch_atac2rna_nonnull_only=int((qo2 != qn2).sum()))
    # stored metrics
    md = {}
    for c in METRICS:
        if c in mo.index and c in mn.index and pd.notna(mo[c]) and pd.notna(mn[c]):
            md[c] = float(mn[c] - mo[c]); mrows.append({"scenario": s, "guide": g, "method": m, "metric": c, "old": float(mo[c]), "new": float(mn[c]), "diff": md[c]})
        elif (c in mo.index and pd.notna(mo[c])) != (c in mn.index and pd.notna(mn[c])):
            md[c] = np.nan
    r.update(max_abs_metric_diff=float(np.nanmax(np.abs(list(md.values())))) if md else np.nan,
             metric_presence_mismatch=bool(any(np.isnan(v) for v in md.values())),
             rna2atac_acc_old=float(mo["rna2atac_acc"]), rna2atac_acc_new=float(mn["rna2atac_acc"]),
             atac2rna_acc_old=float(mo["atac2rna_acc"]), atac2rna_acc_new=float(mn["atac2rna_acc"]),
             ci_overlap=bool(mn["rna2atac_acc_lo"] <= mo["rna2atac_acc_hi"] and mo["rna2atac_acc_lo"] <= mn["rna2atac_acc_hi"]),
             evaluator_consistent=bool(abs((po == y2).mean() - mo["rna2atac_acc"]) < 1e-12 and abs((pn == y2).mean() - mn["rna2atac_acc"]) < 1e-12))
    # dims sweep
    fo, fn = (os.path.join(root, "runs", s, g, m, "metrics_dims.csv") for root in (a.old, a.new))
    if os.path.exists(fo) and os.path.exists(fn):
        so, sn = pd.read_csv(fo), pd.read_csv(fn)
        j = so.merge(sn, on=["scenario", "guide", "method", "r"], suffixes=("_old", "_new"), how="outer", indicator=True)
        r["dims_sweep_rows_unmatched"] = int((j["_merge"] != "both").sum())
        for c in ("rna2atac_acc", "atac2rna_acc", "foscttm"):
            if c + "_old" in j:
                j["diff_" + c] = j[c + "_new"] - j[c + "_old"]
        j["is_nonnull_prefix"] = j["r"] <= kk
        dc = [c for c in j.columns if c.startswith("diff_")]
        r["dims_sweep_max_abs_diff_nonnull_prefix"] = float(np.nanmax(np.abs(j.loc[j.is_nonnull_prefix, dc].values))) if j.is_nonnull_prefix.any() else 0.0
        r["dims_sweep_max_abs_diff_with_null"] = float(np.nanmax(np.abs(j.loc[~j.is_nonnull_prefix, dc].values))) if (~j.is_nonnull_prefix).any() else 0.0
        drows.append(j.drop(columns="_merge"))
    elif os.path.exists(fo) != os.path.exists(fn):
        r["dims_sweep_rows_unmatched"] = -1
    same_pred = r["pred_mismatch_rna2atac"] == 0 and r["pred_mismatch_atac2rna"] == 0
    same_metric = (r["max_abs_metric_diff"] == 0 or (md and r["max_abs_metric_diff"] < 1e-12)) and not r["metric_presence_mismatch"] \
                  and r.get("dims_sweep_max_abs_diff_nonnull_prefix", 0) < 1e-12 and r.get("dims_sweep_max_abs_diff_with_null", 0) < 1e-12 \
                  and r.get("dims_sweep_rows_unmatched", 0) == 0
    if same_pred and same_metric:
        if r["exact_scores"]: r.update(status="exact", cause="")
        elif r["within_tol_nonnull"]:
            r.update(status="within_tolerance", cause="sign / rounding only" + ("; null component differs without effect" if len(null) else ""))
        else: r.update(status="differs", cause="unexplained: scores outside tolerance although predictions agree")
    else:
        if not r["within_tol_nonnull"]:
            r.update(status="differs", cause="unexplained: non-null scores outside tolerance")
        elif len(null) and r["pred_mismatch_rna2atac_nonnull_only"] == 0 and r["pred_mismatch_atac2rna_nonnull_only"] == 0 \
                and r.get("dims_sweep_max_abs_diff_nonnull_prefix", 0) < 1e-12:
            r.update(status="differs", cause="null component only: the arbitrary direction of the numerically null component(s) differs "
                     "between solvers and enters kNN after z-scoring; identical on the non-null components")
        elif not len(null):
            r.update(status="differs", cause="near-tie / neighbour boundary: scores within tolerance, no null component" if r["within_tol_nonnull"] else "unexplained")
        else:
            r.update(status="differs", cause="unexplained: differences remain on the non-null components")
    rows.append(r)

D = pd.DataFrame(rows); D.to_csv(f"{a.out}/diff_by_key.csv", index=False)
pd.DataFrame(mrows).to_csv(f"{a.out}/diff_metrics_long.csv", index=False)
if drows: pd.concat(drows, ignore_index=True).to_csv(f"{a.out}/diff_dims_sweep.csv", index=False)
D["base_method"] = D.method.str.replace("@pamonacells", "", regex=False) + np.where(D.method.str.contains("@"), " @pamonacells", "")
S = D.groupby("base_method").agg(
    n=("status", "size"), exact=("status", lambda v: (v == "exact").sum()), within_tolerance=("status", lambda v: (v == "within_tolerance").sum()),
    differs=("status", lambda v: (v == "differs").sum()), not_verified=("status", lambda v: (v == "not_verified").sum()),
    unexplained=("cause", lambda v: v.astype(str).str.startswith("unexplained").sum()),
    max_abs_score_diff_nonnull=("max_abs_diff_nonnull", "max"), max_rel_frobenius_nonnull=("rel_frobenius_nonnull", "max"),
    max_sv_rel_diff=("sv_max_rel_diff_nonnull", "max"),
    max_pred_mismatch_rate_rna2atac=("pred_mismatch_rate_rna2atac", "max"), mean_pred_mismatch_rate_rna2atac=("pred_mismatch_rate_rna2atac", "mean"),
    max_pred_mismatch_rate_atac2rna=("pred_mismatch_rate_atac2rna", "max"),
    max_abs_metric_diff=("max_abs_metric_diff", "max"),
    mean_acc_diff_rna2atac=("rna2atac_acc_new", lambda v: float((v - D.loc[v.index, "rna2atac_acc_old"]).mean())),
    max_abs_acc_diff_rna2atac=("rna2atac_acc_new", lambda v: float((v - D.loc[v.index, "rna2atac_acc_old"]).abs().max())),
    n_ci_not_overlapping=("ci_overlap", lambda v: int((~v.astype(bool)).sum())),
    evaluator_consistent=("evaluator_consistent", "all")).reset_index()
S.to_csv(f"{a.out}/diff_summary_by_method.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(S.to_string(index=False)); print(D.status.value_counts().to_dict()); print(D.cause.value_counts().to_dict())
