#!/usr/bin/env python3
# =============================================================================
# Fig. S6 (Organogenesis): germ-layer scoring of the four fixed predictions
# (guided-PLS with stage as metadata and 2 valid components, Seurat, Harmony,
# Scanorama) with the fixed cell-type -> germ-layer table
# (config/organogenesis_celltype_germ_layer.tsv), next to the earlier scoring,
# and of Pamona with the stage as prior (added 2026-12-24, workflow/figS6_pamona.sh).
# Pamona has no earlier scoring and no earlier measurement: its old_* columns are NA.
# No model is refitted and no prediction or embedding file is written.
#   1. hashes of all inputs; cell-ID checks (unique, same set, same order)
#   2. row order of every prediction file traced back to the cell IDs
#   3. earlier scoring rule reproduced from the existing metadata
#   4. new scoring: all ATAC cells in the denominator, 'Unknown' is an error
# Usage: python3 src/org_rescore_germ_layer.py [--publish] [--rds-order <csv>]
#   results go to output/final_v131/Organogenesis/germ_layer_rescore/ ; with
#   --publish the small tables are also copied to report/final_v131/tables/.
#   --rds-order: cell order of the two preprocessed .rds files (written by
#   src/org_rds_cell_order.R), used for the Seurat row-order check.
# =============================================================================
import os, sys, json, shutil, numpy as np, pandas as pd
from sklearn.neighbors import NearestNeighbors
sys.path.insert(0, "src"); import org_germ_layer as og

F = "output/final_v131"; TMP = os.environ.get("ORG_RESCORE_OUT", f"{F}/Organogenesis/germ_layer_rescore"); PUB = "report/final_v131/tables"; OLD = f"{PUB}/figS6_old_mapping"
os.makedirs(TMP, exist_ok=True)
publish = "--publish" in sys.argv
rds_order = sys.argv[sys.argv.index("--rds-order") + 1] if "--rds-order" in sys.argv else f"{TMP}/rds_cell_order.csv"
K = 11
METHODS = {"gPLS": (f"{F}/Organogenesis/guidedpls/stage/predicted_labels.csv", f"{F}/Organogenesis/guidedpls/stage/embeddings.csv"),
           "Seurat": ("output/Organogenesis/comparison/seurat/predicted_labels.csv", "output/Organogenesis/comparison/seurat/embeddings.csv"),
           "Harmony": ("output/Organogenesis/comparison/harmony/predicted_labels.csv", "output/Organogenesis/comparison/harmony/embeddings.csv"),
           "Scanorama": ("output/Organogenesis/comparison/scanorama/predicted_labels.csv", "output/Organogenesis/comparison/scanorama/embeddings.csv"),
           "Pamona": (f"{F}/Organogenesis/pamona_stage/predicted_labels.csv", f"{F}/Organogenesis/pamona_stage/embeddings.csv")}
ORIG4 = ["gPLS", "Seurat", "Harmony", "Scanorama"]        # the methods of the archived table; the earlier scoring and the earlier measurements exist only for these
PAMONA_COST = f"{F}/Organogenesis/pamona_stage/cost.json"
RNA_META = os.environ.get("ORG_RNA_META", "output/Organogenesis/preprocess/rna_metadata.csv");   # override only to test another cache state
ATAC_META = "output/Organogenesis/preprocess/atac_metadata.csv"

checks = []
def check(name, passed, detail=""):
    checks.append(dict(check=name, result="PASS" if passed else "FAIL", detail=str(detail))); print(("PASS  " if passed else "FAIL  ") + name + (f"  [{detail}]" if detail != "" else ""))
    if not passed: raise SystemExit(f"stopped at the first failed check: {name}")

# ----------------------------------------------------------------------------- 1. inputs
rna = pd.read_csv(RNA_META, dtype=str, keep_default_na=False); atac = pd.read_csv(ATAC_META, dtype=str, keep_default_na=False)
mapping, table = og.load_map()
ver = json.load(open(og.VERSION_FILE))
hashes = {p: og.sha256(p) for p in [RNA_META, ATAC_META, og.TABLE] + [f for v in METHODS.values() for f in v]}
check("ATAC cell IDs: none missing, all unique", (atac.cell_id != "").all() and atac.cell_id.is_unique, f"{len(atac)} cells")
check("ATAC cell IDs: the two ID columns of the metadata agree", (atac.cell_id == atac["cell.id"]).all())
check("RNA cell IDs: none missing, all unique", (rna.cell_id != "").all() and rna.cell_id.is_unique, f"{len(rna)} cells")
check("no missing cell type (RNA, ATAC) and no missing reference germ layer", (rna.celltype != "").all() and (atac.celltype != "").all() and (atac["Germ.layer"] != "").all())
truth = atac["Germ.layer"]
check("reference germ layers are the five classes of the label system", set(truth) <= set(og.CLASSES), dict(truth.value_counts()))
check("every RNA cell type is a key of the mapping table (exact string)", set(rna.celltype) <= set(mapping), f"{rna.celltype.nunique()} types")
rna_gl_new = og.apply_map(rna.celltype, mapping)

# ----------------------------------------------------------------------------- 2. row order of the prediction files
def vote(labels):                       # majority, ties -> alphabetically first (as which.max(table()) / np.unique in the generating scripts)
    u, c = np.unique(labels, return_counts=True); return u[np.argmax(c)]
def knn_labels(ref, qry, ref_lab):
    idx = NearestNeighbors(n_neighbors=K, algorithm="brute").fit(ref).kneighbors(qry, return_distance=False)
    return np.array([vote(ref_lab[i]) for i in idx])
rng = np.random.default_rng(42); pred = {}; order_rows = []
ord_rds = pd.read_csv(rds_order, dtype=str, keep_default_na=False) if os.path.exists(rds_order) else None
for m, (pf, ef) in METHODS.items():
    p = pd.read_csv(pf, dtype=str, keep_default_na=False); e = pd.read_csv(ef, dtype={"cell_id": str, "modality": str, "celltype": str}, keep_default_na=False)
    has_id = "cell_id" in p.columns                    # decided from the file itself
    if has_id:                                          # rows identified by cell ID and put in metadata order (duplicated, missing or extra IDs raise)
        p = pd.DataFrame({c: og.join_by_id(p.cell_id, p[c], atac.cell_id) for c in p.columns})
        check(f"{m}: prediction file carries cell IDs; aligned to the ATAC metadata by ID", list(p.cell_id) == list(atac.cell_id))
        if "predicted_germ_layer" in p.columns:
            check(f"{m}: stored germ layer = fixed table applied to the stored cell type", list(p.predicted_germ_layer) == list(p.predicted_celltype.map(mapping)))
    check(f"{m}: prediction file has one row per ATAC cell and no missing label", len(p) == len(atac) and (p.predicted_celltype != "").all(), len(p))
    check(f"{m}: predicted labels are RNA cell types of the mapping table", set(p.predicted_celltype) <= set(mapping), f"{p.predicted_celltype.nunique()} types")
    ea, er = e[e.modality == "ATAC"], e[e.modality == "RNA"]
    check(f"{m}: embedding cell IDs unique, same set as the metadata", e.cell_id.is_unique and set(ea.cell_id) == set(atac.cell_id) and set(er.cell_id) == set(rna.cell_id))
    check(f"{m}: embedding rows are in metadata order (RNA and ATAC)", list(ea.cell_id) == list(atac.cell_id) and list(er.cell_id) == list(rna.cell_id))
    check(f"{m}: cell types stored with the embedding equal the metadata (joined by ID)",
          list(og.join_by_id(ea.cell_id, ea.celltype, atac.cell_id)) == list(atac.celltype) and list(og.join_by_id(er.cell_id, er.celltype, rna.cell_id)) == list(rna.celltype))
    X = e.drop(columns=["cell_id", "modality", "celltype"]).to_numpy(float); Xr, Xa = X[(e.modality == "RNA").values], X[(e.modality == "ATAC").values]
    if m == "gPLS":                     # the job standardises each modality and component before the search (src/final_rank_utils.R)
        Xr = (Xr - Xr.mean(0)) / Xr.std(0, ddof=1); Xa = (Xa - Xa.mean(0)) / Xa.std(0, ddof=1)
    re = knn_labels(Xr, Xa, er.celltype.to_numpy()); stored = p.predicted_celltype.to_numpy()
    agree = float((re == stored).mean()); perm = float(np.mean([(re[rng.permutation(len(re))] == stored).mean() for _ in range(20)]))
    if m == "Seurat":
        # TransferData labels cannot be recomputed from the saved CCA embedding. The generating script writes predictions in the
        # order of the query object; evidence used here: (a) cell order of the .rds = metadata order, (b) the stored labels agree
        # with a kNN in the saved joint embedding far more often in this order than after shuffling the rows.
        if ord_rds is not None:
            check("Seurat: cell order of the preprocessed ATAC .rds (the query of TransferData) equals the metadata order", list(ord_rds[ord_rds.modality == "ATAC"].cell_id) == list(atac.cell_id))
            check("Seurat: cell order of the preprocessed RNA .rds equals the metadata order", list(ord_rds[ord_rds.modality == "RNA"].cell_id) == list(rna.cell_id))
        check("Seurat: stored labels agree with a kNN in its saved embedding much more in file order than after shuffling", agree > 3 * perm and agree > 0.3, f"{agree:.3f} vs {perm:.3f} shuffled")
        how = "code path (row order of the query object) + .rds cell order + agreement with embedding kNN vs shuffled rows; not an exact reproduction" if ord_rds is not None else "agreement with embedding kNN vs shuffled rows only (.rds order not checked)"
    else:
        check(f"{m}: labels recomputed from the saved embedding (rows identified by cell ID) equal the stored file", agree == 1.0 if m == "Pamona" else agree > 0.995, f"{int((re != stored).sum())} of {len(re)} differ; {perm:.3f} after shuffling")
        how = "labels recomputed by kNN (k = 11) from the saved embedding with cell IDs"
    order_rows.append(dict(method=m, prediction_file=pf, sha256=hashes[pf], n_rows=len(p), has_cell_id_column=has_id, agreement_with_embedding_knn=agree,
                           agreement_after_shuffling_rows=perm, n_labels_differing=int((re != stored).sum()), row_order_evidence=how))
    pred[m] = p.predicted_celltype.reset_index(drop=True)

# ----------------------------------------------------------------------------- 3. earlier scoring reproduced
# The earlier rule (src/build_org_fig4.R, src/final_tables.py at 99925f5) took, for each RNA cell type, the germ_layer column of the
# RNA metadata, which then held the dictionary of src/merge_rna.R. That mapping is archived by cell type (og.OLD_MAP_FILE) and is read
# from there. The germ_layer column of the current metadata is NOT used: it holds the old dictionary in a cache preprocessed before
# 2026-12-22 and the fixed table after a new preprocessing run, and the result must not depend on which of the two is on disk.
old_all = og.load_old_map(); hashes[og.OLD_MAP_FILE] = og.sha256(og.OLD_MAP_FILE)
old_map, new_present = og.maps_for(rna.celltype, old_all, mapping)
check("earlier mapping (archived by cell type): keys unique and exactly the RNA cell types of the metadata", set(old_all) == set(rna.celltype), f"{len(old_all)} keys")
check("earlier mapping = column old_germ_layer of the fixed table, for every cell type", all(table.set_index("celltype").old_germ_layer[c] == g for c, g in old_all.items()) and set(old_all) == set(table.celltype))
if "germ_layer" in rna.columns:
    col = rna.groupby("celltype").germ_layer.agg(lambda v: "|".join(sorted(set(v)))).to_dict()
    state = "earlier dictionary" if col == old_map else "fixed table" if col == new_present else "neither"
else: state = "absent"
print(f"NOTE  germ_layer column of {RNA_META}: {state} (informational; not used for any score)")
old_tab = pd.read_csv(f"{OLD}/figS6_organogenesis_methods.csv").set_index("method"); old_f1 = pd.read_csv(f"{OLD}/figS6_organogenesis_per_germ_layer_f1.csv")
res, cms, f1s = [], [], []
check("archived table holds exactly the four earlier methods", list(old_tab.index) == ORIG4 and set(old_f1.method) == set(ORIG4))
NA = float("nan")
for m in ORIG4:
    (so, cmo, pero), (sn, cmn, pern) = og.score_old_new(pred[m], truth, rna.celltype, old_all, mapping)
    check(f"{m}: earlier scoring reproduced (correct, denominator, predicted Unknown = archived table)",
          so["n_correct"] == old_tab.loc[m, "n_correct"] and so["denominator"] == old_tab.loc[m, "denominator"] and so["n_predicted_unknown"] == old_tab.loc[m, "n_predicted_germ_layer_Unknown"],
          f"{so['n_correct']} / {so['denominator']}, Unknown {so['n_predicted_unknown']}")
    of = old_f1[old_f1.method == m].set_index("germ_layer").f1
    check(f"{m}: earlier per-germ-layer F1 reproduced", np.allclose(pero.set_index("germ_layer").f1.reindex(of.index).values, of.values, atol=1e-12))
    check(f"{m}: confusion matrix (new) sums to all ATAC cells, diagonal = correct", int(cmn.values.sum()) == len(atac) == sn["denominator"] and int(np.trace(cmn.values[:, :5])) == sn["n_correct"])
    o = old_tab.loc[m]
    res.append(dict(order=int(o["order"]), method=m, guide=o["guide"], n_components=o["n_components"], germ_layer_accuracy=sn["accuracy"], n_correct=sn["n_correct"], denominator=sn["denominator"],
                    n_atac=len(atac), n_excluded_missing_truth=0, n_excluded_unmapped_prediction=0, n_predicted_germ_layer_Unknown=sn["n_predicted_unknown"],
                    mapped_prediction_rate=sn["mapped_prediction_rate"], n_mapped_predictions=sn["n_mapped_predictions"], aux_accuracy_among_mapped_predictions=sn["accuracy_among_mapped_predictions"],
                    old_germ_layer_accuracy=so["accuracy"], old_n_correct=so["n_correct"], old_n_predicted_germ_layer_Unknown=so["n_predicted_unknown"], old_mapped_prediction_rate=so["mapped_prediction_rate"],
                    old_aux_accuracy_among_mapped_predictions=so["accuracy_among_mapped_predictions"], old_n_mapped_predictions=so["n_mapped_predictions"],
                    celltype_accuracy=float((pred[m] == atac.celltype).mean()), mapping_version=ver["version"], mapping_sha256=ver["sha256"], prediction_source=o["prediction_source"],
                    prediction_sha256=hashes[METHODS[m][0]], wall_s=o["wall_s"], peak_memory_gb=o["peak_memory_gb"], cost_scope=o["cost_scope"], cost_source=o["cost_source"]))
    for lab, cm in (("old", cmo), ("new", cmn)):
        l = cm.stack().rename("n").reset_index(); l.insert(0, "mapping", lab); l.insert(0, "method", m); cms.append(l)
    j = pern.merge(pero[["germ_layer", "f1", "n_predicted"]].rename(columns={"f1": "old_f1", "n_predicted": "old_n_predicted"}), on="germ_layer"); j.insert(0, "method", m); f1s.append(j)
# Pamona: scored with the fixed table only. No earlier scoring and no earlier measurement exist; those fields are NA.
m = "Pamona"; cost = json.load(open(PAMONA_COST)); hashes[PAMONA_COST] = og.sha256(PAMONA_COST); pi = cost["pamona"]
sn, cmn, pern = og.score(pred[m].map(mapping), truth)
check("Pamona: run on all cells (no subsample), stage prior 0.5, 30 dimensions", pi["subsampled"] is False and pi["n1"] == len(rna) and pi["n2"] == len(atac) and pi["guide"] == "stage" and pi["gamma"] == 0.5 and pi["output_dim"] == 30,
      f"{pi['n1']} x {pi['n2']}, seed {pi['seed']}, internal seed {pi['pamona_internal_seed']}")
check("Pamona: confusion matrix sums to all ATAC cells, diagonal = correct", int(cmn.values.sum()) == len(atac) == sn["denominator"] and int(np.trace(cmn.values[:, :5])) == sn["n_correct"])
tline = [float(x) for x in open(cost["time_file"]).read().split()]
check("Pamona: time and memory are the values of the one timed run (/usr/bin/time, kB / 1024^2)", cost["wall_s"] == tline[0] and cost["peak_memory_gb"] == tline[1] / 1024**2 and cost["runs"] == 1, f"{tline[0]} s, {tline[1] / 1024**2:.2f} GB")
res.append(dict(order=5, method=m, guide="stage (3 categories), as prior", n_components=float(pi["output_dim"]), germ_layer_accuracy=sn["accuracy"], n_correct=sn["n_correct"], denominator=sn["denominator"],
                n_atac=len(atac), n_excluded_missing_truth=0, n_excluded_unmapped_prediction=0, n_predicted_germ_layer_Unknown=sn["n_predicted_unknown"],
                mapped_prediction_rate=sn["mapped_prediction_rate"], n_mapped_predictions=sn["n_mapped_predictions"], aux_accuracy_among_mapped_predictions=sn["accuracy_among_mapped_predictions"],
                old_germ_layer_accuracy=NA, old_n_correct=NA, old_n_predicted_germ_layer_Unknown=NA, old_mapped_prediction_rate=NA, old_aux_accuracy_among_mapped_predictions=NA, old_n_mapped_predictions=NA,
                celltype_accuracy=float((pred[m] == atac.celltype).mean()), mapping_version=ver["version"], mapping_sha256=ver["sha256"], prediction_source=METHODS[m][0],
                prediction_sha256=hashes[METHODS[m][0]], wall_s=cost["wall_s"], peak_memory_gb=cost["peak_memory_gb"],
                cost_scope=f"embedding step only: read 30 PCs per modality, Pamona, write; PCA, label transfer and UMAP not included; {cost['threads']} threads; one run (/usr/bin/time)", cost_source=cost["time_file"]))
l = cmn.stack().rename("n").reset_index(); l.insert(0, "mapping", "new"); l.insert(0, "method", m); cms.append(l)
j = pern.assign(old_f1=NA, old_n_predicted=NA); j.insert(0, "method", m); f1s.append(j)
res = pd.DataFrame(res); cms = pd.concat(cms); f1s = pd.concat(f1s)
for c in ("old_n_correct", "old_n_predicted_germ_layer_Unknown", "old_n_mapped_predictions"): res[c] = res[c].astype("Int64")       # integer counts, NA for Pamona
f1s["old_n_predicted"] = f1s["old_n_predicted"].astype("Int64")
check("cost columns of the four earlier methods are copied unchanged from the archived table (no re-measurement)", res.set_index("method").loc[ORIG4, ["wall_s", "peak_memory_gb", "cost_scope"]].equals(old_tab.loc[ORIG4, ["wall_s", "peak_memory_gb", "cost_scope"]]))
check("Pamona has no earlier scoring and no earlier measurement (old_* fields are NA)", res.set_index("method").loc["Pamona", [c for c in res.columns if c.startswith("old_")]].isna().all() and f1s[f1s.method == "Pamona"].old_f1.isna().all() and not ((cms.method == "Pamona") & (cms.mapping == "old")).any())

# ----------------------------------------------------------------------------- 4. RNA side: what is mapped
# counts come from the cell-type column of the metadata (not from the rna_cells column of the table, not from a germ_layer column)
nct = rna.celltype.value_counts()
check("cell counts per type in the table = counts in the RNA metadata", all(int(r_.rna_cells) == int(nct.get(r_.celltype, 0)) for r_ in table.itertuples()))
cur = table.assign(n=table.celltype.map(nct).fillna(0).astype(int), old_from_archive=table.celltype.map(old_all)); cur = cur[cur.n > 0]
summ = []
for lab, col in (("old", "old_from_archive"), ("new", "germ_layer")):
    mp = cur[cur[col] != og.UNKNOWN]
    summ.append(dict(mapping=lab, rna_celltypes=len(cur), rna_cells=int(cur.n.sum()), celltypes_mapped=len(mp), cells_mapped=int(mp.n.sum()), celltypes_unknown=len(cur) - len(mp), cells_unknown=int(cur.n.sum() - mp.n.sum()),
                     **{f"celltypes_{c}": int((mp[col] == c).sum()) for c in og.CLASSES}, **{f"cells_{c}": int(mp.n[mp[col] == c].sum()) for c in og.CLASSES}))
summ = pd.DataFrame(summ)
check("RNA germ layer from the table equals the table counts (cells)", int((rna_gl_new != og.UNKNOWN).sum()) == int(summ.cells_mapped[1]))
noclass = [c for c in og.CLASSES if (truth == c).any() and not (cur.germ_layer == c).any()]
check("every reference class has at least one RNA cell type mapped to it (otherwise it cannot be predicted)", not noclass, noclass if noclass else "all five")

# ----------------------------------------------------------------------------- 5. diagnostics (not used for the figure)
# The table was fixed before these were computed; they only show how much the unresolved types and the class sizes matter.
sens = []
unres = list(table[table.status == "unresolved"].celltype)
alts = {"fixed table (used)": {}, "diagnostic: Neuromesodermal progenitors = Neuroectoderm (RNA atlas authors' group)": {"Neuromesodermal progenitors": "Neuroectoderm"},
        "diagnostic: Neuromesodermal progenitors = Mesoderm (name as listed in the ATAC metadata)": {"Neuromesodermal progenitors": "Mesoderm"}}
for lab, ch in alts.items():
    assert set(ch) <= set(unres); mp = {**mapping, **ch}
    for m in METHODS:
        sc_, _, _ = og.score(pred[m].map(mp), truth)
        sens.append(dict(variant=lab, method=m, n_correct=sc_["n_correct"], denominator=sc_["denominator"], accuracy=sc_["accuracy"], n_predicted_unknown=sc_["n_predicted_unknown"]))
# stage-wise majority germ layer of the RNA cells (guide-only reference at the germ-layer level); reference labels only for scoring
st_tab, st_sum, st_pred = og.stage_majority(rna.Stage, rna.celltype, atac.Stage, truth, mapping)
st_tab = st_tab.assign(rule="per stage: most frequent germ layer among the RNA cells (fixed table applied to each RNA cell); assigned to all ATAC cells of the stage",
                       n_correct_total=st_sum["n_correct"], denominator_total=st_sum["denominator"], accuracy_total=st_sum["accuracy"])
check("stage-wise majority: every ATAC cell received a label and all cells are in the denominator", st_sum["denominator"] == len(atac) and st_tab.n_atac.sum() == len(atac) and st_tab.n_atac_correct.sum() == st_sum["n_correct"])
sens.append(dict(variant="reference: stage-wise majority germ layer of the RNA cells, assigned to the ATAC cells of the same stage", method="(guide only)", n_correct=st_sum["n_correct"], denominator=st_sum["denominator"], accuracy=st_sum["accuracy"], n_predicted_unknown=st_sum["n_predicted_unknown"]))
maj = truth.value_counts().sort_index().idxmax(); sc_, _, _ = og.score([maj] * len(truth), truth)
sens.append(dict(variant=f"reference: every cell predicted as the largest class of the ATAC reference labels ({maj}; uses the reference, shown for comparison only)", method="(constant)", n_correct=sc_["n_correct"], denominator=sc_["denominator"], accuracy=sc_["accuracy"], n_predicted_unknown=0))
sens = pd.DataFrame(sens)

# ----------------------------------------------------------------------------- outputs
sens.to_csv(f"{TMP}/figS6_diagnostics_not_used.csv", index=False)
st_tab.to_csv(f"{TMP}/figS6_stage_majority_baseline.csv", index=False)
res.to_csv(f"{TMP}/figS6_organogenesis_methods.csv", index=False)
f1s[["method", "germ_layer", "f1", "precision", "recall", "n_true", "n_predicted", "tp", "old_f1", "old_n_predicted"]].to_csv(f"{TMP}/figS6_organogenesis_per_germ_layer_f1.csv", index=False)
cms.to_csv(f"{TMP}/figS6_organogenesis_confusion.csv", index=False)
table[["celltype", "germ_layer", "status", "old_germ_layer", "rna_cells", "source_group"]].to_csv(f"{TMP}/figS6_celltype_to_germ_layer_map.csv", index=False)
summ.to_csv(f"{TMP}/figS6_rna_mapping_summary.csv", index=False)
pd.DataFrame(order_rows).to_csv(f"{TMP}/figS6_prediction_row_order_checks.csv", index=False)
pd.DataFrame(checks).to_csv(f"{TMP}/figS6_rescore_checks.csv", index=False)
json.dump(dict(mapping_version=ver, input_sha256=hashes), open(f"{TMP}/inputs.json", "w"), indent=1)
after = {p: og.sha256(p) for p in hashes}
assert after == hashes, "an input file changed during the run"
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(summ[["mapping", "celltypes_mapped", "cells_mapped", "celltypes_unknown", "cells_unknown"]].to_string(index=False))
print(res[["method", "old_n_correct", "n_correct", "denominator", "old_germ_layer_accuracy", "germ_layer_accuracy", "old_n_predicted_germ_layer_Unknown", "n_predicted_germ_layer_Unknown", "aux_accuracy_among_mapped_predictions", "n_mapped_predictions"]].round(4).to_string(index=False))
print(sens.round(4).to_string(index=False)); print(st_tab.drop(columns='rule').to_string(index=False))
print(f1s.pivot(index="germ_layer", columns="method", values="f1")[list(METHODS)].round(3).to_string())
if publish:
    for f in ("figS6_organogenesis_methods.csv", "figS6_organogenesis_per_germ_layer_f1.csv", "figS6_organogenesis_confusion.csv", "figS6_celltype_to_germ_layer_map.csv",
              "figS6_rna_mapping_summary.csv", "figS6_prediction_row_order_checks.csv", "figS6_rescore_checks.csv", "figS6_diagnostics_not_used.csv", "figS6_stage_majority_baseline.csv"):
        shutil.copyfile(f"{TMP}/{f}", f"{PUB}/{f}")
    print("published to", PUB)
