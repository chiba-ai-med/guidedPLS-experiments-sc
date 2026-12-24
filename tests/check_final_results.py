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
# (a) the EARLIER scoring (germ layer = dictionary column of the RNA metadata) is reproduced against the archived tables;
# (b) the CURRENT scoring (fixed table, config/organogenesis_celltype_germ_layer.tsv) is recomputed here with code that does not
#     use src/org_germ_layer.py (plain csv reader, explicit loops; F1 from scikit-learn). The two are checked separately.
import csv, hashlib, subprocess
from sklearn.metrics import f1_score
s6 = pd.read_csv(f"{T}/figS6_organogenesis_methods.csv").set_index("method"); s6old = pd.read_csv(f"{T}/figS6_old_mapping/figS6_organogenesis_methods.csv").set_index("method")
orna = pd.read_csv("output/Organogenesis/preprocess/rna_metadata.csv"); oatac = pd.read_csv("output/Organogenesis/preprocess/atac_metadata.csv")
OPRED = {"gPLS": f"{F}/Organogenesis/guidedpls/stage/predicted_labels.csv", "Seurat": "output/Organogenesis/comparison/seurat/predicted_labels.csv",
         "Harmony": "output/Organogenesis/comparison/harmony/predicted_labels.csv", "Scanorama": "output/Organogenesis/comparison/scanorama/predicted_labels.csv"}
# earlier mapping: the archived table, by cell type. The germ_layer column of the RNA metadata is not used anywhere below
# (it holds the earlier dictionary or the fixed table, depending on when the preprocessing was run).
with open(f"{T}/figS6_old_mapping/figS6_celltype_to_germ_layer_map.csv", newline="") as fh: old_rows = list(csv.DictReader(fh))
check("Organogenesis, earlier mapping (archived): keys unique and exactly the 67 RNA cell types", len({r_["celltype"] for r_ in old_rows}) == len(old_rows) == 67 and {r_["celltype"] for r_ in old_rows} == set(orna.celltype))
ct2gl = {r_["celltype"]: r_["germ_layer"] for r_ in old_rows}
def germ_acc(f, mp=ct2gl):
    p = pd.read_csv(f).predicted_celltype.values; t = oatac["Germ.layer"].values; n = ok = unk = 0
    for a_, b_ in zip(p, t):
        assert a_ in mp and isinstance(b_, str); n += 1; ok += mp[a_] == b_; unk += mp[a_] == "Unknown"
    return ok / n, n, ok, unk
selo = json.load(open(f"{F}/Organogenesis/guidedpls/stage/selection.json")); do = np.array(selo["singular_values"])
check("Organogenesis: 2 of 3 components used (d_i/d_1 > 1e-8)", selo["columns_used"] == [1, 2] and len(do) == 3, np.round(do / do[0], 6).tolist())
# --- (a) earlier scoring
a3 = germ_acc("output/v1.3.1/main/Organogenesis/guidedpls/stage/predicted_labels.csv")[0]; a_old = germ_acc("output/Organogenesis/guidedpls/stage/predicted_labels.csv")[0]
check("Organogenesis, earlier scoring: reproduces the earlier all-component values (0.2801, 0.2706)", abs(a3 - 0.2801) < 5e-5 and abs(a_old - 0.2706) < 5e-5, f"{a3:.4f}, {a_old:.4f}")
OLD_REF = {"gPLS": (2662, 4139), "Seurat": (4807, 4685), "Harmony": (2253, 7238), "Scanorama": (2952, 6867)}     # task description: correct, predicted Unknown (comparison only)
for lab, f in OPRED.items():
    av, nv, okv, unkv = germ_acc(f)
    check(f"Organogenesis {lab}, earlier scoring: archived table reproduced from the unchanged prediction file", okv == s6old.loc[lab, "n_correct"] and nv == s6old.loc[lab, "denominator"] == 9977
          and unkv == s6old.loc[lab, "n_predicted_germ_layer_Unknown"] and okv == s6.loc[lab, "old_n_correct"], f"{okv} / {nv}, Unknown {unkv}")
    check(f"Organogenesis {lab}, earlier scoring: equals the reference counts", (okv, unkv) == OLD_REF[lab], f"{okv}, {unkv}")
check("Organogenesis, earlier dictionary: 28 of 67 RNA cell types (4,798 of 10,000 cells) had a germ layer; none was 'ExE embryo'",
      sum(v != "Unknown" for v in ct2gl.values()) == 28 and len(ct2gl) == 67 and sum(ct2gl[c] != "Unknown" for c in orna.celltype) == 4798 and "ExE embryo" not in set(ct2gl.values()))
# --- (b) current scoring
with open("config/organogenesis_celltype_germ_layer.tsv", newline="") as fh: rows_ = list(csv.DictReader(fh, delimiter="\t"))
keys = [r_["celltype"] for r_ in rows_]; newmap = {r_["celltype"]: r_["germ_layer"] for r_ in rows_}
ver = json.load(open("config/organogenesis_celltype_germ_layer.version.json")); h_tab = hashlib.sha256(open("config/organogenesis_celltype_germ_layer.tsv", "rb").read()).hexdigest()
check("Organogenesis table: file hash = pinned version = version recorded in the Fig. S6 table", h_tab == ver["sha256"] and set(s6.mapping_sha256) == {h_tab}, f"version {ver['version']}, {h_tab[:12]}")
check("Organogenesis table: keys unique, also after lower-casing / removing punctuation", len(set(keys)) == len(keys) and len({"".join(ch for ch in k.lower() if ch.isalnum()) for k in keys}) == len(keys), len(keys))
check("Organogenesis table: covers exactly the 67 RNA cell types; values are the five reference classes or Unknown", set(keys) == set(orna.celltype) and set(newmap.values()) <= set(oatac["Germ.layer"]) | {"Unknown"})
unres = sorted(k for k, v in newmap.items() if v == "Unknown"); ncell = orna.celltype.map(newmap)
check("Organogenesis table: 65 types / 9,693 cells mapped, 2 types / 307 cells unresolved", len(unres) == 2 and int((ncell != "Unknown").sum()) == 9693 and int((ncell == "Unknown").sum()) == 307, unres)
check("Organogenesis table: every reference class can be predicted (has an RNA cell type)", set(oatac["Germ.layer"]) <= set(newmap.values()))
check("Organogenesis table: its column old_germ_layer equals the archived earlier mapping", all(r_["old_germ_layer"] == ct2gl[r_["celltype"]] for r_ in rows_))
# both scorings recomputed twice: with the metadata as it is, and with its germ_layer column replaced by the other dictionary (in memory)
def pair_counts(meta):
    out = []
    for f in OPRED.values():
        p_ = pd.read_csv(f).predicted_celltype; assert set(meta.celltype) >= set(p_)
        out.append((int((p_.map(ct2gl).values == oatac["Germ.layer"].values).sum()), int((p_.map(newmap).values == oatac["Germ.layer"].values).sum())))
    return out
alt_old = orna.assign(germ_layer=orna.celltype.map(ct2gl)); alt_new = orna.assign(germ_layer=orna.celltype.map(newmap))
check("Organogenesis: (earlier, current) correct counts identical for old-style and new-style RNA metadata", pair_counts(alt_old) == pair_counts(alt_new) == pair_counts(orna) == [(2662, 4158), (4807, 8601), (2253, 7275), (2952, 7021)], pair_counts(orna))
# stage-wise majority germ layer of the RNA cells, recomputed with explicit loops (reference labels only for scoring)
stg = {}
for st_, ct_ in zip(orna.Stage, orna.celltype): stg.setdefault(st_, collections.Counter())[newmap[ct_]] += 1
maj_st = {st_: max(sorted(c_), key=lambda k_: c_[k_]) for st_, c_ in stg.items()}
n_ok_st = sum(maj_st[st_] == g_ for st_, g_ in zip(oatac.Stage, oatac["Germ.layer"])); smt = pd.read_csv(f"{T}/figS6_stage_majority_baseline.csv").set_index("stage")
check("Organogenesis stage-wise majority: no tie; Mesoderm at each stage with 1377 / 1022 / 2485 RNA cells (reference counts)",
      all(sorted(c_.values())[-1] > sorted(c_.values())[-2] for c_ in stg.values()) and maj_st == {"E8.5": "Mesoderm", "E9.5": "Mesoderm", "E10.5": "Mesoderm"}
      and [stg[s_]["Mesoderm"] for s_ in ("E8.5", "E9.5", "E10.5")] == [1377, 1022, 2485], {s_: dict(c_) for s_, c_ in stg.items()})
check("Organogenesis stage-wise majority: 6487 / 9977 = 0.650 and equal to the table", n_ok_st == 6487 == int(smt.n_correct_total.iloc[0]) and len(oatac) == 9977 == int(smt.denominator_total.iloc[0])
      and all(smt.loc[s_, "majority_germ_layer"] == maj_st[s_] and smt.loc[s_, "n_rna_majority"] == stg[s_][maj_st[s_]] for s_ in maj_st), f"{n_ok_st / len(oatac):.4f}")
f1t = pd.read_csv(f"{T}/figS6_organogenesis_per_germ_layer_f1.csv"); cmt = pd.read_csv(f"{T}/figS6_organogenesis_confusion.csv"); classes = sorted(set(oatac["Germ.layer"]))
for lab, f in OPRED.items():
    av, nv, okv, unkv = germ_acc(f, newmap)
    check(f"Organogenesis {lab}: germ-layer accuracy re-computed = table (all 9,977 cells in the denominator)", okv == s6.loc[lab, "n_correct"] and nv == s6.loc[lab, "denominator"] == len(oatac) == 9977
          and abs(av - s6.loc[lab, "germ_layer_accuracy"]) < 1e-12 and unkv == s6.loc[lab, "n_predicted_germ_layer_Unknown"], f"{okv} / {nv} = {av:.4f}, Unknown {unkv}")
    pg = [newmap[x] for x in pd.read_csv(f).predicted_celltype]; tt = list(oatac["Germ.layer"])
    f1i = f1_score(tt, pg, labels=classes, average=None, zero_division=0); ft = f1t[f1t.method == lab].set_index("germ_layer").f1.reindex(classes).values
    c_new = cmt[(cmt.method == lab) & (cmt.mapping == "new")]; cnt = collections.Counter(zip(tt, pg))
    check(f"Organogenesis {lab}: per-germ-layer F1 and confusion matrix re-computed = tables; sum = 9,977, diagonal = correct", np.allclose(f1i, ft, atol=1e-12) and int(c_new.n.sum()) == 9977
          and int(c_new[c_new["true"] == c_new.predicted].n.sum()) == okv and all(int(r_.n) == cnt.get((r_["true"], r_.predicted), 0) for _, r_ in c_new.iterrows()) and "Unknown" in set(c_new.predicted))
    check(f"Organogenesis {lab}: time and memory are the archived values (not re-measured)", s6.loc[lab, "wall_s"] == s6old.loc[lab, "wall_s"] and s6.loc[lab, "peak_memory_gb"] == s6old.loc[lab, "peak_memory_gb"])
inp = json.load(open(f"{F}/Organogenesis/germ_layer_rescore/inputs.json"))["input_sha256"]
check("Organogenesis: prediction files have the hashes recorded by the re-scoring run and by the table", all(hashlib.sha256(open(f, "rb").read()).hexdigest() == inp[f] == s6.loc[lab, "prediction_sha256"] for lab, f in OPRED.items()))
oc = pd.read_csv(f"{T}/figS6_prediction_row_order_checks.csv").set_index("method")
check("Organogenesis: row order of the prediction files (no cell-ID column) verified against cell IDs", all(oc.loc[m_, "n_labels_differing"] == 0 for m_ in ("gPLS", "Harmony", "Scanorama")) and oc.loc["Seurat", "agreement_with_embedding_knn"] > 3 * oc.loc["Seurat", "agreement_after_shuffling_rows"],
      "gPLS / Harmony / Scanorama: labels recomputed from embeddings with IDs, 0 differ; Seurat: code path + .rds order + agreement test, not an exact reproduction")
eo = pd.read_csv(f"{F}/Organogenesis/guidedpls/stage/embeddings.csv"); co = [c for c in eo.columns if c.startswith("gPLS_")]
po, _ = knn_vote(zs(eo[eo.modality == "RNA"][co].values), zs(eo[eo.modality == "ATAC"][co].values), orna.celltype.values)
pr_o = pd.read_csv(OPRED["gPLS"]).predicted_celltype.values
check("Organogenesis: embedding file (UMAP input) has the 2 used columns and gives the same labels", co == ["gPLS_1", "gPLS_2"] and (po != pr_o).mean() < 0.002, f"{int((po != pr_o).sum())} of {len(po)} labels differ (near-ties in 2 dimensions)")

# --- five methods of Fig. S6 (Pamona with the stage as prior added 2026-12-24)
REF5 = {"gPLS": (4158, 225), "Seurat": (8601, 202), "Harmony": (7275, 0), "Scanorama": (7021, 2)}        # correct of 9,977, predicted Unknown (fixed regression values)
check("Fig. S6 table: five methods in the order gPLS, Seurat, Harmony, Scanorama, Pamona; denominator 9,977 everywhere", list(s6.index) == ["gPLS", "Seurat", "Harmony", "Scanorama", "Pamona"] and (s6.denominator == 9977).all() and (s6.n_atac == 9977).all())
check("Fig. S6 table: the four earlier methods keep their counts and displayed accuracies (0.417, 0.862, 0.729, 0.704)",
      all((int(s6.loc[m_, "n_correct"]), int(s6.loc[m_, "n_predicted_germ_layer_Unknown"])) == v_ for m_, v_ in REF5.items()) and [f"{s6.loc[m_, 'germ_layer_accuracy']:.3f}" for m_ in REF5] == ["0.417", "0.862", "0.729", "0.704"])
PD = f"{F}/Organogenesis/pamona_stage"
m1p = pd.read_csv(f"{PD}/scenario/rna_meta.csv", dtype=str); m2p = pd.read_csv(f"{PD}/scenario/atac_meta.csv", dtype=str)
check("Pamona fit metadata: cell_id and guide_stage only (no cell type, germ layer or reference label); IDs and stage = preprocessing metadata, in order",
      list(m1p.columns) == list(m2p.columns) == ["cell_id", "guide_stage"] and list(m1p.cell_id) == list(orna.cell_id) and list(m2p.cell_id) == list(oatac.cell_id)
      and list(m1p.guide_stage) == list(orna.Stage) and list(m2p.guide_stage) == list(oatac.Stage))
stc = {s_: (int((m1p.guide_stage == s_).sum()), int((m2p.guide_stage == s_).sum())) for s_ in ("E8.5", "E9.5", "E10.5")}
check("Pamona fit: stage counts RNA / ATAC = 3,003 / 2,902, 2,063 / 2,685, 4,934 / 4,390", stc == {"E8.5": (3003, 2902), "E9.5": (2063, 2685), "E10.5": (4934, 4390)}, stc)
pinfo = json.load(open(f"{PD}/fit/info.json")); cells_p = pd.read_csv(f"{PD}/fit/cells.csv")
check("Pamona fit: all cells (no subsample), settings as the full-size run of Fig. 4", pinfo["subsampled"] is False and (pinfo["n1"], pinfo["n2"]) == (10000, 9977) and pinfo["guide"] == "stage"
      and (pinfo["gamma"], pinfo["n_neighbors"], pinfo["epsilon"], pinfo["Lambda"], pinfo["output_dim"], pinfo["seed"], pinfo["pamona_internal_seed"]) == (0.5, 10, 0.001, 1.0, 30, 42, 666))
check("Pamona fit: index list holds every cell once per column (10,000 RNA, 9,977 ATAC; the columns are checked separately)",
      np.array_equal(cells_p.rna_idx.dropna().astype(int).values, np.arange(10000)) and np.array_equal(cells_p.atac_idx.dropna().astype(int).values, np.arange(9977)) and len(cells_p.dropna()) == 9977)
Zp1 = pd.read_csv(f"{PD}/fit/Z1.csv").values; Zp2 = pd.read_csv(f"{PD}/fit/Z2.csv").values
ep = pd.read_csv(f"{PD}/embeddings.csv"); cp = [c for c in ep.columns if c.startswith("Pamona_")]; epr, epa = ep[ep.modality == "RNA"], ep[ep.modality == "ATAC"]
check("Pamona embedding: 10,000 x 30 and 9,977 x 30, all finite; the file with cell IDs holds the same values in metadata order",
      Zp1.shape == (10000, 30) and Zp2.shape == (9977, 30) and np.isfinite(Zp1).all() and np.isfinite(Zp2).all() and len(cp) == 30 and ep.cell_id.is_unique
      and list(epr.cell_id) == list(orna.cell_id) and list(epa.cell_id) == list(oatac.cell_id) and np.allclose(epr[cp].values, Zp1, rtol=0, atol=1e-12) and np.allclose(epa[cp].values, Zp2, rtol=0, atol=1e-12))
pp = pd.read_csv(f"{PD}/predicted_labels.csv"); idp = {c_: i_ for i_, c_ in enumerate(pp.cell_id)}
check("Pamona predictions: one row per ATAC cell with its cell ID (unique, same set as the metadata)", "cell_id" in pp.columns and len(idp) == len(pp) == 9977 and set(idp) == set(oatac.cell_id))
pct = [pp.predicted_celltype.iloc[idp[c_]] for c_ in oatac.cell_id]                 # aligned by cell ID
ct_by_id = dict(zip(orna.cell_id, orna.celltype))
pk, _ = knn_vote(epr[cp].values, epa[cp].values, [ct_by_id[c_] for c_ in epr.cell_id])       # 30 dimensions as they are (no re-standardisation), Euclidean, k = 11, vote on cell types
check("Pamona predictions: rebuilt from the saved embedding (independent kNN, ties alphabetical) = stored labels, all 9,977", list(pk) == pct, f"{int(sum(a_ != b_ for a_, b_ in zip(pk, pct)))} differ")
pgl = [newmap[x] for x in pct]; ttp = list(oatac["Germ.layer"]); okp = sum(a_ == b_ for a_, b_ in zip(pgl, ttp)); unkp = sum(a_ == "Unknown" for a_ in pgl)
check("Pamona: germ-layer accuracy re-computed = table (cell type voted first, then the fixed table; Unknown = error; denominator 9,977)",
      okp == s6.loc["Pamona", "n_correct"] and unkp == s6.loc["Pamona", "n_predicted_germ_layer_Unknown"] and abs(okp / 9977 - s6.loc["Pamona", "germ_layer_accuracy"]) < 1e-12
      and list(pp.predicted_germ_layer.iloc[[idp[c_] for c_ in oatac.cell_id]]) == pgl, f"{okp} / 9977 = {okp / 9977:.4f}, Unknown {unkp}")
f1p = f1_score(ttp, pgl, labels=classes, average=None, zero_division=0); c_p = cmt[cmt.method == "Pamona"]; cntp = collections.Counter(zip(ttp, pgl))
check("Pamona: per-germ-layer F1 and confusion matrix re-computed = tables; sum = 9,977; Unknown column present", np.allclose(f1p, f1t[f1t.method == "Pamona"].set_index("germ_layer").f1.reindex(classes).values, atol=1e-12)
      and int(c_p.n.sum()) == 9977 and all(int(r_.n) == cntp.get((r_["true"], r_.predicted), 0) for _, r_ in c_p.iterrows()) and "Unknown" in set(c_p.predicted))
check("Pamona: no earlier scoring and no earlier measurement (old fields NA, no 'old' confusion rows, not in the archived table)",
      s6.loc["Pamona", [c for c in s6.columns if c.startswith("old_")]].isna().all() and f1t[f1t.method == "Pamona"].old_f1.isna().all() and set(c_p.mapping) == {"new"} and "Pamona" not in s6old.index
      and len(s6old) == 4 and set(f1t.method) == set(s6.index) and len(f1t) == 25)
tl = [float(x) for x in open(f"{PD}/logs/pamona.time").read().split()]
check("Pamona: time and memory in the table = the one timed run of the embedding step (kB / 1024^2)", s6.loc["Pamona", "wall_s"] == tl[0] and abs(s6.loc["Pamona", "peak_memory_gb"] - tl[1] / 1024**2) < 1e-12
      and "embedding step only" in s6.loc["Pamona", "cost_scope"] and "one run" in s6.loc["Pamona", "cost_scope"], f"{tl[0]:.1f} s, {tl[1] / 1024**2:.2f} GB")
check("Pamona: prediction file has the hash recorded by the scoring run and by the table", hashlib.sha256(open(f"{PD}/predicted_labels.csv", "rb").read()).hexdigest() == inp[f"{PD}/predicted_labels.csv"] == s6.loc["Pamona", "prediction_sha256"])
check("Fig. S6 row-order table: cell-ID column detected from the files (Pamona yes, the four earlier files no)", list(oc.index) == list(s6.index) and bool(oc.loc["Pamona", "has_cell_id_column"]) and not oc.loc[list(REF5), "has_cell_id_column"].any()
      and oc.loc["Pamona", "n_labels_differing"] == 0)
# coordinates that are drawn (written by src/final_figures.R)
pc_ = pd.read_csv(f"{F}/Organogenesis/figS6_plotted_coords.csv"); kc = pd.read_csv(f"{F}/Organogenesis/figS6_umap_coords.csv"); kp = pd.read_csv(f"{F}/Organogenesis/figS6_umap_coords_pamona.csv")
def xy_by_id(df, m_, ids):
    d_ = df[df.method == m_].set_index("cell_id"); assert d_.index.is_unique and set(d_.index) == set(ids); return d_.loc[list(ids), ["UMAP1", "UMAP2"]].values
ids_all = list(eo.cell_id)
dmax = {m_: float(np.abs(xy_by_id(pc_, m_, ids_all) - xy_by_id(kc, m_, ids_all)).max()) for m_ in ("Seurat", "Harmony", "Scanorama")}
check("Fig. S6a: Seurat, Harmony and Scanorama are drawn with the kept cosine UMAP coordinates (matched by cell ID)", max(dmax.values()) < 1e-12 and hashlib.sha256(open(f"{F}/Organogenesis/figS6_umap_coords.csv", "rb").read()).hexdigest() == "d0ae93496ac7b872eab252d37db21b964154e47272fc00d68b59874ee1e7a20a", dmax)
zg = np.empty((len(eo), 2))
for mo_ in ("RNA", "ATAC"): zg[(eo.modality == mo_).values] = zs(eo[eo.modality == mo_][co].values)
dg = float(np.abs(xy_by_id(pc_, "gPLS", ids_all) - zg).max())
check("Fig. S6a: the gPLS column is drawn with scores 1 and 2 standardised within modality (the kNN input), not with UMAP coordinates", dg < 1e-10 and float(np.abs(xy_by_id(pc_, "gPLS", ids_all) - xy_by_id(kc, "gPLS", ids_all)).max()) > 1, f"max difference {dg:.1e}")
check("Fig. S6a: the Pamona column is drawn with its own kept cosine UMAP (19,977 cells); five methods, 19,977 cells each", float(np.abs(xy_by_id(pc_, "Pamona", ids_all) - xy_by_id(kp, "Pamona", ids_all)).max()) < 1e-12
      and pc_.groupby("method").size().to_dict() == {m_: 19977 for m_ in s6.index} and "Pamona" not in set(kc.method))

# ---------------------------------------------------------------- unchanged results (PBMC main, BMMC)
def same_as_head(path):
    r_ = subprocess.run(["git", "show", f"99925f5:{path}"], capture_output=True)
    return r_.returncode == 0 and r_.stdout == open(path, "rb").read()
unch = ["fig4b_pbmc_methods.csv", "fig4_pbmc_additional_comparisons.csv", "pbmc_pamona_subset_3000.csv", "figS5_pbmc_per_celltype_f1.csv", "figS7_bmmc_scenario_points.csv", "figS7_bmmc_class_means.csv", "figS7_bmmc_differences_vs_gpls.csv"]
check("PBMC (Fig. 4) and BMMC (Fig. S7) tables are byte-identical to commit 99925f5", all(same_as_head(f"{T}/{f}") for f in unch), f"{len(unch)} files")
check("BMMC: 560 scenario rows = 8 methods x 70 scenarios", len(pd.read_csv(f"{T}/figS7_bmmc_scenario_points.csv")) == 560)

# ---------------------------------------------------------------- PBMC class-size variants (valid components)
pv = pd.read_csv(f"{T}/pbmc_class_size_variants_valid_components.csv").set_index("variant"); ysc = pd.read_csv("output/revision/scenarios/PBMC_paired/rna_meta.csv"); ysa = pd.read_csv("output/revision/scenarios/PBMC_paired/atac_meta.csv")
for key, lab, want in (("gpls_classmean", "class mean (sum / n_c)", (0.4375, 0.6232)), ("gpls_classsqrt", "class sum / sqrt(n_c)", (0.6599, 0.6512))):
    info_ = json.load(open(f"output/revision/runs/PBMC_paired/g5/{key}/info.json")); dd = np.array(info_["singular_values"]); kk = int((dd / dd[0] > 1e-8).sum())
    z1_ = pd.read_csv(f"output/revision/runs/PBMC_paired/g5/{key}/Z1.csv").values[:, :kk]; z2_ = pd.read_csv(f"output/revision/runs/PBMC_paired/g5/{key}/Z2.csv").values[:, :kk]
    pa, _ = knn_vote(z1_, z2_, ysc.celltype.astype(str).values); pb_, _ = knn_vote(z2_, z1_, ysa.celltype.astype(str).values)
    fa, fb = float((pa == ysa.celltype.astype(str).values).mean()), float((pb_ == ysc.celltype.astype(str).values).mean())
    check(f"PBMC {key}: {kk} valid of {len(dd)} saved components; both directions re-predicted from the saved scores = table", kk == 4 == pv.loc[lab, "n_components"] and abs(fa - pv.loc[lab, "rna2atac_acc"]) < 2e-3 and abs(fb - pv.loc[lab, "atac2rna_acc"]) < 2e-3, f"{fa:.4f}, {fb:.4f}")
    check(f"reference value: PBMC {key}, 4 components", abs(pv.loc[lab, "rna2atac_acc"] - want[0]) < 6e-5 and abs(pv.loc[lab, "atac2rna_acc"] - want[1]) < 6e-5, f"{pv.loc[lab, 'rna2atac_acc']:.4f} / {pv.loc[lab, 'atac2rna_acc']:.4f}")
    check(f"PBMC {key}: the table is not the all-component (5-column) result", abs(pv.loc[lab, "rna2atac_acc"] - pv.loc[lab, "all_saved_components_rna2atac_acc"]) > 1e-3)
st_ = pv.loc["standard (class sum; guidedPLS 1.3.1)"]
check("reference value: PBMC standard guided-PLS, 4 components, both directions", abs(st_.rna2atac_acc - 0.6439) < 6e-5 and abs(st_.atac2rna_acc - 0.5913) < 6e-5, f"{st_.rna2atac_acc:.4f} / {st_.atac2rna_acc:.4f}")
rv = pd.read_csv(f"{T}/pbmc_values_for_response.csv")
def rvv(item, guide, direction="RNA->ATAC"):
    x = rv[(rv["item"] == item) & (rv.guide == guide) & (rv.direction == direction)]; assert len(x) == 1, (item, guide, len(x)); return float(x.value.iloc[0])
gran = [rvv("granularity: guided-PLS (valid components)", g_) for g_ in ("g2", "g3", "g5", "g7")]; gon = [rvv("granularity: guide only", g_) for g_ in ("g2", "g3", "g5", "g7")]
check("reference values: PBMC granularity (guided-PLS / guide only; 2, 3, 5, 7 categories)", np.allclose(gran, [0.3603, 0.4750, 0.6439, 0.8319], atol=6e-5) and np.allclose(gon, [0.4341, 0.5180, 0.5660, 0.7226], atol=6e-5), f"{gran} / {gon}")
check("PBMC granularity: guide only is exactly 1 with 11 cell types and with 17 clusters", rvv("granularity: guide only", "celltype") == 1.0 and rvv("granularity: guide only", "seurat_clusters") == 1.0)
check("reference values: PBMC reverse direction (aggrPCA unit 0.6560, LS 0.6389)", abs(rvv("aggrPCA (unit), 5-category guide", "g5", "ATAC->RNA") - 0.6560) < 6e-5 and abs(rvv("aggrPCA (LS), 5-category guide", "g5", "ATAC->RNA") - 0.6389) < 6e-5)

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
