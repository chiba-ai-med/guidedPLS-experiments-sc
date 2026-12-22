#!/usr/bin/env python3
# Known-answer tests and negative controls for src/org_germ_layer.py (no real data needed).
# Usage: python3 tests/test_org_germ_layer.py
import sys, numpy as np, pandas as pd
sys.path.insert(0, "src"); import org_germ_layer as og
from sklearn.metrics import f1_score, confusion_matrix
n_ok = n_bad = 0
def ok(name, cond):
    global n_ok, n_bad
    print(("PASS  " if cond else "FAIL  ") + name); n_ok += bool(cond); n_bad += (not cond)
def raises(fn, exc=Exception, word=""):
    try: fn()
    except exc as e: return word in str(e)
    return False
def tab(rows): return pd.DataFrame(rows, columns=["celltype", "germ_layer", "status"])

T = tab([("Spinal cord", "Neuroectoderm", "confirmed"), ("Gut", "Endoderm", "confirmed"), ("Somite", "Mesoderm", "confirmed"),
         ("Skin", "Surface ectoderm", "confirmed"), ("Yolk", "ExE embryo", "confirmed"), ("Bipotent", "Unknown", "unresolved")])
og.validate_table(T); M = dict(zip(T.celltype, T.germ_layer))

# --- table validation
ok("valid table passes", True)
ok("same key with different assignments is an error", raises(lambda: og.validate_table(pd.concat([T, tab([("Gut", "Mesoderm", "confirmed")])])), ValueError, "different assignments"))
ok("same key repeated with the same assignment is also an error", raises(lambda: og.validate_table(pd.concat([T, tab([("Gut", "Endoderm", "confirmed")])])), ValueError, "duplicated key"))
ok("keys that collide after normalisation are an error", raises(lambda: og.validate_table(pd.concat([T, tab([("spinal  cord", "Neuroectoderm", "confirmed")])])), ValueError, "collide"))
ok("assignment outside the label system is an error", raises(lambda: og.validate_table(tab([("X", "Ectoderm", "confirmed")])), ValueError, "outside"))
ok("an unresolved type must be Unknown", raises(lambda: og.validate_table(tab([("X", "Mesoderm", "unresolved")])), ValueError, "unresolved"))

# --- mapping: exact strings only
ok("known answer", list(og.apply_map(["Gut", "Somite", "Bipotent"], M)) == ["Endoderm", "Mesoderm", "Unknown"])
ok("a sub-type name is NOT mapped through a partial match ('Spinal cord (dorsal)')", raises(lambda: og.apply_map(["Spinal cord (dorsal)"], M), KeyError, "not in the mapping table"))
ok("control: a substring matcher would have mapped it (so the test can fail)", any(k in "Spinal cord (dorsal)" for k in M))
ok("a different spelling is an unknown string, not Unknown", raises(lambda: og.apply_map(["gut"], M), KeyError))
ok("a missing value is reported as missing (different from an unknown string)", raises(lambda: og.apply_map(["Gut", None], M), ValueError, "missing"))
cat = pd.Categorical(["Somite", "Gut", "Somite"], categories=["Somite", "Gut"])         # category order differs from alphabetical
cat2 = pd.Categorical(["Somite", "Gut", "Somite"], categories=["Gut", "Somite"])
ok("categorical input with any category order gives the string result", list(og.apply_map(cat, M)) == list(og.apply_map(cat2, M)) == ["Mesoderm", "Endoderm", "Mesoderm"])
ok("control: indexing by category codes gives a different (wrong) answer", [list(M.values())[c] for c in cat.codes] != ["Mesoderm", "Endoderm", "Mesoderm"])

# --- scoring
truth = ["Mesoderm"] * 4 + ["Endoderm"] * 2 + ["ExE embryo"] * 2 + ["Neuroectoderm"] * 2
pred_ct = ["Somite", "Somite", "Bipotent", "Gut", "Gut", "Somite", "Bipotent", "Gut", "Spinal cord", "Skin"]
s, cm, per = og.score(og.apply_map(pred_ct, M), truth)
ok("known answer: 4 correct of 10, 2 predicted Unknown", s["n_correct"] == 4 and s["denominator"] == 10 and s["n_predicted_unknown"] == 2 and abs(s["accuracy"] - 0.4) < 1e-12)
ok("an unmapped (Unknown) prediction stays in the denominator and is an error", s["denominator"] == len(truth) and cm["Unknown"].sum() == 2)
ok("control: dropping Unknown predictions would give another value", abs(s["accuracy_among_mapped_predictions"] - 4 / 8) < 1e-12 and s["accuracy_among_mapped_predictions"] != s["accuracy"])
ok("confusion matrix: total = n, diagonal = n_correct", cm.values.sum() == 10 and sum(cm.loc[c, c] for c in og.CLASSES) == 4)
pg = list(og.apply_map(pred_ct, M)); labs = og.CLASSES + ["Unknown"]
f1_ref = f1_score(truth, pg, labels=og.CLASSES, average=None, zero_division=0)
ok("per-class F1 equals an independent computation (scikit-learn)", np.allclose(per.set_index("germ_layer").loc[og.CLASSES, "f1"].values, f1_ref))
ok("confusion matrix equals an independent computation", (confusion_matrix(truth, pg, labels=labs)[:5] == cm.values).all())
ok("a class that occurs only in the reference keeps its rows and gets F1 = 0", per.set_index("germ_layer").loc["ExE embryo", ["n_true", "n_predicted", "f1"]].tolist() == [2, 0, 0.0])
ok("a class absent from reference and predictions is listed with n_true = 0", per.set_index("germ_layer").loc["Surface ectoderm", "n_true"] == 0)
ok("missing reference labels raise (never dropped)", raises(lambda: og.score(pg, truth[:-1] + [None]), ValueError, "without a reference"))
ok("a reference label outside the label system raises", raises(lambda: og.score(pg, truth[:-1] + ["Unknown"]), ValueError, "outside"))

# --- IDs
ids = [f"c{i}" for i in range(10)]; rng = np.random.default_rng(1); perm = rng.permutation(10)
al = og.join_by_id([ids[i] for i in perm], [pg[i] for i in perm], ids)
ok("predictions in shuffled order are re-aligned by ID", list(al) == pg)
s_shuf, _, _ = og.score([pg[i] for i in perm], truth)
ok("control: scoring the shuffled order without the ID join changes the result", s_shuf["n_correct"] != s["n_correct"])
ok("duplicated ID raises", raises(lambda: og.join_by_id(ids[:-1] + ["c0"], pg, ids), ValueError, "duplicated"))
ok("missing / extra ID raises", raises(lambda: og.join_by_id(ids[:-1] + ["zz"], pg, ids), ValueError, "differ"))
ok("different number of rows raises", raises(lambda: og.join_by_id(ids[:-1], pg[:-1], ids), ValueError, "differ"))

# --- earlier and current scoring must not depend on which dictionary the metadata's germ_layer column holds
OLDM = {"Spinal cord": "Neuroectoderm", "Gut": "Unknown", "Somite": "Mesoderm", "Skin": "Unknown", "Yolk": "Endoderm", "Bipotent": "Mesoderm"}   # earlier: incomplete, 2 differing
rna_ct = ["Spinal cord"] * 3 + ["Gut"] * 2 + ["Somite"] * 4 + ["Skin", "Yolk", "Bipotent"]
meta_old = pd.DataFrame(dict(cell_id=[f"r{i}" for i in range(len(rna_ct))], celltype=rna_ct, germ_layer=[OLDM[c] for c in rna_ct]))   # cache preprocessed before the change
meta_new = meta_old.assign(germ_layer=[M[c] for c in rna_ct])                                                                        # cache after a new preprocessing run
meta_none = meta_old.drop(columns="germ_layer")
predc = ["Gut", "Somite", "Yolk", "Skin", "Bipotent", "Spinal cord", "Somite", "Gut"]
truthc = ["Endoderm", "Mesoderm", "ExE embryo", "Surface ectoderm", "Mesoderm", "Neuroectoderm", "Neuroectoderm", "Mesoderm"]
def pair(meta): return og.score_old_new(predc, truthc, meta.celltype, OLDM, M)
def same(x, y): return x[0][0] == y[0][0] and x[1][0] == y[1][0] and all(x[i][j].equals(y[i][j]) for i in (0, 1) for j in (1, 2))
P_old, P_new, P_none = pair(meta_old), pair(meta_new), pair(meta_none)
ok("old-style and new-style metadata give the identical pair (earlier scoring, current scoring)", same(P_old, P_new) and same(P_old, P_none))
ok("known answer: earlier scoring 3 of 8 correct with 3 Unknown; current scoring 5 of 8 with 1 Unknown",
   (P_old[0][0]["n_correct"], P_old[0][0]["n_predicted_unknown"], P_old[1][0]["n_correct"], P_old[1][0]["n_predicted_unknown"]) == (3, 3, 5, 1))
def former_rule(meta): return og.score(pd.Series(predc).map(meta.groupby("celltype").germ_layer.first().to_dict()), truthc)[0]["n_correct"]   # what the scripts did before
ok("control: the former rule (earlier mapping read from the metadata column) breaks with new-style metadata", former_rule(meta_old) == 3 and former_rule(meta_new) == 5)
ok("mapped types / cells under each mapping come from the cell-type column only", og.mapping_counts(meta_new.celltype, OLDM) == og.mapping_counts(meta_old.celltype, OLDM)
   and og.mapping_counts(meta_old.celltype, OLDM)["celltypes_mapped"] == 4 and og.mapping_counts(meta_old.celltype, OLDM)["cells_mapped"] == 9 and og.mapping_counts(meta_old.celltype, M)["cells_mapped"] == 11)
ok("an RNA cell type missing from the earlier mapping is an error", raises(lambda: og.maps_for(rna_ct + ["Heart"], OLDM, {**M, "Heart": "Mesoderm"}), KeyError, "earlier mapping"))
ok("an RNA cell type missing from the fixed table is an error", raises(lambda: og.maps_for(rna_ct + ["Heart"], {**OLDM, "Heart": "Mesoderm"}, M), KeyError, "fixed table"))
ok("missing cell type in the metadata is an error", raises(lambda: og.maps_for(rna_ct + [None], OLDM, M), ValueError, "missing cell type"))
import tempfile, os
def old_file(rows, cols=("celltype", "germ_layer")):
    f = tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False); pd.DataFrame(rows, columns=list(cols)).to_csv(f.name, index=False); f.close(); return f.name
f_ok = old_file(list(OLDM.items())); ok("archived earlier mapping loads by cell-type key", og.load_old_map(f_ok) == OLDM)
ok("duplicated key in the earlier mapping (different assignments) is an error", raises(lambda: og.load_old_map(old_file(list(OLDM.items()) + [("Gut", "Endoderm")])), ValueError, "different assignments"))
ok("duplicated key in the earlier mapping (same assignment) is an error", raises(lambda: og.load_old_map(old_file(list(OLDM.items()) + [("Gut", "Unknown")])), ValueError, "duplicated key"))
ok("value outside the label system in the earlier mapping is an error", raises(lambda: og.load_old_map(old_file([("Gut", "Ectoderm")])), ValueError, "outside"))
ok("earlier mapping file with other columns is an error", raises(lambda: og.load_old_map(old_file([("Gut", "Endoderm")], ("type", "layer"))), ValueError, "columns"))

# --- stage-wise majority germ layer of the RNA cells (guide-only reference)
# stage A: cell types Gut x3 (Endoderm), Somite x2 + Heart x2 (Mesoderm x4): the most frequent cell type is Gut, the most frequent germ layer is Mesoderm
M2 = {**M, "Heart": "Mesoderm"}
r_st = ["A"] * 7 + ["B"] * 3; r_ct = ["Gut"] * 3 + ["Somite"] * 2 + ["Heart"] * 2 + ["Spinal cord"] * 2 + ["Gut"]
a_st = ["A", "A", "A", "B", "B"]; a_tr = ["Mesoderm", "Endoderm", "Mesoderm", "Neuroectoderm", "Mesoderm"]
tb, sm, pr = og.stage_majority(r_st, r_ct, a_st, a_tr, M2)
ok("stage majority, known answer: A -> Mesoderm (4 of 7), B -> Neuroectoderm (2 of 3); 3 of 5 ATAC cells correct",
   dict(zip(tb.stage, tb.majority_germ_layer)) == {"A": "Mesoderm", "B": "Neuroectoderm"} and list(tb.n_rna_majority) == [4, 2] and sm["n_correct"] == 3 and sm["denominator"] == 5 and list(tb.n_atac_correct) == [2, 1])
ct_first = {st: pd.Series([c for s_, c in zip(r_st, r_ct) if s_ == st]).value_counts().sort_index().idxmax() for st in ("A", "B")}
ok("control: 'most frequent cell type per stage, converted afterwards' is a different rule (A -> Endoderm)", M2[ct_first["A"]] == "Endoderm" and tb.majority_germ_layer[0] != M2[ct_first["A"]])
ok("control: not the largest class of the reference labels restricted to a stage (B: reference tie, RNA decides)", pr.tolist() == ["Mesoderm"] * 3 + ["Neuroectoderm"] * 2)
ok("the result does not depend on the reference labels except for scoring", og.stage_majority(r_st, r_ct, a_st, ["Endoderm"] * 5, M2)[2].equals(pr))
ok("a tie within a stage is an error", raises(lambda: og.stage_majority(["A", "A"], ["Gut", "Somite"], ["A"], ["Mesoderm"], M2), ValueError, "tie"))
ok("an ATAC stage without RNA cells is an error", raises(lambda: og.stage_majority(r_st, r_ct, ["C"], ["Mesoderm"], M2), ValueError, "without RNA"))
ok("unresolved RNA cells are counted and can be the majority", og.stage_majority(["A"] * 3, ["Bipotent", "Bipotent", "Gut"], ["A"], ["Mesoderm"], M2)[0].majority_germ_layer[0] == "Unknown")

# --- the real table
m, t = og.load_map()
ok("pinned table loads and its hash matches the recorded version", len(m) == len(t))
om = og.load_old_map()
ok("archived earlier mapping: same keys as the fixed table and equal to its column old_germ_layer", set(om) == set(t.celltype) and all(om[c] == g for c, g in zip(t.celltype, t.old_germ_layer)))
ok("archived earlier mapping: 28 of 67 types had a germ layer, none 'ExE embryo'", sum(v != "Unknown" for v in om.values()) == 28 and len(om) == 67 and "ExE embryo" not in om.values())
ok("every confirmed entry is one of the five germ layers", set(t[t.status == "confirmed"].germ_layer) <= set(og.CLASSES))
print(f"\n{n_ok} passed, {n_bad} failed"); sys.exit(1 if n_bad else 0)
