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

# --- the real table
m, t = og.load_map()
ok("pinned table loads and its hash matches the recorded version", len(m) == len(t))
ok("every confirmed entry is one of the five germ layers", set(t[t.status == "confirmed"].germ_layer) <= set(og.CLASSES))
print(f"\n{n_ok} passed, {n_bad} failed"); sys.exit(1 if n_bad else 0)
