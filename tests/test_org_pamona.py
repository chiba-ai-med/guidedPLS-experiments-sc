# Tests for the Pamona column of Fig. S6 (src/org_pamona.py, src/rev_pamona.py) on small data.
# Usage: python3 tests/test_org_pamona.py     (repository root, r-guidedpls on PATH; no real data needed)
import os, sys, json, subprocess, shutil, tempfile, pathlib, contextlib, numpy as np, pandas as pd
@contextlib.contextmanager
def raises(exc):
    try: yield
    except exc: return
    raise AssertionError(f"{exc.__name__} was not raised")
sys.path.insert(0, "src"); import org_pamona as op

RNG = np.random.default_rng(7)
N1, N2, P = 120, 107, 80
ST1 = np.array(["E8.5"] * 50 + ["E9.5"] * 30 + ["E10.5"] * 40); ST2 = np.array(["E8.5"] * 27 + ["E9.5"] * 45 + ["E10.5"] * 35)     # three stages, unequal

def metas(celltype_seed=0):
    r = np.random.default_rng(celltype_seed)
    rna = pd.DataFrame({"cell_id": [f"r{i:03d}" for i in range(N1)], "Stage": ST1, "celltype": r.choice(["a", "b", "c"], N1), "germ_layer": r.choice(["Mesoderm", "Endoderm"], N1)})
    atac = pd.DataFrame({"cell_id": [f"a{i:03d}" for i in range(N2)], "Stage": ST2, "celltype": r.choice(["a", "b", "c"], N2), "Germ.layer": r.choice(["Mesoderm", "Endoderm"], N2)})
    return rna, atac
def onehot(st): return pd.get_dummies(pd.Series(st)).reindex(columns=sorted(set(ST1) | set(ST2)), fill_value=0).astype(int)

# ----------------------------------------------------------------------------- prior
def test_prior_direction_and_values():
    M = op.prior(ST1, ST2, 0.5)
    assert M.shape == (N1, N2)                                           # RNA rows x ATAC columns
    assert set(np.unique(M)) == {0.5, 1.0}
    for i in (0, 49, 50, 79, 80, 119):
        for j in (0, 26, 27, 71, 72, 106): assert M[i, j] == (0.5 if ST1[i] == ST2[j] else 1.0)
    assert int((M == 0.5).sum()) == 50 * 27 + 30 * 45 + 40 * 35

# ----------------------------------------------------------------------------- metadata of the fit
def test_fit_meta_columns_and_order():
    rna, atac = metas()
    m = op.fit_meta(rna, rna, onehot(ST1), rna.cell_id, N1, "RNA")
    assert list(m.columns) == ["cell_id", "guide_stage"] and list(m.cell_id) == list(rna.cell_id) and list(m.guide_stage) == list(ST1)

def test_fit_meta_independent_of_evaluation_labels():
    r0, a0 = metas(0); r1, a1 = metas(1)                                 # same cells and stages, other cell types / germ layers
    assert not r0.celltype.equals(r1.celltype)
    for x0, x1, st, n, w in ((r0, r1, ST1, N1, "RNA"), (a0, a1, ST2, N2, "ATAC")):
        assert op.fit_meta(x0, x0, onehot(st), x0.cell_id, n, w).equals(op.fit_meta(x1, x1, onehot(st), x1.cell_id, n, w))

CASES = ["duplicate", "missing", "row_count", "order", "object_order", "stage_mismatch", "guide_mismatch", "other_cells"]
def check_fit_meta_detects(case):
    rna, _ = metas(); im, rm, oh, order, n = rna.copy(), rna.copy(), onehot(ST1), rna.cell_id.copy(), N1
    if case == "duplicate": im.loc[1, "cell_id"] = im.cell_id[0]
    if case == "missing": im.loc[1, "cell_id"] = ""
    if case == "row_count": n = N1 - 1
    if case == "order": im = im.iloc[::-1].reset_index(drop=True); oh = oh.iloc[::-1].reset_index(drop=True)
    if case == "object_order": order = order.iloc[::-1].reset_index(drop=True)
    if case == "stage_mismatch": rm.loc[0, "Stage"] = "E9.5"
    if case == "guide_mismatch": oh = oh.iloc[::-1].reset_index(drop=True)
    if case == "other_cells": rm.loc[0, "cell_id"] = "zzz"
    with raises(ValueError): op.fit_meta(im, rm, oh, order, n, "RNA")
def test_fit_meta_detects_problems():
    for c in CASES: check_fit_meta_detects(c)

# ----------------------------------------------------------------------------- vote, ties, Unknown
def test_vote_tie_is_alphabetically_first():
    assert op.vote(np.array(["b", "a", "b", "a", "c"])) == "a" and op.vote(np.array(["z", "y", "z"])) == "z"

def _ref(labels):                                                         # 11 reference points next to the query at the origin, the rest far away
    far = ["far"] * 20
    X = np.vstack([np.c_[np.linspace(0.01, 0.11, 11), np.zeros(11)], np.c_[np.full(20, 50.0), np.arange(20)]])
    return X, np.array(list(labels) + far)

def test_transfer_votes_on_cell_types_not_germ_layers():
    X, lab = _ref(["A"] * 5 + ["B"] * 3 + ["C"] * 3)                      # cell-type vote: A (Mesoderm); a germ-layer vote would give Neuroectoderm (6 of 11)
    mp = {"A": "Mesoderm", "B": "Neuroectoderm", "C": "Neuroectoderm", "far": "Endoderm"}
    ct, gl, sc = op.transfer(X, np.zeros((1, 2)), lab, mp)
    assert ct[0] == "A" and gl[0] == "Mesoderm" and abs(sc[0] - 5 / 11) < 1e-12

def test_transfer_tie_and_unknown():
    X, lab = _ref(["N"] * 4 + ["M"] * 4 + ["Q"] * 3)                      # tie M / N -> M (alphabetically first), which is unresolved in the table
    mp = {"M": "Unknown", "N": "Mesoderm", "Q": "Endoderm", "far": "Endoderm"}
    ct, gl, _ = op.transfer(X, np.zeros((1, 2)), lab, mp)
    assert ct[0] == "M" and gl[0] == "Unknown"
    sys.path.insert(0, "src"); import org_germ_layer as og                # Unknown is an error and stays in the denominator
    s, _, _ = og.score(pd.Series(["Unknown", "Mesoderm"]), pd.Series(["Mesoderm", "Mesoderm"]))
    assert s["n_correct"] == 1 and s["denominator"] == 2 and s["n_predicted_unknown"] == 1

def test_transfer_rejects_unmapped_type_and_length_mismatch():
    X, lab = _ref(["A"] * 11)
    with raises(ValueError): op.transfer(X, np.zeros((1, 2)), lab, {"far": "Endoderm"})
    with raises(ValueError): op.transfer(X, np.zeros((1, 2)), lab[:-1], {"A": "Mesoderm", "far": "Endoderm"})

# ----------------------------------------------------------------------------- output of the fit
def _write_fit(d, z1, z2, i1=None, i2=None, sub=False):
    os.makedirs(d, exist_ok=True); i1 = np.arange(len(z1)) if i1 is None else i1; i2 = np.arange(len(z2)) if i2 is None else i2
    pd.DataFrame({"rna_idx": pd.Series(i1), "atac_idx": pd.Series(i2)}).to_csv(os.path.join(d, "cells.csv"), index=False)       # columns of different lengths, as written by rev_pamona.py
    pd.DataFrame(z1).to_csv(os.path.join(d, "Z1.csv"), index=False); pd.DataFrame(z2).to_csv(os.path.join(d, "Z2.csv"), index=False)
    json.dump({"subsampled": sub, "n1": len(i1), "n2": len(i2)}, open(os.path.join(d, "info.json"), "w"))

def test_read_fit_keeps_all_cells_of_the_longer_column(tmp_path):
    z1, z2 = RNG.normal(size=(N1, 30)), RNG.normal(size=(N2, 30)); _write_fit(tmp_path / "ok", z1, z2)
    assert len(pd.read_csv(tmp_path / "ok" / "cells.csv").dropna()) == N2 < N1          # a joint dropna would lose 13 RNA cells
    Z1, Z2, _ = op.read_fit(str(tmp_path / "ok"), N1, N2)
    assert Z1.shape == (N1, 30) and Z2.shape == (N2, 30) and np.allclose(Z1, z1) and np.allclose(Z2, z2)

def test_read_fit_rejects_subsample_and_nan(tmp_path):
    z1, z2 = RNG.normal(size=(N1, 30)), RNG.normal(size=(N2, 30))
    _write_fit(tmp_path / "sub", z1, z2, i1=np.arange(100), sub=True)
    with raises(ValueError): op.read_fit(str(tmp_path / "sub"), N1, N2)
    zn = z1.copy(); zn[3, 2] = np.nan; _write_fit(tmp_path / "nan", zn, z2)
    with raises(ValueError): op.read_fit(str(tmp_path / "nan"), N1, N2)
    _write_fit(tmp_path / "perm", z1, z2, i2=np.arange(N2)[::-1])
    with raises(ValueError): op.read_fit(str(tmp_path / "perm"), N1, N2)

# ----------------------------------------------------------------------------- the real scripts on small data
PY = "envs/revision-venv/bin/python"
DRIVER = r'''
import sys, runpy, types, numpy as np
REC = sys.argv[-1]; sys.argv = ["src/rev_pamona.py"] + sys.argv[1:-1]
import ot
for m in ("torch", "umap"): sys.modules.setdefault(m, types.ModuleType(m))
import matplotlib; matplotlib.use("Agg")
from pamona import Pamona
orig = Pamona.Pamona
class Rec(orig):                                   # records the prior and the input given to Pamona, then runs the unchanged class
    def __init__(self, *a, **k):
        np.save(REC + "/M.npy", k["M"][0]); open(REC + "/kw.txt", "w").write(repr({x: k[x] for x in ("n_neighbors", "epsilon", "Lambda", "output_dim")})); super().__init__(*a, **k)
    def run_Pamona(self, data):
        np.save(REC + "/in1.npy", data[0]); np.save(REC + "/in2.npy", data[1]); return super().run_Pamona(data)
Pamona.Pamona = Rec
runpy.run_path("src/rev_pamona.py", run_name="__main__")
'''

def test_small_run_of_the_real_scripts(tmp_path):
    if not (os.path.exists(PY) and shutil.which("Rscript")): return "SKIP (Pamona environment or Rscript not available)"
    sd, pc, fit, rec = (str(tmp_path / x) for x in ("scenario", "pca", "fit", "rec"))
    for d in (sd, rec): os.makedirs(d)
    out = {}
    for lab in ("labels0", "labels1"):                                    # same cells, different evaluation labels: the files of the fit must be identical
        rna, atac = metas(0 if lab == "labels0" else 1)
        m1 = op.fit_meta(rna, rna, onehot(ST1), rna.cell_id, N1, "RNA"); m2 = op.fit_meta(atac, atac, onehot(ST2), atac.cell_id, N2, "ATAC")
        out[lab] = (m1.to_csv(index=False), m2.to_csv(index=False))
    assert out["labels0"] == out["labels1"]
    open(os.path.join(sd, "rna_meta.csv"), "w").write(out["labels0"][0]); open(os.path.join(sd, "atac_meta.csv"), "w").write(out["labels0"][1])
    r = ('suppressPackageStartupMessages(library(Matrix)); set.seed(3); f <- function(n) { x <- matrix(rpois(n * %d, 1.2), n); x[x < 2] <- 0; as(Matrix(x, sparse = TRUE), "CsparseMatrix") }; '
         'saveRDS(f(%d), "%s/X1.rds"); saveRDS(f(%d), "%s/X2.rds")') % (P, N1, sd, N2, sd)
    subprocess.run(["Rscript", "-e", r], check=True, capture_output=True)
    subprocess.run(["Rscript", "src/rev_linear_methods.R", sd, "stage", "pca", pc, "42", "30"], check=True, capture_output=True)
    drv = str(tmp_path / "driver.py"); open(drv, "w").write(DRIVER)
    pr = subprocess.run([PY, drv, sd, "stage", pc, fit, "42", "0.5", "10000", rec], capture_output=True, text=True)
    assert pr.returncode == 0, pr.stderr[-600:]
    M = np.load(os.path.join(rec, "M.npy"))
    assert M.shape == (N1, N2) and np.array_equal(M, op.prior(ST1, ST2, 0.5))                       # rows RNA, columns ATAC; 0.5 same stage, 1.0 otherwise
    assert open(os.path.join(rec, "kw.txt")).read() == repr({"n_neighbors": 10, "epsilon": 0.001, "Lambda": 1.0, "output_dim": 30})
    z1 = pd.read_csv(os.path.join(pc, "Z1.csv")).values; z2 = pd.read_csv(os.path.join(pc, "Z2.csv")).values
    assert np.allclose(np.load(os.path.join(rec, "in1.npy")), z1) and np.allclose(np.load(os.path.join(rec, "in2.npy")), z2)      # all cells, in order, the 30 PCs
    assert z1.shape == (N1, 30) and z2.shape == (N2, 30) and np.allclose(z1.std(0, ddof=1), 1) and np.allclose(z1.mean(0), 0, atol=1e-8)
    Z1, Z2, info = op.read_fit(fit, N1, N2)
    assert Z1.shape == (N1, 30) and Z2.shape == (N2, 30) and info["subsampled"] is False and info["gamma"] == 0.5 and info["seed"] == 42 and info["pamona_internal_seed"] == 666
    c = pd.read_csv(os.path.join(fit, "cells.csv"))
    assert c.rna_idx.notna().sum() == N1 and c.atac_idx.notna().sum() == N2
    rna, atac = metas(0); mp = {"a": "Mesoderm", "b": "Unknown", "c": "Endoderm"}
    ct, gl, sc = op.transfer(Z1, Z2, rna.celltype.to_numpy(), mp)
    assert len(ct) == len(gl) == N2 and set(gl) <= {"Mesoderm", "Unknown", "Endoderm"} and all(mp[c_] == g for c_, g in zip(ct, gl))

if __name__ == "__main__":
    n_ok = n_bad = 0
    for name, fn in [(k, v) for k, v in list(globals().items()) if k.startswith("test_") and callable(v)]:
        try:
            with tempfile.TemporaryDirectory() as td:
                r = fn(pathlib.Path(td)) if fn.__code__.co_argcount else fn()
            print(("PASS  " if r is None else r + "  ") + name); n_ok += r is None
        except Exception as e:
            print(f"FAIL  {name}: {type(e).__name__}: {str(e)[:300]}"); n_bad += 1
    print(f"\n{n_ok} passed, {n_bad} failed"); sys.exit(1 if n_bad else 0)
