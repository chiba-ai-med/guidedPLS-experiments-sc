#!/usr/bin/env python3
# =============================================================================
# PBMC: small reference tables for the response letter (valid components only).
#  (1) class-size variants (class mean, class sum / sqrt(n)): the scores saved by the 2026-12-08
#      run (re-implementation in src/rev_linear_methods.R, base-R SVD; NOT refitted here and not
#      part of the guidedPLS package) are truncated to the components with d_i/d_1 > 1e-8 with the
#      existing src/rev_truncate_rank.py and scored with the existing src/rev_evaluate.py
#      (scores already standardised per modality and component by the fitting script; k = 11).
#  (2) one table with the key (scenario, guide, method, direction, cells, dimensions, source file)
#      of every PBMC number quoted in the response.
# Nothing is typed in; expected values are compared in tests/check_final_results.py only.
# Usage: python3 src/pbmc_reference_tables.py
# =============================================================================
import os, sys, json, subprocess, numpy as np, pandas as pd
REV = "report/v1.3.1/revision/tables"; OLD = "output/revision"; F = "output/final_v131/PBMC/class_size_variants"; OUT = "report/final_v131/tables"
SC, G, K, TOL = "PBMC_paired", "g5", 11, 1e-8
A = pd.read_csv(f"{REV}/all_metrics.csv"); D = pd.read_csv(f"{REV}/dims_sweep.csv"); GR = pd.read_csv(f"{REV}/D_granularity.csv")
def one(df, **kw):
    for k, v in kw.items(): df = df[df[k] == v]
    assert len(df) == 1, (kw, len(df)); return df.iloc[0]
COLS = ["rna2atac_acc", "rna2atac_acc_lo", "rna2atac_acc_hi", "rna2atac_bal_acc", "rna2atac_macro_f1", "atac2rna_acc", "atac2rna_acc_lo", "atac2rna_acc_hi", "atac2rna_bal_acc", "atac2rna_macro_f1", "foscttm"]

# ----------------------------------------------------------------------------- (1) class-size variants, valid components
rows = []
for m, label in (("gpls_classmean", "class mean (sum / n_c)"), ("gpls_classsqrt", "class sum / sqrt(n_c)")):
    src = f"{OLD}/runs/{SC}/{G}/{m}"; dst = f"{F}/{m}_valid"; info = json.load(open(f"{src}/info.json"))
    d = np.array(info["singular_values"], float); keep = int((d / d[0] > TOL).sum())
    assert np.all(np.diff(d) <= 0) and np.isfinite(d).all() and d[0] > 0
    z1 = pd.read_csv(f"{src}/Z1.csv").to_numpy(float); assert z1.shape == (info["n1"], len(d)), z1.shape
    assert np.allclose(z1.mean(0), 0, atol=1e-8) and np.allclose(z1.std(0, ddof=1), 1, atol=1e-8), "saved scores are expected to be standardised per component"
    subprocess.run([sys.executable, "src/rev_truncate_rank.py", src, dst, str(TOL)], check=True, stdout=subprocess.DEVNULL)
    subprocess.run([sys.executable, "src/rev_evaluate.py", "--scenario-dir", f"{OLD}/scenarios/{SC}", "--guide", G, "--method", f"{m}_valid", "--z1", f"{dst}/Z1.csv", "--z2", f"{dst}/Z2.csv",
                    "--k", str(K), "--seed", "42", "--out", f"{dst}/metrics.csv"], check=True, stdout=subprocess.DEVNULL)
    e = pd.read_csv(f"{dst}/metrics.csv").iloc[0]; sw = one(D, scenario=SC, guide=G, method=m, r=keep); al = one(A, scenario=SC, guide=G, method=m)
    assert e["dims"] == keep and abs(e.rna2atac_acc - sw.rna2atac_acc) < 1e-12 and abs(e.atac2rna_acc - sw.atac2rna_acc) < 1e-12, "does not agree with the dims sweep of the original evaluation"
    rows.append(dict(variant=label, method_key=f"{m} (first {keep} of {len(d)} saved components)", n_components=keep, n_components_saved=len(d), rel_singular_values=";".join(f"{v:.3g}" for v in d / d[0]),
                     **{c: e[c] for c in COLS}, all_saved_components_rna2atac_acc=al.rna2atac_acc, all_saved_components_atac2rna_acc=al.atac2rna_acc,
                     fit="2026-12-08, src/rev_linear_methods.R (re-implementation, base-R SVD); scores reused, not refitted", scores=f"{src}/Z{{1,2}}.csv", evaluation=f"{dst}/metrics.csv"))
s = one(A, scenario=SC, guide=G, method="gpls_rank")
rows.insert(0, dict(variant="standard (class sum; guidedPLS 1.3.1)", method_key="gpls_rank", n_components=int(s.dims), n_components_saved=int(one(A, scenario=SC, guide=G, method="gpls").dims),
                    rel_singular_values="", **{c: s[c] for c in COLS}, all_saved_components_rna2atac_acc=one(A, scenario=SC, guide=G, method="gpls").rna2atac_acc,
                    all_saved_components_atac2rna_acc=one(A, scenario=SC, guide=G, method="gpls").atac2rna_acc, fit="2026-12-22, guidedPLS 1.3.1 (QR)", scores="output/v1.3.1/revision/runs/PBMC_paired/g5/gpls_rank", evaluation=f"{REV}/all_metrics.csv"))
V = pd.DataFrame(rows); V.to_csv(f"{OUT}/pbmc_class_size_variants_valid_components.csv", index=False)

# ----------------------------------------------------------------------------- (2) keys of the PBMC numbers used in the response
ref = []
def add(item, value, scenario, guide, method, direction, n_cells, dims, source, note=""):
    ref.append(dict(item=item, value=value, scenario=scenario, guide=guide, method_key=method, direction=direction, n_cells_per_modality=n_cells, dims=dims, source=source, note=note))
for m, lab in (("gpls_rank", "guided-PLS (valid components)"), ("aggpca", "aggrPCA (unit)"), ("aggpca_ls", "aggrPCA (LS)"), ("meta_majority", "guide only")):
    r = one(A, scenario=SC, guide=G, method=m)
    for dr, col in (("RNA->ATAC", "rna2atac_acc"), ("ATAC->RNA", "atac2rna_acc")):
        add(f"{lab}, 5-category guide", r[col], SC, G, m, dr, int(r.n_rna), int(r.dims), f"{REV}/all_metrics.csv", "no molecular features" if m == "meta_majority" else "")
for g in ("g2", "g3", "g5", "g7", "celltype", "seurat_clusters"):
    r = one(A, scenario=SC, guide=g, method="gpls_rank"); q = one(A, scenario=SC, guide=g, method="meta_majority"); gg = one(GR, scenario=SC, guide=g, method="gpls_rank")
    add("granularity: guided-PLS (valid components)", r.rna2atac_acc, SC, g, "gpls_rank", "RNA->ATAC", int(r.n_rna), int(r.dims), f"{REV}/all_metrics.csv",
        f"{int(r.n_guide_categories)} categories; numerical rank {int(gg.numerical_rank)}; effective rank of the spectrum {gg.effective_rank:.2f}; FOSCTTM {r.foscttm:.4f}")
    add("granularity: guide only", q.rna2atac_acc, SC, g, "meta_majority", "RNA->ATAC", int(q.n_rna), 0, f"{REV}/all_metrics.csv",
        "1.0 by construction: every guide category contains a single cell type" if q.rna2atac_acc == 1 else "")
for _, r in V.iterrows():
    for dr, c in (("RNA->ATAC", "rna2atac"), ("ATAC->RNA", "atac2rna")):
        add(f"class-size variant: {r.variant}", r[f"{c}_acc"], SC, G, r.method_key, dr, 10000, int(r.n_components), r.evaluation, f"balanced accuracy {r[c + '_bal_acc']:.4f}; macro-F1 {r[c + '_macro_f1']:.4f}")
f4 = pd.read_csv(f"{OUT}/fig4b_pbmc_methods.csv"); ad = pd.read_csv(f"{OUT}/fig4_pbmc_additional_comparisons.csv"); sub = pd.read_csv(f"{OUT}/pbmc_pamona_subset_3000.csv")
for _, r in f4.iterrows(): add(f"Fig. 4b: {r.method}", r.accuracy, "PBMC (main analysis = PBMC_paired)", "g5 for gPLS and Pamona; none otherwise", r.method_key, r.direction, int(r.n_atac), int(r.n_components), r.accuracy_source, r.prediction)
for _, r in ad.iterrows(): add(f"additional: {r.comparison}", r.accuracy, SC, G, r.method_key, r.direction, int(r.n_atac), int(r.n_components), r.source, r.note if isinstance(r.note, str) else "")
for k, lab in (("pamona", "Pamona with prior"), ("gpls_rank@pamonacells", "guided-PLS (valid components)"), ("seurat@pamonacells", "Seurat")):
    r = one(sub, method=k); add(f"3,000-nuclei subset: {lab}", r.rna2atac_acc, "PBMC_paired, Pamona subset", G, k, "RNA->ATAC", int(r.n_atac), int(r.dims), f"{OUT}/pbmc_pamona_subset_3000.csv", "earlier subset run; not the value of Fig. 4")
se = one(A, scenario=SC, guide=G, method="seurat")
add("Seurat, reverse direction", se.atac2rna_acc, SC, "none", "seurat", "ATAC->RNA", int(se.n_rna), int(se.dims), f"{REV}/all_metrics.csv", "kNN (k = 11) in Seurat's joint CCA embedding (src/rev_evaluate.py); TransferData was run in the RNA->ATAC direction only")
pd.DataFrame(ref).to_csv(f"{OUT}/pbmc_values_for_response.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(V[["variant", "n_components", "rna2atac_acc", "atac2rna_acc", "rna2atac_bal_acc", "rna2atac_macro_f1", "atac2rna_bal_acc", "atac2rna_macro_f1", "foscttm", "all_saved_components_rna2atac_acc"]].round(4).to_string(index=False))
print(V[["variant", "rna2atac_acc_lo", "rna2atac_acc_hi", "atac2rna_acc_lo", "atac2rna_acc_hi", "rel_singular_values"]].round(4).to_string(index=False))
print(pd.DataFrame(ref)[lambda d: d.item.str.startswith("granularity") | d.item.str.startswith("Seurat")][["item", "guide", "value", "note"]].round(4).to_string(index=False))
