#!/usr/bin/env python3
# =============================================================================
# Fig. S6 (Organogenesis): Pamona with the developmental stage as prior, as the
# fifth method. Helpers around the unchanged src/rev_pamona.py:
#   prepare  metadata of the fit (cell_id and guide_stage only), after checking
#            the cell order of the guided-PLS input against the cell IDs
#   collect  embedding with cell IDs, RNA -> ATAC label transfer (k = 11,
#            Euclidean, in the 30 Pamona dimensions as they are), cost record
# Cell types, germ layers and reference labels never enter the fit: the files
# written by `prepare` hold cell_id and guide_stage only.
# Usage: org_pamona.py prepare <guidedpls_input_dir> <preprocess_dir> <rds_cell_order.csv> <scenario_dir>
#        org_pamona.py collect <scenario_dir> <fit_dir> <time_file> <out_dir>
# =============================================================================
import os, sys, json, hashlib, numpy as np, pandas as pd

K = 11
STAGE_COUNTS = {"E8.5": (3003, 2902), "E9.5": (2063, 2685), "E10.5": (4934, 4390)}       # RNA, ATAC (reference counts of the task)

def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

def check_ids(ids, what):
    ids = pd.Series(ids, dtype=str).reset_index(drop=True)
    if ids.isna().any() or (ids.str.strip() == "").any(): raise ValueError(f"{what}: missing cell ID")
    if not ids.is_unique: raise ValueError(f"{what}: duplicated cell ID ({ids[ids.duplicated()].iloc[0]})")
    return ids

def fit_meta(input_meta, ref_meta, onehot, order_ids, n_rows, what):
    """Metadata of one modality for the fit: cell_id and guide_stage only.
    input_meta: metadata saved next to X*.mtx (row order of the matrix as written by the preparation script);
    ref_meta: metadata of the preprocessing step; onehot: Y*.csv (the guide given to guided-PLS);
    order_ids: cell order of the preprocessed object the matrix was taken from; n_rows: rows of the matrix.
    The order is accepted only if all four sources name the same cells in the same order."""
    ids = check_ids(input_meta["cell_id"], f"{what} input metadata"); ref = check_ids(ref_meta["cell_id"], f"{what} preprocess metadata")
    order_ids = check_ids(order_ids, f"{what} object order")
    if len(ids) != n_rows: raise ValueError(f"{what}: {len(ids)} metadata rows but {n_rows} matrix rows")
    if set(ids) != set(ref): raise ValueError(f"{what}: cell sets of the input and the preprocess metadata differ")
    if list(ids) != list(ref): raise ValueError(f"{what}: input metadata is not in the order of the preprocess metadata")
    if list(ids) != list(order_ids): raise ValueError(f"{what}: metadata order differs from the cell order of the preprocessed object")
    stage = input_meta["Stage"].astype(str).reset_index(drop=True)
    if stage.isna().any() or (stage == "").any() or (stage == "nan").any(): raise ValueError(f"{what}: missing stage")
    if list(stage) != list(ref_meta["Stage"].astype(str)): raise ValueError(f"{what}: stage differs between the two metadata files")
    oh = onehot.reset_index(drop=True)
    if len(oh) != n_rows or not (oh.sum(axis=1) == 1).all(): raise ValueError(f"{what}: guide matrix is not one-hot with one row per cell")
    if list(oh.columns[oh.values.argmax(axis=1)]) != list(stage): raise ValueError(f"{what}: guide matrix given to guided-PLS differs from the stage column")
    return pd.DataFrame({"cell_id": ids, "guide_stage": stage})

def prior(g1, g2, gamma=0.5):
    """Disagreement matrix as built in src/rev_pamona.py: RNA rows x ATAC columns, gamma for the same category, 1 otherwise."""
    g1 = np.asarray(g1, dtype=str); g2 = np.asarray(g2, dtype=str)
    return np.where(g1[:, None] == g2[None, :], gamma, 1.0)

def read_fit(fit_dir, n_rna, n_atac, dims=30):
    """Pamona output for all cells. cells.csv has two columns of different lengths: each is checked on its own (no joint dropna)."""
    info = json.load(open(os.path.join(fit_dir, "info.json")))
    cells = pd.read_csv(os.path.join(fit_dir, "cells.csv"))
    i1 = cells["rna_idx"].dropna().astype(int).to_numpy(); i2 = cells["atac_idx"].dropna().astype(int).to_numpy()
    if info["subsampled"] or info["n1"] != n_rna or info["n2"] != n_atac: raise ValueError("Pamona was not run on all cells")
    if not (np.array_equal(i1, np.arange(n_rna)) and np.array_equal(i2, np.arange(n_atac))): raise ValueError("cells.csv does not list every cell once, in order")
    Z1 = pd.read_csv(os.path.join(fit_dir, "Z1.csv")).to_numpy(float); Z2 = pd.read_csv(os.path.join(fit_dir, "Z2.csv")).to_numpy(float)
    if Z1.shape != (n_rna, dims) or Z2.shape != (n_atac, dims): raise ValueError(f"embedding shape {Z1.shape}, {Z2.shape}")
    if not (np.isfinite(Z1).all() and np.isfinite(Z2).all()): raise ValueError("non-finite value in the embedding")
    return Z1, Z2, info

def vote(labels):                 # majority; ties -> alphabetically first (same rule as vote() in src/org_rescore_germ_layer.py)
    u, c = np.unique(labels, return_counts=True); return u[np.argmax(c)]

def transfer(ref, qry, ref_celltype, mapping, k=K):
    """RNA -> ATAC: majority cell type of the k nearest RNA cells (Euclidean, embedding as it is), then cell type -> germ layer
    with the fixed table. The vote is on cell types, never on germ layers."""
    from sklearn.neighbors import NearestNeighbors
    ref_celltype = np.asarray(ref_celltype, dtype=str)
    if len(ref) != len(ref_celltype): raise ValueError("reference labels and embedding rows differ in length")
    idx = NearestNeighbors(n_neighbors=k, algorithm="brute", metric="euclidean").fit(ref).kneighbors(qry, return_distance=False)
    ct = np.array([vote(ref_celltype[i]) for i in idx]); score = np.array([(ref_celltype[i] == c).mean() for i, c in zip(idx, ct)])
    miss = sorted(set(ct) - set(mapping))
    if miss: raise ValueError(f"predicted cell types not in the mapping table: {miss[:3]}")
    return ct, np.array([mapping[c] for c in ct]), score

def main_prepare(indir, predir, order_csv, sdir):
    os.makedirs(sdir, exist_ok=True)
    dims = pd.read_csv(os.path.join(sdir, "matrix_dims.csv")).set_index("matrix")
    order = pd.read_csv(order_csv, dtype=str, keep_default_na=False); out = {}
    for mod, k, f in (("RNA", 1, "rna"), ("ATAC", 2, "atac")):
        im = pd.read_csv(os.path.join(indir, f"{f}_metadata.csv"), dtype=str, keep_default_na=False); rm = pd.read_csv(os.path.join(predir, f"{f}_metadata.csv"), dtype=str, keep_default_na=False)
        oh = pd.read_csv(os.path.join(indir, f"Y{k}.csv"))
        out[f] = fit_meta(im, rm, oh, order[order.modality == mod].cell_id, int(dims.loc[f"X{k}", "n_cells"]), mod)
    if set(out["rna"].cell_id) & set(out["atac"].cell_id): raise ValueError("a cell ID occurs in both modalities")
    cnt = {s: (int((out["rna"].guide_stage == s).sum()), int((out["atac"].guide_stage == s).sum())) for s in sorted(set(out["rna"].guide_stage) | set(out["atac"].guide_stage))}
    if cnt != dict(sorted(STAGE_COUNTS.items())): raise ValueError(f"stage counts differ from the reference: {cnt}")
    for f in ("rna", "atac"):
        assert list(out[f].columns) == ["cell_id", "guide_stage"]; out[f].to_csv(os.path.join(sdir, f"{f}_meta.csv"), index=False)
    rec = dict(stage_counts_rna_atac=cnt, n_rna=len(out["rna"]), n_atac=len(out["atac"]), fit_metadata_columns=["cell_id", "guide_stage"],
               input_sha256={p: sha256(p) for p in [os.path.join(indir, x) for x in ("X1.mtx", "X2.mtx", "Y1.csv", "Y2.csv", "rna_metadata.csv", "atac_metadata.csv")] +
                             [os.path.join(predir, "rna_metadata.csv"), os.path.join(predir, "atac_metadata.csv"), order_csv]})
    json.dump(rec, open(os.path.join(sdir, "prepare.json"), "w"), indent=1)
    print(f"fit metadata written: RNA {len(out['rna'])}, ATAC {len(out['atac'])}; stage counts (RNA, ATAC) {cnt}")

def main_collect(sdir, fit_dir, time_file, out_dir):
    sys.path.insert(0, "src"); import org_germ_layer as og
    os.makedirs(out_dir, exist_ok=True)
    m1 = pd.read_csv(os.path.join(sdir, "rna_meta.csv"), dtype=str); m2 = pd.read_csv(os.path.join(sdir, "atac_meta.csv"), dtype=str)
    Z1, Z2, info = read_fit(fit_dir, len(m1), len(m2))
    rna = pd.read_csv("output/Organogenesis/preprocess/rna_metadata.csv", dtype=str, keep_default_na=False); atac = pd.read_csv("output/Organogenesis/preprocess/atac_metadata.csv", dtype=str, keep_default_na=False)
    ct1 = og.join_by_id(rna.cell_id, rna.celltype, m1.cell_id); ct2 = og.join_by_id(atac.cell_id, atac.celltype, m2.cell_id)      # labels joined by cell ID, only now
    mapping, _ = og.load_map()
    ct, gl, score = transfer(Z1, Z2, np.asarray(ct1), mapping)
    cols = [f"Pamona_{i + 1}" for i in range(Z1.shape[1])]
    emb = pd.DataFrame(np.vstack([Z1, Z2]), columns=cols)
    emb.insert(0, "celltype", list(ct1) + list(ct2)); emb.insert(0, "modality", ["RNA"] * len(m1) + ["ATAC"] * len(m2)); emb.insert(0, "cell_id", list(m1.cell_id) + list(m2.cell_id))
    emb.to_csv(os.path.join(out_dir, "embeddings.csv"), index=False)
    pd.DataFrame({"cell_id": m2.cell_id, "predicted_celltype": ct, "predicted_germ_layer": gl, "prediction_score": score}).to_csv(os.path.join(out_dir, "predicted_labels.csv"), index=False)
    wall, rss_kb = [float(x) for x in open(time_file).read().split()]
    cost = dict(wall_s=wall, peak_memory_gb=rss_kb / 1024**2, peak_rss_kb=rss_kb, threads=4, runs=1,
                scope="embedding step only: read 30 PCs per modality, Pamona, write the embedding; PCA, label transfer and UMAP not included",
                pamona=info, time_file=time_file)
    json.dump(cost, open(os.path.join(out_dir, "cost.json"), "w"), indent=1)
    print(f"embedding {Z1.shape} + {Z2.shape}; {len(ct)} ATAC cells labelled; wall {wall:.1f} s, peak {rss_kb / 1024**2:.2f} GB")

if __name__ == "__main__":
    {"prepare": main_prepare, "collect": main_collect}[sys.argv[1]](*sys.argv[2:])
