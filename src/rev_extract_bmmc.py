#!/usr/bin/env python3
# =============================================================================
# [Revision BIOINF-2026-2613] BMMC multiome (GSE194122) -> per-batch matrices
# =============================================================================
# For one batch (= site x donor, e.g. s1d1) draw two DISJOINT random cell sets
# S1 and S2 (n cells each, seeded) and export raw counts for S1 u S2:
#   rna_counts.mtx (genes x cells), atac_counts.mtx (peaks x cells),
#   gam.mtx (gene activity supplied by the authors, log-normalised; genes x cells)
#   obs.csv (barcode, celltype, donor, batch, site, set)
# S1 is the RNA cell set of every scenario and the ATAC set of the "paired"
# scenario; S2 is the ATAC set of the "split" and cross-batch scenarios.
#
# Usage: rev_extract_bmmc.py <h5ad> <batch> <n_per_set> <seed> <outdir>
# =============================================================================
import sys, os, zlib
import numpy as np, pandas as pd, anndata as ad
import scipy.sparse as sp
from scipy.io import mmwrite

h5ad, batch, n, seed, outdir = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
os.makedirs(outdir, exist_ok=True)
a = ad.read_h5ad(h5ad, backed="r")
idx = np.where(a.obs["batch"].values == batch)[0]
assert len(idx) >= 2 * n, f"{batch}: {len(idx)} cells < 2 x {n}"
# batch-specific deterministic seed (seed + CRC32 of the batch name)
rng = np.random.default_rng(seed + zlib.crc32(batch.encode()))
pick = rng.choice(idx, size=2 * n, replace=False)
s1, s2 = np.sort(pick[:n]), np.sort(pick[n:])
order = np.concatenate([s1, s2])
sub = a[np.sort(order)].to_memory()
sub = sub[a.obs_names[order]].copy()

is_gex = sub.var["feature_types"].values == "GEX"
cnt = sp.csc_matrix(sub.layers["counts"])
mmwrite(os.path.join(outdir, "rna_counts.mtx"),  sp.coo_matrix(cnt[:, is_gex].T).astype(np.int32))
mmwrite(os.path.join(outdir, "atac_counts.mtx"), sp.coo_matrix(cnt[:, ~is_gex].T).astype(np.int32))
mmwrite(os.path.join(outdir, "gam.mtx"), sp.coo_matrix(sp.csr_matrix(sub.obsm["ATAC_gene_activity"]).T))
pd.Series(sub.var_names[is_gex]).to_csv(os.path.join(outdir, "genes.txt"), index=False, header=False)
pd.Series(sub.var_names[~is_gex]).to_csv(os.path.join(outdir, "peaks.txt"), index=False, header=False)
pd.Series(list(a.uns["ATAC_gene_activity_var_names"])).to_csv(
    os.path.join(outdir, "gam_genes.txt"), index=False, header=False)
obs = pd.DataFrame({
    "barcode": sub.obs_names,
    "celltype": sub.obs["cell_type"].astype(str).values,
    "donor": sub.obs["DonorNumber"].astype(str).values,
    "batch": batch,
    "site": sub.obs["Site"].astype(str).values,
    "set": ["S1"] * n + ["S2"] * n,
})
obs.to_csv(os.path.join(outdir, "obs.csv"), index=False)
print(f"{batch}: exported {2*n} cells (S1={n}, S2={n}); "
      f"{is_gex.sum()} genes, {(~is_gex).sum()} peaks")
