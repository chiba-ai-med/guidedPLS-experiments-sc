#!/usr/bin/env python3
# =============================================================================
# [Revision BIOINF-2026-2613] Pamona (Cao et al., Bioinformatics 2022) baseline
# =============================================================================
# Pamona 0.1.0 (PyPI), algorithm code unmodified. Inputs are the per-modality
# standardised top-PCs written by `rev_linear_methods.R ... pca` (Pamona builds
# Euclidean kNN graphs, so low-dimensional inputs are required in practice).
# Prior: the disagreement matrix M of the Pamona README, M_ij = gamma if RNA cell
# i and ATAC cell j share the SAME GUIDE CATEGORY (the coarse metadata given to
# guided-PLS), 1 otherwise. The evaluation label `celltype` is never used.
# guide = "none" runs Pamona without any prior (M = None).
# Pamona is O(n^2) memory / O(n^3) time: if a modality has more than max_cells
# cells, a seeded random subset is used and written to cells.csv so that every
# other method can be re-scored on exactly the same cells.
#
# Usage: rev_pamona.py <scenario_dir> <guide|none> <pca_dir> <outdir> <seed> <gamma> <max_cells>
# Seeds: `seed` drives the subsampling; Pamona itself re-seeds numpy/random with
# its hard-coded 666 inside run_Pamona().
# =============================================================================
import sys, os, time, json, types
import numpy as np, pandas as pd
import ot                                    # must be imported before the stubs below
for _m in ("torch", "umap"):                 # only needed by pamona.eval / pamona.visualization
    sys.modules.setdefault(_m, types.ModuleType(_m))
import matplotlib; matplotlib.use("Agg")
from pamona import Pamona

sdir, guide, pca_dir, outdir = sys.argv[1:5]
seed, gamma, max_cells = int(sys.argv[5]), float(sys.argv[6]), int(sys.argv[7])
os.makedirs(outdir, exist_ok=True)
t0 = time.time()
m1 = pd.read_csv(os.path.join(sdir, "rna_meta.csv")); m2 = pd.read_csv(os.path.join(sdir, "atac_meta.csv"))
z1 = pd.read_csv(os.path.join(pca_dir, "Z1.csv")).values; z2 = pd.read_csv(os.path.join(pca_dir, "Z2.csv")).values
rng = np.random.default_rng(seed)
paired = ("paired_barcode" in m1 and len(m1) == len(m2)
          and (m1["paired_barcode"].values == m2["paired_barcode"].values).all())
i1 = np.sort(rng.choice(len(m1), max_cells, replace=False)) if len(m1) > max_cells else np.arange(len(m1))
if paired:   i2 = i1.copy()                  # keep the pairing for FOSCTTM (never shown to Pamona)
else:        i2 = np.sort(rng.choice(len(m2), max_cells, replace=False)) if len(m2) > max_cells else np.arange(len(m2))
pd.DataFrame({"rna_idx": pd.Series(i1), "atac_idx": pd.Series(i2)}).to_csv(os.path.join(outdir, "cells.csv"), index=False)

M = None
if guide != "none":
    g1 = m1["guide_" + guide].astype(str).values[i1]; g2 = m2["guide_" + guide].astype(str).values[i2]
    M = [np.where(g1[:, None] == g2[None, :], gamma, 1.0)]
P = Pamona.Pamona(M=M, n_neighbors=10, epsilon=0.001, Lambda=1.0, output_dim=30, verbose=False)
Z, T = P.run_Pamona([z1[i1], z2[i2]])
Z1, Z2 = np.real(Z[0]), np.real(Z[1])
# full-size files (NaN rows for cells not used) keep the evaluator's indexing simple
def full(z, idx, n):
    out = np.full((n, z.shape[1]), np.nan); out[idx] = z; return out
pd.DataFrame(full(Z1, i1, len(m1))).to_csv(os.path.join(outdir, "Z1.csv"), index=False)
pd.DataFrame(full(Z2, i2, len(m2))).to_csv(os.path.join(outdir, "Z2.csv"), index=False)
json.dump({"method": "pamona" if M is not None else "pamona_noprior", "guide": guide, "gamma": gamma,
           "n_neighbors": 10, "epsilon": 0.001, "Lambda": 1.0, "output_dim": 30,
           "n1": int(len(i1)), "n2": int(len(i2)), "subsampled": bool(len(i1) < len(m1) or len(i2) < len(m2)),
           "seed": seed, "pamona_internal_seed": 666, "seconds": time.time() - t0},
          open(os.path.join(outdir, "info.json"), "w"), indent=1)
print(f"Pamona done: {len(i1)} x {len(i2)} cells, {time.time()-t0:.0f} s")
