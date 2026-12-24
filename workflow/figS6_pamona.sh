#!/usr/bin/env bash
# =============================================================================
# Fig. S6 (Organogenesis): Pamona with the developmental stage as prior, all
# 10,000 RNA + 9,977 ATAC cells. One condition, one run; nothing else is refitted.
# Resumable: a step is skipped when its output exists and the stamp of its
# inputs and settings is unchanged.
# Usage (repository root, r-guidedpls on PATH):  bash workflow/figS6_pamona.sh      (STOP_AFTER=pca: preparation only)
#   afterwards: python3 src/final_tables.py s6 ; Rscript src/final_figures.R figS6
# Settings (as the full-size Pamona run of Fig. 4): 30 standardised PCs per
# modality (seed 42), Pamona 0.1.0, n_neighbors 10, epsilon 0.001, Lambda 1.0,
# output_dim 30, prior 0.5 for the same stage and 1.0 otherwise, seed 42
# (Pamona re-seeds with its internal 666), cell limit 10,000 for this call only
# (config/config.yaml is not changed), 4 threads.
# Time and memory: /usr/bin/time around the embedding step (read PCs, Pamona,
# write the embedding), one run. PCA, label transfer and UMAP are not included.
# =============================================================================
set -euo pipefail
in=output/Organogenesis/guidedpls_input/stage
pre=output/Organogenesis/preprocess
root=output/final_v131/Organogenesis/pamona_stage
order=output/final_v131/Organogenesis/germ_layer_rescore/rds_cell_order.csv
scenario="$root/scenario"; pc="$root/pca"; fit="$root/fit"
py=envs/revision-venv/bin/python
SEED=42; NPC=30; GAMMA=0.5; MAXCELLS=10000; THREADS=4
mkdir -p "$scenario" "$pc" "$fit" "$root/logs"

stamp() { cat "$@" 2>/dev/null | sha256sum | cut -d' ' -f1; }          # hash of the files given
fresh() { [ -f "$1" ] && [ "$(cat "$1")" = "$2" ]; }                   # stamp file equals the expected value

# 0. cell order of the preprocessed objects (the matrices carry no cell IDs)
[ -f "$order" ] || Rscript src/org_rds_cell_order.R "$pre/rna_combined.rds" "$pre/atac_processed.rds" "$order"

# 1. the matrices of guided-PLS, unchanged, as sparse .rds
s1="$(stamp "$in/X1.mtx" "$in/X2.mtx" src/org_mtx_to_rds.R)"
if fresh "$scenario/.stamp_matrices" "$s1" && [ -f "$scenario/X1.rds" ] && [ -f "$scenario/X2.rds" ]; then echo "[1] matrices: reused"
else Rscript src/org_mtx_to_rds.R "$in/X1.mtx" "$in/X2.mtx" "$scenario"; echo "$s1" > "$scenario/.stamp_matrices"; fi

# 2. metadata of the fit (cell_id and guide_stage only), after the cell-order checks
python3 src/org_pamona.py prepare "$in" "$pre" "$order" "$scenario"

# 3. 30 standardised principal components per modality
s3="$(stamp "$scenario/.stamp_matrices" "$scenario/rna_meta.csv" "$scenario/atac_meta.csv" src/rev_linear_methods.R; echo "$SEED $NPC")"
s3="$(echo "$s3" | sha256sum | cut -d' ' -f1)"
if fresh "$pc/.stamp" "$s3" && [ -f "$pc/Z1.csv" ] && [ -f "$pc/Z2.csv" ]; then echo "[3] PCA: reused"
else OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript src/rev_linear_methods.R "$scenario" stage pca "$pc" "$SEED" "$NPC" > "$root/logs/pca.log" 2>&1; echo "$s3" > "$pc/.stamp"; fi

if [ "${STOP_AFTER:-}" = pca ]; then echo "stopped after the PCA (STOP_AFTER=pca)"; exit 0; fi

# 4. Pamona (the only step that is timed)
s4="$(stamp "$pc/Z1.csv" "$pc/Z2.csv" "$scenario/rna_meta.csv" "$scenario/atac_meta.csv" src/rev_pamona.py; echo "$SEED $GAMMA $MAXCELLS $THREADS")"
s4="$(echo "$s4" | sha256sum | cut -d' ' -f1)"
if fresh "$fit/.stamp" "$s4" && [ -f "$fit/info.json" ] && [ -f "$root/logs/pamona.time" ]; then echo "[4] Pamona: reused"
else
  export OMP_NUM_THREADS=$THREADS OPENBLAS_NUM_THREADS=$THREADS MKL_NUM_THREADS=$THREADS
  { date -Is; uptime; free -g | sed -n 2p; "$py" -c "import pamona, ot, numpy, scipy, sklearn, sys; print('python', sys.version.split()[0], 'POT', ot.__version__, 'numpy', numpy.__version__, 'scipy', scipy.__version__, 'scikit-learn', sklearn.__version__)"; "$py" -m pip show pamona 2>/dev/null | sed -n 1,2p; echo "threads $THREADS seed $SEED gamma $GAMMA max_cells $MAXCELLS"; } > "$root/logs/pamona.env"
  /usr/bin/time -f '%e %M' -o "$root/logs/pamona.time" \
    "$py" src/rev_pamona.py "$scenario" stage "$pc" "$fit" "$SEED" "$GAMMA" "$MAXCELLS" > "$root/logs/pamona.log" 2>&1
  echo "$s4" > "$fit/.stamp"
  unset OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS
fi

# 5. embedding with cell IDs, label transfer (k = 11, Euclidean, 30 dimensions as they are), cost record
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 src/org_pamona.py collect "$scenario" "$fit" "$root/logs/pamona.time" "$root"
echo "done: $root"
