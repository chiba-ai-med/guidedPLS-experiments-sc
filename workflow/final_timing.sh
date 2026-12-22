#!/usr/bin/env bash
# [Final revision] wall time and peak RSS of the valid-component guided-PLS job
# (src/final_gpls_rank.R: read -> fit (guidedPLS 1.3.1, QR) -> select -> kNN -> write),
# one process at a time, 1 thread, alternating PBMC / Organogenesis.
# Usage: bash workflow/final_timing.sh [reps=3]      (run on an otherwise idle machine)
# Appends to output/final_v131/timing/gpls_rank_job_times.csv; scratch outputs are compared
# with the production predictions and removed.
set -euo pipefail
REPS=${1:-3}
[ -n "${R_ENV_BIN:-}" ] && export PATH=$R_ENV_BIN:$PATH      # bin directory of the r-guidedpls conda env, if not already on PATH
export GUIDEDPLS_LIB=$PWD/envs/Rlib-guidedPLS-1.3.1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
T=output/final_v131/timing; mkdir -p $T; OUT=$T/gpls_rank_job_times.csv
[ -f $OUT ] || echo "dataset,condition,rep,order,started,load1_before,other_R_or_snakemake,wall_s,max_rss_mb,read_s,fit_s,select_standardize_knn_s,write_s,labels_identical_to_production" > $OUT
n=0
for rep in $(seq 1 $REPS); do
  for dc in PBMC:germlayer Organogenesis:stage; do
    d=${dc%%:*}; c=${dc##*:}; n=$((n+1)); S=$T/scratch_${d}_$rep
    L=$(cut -d' ' -f1 /proc/loadavg); B=$(pgrep -fc "snakemake -s|Rscript |rev_pamona" || true)
    /usr/bin/time -f "%e %M" -o $T/time.tmp Rscript src/final_gpls_rank.R output/$d/guidedpls_input/$c output/$d/preprocess $S 11 > $T/log_${d}_$rep.txt 2>&1
    same=$(cmp -s $S/predicted_labels.csv output/final_v131/$d/guidedpls/$c/predicted_labels.csv && echo TRUE || echo FALSE)
    st=$(awk -F, 'NR>1{printf "%s%s", (NR>2?",":""), $2}' $S/timing.csv)
    echo "$d,$c,$rep,$n,$(date '+%F %T'),$L,$B,$(awk '{printf "%s,%.1f",$1,$2/1024}' $T/time.tmp),$st,$same" >> $OUT
    rm -rf $S $T/time.tmp
  done
done
cat $OUT
