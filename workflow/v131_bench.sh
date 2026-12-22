#!/usr/bin/env bash
# =============================================================================
# guidedPLS 1.3.1 re-computation: solver timing under identical conditions.
# Run on an otherwise idle machine:   [SINGULARITY=...] bash workflow/v131_bench.sh [reps=3] [threads=4]
# One fresh R process per measurement, strictly sequential, fixed thread count, order of the
# modes reversed on every other repetition. Two environments, never mixed in one ratio:
#   conda      r-guidedpls env (R 4.5.1, OpenBLAS 0.3.30): guidedPLS 1.2.0 (as in the old runs),
#              and CRAN 1.3.1 from envs/Rlib-guidedPLS-1.3.1 with solver = svd / qr
#   container  ghcr.io/rikenbit/guidedpls:e6c1678 (sandbox): 1.3.1 with solver = svd / qr
# Raw rows: report/v1.3.1/benchmark/bench_raw.csv (appended; delete to start again).
# =============================================================================
set -euo pipefail
REPS=${1:-3}; THREADS=${2:-4}
export PATH=/home/koki/anaconda3/envs/r-guidedpls/bin:$PATH
SING=${SINGULARITY:-singularity}     # a singularity >= 3.6 binary (e.g. SINGULARITY=/path/to/conda-env/bin/singularity)
export OMP_NUM_THREADS=$THREADS OPENBLAS_NUM_THREADS=$THREADS
LIB=$PWD/envs/Rlib-guidedPLS-1.3.1; SB=$PWD/envs/sif/guidedpls_e6c1678_sandbox
OUT=report/v1.3.1/benchmark/bench_raw.csv; mkdir -p "$(dirname $OUT)"
uptime | tee report/v1.3.1/benchmark/load_before.txt
one() {   # env mode scenario guide rep order
  local env=$1 mode=$2 sc=$3 g=$4 rep=$5 ord=$6
  case "$env:$mode" in
    conda:gpls_default|conda:agg_local_*) Rscript src/v131_bench.R output/revision/scenarios/$sc $g $mode conda $rep $ord $OUT 2>&1 | tail -1 ;;
    conda:*)     GUIDEDPLS_LIB=$LIB Rscript src/v131_bench.R output/revision/scenarios/$sc $g $mode conda $rep $ord $OUT 2>&1 | tail -1 ;;
    container:*) $SING exec --env OMP_NUM_THREADS=$THREADS,OPENBLAS_NUM_THREADS=$THREADS $SB Rscript src/v131_bench.R output/revision/scenarios/$sc $g $mode container $rep $ord $OUT 2>&1 | tail -1 ;;
  esac
}
for scg in "PBMC_paired g5" "BMMC_paired_s1d1 g6"; do set -- $scg; sc=$1; g=$2
  for rep in $(seq 1 $REPS); do
    L="conda:gpls_default conda:gpls_svd conda:gpls_qr container:gpls_svd container:gpls_qr conda:agg_local_unit conda:agg_pkg_unit conda:agg_local_ls conda:agg_pkg_ls container:agg_pkg_unit container:agg_pkg_ls"
    if (( rep % 2 == 0 )); then L=$(echo $L | tr ' ' '\n' | tac | tr '\n' ' '); ord=reversed; else ord=forward; fi
    for em in $L; do one ${em%%:*} ${em##*:} $sc $g $rep $ord; done
  done
done
uptime | tee report/v1.3.1/benchmark/load_after.txt
