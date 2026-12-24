#!/bin/bash
# centers.sh -- all center trials and their analysis, in the order in which the parts depend on each other
# Run from the repository root: bash full_run/centers.sh [cores]
# Every step skips trials that are already saved, so the same command continues a run that was stopped.
set -e
[ -f build.sh ] || { echo "Run this script from the repository root."; exit 1; }
CORES=${1:-4}

R="env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 Rscript --no-init-file"
step() { echo "[$(date +%H:%M:%S)] $*"; "$@"; }

KINDS=("main 0.10" "large 0.10" "main 0.02" "main 0.362" "large 0.02" "large 0.362")

# ---- 1. first set of runs
A=centers/v3
for p in tune report summ; do for c in "${KINDS[@]}"; do step $R $A/cell_v3.R $c $p $CORES; done; done
step $R $A/combine_v3.R

# ---- 2. fixed factorial with the LAGO final rule, matched effects at intracluster correlation 0.362, first repeated tunings
A=centers/v4
for p in tune report; do for c in "${KINDS[@]}"; do step $R $A/cell_v4.R $c $p $CORES 1000 2000 5000 5000 B2L; done; done
for p in tune report summ; do for d in main large; do
  step $R $A/cell_v4.R $d 0.362 $p $CORES 1000 2000 5000 5000 B2,B2m,B3,B3-2,B3t,B2L centers/v4/cells match; done; done
for r in 1 2 3 4 5; do step $R $A/cell_v4.R main 0.10 tune $CORES 1000 2000 5000 5000 B2,B3,B3-2,B2L centers/v4/c4/rep$r rep$r; done
step $R $A/c4_summ_v4.R

# ---- 3. final runs
A=centers/v6
mkdir -p $A/out
step $R $A/run_v6.R curves $CORES
step $R $A/run_v6.R tune $CORES
step $R $A/run_v6.R report1 $CORES
step $R $A/analyse_v6.R screen $CORES
step $R $A/run_v6.R report2 $CORES
step $R $A/run_v6.R reps $CORES 1-9 B_main_icc0.020,B_large_icc0.100 FA,SC,L3n,L3s
step $R $A/run_v6.R reps $CORES 1-9 B_large_icc0.100 L2
step $R $A/run_v6.R reps $CORES 1-9 B_large_icc0.020 FA,SC,L3n,L3s
step $R $A/run_v6.R reps $CORES 1-9 B_main_icc0.100,B_large_icc0.362,B_large_icc0.362m FA,SC
step $R $A/run_v6.R check $CORES
step $R $A/analyse_v6.R final $CORES
step $R $A/second_route_v6.R B_main_icc0.020,0.10,B2m,B2,B2L B_main_icc0.020,0.10,B3,B2 B_large_icc0.100,0.10,B2m,B2 B_main_icc0.100,0.10,B3,B2,B2L
echo CENTERS_DONE
