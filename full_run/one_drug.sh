#!/bin/bash
# one_drug.sh -- all trials of one drug and their analysis, in the order in which the parts depend on each other
# Run from the repository root: bash full_run/one_drug.sh [cores]
# Every step skips trials that are already saved, so the same command continues a run that was stopped.
set -e
[ -f build.sh ] || { echo "Run this script from the repository root."; exit 1; }
CORES=${1:-4}

R="env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 Rscript --no-init-file"
step() { echo "[$(date +%H:%M:%S)] $*"; "$@"; }

# ---- 1. first set of runs: tuning and reporting trials of nine designs in 23 kinds of trial
A=one_drug/v3
step $R $A/make_jobs3.R phase=tune out=out
step $R $A/run_jobs3.R jobs=$A/out/jobs_tune.csv cores=$CORES
step $R $A/tune_v3.R out=out cores=$CORES
step $R $A/make_jobs3.R phase=rep out=out
step $R $A/run_jobs3.R jobs=$A/out/jobs_rep.csv cores=$CORES
step $R $A/summarize_v3.R out=out cores=$CORES

# ---- 2. constants of the planned trial used in the other kinds of trial
step $R misplanned/make_jobs_mis3.R
step $R $A/run_jobs3.R jobs=$A/out/jobs_mis3.csv cores=$CORES
step $R misplanned/summarize_mis3.R cores=$CORES

# ---- 3. fixed design with the LAGO final rule, other starting doses, second set of random curves, first repeated tunings
A=one_drug/v4
step $R $A/make_jobs4.R phase=tune items=O4,O5,O7,O8
step $R $A/make_jobs4.R phase=rep1 items=O4,O6
step $R $A/run_jobs4.R jobs=$A/out/jobs_tune_O4O5O7O8.csv,$A/out/jobs_rep1_O4O6.csv cores=$CORES
step $R $A/tune_v4.R mode=v4 cores=$CORES
step $R $A/make_jobs4.R phase=rep2 items=O5,O7,O8
step $R $A/run_jobs4.R jobs=$A/out/jobs_rep2_O5O7O8.csv cores=$CORES
for it in O4 O6 O5 O7 O8; do step $R $A/summarize_v4.R item=$it cores=$CORES; done
step $R $A/rescore_o12_v4.R cores=$CORES

# ---- 4. further repeated tunings
A=one_drug/v5
step $R $A/make_jobs5.R phase=tune
step $R $A/run_jobs5.R jobs=$A/out/jobs_tune_O9.csv cores=$CORES
step $R $A/tune_v5.R mode=v5 cores=$CORES
step $R $A/make_jobs5.R phase=rep
step $R $A/run_jobs5.R jobs=$A/out/jobs_rep_O9.csv cores=$CORES
step $R $A/summarize_v5.R cores=$CORES
step $R $A/widen_v5.R cores=$CORES
step $R $A/make_jobs_o10.R phase=tune
step $R $A/run_jobs_o10.R jobs=$A/out/jobs_tune_O10.csv cores=$CORES
step $R $A/tune_o10.R cores=$CORES
step $R $A/make_jobs_o10.R phase=rep
step $R $A/run_jobs_o10.R jobs=$A/out/jobs_rep_O10.csv cores=$CORES
step $R $A/summarize_o10.R cores=$CORES
step $R $A/widen_o10.R

# ---- 5. LAGO design with one stage
step $R checks/independent/one_engine/run_st1.R

# ---- 6. final runs of the quasi-likelihood and continual designs, and stochastic approximation with the LAGO final rule
A=one_drug/v6_bqd_continual
step $R $A/make_jobs6.R phase=tune rules=continual
step $R $A/run_jobs6.R jobs=$A/out/jobs_tune_continual.csv cores=$CORES
step $R $A/tune_v6.R rules=F1,F2,F1L,continual cores=1
step $R $A/make_jobs6.R phase=rep rules=continual
step $R $A/run_jobs6.R jobs=$A/out/jobs_rep_continual.csv cores=$CORES
step $R $A/summarize_v6.R rules=continual tag=continual cores=1
step $R $A/make_jobs6.R phase=tune rules=bqd
step $R $A/run_jobs6.R jobs=$A/out/jobs_tune_bqd.csv cores=$CORES
step $R $A/tune_v6.R rules=bqd cores=$CORES
step $R $A/make_jobs6.R phase=rep rules=bqd
step $R $A/run_jobs6.R jobs=$A/out/jobs_rep_bqd.csv cores=$CORES
step $R $A/summarize_v6.R rules=bqd,continual tag=v6 cores=$CORES
step $R $A/make_jobs6.R phase=tune rules=bsa
step $R $A/run_jobs6.R jobs=$A/out/jobs_tune_bsa.csv cores=$CORES
step $R $A/tune_v6.R rules=bsaL,bsa,stagewise cores=$CORES
step $R $A/make_jobs6.R phase=rep rules=bsa
step $R $A/run_jobs6.R jobs=$A/out/jobs_rep_bsa.csv cores=$CORES
step $R $A/summarize_v6.R rules=bsaL vs=stagewise,bsa tag=sens cores=$CORES

# ---- 7. final cutoffs, 10 repeated tunings where a design needs them, final results
A=one_drug/v6_main
step $R $A/s1_retune.R $CORES
step $R $A/s2_screen.R
step $R $A/s3_jobs.R phase=tune
step $R $A/run6.R jobs=$A/out/jobs_tune_D2.csv cores=$CORES
step $R $A/s3_jobs.R phase=rep
step $R $A/run6.R jobs=$A/out/jobs_rep_D2.csv cores=$CORES
step $R $A/s4_reps.R cells=A02,A03,A07,A08,A09,A10,A12,A13,A14,A15,A16,A23 cores=$CORES
step $R $A/s7_onestage.R
step $R $A/s9_merge.R tag=v6
step $R $A/s3_jobs.R phase=tune cells=A05 rules=F1,F2,F1L tag=A05
step $R $A/run6.R jobs=$A/out/jobs_tune_A05.csv cores=$CORES
step $R $A/s4_reps.R cells=A05 rules=F1,F2,F1L cores=$CORES
for p in tune rep sum; do step $R $A/sB_reps.R phase=$p cells=A03,A05,A23 rule=continual cores=$CORES; done
step $R $A/s5_verdict.R tag=_final
step $R $A/s13_fragile.R

# ---- 8. starting doses 0.4 and 0.8 in the two kinds of trial in which an adaptive design is better
step $R $A/s6_start.R phase=jobs cells=A12,A23 rules=stagewise tag=start
step $R $A/run6.R jobs=$A/out/jobs_jobs_start.csv cores=$CORES
step $R $A/s6_start.R phase=rep cells=A12,A23 rules=stagewise tag=start
step $R $A/run6.R jobs=$A/out/jobs_rep_start.csv cores=$CORES
for s in 0.4 0.8; do step $R $A/s4_reps.R cells=A12,A23 rules=stagewise suffix=_s$s; done
step $R $A/s6_start.R phase=sum cells=A12,A23 rules=stagewise tag=start
for s in 0.4 0.8; do for p in tune rep sum; do step $R $A/sB_reps.R phase=$p cells=A23 rule=continual start=$s cores=$CORES; done; done
step $R $A/s6_start.R phase=sum cells=A23 rules=continual tag=start_continual
for s in 0.4 0.8; do for q in A12:continual A12:bqd A23:bqd; do for p in tune rep sum; do
  step $R $A/sB_reps.R phase=$p cells=${q%%:*} rule=${q##*:} start=$s cores=$CORES n=1; done; done; done
for q in A12:threestage,cobe,bsa A23:threestage,cobe,bsa,rarlisted; do c=${q%%:*}; r=${q##*:}
  step $R $A/s6_start.R phase=jobs cells=$c rules=$r n=1 tag=other$c
  step $R $A/run6.R jobs=$A/out/jobs_jobs_other$c.csv cores=$CORES
  step $R $A/s6_start.R phase=rep cells=$c rules=$r n=1 tag=other$c
  step $R $A/run6.R jobs=$A/out/jobs_rep_other$c.csv cores=$CORES
  for s in 0.4 0.8; do step $R $A/s4_reps.R cells=$c rules=$r suffix=_s$s n=1 cores=$CORES; done; done
step $R $A/s6_start.R phase=sum cells=A12 rules=continual,bqd,threestage,cobe,bsa n=1 tag=start_otherA12
step $R $A/s6_start.R phase=sum cells=A23 rules=bqd,threestage,cobe,bsa,rarlisted n=1 tag=start_otherA23
for p in tune rep sum; do step $R $A/sB_reps.R phase=$p cells=A12 rule=continual start=0.8 cores=$CORES; done
step $R $A/s6_start.R phase=sum cells=A12 rules=continual starts=0.8 tag=start_continualA12

# ---- 9. result files and the calculations of the supplement
step $R $A/s11_compat.R
B=analysis/supplement
step $R $B/run_mis.R cores=$CORES
step $R $B/run_mistune.R cores=$CORES
for f in rescore mis alt match bqd_safe; do step $R $B/$f.R cores=$CORES; done

# ---- 10. independent recomputation of the final results
step $R $A/s8_second.R cells=A03,A05,A23 rule=continual tag=_final
step $R $A/s8_second.R cells=A12,A23,A10,A15 rule=stagewise tag=_final
echo ONE_DRUG_DONE
