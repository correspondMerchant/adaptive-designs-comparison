#!/bin/bash
# two_drugs.sh -- all trials of two drugs and their analysis, in the order in which the parts depend on each other
# Run from the repository root: bash full_run/two_drugs.sh [cores]
# Every step skips trials that are already saved, so the same command continues a run that was stopped.
set -e
[ -f build.sh ] || { echo "Run this script from the repository root."; exit 1; }
CORES=${1:-4}

R="env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 Rscript --no-init-file"
step() { echo "[$(date +%H:%M:%S)] $*"; "$@"; }

# ---- 1. first set of runs: tuning and reporting trials of five designs
A=two_drugs/v3
[ -s $A/out/timing_2d_v3.csv ] || { mkdir -p $A/out; step $R $A/timing_2d_v3.R cores=$CORES; }   # seconds per trial, for the estimates only
step python3 $A/make_jobs_2d_v3.py tune
step $R $A/run_jobs_2d_v3.R jobs=out/jobs_tune.csv cores=$CORES
step $R $A/tune_2d_v3.R
step python3 $A/make_jobs_2d_v3.py rep
step $R $A/run_jobs_2d_v3.R jobs=out/jobs_rep.csv cores=$CORES
step $R $A/summarize_2d_v3.R
step $R misplanned/mis3_2d.R mode=plan
step $R $A/run_jobs_2d_v3.R jobs=out/jobs_mis3.csv cores=$CORES

# ---- 2. larger final computation of the design of Jimenez and Tighiouart (key ewoc2v4), first repeated tunings
A=two_drugs/v4
run4() { step $R two_drugs/v4/run_jobs_2d_v4.R jobs=out/jobs_$1.csv cores=$CORES; }
step python3 $A/make_jobs_2d_v4.py tune t1_tune rules=stagewise4:8; run4 t1_tune
step $R $A/tune_2d_v4.R rules=stagewise4 name=t1
step python3 $A/make_jobs_2d_v4.py rep t1_rep choice=out/tuning_choice_t1.csv; run4 t1_rep
step python3 $A/make_jobs_2d_v4.py tune t3b_tune rules=ewoc2v4:1-2 sec=ewoc2v4:4.6; run4 t3b_tune
step $R $A/tune_2d_v4.R rules=ewoc2v4 name=t3 learns=1-2
step python3 $A/choice_rep_v4.py                                   # settings reported with this computation: 200 patients
step python3 $A/make_jobs_2d_v4.py rep t3_rep choice=out/tuning_choice_t3_rep.csv sec=ewoc2v4:4.6; run4 t3_rep
step python3 $A/make_jobs_2d_v4.py tune t4_tune rules=ewoc2v4:3-4-5-6-7 Ns=200 sec=ewoc2v4:4.6; run4 t4_tune
step $R $A/tune_2d_v4.R rules=ewoc2v4 name=t4 Ns=200
step python3 $A/t4_wins_v4.py
for r in 1 2; do
  step python3 $A/make_jobs_2d_v4.py tune t6v_r$r rules=factorial:1,ewoc2v4:1-2 Ns=200 off=$((20000000 + 1000000 * r)) phase=tune_r$r sec=ewoc2v4:4.6; run4 t6v_r$r
done

# ---- 3. all seven learning settings of that design with 200 patients, more trials for false selection
A=two_drugs/v5
run5() { step $R two_drugs/v5/run_jobs_2d_v5.R jobs=$1 cores=$CORES; }
step python3 $A/make_jobs_2d_v5.py rep t7_rep choice=two_drugs/v4/out/tuning_choice_t4_win.csv Ns=200 sec=ewoc2v4:1.75
step python3 $A/make_jobs_2d_v5.py elig t8_elig specs=ewoc2v4:1,ewoc2v4:5,factorial5:1 groups=S6_2d,T10 R=6000 off=60000000 Ns=200 sec=ewoc2v4:1.75
run5 out/jobs_t7_rep.csv,out/jobs_t8_elig.csv
for r in 1 2; do step python3 $A/make_jobs_2d_v5.py tune t6f5_r$r rules=factorial5:1 Ns=200 off=$((20000000 + 1000000 * r)) phase=tune_r$r; done
run5 out/jobs_t6f5_r1.csv,out/jobs_t6f5_r2.csv
for r in 1 2; do step $R $A/tune_2d_v5.R rules=factorial,factorial5,ewoc2v4 name=t6_r$r phase=tune_r$r Ns=200; done
step python3 $A/make_jobs_2d_v5.py rep t6_rep_L2 choice=out/tuning_choice_t6_r1.csv rules=ewoc2v4 learns=2 groups=RC2 Ns=200 sec=ewoc2v4:1.65
run5 out/jobs_t6_rep_L2.csv
step python3 $A/choice_t7_v5.py
T1=two_drugs/v4/out/tuning_choice_t1.csv
OLD=$T1,two_drugs/v4/out/tuning_choice_t3_rep.csv
NEW=$T1,two_drugs/v5/out/tuning_choice_t7new.csv
REP=stagewise:stagewise4,ewoc2:ewoc2v4
step $R $A/summarize_2d_v5.R choice=$NEW replace=$REP tag=_t7new Ns=200
step $R $A/summarize_2d_v5.R choice=$OLD replace=$REP tag=_t8 Ns=200 pool=elig pool_cells=T200_010
step $R $A/t8_2d_v5.R

# ---- 4. final runs: one order of selection for all designs, six tunings of every design
A=two_drugs/v6
mkdir -p $A/out
run6() { step $R two_drugs/v6/run_jobs_2d_v6.R jobs=$1 cores=$CORES; }
step python3 $A/mk_lists_v6.py; step python3 $A/mk_lists2_v6.py; step python3 $A/mk_lists3_v6.py
run6 out/jobs_short.csv,out/jobs_rep_lago.csv
run6 out/jobs_long.csv,out/jobs_nomin.csv
run6 out/jobs_cei100.csv
for r in 0 1 2 3 4 5; do for N in 100 200; do
  e=ewoc2; [ $N = 200 ] && e=ewoc2v4; p=tune_r$r; [ $r = 0 ] && p=tune
  step $R $A/tune_2d_v6.R rules=factorial,factorial5,stagewise6,$e,cei name=r${r}_N$N phase=$p min3=yes Ns=$N
  step $R $A/tune_2d_v6.R rules=factorial,factorial5,stagewise6,$e,cei name=nomin_r${r}_N$N phase=$p min3=no Ns=$N
done; done
step $R $A/choice0_v6.R
step $R $A/need_rep_v6.R                                           # settings that a repetition chose and that have no reporting trials
[ -f $A/out/jobs_need.csv ] && run6 out/jobs_need.csv
step $R $A/summarize_2d_v6.R tag= pool=elig pool_cells=T200_010
step $R $A/rec_rows_2d_v6.R tag=
step $R $A/t2_rescore_2d_v6.R tag= nlearn=ewoc2v4:2
step $R $A/mis3_2d_v6.R
step $R $A/d2_2d_v6.R tag=
step $R $A/nomin_2d_v6.R
step $R $A/d2_2d_v6.R tag=_nomin pre=nomin_ min3=no
step $R $A/check1_v6.R
step $R $A/check2_v6.R

# ---- 5. sensitivity run: the larger final computation with 100 patients
A=two_drugs/v6_large
mkdir -p $A/out
step python3 $A/make_jobs_large.py
step $R $A/tune_large.R rules=ewoc2v4 name=large_N100 phase=tune Ns=100
step $R $A/run_jobs_large.R jobs=out/jobs_rep.csv cores=$CORES
step $R $A/analyse_large.R
step $R $A/check_large.R
step $R $A/breakeven.R
echo TWO_DRUGS_DONE
