#!/bin/bash
# build.sh -- compiles the C code (needs R and a C compiler). Run from the repository root: bash build.sh
# No contraction of floating-point operations, so that the results are the same on every x86-64 processor.
[ -f designs/v3/cei_fast_2d_v3.c ] || { echo "Run this script from the repository root: bash build.sh"; exit 1; }
for f in designs/v3/cei_fast_2d_v3 designs/v3/ewoc2_fast_2d_v3 one_drug/v3/src/ms_nm one_drug/v6_bqd_continual/src/fast6b; do
  PKG_CFLAGS="-ffp-contract=off -fno-fast-math" R CMD SHLIB -o "$f.so" "$f.c" || exit 1
  rm -f "$f.o"
done
echo "Compiled 4 files."
