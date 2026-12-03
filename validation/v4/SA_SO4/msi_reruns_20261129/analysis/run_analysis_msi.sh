#!/bin/bash
# SA_SO4 V4 msi 10.8.3 reruns: analysis of record for the linear optics (29 Nov 2026). Copy of the SA_Cl package's
# run_analysis_msi.sh (validation/v4/SA_Cl/msi_reruns_20261126/analysis, md5 ce04bd99) with SA_SO4 paths, md5s and legs;
# every difference is listed in DIFFS_vs_SA_Cl.txt.
# Runs ON msi, inside the staged tree $ROOT (stage_and_run.sh copies it there from the Pi):
#   $ROOT/scripts/optic_analysis.py (f0726aba), $ROOT/tools/optic_nan_check.py (e0d17c33),
#   $ROOT/stage_v4/nb6/SA_SO4/{system_info.json, 03_abinit_optics/gs.abi} (the V4 inputs of record),
#   $ROOT/data/msi/run/<leg>/ (= /root/sulfa-nlo-archive/msi/v4_reruns/SA_SO4/run/<leg>/),
#   $ROOT/data/vm/run/ (= /root/sulfa-nlo-archive/skdt3/s6/runs/v4/SA_SO4/run/, the guarded 10.0.3 VM legs),
#   $ROOT/data/MD5SUMS (the archive md5 of every staged data file), $ROOT/helper/lin_lambda.py.
# Light: one Python process at a time, nice 19, 1 BLAS thread.
set -u
ROOT=${1:?usage: run_analysis_msi.sh ROOT}
cd "$ROOT" || exit 2
PY=/data/miniforge3/envs/py/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
SI=stage_v4/nb6/SA_SO4/system_info.json
GS=stage_v4/nb6/SA_SO4/03_abinit_optics/gs.abi
OUT=out
mkdir -p $OUT
stop() { echo "ANALYSIS_STOP: $*"; exit 3; }
chk() { [ "$(md5sum < "$1" | cut -c1-32)" = "$2" ] || stop "$1 md5 $(md5sum < "$1" | cut -c1-32), expected $2"; }
chk scripts/optic_analysis.py f0726aba799e893061f3ff2c8b2d96e2
chk tools/optic_nan_check.py e0d17c332e464418cdc17dec2a05d9d4
chk $SI c57af2ebf95ccf7719e2c27f9112b35b
chk $GS 5c918425c3f9ae8f7c390279830b5464
chk helper/lin_lambda.py 73eb12e531f67e966f460cfdbad5f15b
(cd data && md5sum -c --quiet MD5SUMS) || stop "data md5 differs from the archive MD5SUMS"
echo "DATA_MD5_OK $(wc -l < data/MD5SUMS)"
T() { /usr/bin/time -f "%e s %M kB" -o "$1.time" nice -n 19 "${@:2}"; }

MSI_LEGS="optic_A3prod_gsr optic_hse optic_pbe optic_hse_plus300meV optic_hse_minus300meV optic_hse_nbs1368 optic_hse_nbs912 optic_hse_nbs732 optic_pbe_nbs1368 optic_pbe_nbs912 optic_pbe_nbs732"
for L in $MSI_LEGS; do
  D=data/msi/run/$L
  T $OUT/${L}_analysis $PY -I scripts/optic_analysis.py $D/$L.in --optic-log $D/$L.log --system-info $SI \
      --structure-abi $GS --json $OUT/${L}_analysis.json > $OUT/${L}_analysis.txt 2> $OUT/${L}_analysis.err \
      || stop "optic_analysis $L: $(tail -n 2 $OUT/${L}_analysis.err)"
  T $OUT/${L}_lin1550 $PY -I helper/lin_lambda.py --script scripts/optic_analysis.py --input $D/$L.in \
      --optic-log $D/$L.log --system-info $SI --structure-abi $GS --json $OUT/${L}_lin1550.json \
      > $OUT/${L}_lin1550.txt 2> $OUT/${L}_lin1550.err || stop "lin_lambda $L: $(tail -n 2 $OUT/${L}_lin1550.err)"
  echo "OK $L"
done
for L in optic_A3prod_gsr optic_A3prod_wfk optic_R optic_A3ref optic_A1ref; do
  D=data/vm/run
  T $OUT/vm_${L}_analysis $PY -I scripts/optic_analysis.py $D/$L.in --optic-log $D/$L.in.log --system-info $SI \
      --structure-abi $GS --json $OUT/vm_${L}_analysis.json > $OUT/vm_${L}_analysis.txt 2> $OUT/vm_${L}_analysis.err \
      || stop "optic_analysis vm $L: $(tail -n 2 $OUT/vm_${L}_analysis.err)"
  T $OUT/vm_${L}_lin1550 $PY -I helper/lin_lambda.py --script scripts/optic_analysis.py --input $D/$L.in \
      --optic-log $D/$L.in.log --system-info $SI --structure-abi $GS --json $OUT/vm_${L}_lin1550.json \
      > $OUT/vm_${L}_lin1550.txt 2> $OUT/vm_${L}_lin1550.err || stop "lin_lambda vm $L"
  echo "OK vm $L"
done
# band scan at the NC scissor: optic_analysis.py --compare --series bands (732 / 912 / 1368 / 1824)
T $OUT/bandscan_hse_compare $PY -I scripts/optic_analysis.py --compare --series bands \
    data/msi/run/optic_hse_nbs732/optic_hse_nbs732.in data/msi/run/optic_hse_nbs912/optic_hse_nbs912.in \
    data/msi/run/optic_hse_nbs1368/optic_hse_nbs1368.in data/msi/run/optic_hse/optic_hse.in \
    --system-info $SI --structure-abi $GS --json $OUT/bandscan_hse_compare.json \
    > $OUT/bandscan_hse_compare.txt 2> $OUT/bandscan_hse_compare.err || stop "compare: $(tail -n 2 $OUT/bandscan_hse_compare.err)"
echo "OK compare"
# PBE band scan (guard 1e-10 Ha), information (SA_SO4 only: SA_Cl had no PBE scan legs)
T $OUT/bandscan_pbe_compare $PY -I scripts/optic_analysis.py --compare --series bands \
    data/msi/run/optic_pbe_nbs732/optic_pbe_nbs732.in data/msi/run/optic_pbe_nbs912/optic_pbe_nbs912.in \
    data/msi/run/optic_pbe_nbs1368/optic_pbe_nbs1368.in data/msi/run/optic_pbe/optic_pbe.in \
    --system-info $SI --structure-abi $GS --json $OUT/bandscan_pbe_compare.json \
    > $OUT/bandscan_pbe_compare.txt 2> $OUT/bandscan_pbe_compare.err || stop "compare pbe: $(tail -n 2 $OUT/bandscan_pbe_compare.err)"
echo "OK compare pbe"
(cd $OUT && md5sum $(ls | grep -v '^MD5SUMS.out$') > MD5SUMS.out)
echo "ANALYSIS_DONE $(ls $OUT | wc -l) files"
