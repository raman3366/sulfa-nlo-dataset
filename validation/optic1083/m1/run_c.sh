#!/usr/bin/env bash
# run_c.sh -- PLAN_2026-11-16 §3 (c): ABINIT's own optic tests for the 10.8.3 msi optic build. The test chains need
# abinit for the DDK/WFK step, which the msi 10.8.3 build does not have (optic target only), so that step runs with
# the validated 10.0.3 abinit (env abinit), as planned ("DDK/WFK from 10.0.3 abinit"). Then:
#   v7 t47 (abinit 10.0.3) -> t48 (1WF route) and t49 (EVK route) with optic 10.8.3, against the 10.8.3 references
#   tutorespfn toptic_1 (abinit 10.0.3) -> toptic_2 with optic 10.8.3, against the 10.8.3 references
#   control: optic 10.0.3 on the same t47/toptic_1 files with the 10.0.3 inputs, against the 10.0.3 references
# Inputs and references: the 10.8.3 source tree on msi (md5 d4181832... tarball) and, for 10.0.3, the files at tag 10.0.3
# from raw.githubusercontent.com (as validation/abinit_toptic/toptic_test.sh). 1 MPI rank each.
set -u
S=/data/build/abinit1083/abinit-10.8.3/tests
W=/data/runs/validation/optic1083/m1/c_tests
O1083=/data/build/abinit1083/abinit-10.8.3/build/src/98_main/optic
G=https://raw.githubusercontent.com/abinit/abinit/10.0.3/tests
mkdir -p $W/ref1003 && cd $W || exit 2
source /data/miniforge3/etc/profile.d/conda.sh; conda activate abinit
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ABI_PSPDIR=$S/Pspdir
log() { echo "$(date -u +%FT%TZ) $*" >> $W/run_c.log; }
for f in v7/Input/t48.abi v7/Input/t49.abi tutorespfn/Input/toptic_2.abi; do
  curl -fsSL -o ref1003/$(basename $f) $G/$f || log "fetch failed $f"
done
for t in t48 t49; do   # the files named in each 10.0.3 input's TEST_INFO
  for f in $(grep -o -E "^#%% +${t}_[0-9_]+-[A-Za-z]+\.out" ref1003/$t.abi | awk '{print $2}'); do
    curl -fsSL -o ref1003/$f $G/v7/Refs/$f || log "no 10.0.3 ref $f"
  done
done
for f in toptic_2_0001_0001-linopt.out toptic_2_0001_0002_0003-ChiTotRe.out toptic_2_0001_0002_0003-ChiTotIm.out; do
  curl -fsSL -o ref1003/$f $G/tutorespfn/Refs/$f || log "no 10.0.3 ref $f"
done
# abinit 10.0.3: t47 and toptic_1
mkdir -p gen && cd gen
cp $S/v7/Input/t47.abi $S/tutorespfn/Input/toptic_1.abi .
log "abinit t47 start"; abinit t47.abi > t47.log 2>&1; log "abinit t47 rc=$?"
log "abinit toptic_1 start"; abinit toptic_1.abi > toptic_1.log 2>&1; log "abinit toptic_1 rc=$?"
cd $W
run() {  # run DIR BIN INPUT_PATH
  mkdir -p $1 && cd $1 && ln -sf ../gen/t47o_* ../gen/toptic_1o_* . 2>/dev/null; cp -f $3 .
  local b=$(basename $3); /usr/bin/time -v -o ${b%.abi}.time $2 $b > ${b%.abi}.log 2>&1; log "$1 $b rc=$?"; cd $W
}
run r1083 $O1083 $S/v7/Input/t48.abi
run r1083 $O1083 $S/v7/Input/t49.abi
run r1083 $O1083 $S/tutorespfn/Input/toptic_2.abi
run c1003 "$(command -v optic)" $W/ref1003/t48.abi
run c1003 "$(command -v optic)" $W/ref1003/t49.abi
run c1003 "$(command -v optic)" $W/ref1003/toptic_2.abi
log "done"
