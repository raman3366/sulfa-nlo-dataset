#!/bin/bash
# Proof test T2 (ph rescue, 19 Nov 2026): the whole rescue procedure on KCl (K PAW + Cl US, D3, eps + Z*):
# reference = one fresh ph.x run of all irreps; rescue = good partials taken from the reference for the first irreps,
# the others recomputed in fresh chunks (separate folders, recover=.false.), then the collection run
# (recover=.true., no irrep solved) and dynmat.x; compare with the reference. 1 MPI rank, nice 19, sequential.
set -u
B=/data/runs/phdiag_20261119/rescue_test; TOOLS=$B/tools
source /data/miniforge3/etc/profile.d/conda.sh && conda activate qe || exit 8
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 ESPRESSO_PSEUDO=/data/pseudo/sssp
RUN="nice -n 19 mpirun -np 1 --bind-to none"
PY=/data/miniforge3/envs/py/bin/python
log() { echo "[$(date -u +%FT%TZ)] $*"; }
variant() {  # v nirr good_last "chunk:a:b:epsil ..." flags_chunk status_chunk
  local v=$1 nirr=$2 glast=$3 chunks=$4 flags=$5 status=$6
  local W=$B/T2_$v; mkdir -p $W/ref; cp -f $TOOLS/T2gen/${v}_ref/* $W/ref/
  cd $W/ref || return 9
  log "$v ref scf";    /usr/bin/time -v -o scf_ph.time $RUN pw.x -in scf_ph.in > scf_ph.out 2>&1
  log "$v ref d3hess"; $RUN d3hess.x -in d3hess.in > d3hess.out 2>&1
  log "$v ref ph";     /usr/bin/time -v -o ph_gamma.time $RUN ph.x -nk 1 -in ph_gamma.in > ph_gamma.out 2>&1; log "rc=$?"
  nice -n 19 dynmat.x -in dynmat.in > dynmat.out 2>&1
  local PMD5; PMD5=$(md5sum < tmp/_ph0/KCl_ph.phsave/patterns.1.xml | cut -d' ' -f1); log "$v patterns md5 $PMD5"
  /usr/bin/python3 -I $TOOLS/check_fresh.py fresh --out ph_gamma.out --input ph_gamma.in --phsave tmp/_ph0/KCl_ph.phsave --irr 1 $nirr --epsil --json check_ref.json > /dev/null; log "ref check rc=$?"
  local parts="--part $W/ref/tmp/_ph0/KCl_ph.phsave:0-$glast"
  for c in $chunks; do
    IFS=: read -r tag a b e <<< "$c"
    mkdir -p $W/$tag && cd $W/$tag || return 9
    bash $TOOLS/stage_rescue.sh $W/ref KCl_ph $TOOLS/T2gen/${v}_inputs/ph_rescue_$tag.in > stage.log 2>&1 || { log "stage $tag failed"; return 3; }
    log "$v chunk $tag irreps $a-$b epsil=$e"
    /usr/bin/time -v -o ph_rescue_$tag.time $RUN ph.x -nk 1 -in ph_rescue_$tag.in > ph_rescue_$tag.out 2>&1; log "rc=$?"
    local ef=""; [ "$e" = T ] && ef="--epsil"
    /usr/bin/python3 -I $TOOLS/check_fresh.py fresh --out ph_rescue_$tag.out --input ph_rescue_$tag.in --phsave tmp/_ph0/KCl_ph.phsave --irr $a $b $ef --patterns-md5 $PMD5 --json check_$tag.json > /dev/null; log "check $tag rc=$?"
    for k in $(seq $a $b); do $PY -I $TOOLS/verify_collect.py partial tmp/_ph0/KCl_ph.phsave/dynmat.1.$k.xml $W/ref/tmp/_ph0/KCl_ph.phsave/dynmat.1.$k.xml --json partial_$k.json > /dev/null; done
    parts="$parts --part $W/$tag/tmp/_ph0/KCl_ph.phsave:$a-$b"
  done
  mkdir -p $W/collect && cd $W/collect || return 9
  bash $TOOLS/stage_rescue.sh $W/ref KCl_ph $TOOLS/T2gen/${v}_inputs/ph_collect.in > stage.log 2>&1 || { log "stage collect failed"; return 3; }
  /usr/bin/python3 -I $TOOLS/assemble_collect.py --prefix KCl_ph --nirr $nirr --patterns-md5 $PMD5 $parts \
     --flags-from $W/$flags/tmp/_ph0/KCl_ph.phsave --status-from $W/$status/tmp/_ph0/KCl_ph.phsave > assemble.log 2>&1; log "assemble rc=$?"
  log "$v collect"; /usr/bin/time -v -o ph_collect.time $RUN ph.x -nk 1 -in ph_collect.in > ph_collect.out 2>&1; log "rc=$?"
  /usr/bin/python3 -I $TOOLS/check_fresh.py collect --out ph_collect.out --input ph_collect.in --phsave tmp/_ph0/KCl_ph.phsave --nirr $nirr --json check_collect.json > /dev/null; log "check collect rc=$?"
  cp -f $W/ref/dynmat.in . && nice -n 19 dynmat.x -in dynmat.in > dynmat.out 2>&1
  $PY -I $TOOLS/verify_collect.py compare KCl_ph.dynG $W/ref/KCl_ph.dynG --ir dynmat.out $W/ref/dynmat.out --json compare_vs_ref.json > /dev/null; log "compare rc=$?"
  $PY -I $TOOLS/verify_collect.py check . KCl_ph --fresh-tensors $W/ref/tmp/_ph0/KCl_ph.phsave/tensors.xml --fresh-out $W/ref/ph_gamma.out --json verify.json > /dev/null; log "verify rc=$?"
}
exec >> $B/t2_driver.log 2>&1
log "T2 start"
variant ns 6 2 "r1:3:4:T r2:5:6:F" r1 r2
variant sym 2 1 "r1:2:2:T" r1 r1
log "T2 end"
