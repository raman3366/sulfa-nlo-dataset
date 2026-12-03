#!/bin/bash
# setup_and_validate.sh  (rit-hpc, user account, run through night_run.sh)
# User-level copy of vm/setup.sh's conda part (vm/setup.sh needs Ubuntu + root): Miniforge 26.7.2-0 (sha256 checked on
# download), envs qe/abinit/py from envs/locks (exact URLs + md5, no solve), explicit-list md5 vs the repo locks, abinit
# binary md5, check_env.py, then vm/validate/run_all.sh at NP=4. /data -> ~/sulfa-data (Anantha 25 Nov).
set -uo pipefail
R=$HOME/sulfa-nlo; D=/data; MF=$D/miniforge3
export SULFA_DATA=$D SULFA_CONDA_PREFIX=$MF
log() { echo "$(date -u +%FT%TZ) [setup] $*"; }
if [ ! -x $MF/bin/conda ]; then
  echo "281b0ac7d550802efc81af633225a5e6116d29ae72f3ab4eae7168c3931a4c05  $D/tmp/Miniforge3-26.7.2-0-Linux-x86_64.sh" | sha256sum -c - || exit 2
  bash $D/tmp/Miniforge3-26.7.2-0-Linux-x86_64.sh -b -p $MF > $D/tmp/miniforge_install.log 2>&1 || { log "miniforge install failed"; exit 3; }
fi
for k in "channel_priority strict" "auto_update_conda false" "auto_activate_base false" "show_channel_urls true"; do
  $MF/bin/conda config --file $MF/.condarc --set $k
done
fail=0
declare -A WANT=([qe]=11cbcea6 [abinit]=86b62fbf [py]=425e43c4)
declare -A MPI=([qe]=openmpi [abinit]=mpich [py]=none)
for e in qe abinit py; do
  if [ ! -d $MF/envs/$e/conda-meta ]; then
    log "creating env $e"
    $MF/bin/conda create -y -q -n $e --file $R/envs/locks/$e.lock.txt > $D/tmp/env_$e.log 2>&1 || { log "env $e FAILED"; fail=1; continue; }
  fi
  got=$($MF/bin/conda list -n $e --explicit --md5 | grep -v '^#' | md5sum | cut -c1-8)
  log "env $e explicit md5 $got (want ${WANT[$e]})"; [ "$got" = "${WANT[$e]}" ] || fail=1
  /usr/bin/python3 -I $R/vm/tools/check_env.py --spec $R/vm/envs/$e.spec --list <($MF/bin/conda list -n $e --json) --mpi ${MPI[$e]} --warn-only 2>&1 | tail -3
done
log "abinit binary md5 $(md5sum $MF/envs/abinit/bin/abinit | cut -c1-8) (want be6b0e90)"
log "pw.x md5 $(md5sum $MF/envs/qe/bin/pw.x | cut -c1-8) (msi 71930ba6); ph.x md5 $(md5sum $MF/envs/qe/bin/ph.x | cut -c1-8) (msi 3f3b50de)"
[ $fail = 0 ] || { log "SETUP_FAIL"; exit 4; }
log "SETUP_OK; starting vm/validate/run_all.sh NP=4"
cd $R && NP=4 bash vm/validate/run_all.sh; rc=$?
log "VALIDATE_RC $rc"
exit $rc
