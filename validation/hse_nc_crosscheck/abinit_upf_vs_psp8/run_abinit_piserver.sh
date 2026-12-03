#!/usr/bin/env bash
# ABINIT 10.0.3 psp8-vs-UPF equivalence runs on piserver, 2 MPI ranks on cores 2-3 (another job keeps 0-1).
# Usage (in tmux, from this folder on piserver): nohup bash run_abinit_piserver.sh NAME1 [NAME2 ...] > runner.log 2>&1
set -u
NP=${NP:-2}
CPUS=${CPUS:-2,3}
source /data/miniforge3/etc/profile.d/conda.sh
conda activate /data/miniforge3/envs/abinit
export OMP_NUM_THREADS=1
echo "start $(date -u +%FT%TZ) abinit $(command -v abinit) $(abinit --version 2>/dev/null | head -1)"
for name in "$@"; do
  { date -u +%FT%TZ; vcgencmd get_throttled; vcgencmd measure_temp; } > "$name.power_before.txt"
  t0=$(date +%s)
  TIME_PREFIX=$PWD/$name.time taskset -c "$CPUS" mpirun -np "$NP" -genv TIME_PREFIX "$PWD/$name.time" \
    bash ../tools/rank_time.sh abinit "$name.abi" > "$name.log" 2> "$name.err"
  rc=$?
  { date -u +%FT%TZ; vcgencmd get_throttled; vcgencmd measure_temp;
    journalctl -k --no-pager 2>/dev/null | grep -i -E 'voltage|undervolt' || echo "(no voltage events)"; } > "$name.power_after.txt"
  echo "end $name rc=$rc wall=$(( $(date +%s) - t0 )) s"
  [[ $rc -eq 0 ]] || { echo "FAILED $name"; exit 1; }
done
echo "all done $(date -u +%FT%TZ)"
