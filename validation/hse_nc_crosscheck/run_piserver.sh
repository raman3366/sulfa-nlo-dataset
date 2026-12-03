#!/usr/bin/env bash
# Run QE inputs one after another on piserver (own hardware, Raspberry Pi 5) with 2 MPI ranks.
# Usage (inside tmux, from the run folder): nohup bash ../tools/run_piserver.sh NAME1 [NAME2 ...] > runner.log 2>&1
#   each NAME runs NAME.in -> NAME.out; per-rank /usr/bin/time -v -> NAME.time.r<rank>;
#   power/thermal snapshots -> NAME.power_{before,after}.txt; 30 s samples -> power_samples.txt.
# piserver rules (validation/piserver_20261114/RESULT.md): 15 W supply, at most 2 ranks per job and 3 in total;
# record vcgencmd get_throttled and the kernel voltage log before and after.
set -u
TOOLS=$(cd "$(dirname "$0")" && pwd)
NP=${NP:-2}
CPUS=${CPUS:-2,3}           # keep cores 0-1 free for another 1-rank job
source /data/miniforge3/etc/profile.d/conda.sh
conda activate /data/miniforge3/envs/qe
export ESPRESSO_PSEUDO=${ESPRESSO_PSEUDO:-/data/pseudo/dojo_nc_pbe_standard_upf}
export OMP_NUM_THREADS=1

snapshot() {  # snapshot FILE
  {
    date -u +%FT%TZ
    uptime
    vcgencmd get_throttled
    vcgencmd measure_temp
    vcgencmd pmic_read_adc EXT5V_V 2>/dev/null
    vcgencmd measure_clock arm
    free -m
    echo "--- journalctl -k (voltage) since boot:"
    journalctl -k --no-pager 2>/dev/null | grep -i -E 'voltage|undervolt' || echo "(none)"
  } > "$1" 2>&1
}

bash "$TOOLS/power_sampler.sh" power_samples.txt &
SAMPLER=$!
trap 'kill $SAMPLER 2>/dev/null' EXIT

echo "start $(date -u +%FT%TZ) host $(hostname) np $NP cpus $CPUS pseudo $ESPRESSO_PSEUDO"
echo "pw.x $(command -v pw.x)  mpirun $(command -v mpirun)"
for name in "$@"; do
  [[ -f $name.in ]] || { echo "missing $name.in"; exit 2; }
  if grep -q 'JOB DONE' "$name.out" 2>/dev/null; then echo "skip $name (done)"; continue; fi
  snapshot "$name.power_before.txt"
  echo "run $name $(date -u +%FT%TZ)"
  t0=$(date +%s)
  TIME_PREFIX=$PWD/$name.time taskset -c "$CPUS" mpirun -np "$NP" --bind-to none -x TIME_PREFIX -x OMP_NUM_THREADS \
    -x ESPRESSO_PSEUDO bash "$TOOLS/rank_time.sh" pw.x -nk 1 -in "$name.in" > "$name.out" 2> "$name.err"
  rc=$?
  t1=$(date +%s)
  snapshot "$name.power_after.txt"
  echo "end $name rc=$rc wall=$((t1-t0)) s $(date -u +%FT%TZ)"
  if [[ $rc -ne 0 ]] || ! grep -q 'JOB DONE' "$name.out"; then echo "FAILED $name"; exit 1; fi
done
echo "all done $(date -u +%FT%TZ)"
