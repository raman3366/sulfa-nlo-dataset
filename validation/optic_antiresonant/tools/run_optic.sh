#!/usr/bin/env bash
# run_optic.sh ENV WORKDIR INPUT  -- one optic run, 1 MPI rank, with power/throttle records before and after
set -u
envname=$1; wd=$2; inp=$3
base=${inp%.in}
cd "$wd" || exit 2
export PATH=/data/miniforge3/envs/$envname/bin:$PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
{
  echo "start $(date -u +%FT%TZ) host $(hostname) env $envname input $inp"
  echo "optic: $(command -v optic)  mpiexec: $(command -v mpiexec)"
  echo "before: $(vcgencmd get_throttled) $(vcgencmd measure_temp) $(vcgencmd pmic_read_adc EXT5V_V 2>/dev/null | tr -s ' ' | sed 's/^ //')"
  echo "before: kernel undervoltage lines this boot: $(journalctl -k -b --no-pager 2>/dev/null | grep -ci voltage)"
  echo "before: load $(cut -d' ' -f1-3 /proc/loadavg)"
} > run_meta.txt
/data/runs/antiresonant/tools/power_sampler.sh power_samples.txt &
sp=$!
/usr/bin/time -v -o time_v.txt mpiexec -n 1 optic "$inp" > "$base.log" 2>&1
rc=$?
kill $sp 2>/dev/null
{
  echo "end $(date -u +%FT%TZ) rc $rc"
  echo "after: $(vcgencmd get_throttled) $(vcgencmd measure_temp) $(vcgencmd pmic_read_adc EXT5V_V 2>/dev/null | tr -s ' ' | sed 's/^ //')"
  echo "after: kernel undervoltage lines this boot: $(journalctl -k -b --no-pager 2>/dev/null | grep -ci voltage)"
  grep -q 'Calculation completed' "$base.log" && echo "status: Calculation completed" || echo "status: NOT completed"
} >> run_meta.txt
