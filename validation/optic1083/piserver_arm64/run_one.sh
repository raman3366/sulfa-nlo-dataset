#!/usr/bin/env bash
# run_one.sh NP WORKDIR INPUT -- one ABINIT 10.8.3 ARM64 optic run (P5 validation, 16 Nov 2026), with power/throttle records
set -u
np=$1; wd=$2; inp=$3
base=${inp%.in}
E=/data/miniforge3/envs/abinit_new
O=/data/runs/antiresonant/build/src/abinit-10.8.3/build/src/98_main/optic
cd "$wd" || exit 2
export PATH=$E/bin:$PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
{
  echo "start $(date -u +%FT%TZ) host $(hostname) np $np input $inp"
  echo "optic: $O md5 $(md5sum $O | cut -d" " -f1)  mpiexec: $(command -v mpiexec)"
  echo "before: $(vcgencmd get_throttled) $(vcgencmd measure_temp) $(vcgencmd pmic_read_adc EXT5V_V 2>/dev/null | tr -s " " | sed "s/^ //")"
  echo "before: kernel voltage lines this boot: $(journalctl -k -b --no-pager 2>/dev/null | grep -ci voltage)"
  echo "before: load $(cut -d" " -f1-3 /proc/loadavg); MemAvailable $(awk "/MemAvailable/{print int(\$2/1024)}" /proc/meminfo) MB"
} > "$base.run_meta.txt"
/data/runs/antiresonant/tools/power_sampler.sh "$base.power_samples.txt" &
sp=$!
/usr/bin/time -v -o "$base.time" mpiexec -n "$np" "$O" "$inp" > "$base.log" 2>&1
rc=$?
kill $sp 2>/dev/null
{
  echo "end $(date -u +%FT%TZ) rc $rc"
  echo "after: $(vcgencmd get_throttled) $(vcgencmd measure_temp) $(vcgencmd pmic_read_adc EXT5V_V 2>/dev/null | tr -s " " | sed "s/^ //")"
  echo "after: kernel voltage lines this boot: $(journalctl -k -b --no-pager 2>/dev/null | grep -ci voltage)"
  grep -q "Calculation completed" "$base.log" && echo "status: Calculation completed" || echo "status: NOT completed"
} >> "$base.run_meta.txt"
exit $rc
