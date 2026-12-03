#!/usr/bin/env bash
# run_leg.sh BASE STEM -- one ABINIT 10.8.3 optic leg of the SA_SO4 V4 msi reruns (validation/v4/SA_SO4/msi_reruns_20261129,
# RUNBOOK §5 item 6; a copy of the SA_Cl package's run_leg.sh 62a55155 with only these header comments changed),
# started by sulfa-queue on msi (env abinit = MPICH 4.3.0 for $MPIRUN; the 10.8.3 binary has RPATH to
# the abinit1083 env). Model: vm/optic1083_job.sh (the M4 msi reruns), with the A3-route files instead of the DFPT ones.
#   BASE/inputs/STEM.in       the input (md5 in BASE/inputs/INPUTS_MD5.txt, written by make_reruns.py)
#   BASE/src/                 a3o_{1,2,3}_EVK.nc + nscf_ibzo_GSR.nc (md5 in BASE/src/MD5SUMS = the Pi archive = s6)
#   BASE/run/STEM/            the run (outputs, STEM.log, STEM.time, run_meta_STEM.txt, mem_STEM.txt)
# Checks the binary md5 (the validated build, validation/optic1083/RESULT.md), the input md5, the four &FILES names and
# the md5 of the four source files at every start. Outputs of an earlier, interrupted attempt are moved to
# BASE/attic/STEM.<UTC>/ (never deleted, and outside run/STEM, so the NaN gate never reads them).
set -u
O=/data/build/abinit1083/abinit-10.8.3/build/src/98_main/optic
OMD5=c038e3cdad60fb1fe4c3d62fb62951ec
FILES="a3o_1_EVK.nc a3o_2_EVK.nc a3o_3_EVK.nc nscf_ibzo_GSR.nc"
[ $# -eq 2 ] || { echo "usage: run_leg.sh BASE STEM"; exit 2; }
base=$1; stem=$2
wd=$base/run/$stem
[ -f "$base/inputs/INPUTS_MD5.txt" ] && [ -f "$base/src/MD5SUMS" ] || { echo "run_leg: $base is not staged"; exit 2; }
mkdir -p "$wd" && cd "$wd" || exit 2
[ "$(md5sum < "$O" | cut -d' ' -f1)" = "$OMD5" ] || { echo "run_leg: optic binary md5 is not $OMD5"; exit 3; }
want=$(awk -v f="$stem.in" '$2==f{print $1}' "$base/inputs/INPUTS_MD5.txt")
[ -n "$want" ] || { echo "run_leg: $stem.in is not in INPUTS_MD5.txt"; exit 4; }
[ "$(md5sum < "$base/inputs/$stem.in" | cut -d' ' -f1)" = "$want" ] || { echo "run_leg: input md5 mismatch $stem.in"; exit 4; }
names=$(sed -n "s/^ *\(ddkfile_[123]\|wfkfile\) *= *'\([^']*\)'.*/\2/p" "$base/inputs/$stem.in" | tr '\n' ' ')
[ "$names" = "$FILES " ] || { echo "run_leg: &FILES of $stem.in names '$names', expected '$FILES'"; exit 4; }
old=$(ls -A | grep -v -e "^$stem\.in$" -e '^a3o_[123]_EVK\.nc$' -e '^nscf_ibzo_GSR\.nc$' || true)
if [ -n "$old" ]; then
  a=$base/attic/$stem.$(date -u +%Y%m%dT%H%M%SZ); mkdir -p "$a" || exit 2
  for f in $old; do mv -- "$f" "$a/" || exit 2; done
  echo "run_leg: earlier attempt's files moved to $a: $(echo $old)"
fi
cp -f "$base/inputs/$stem.in" "$stem.in" || exit 2
for f in $FILES; do
  w=$(awk -v f="$f" '$2==f{print $1}' "$base/src/MD5SUMS")
  [ -n "$w" ] || { echo "run_leg: no md5 for $f in $base/src/MD5SUMS"; exit 5; }
  [ "$(md5sum < "$base/src/$f" | cut -d' ' -f1)" = "$w" ] || { echo "run_leg: $base/src/$f md5 is not $w"; exit 5; }
  ln -sfn "$base/src/$f" "$f" || exit 5
done
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
pkg() { for z in /sys/class/thermal/thermal_zone*; do [ "$(cat $z/type)" = x86_pkg_temp ] && echo "$(( $(cat $z/temp) / 1000 ))C"; done; }
{
  echo "start $(date -u +%FT%TZ) host $(hostname) stem $stem input md5 $want src $base/src"
  echo "optic $O (md5 $OMD5) MPIRUN ${MPIRUN:-unset} mpiexec $(command -v mpiexec)"
  echo "before: load $(cut -d' ' -f1-3 /proc/loadavg) pkg_temp $(pkg) MemAvailable $(awk '/MemAvailable/{print $2}' /proc/meminfo) kB"
} > "run_meta_$stem.txt"
(
  echo "# UTC  optic_RSS_sum_kB  MemAvailable_kB  SwapFree_kB  pkg_temp"
  while sleep 30; do
    rss=$(ps -C optic -o rss= 2>/dev/null | awk '{s+=$1} END{print s+0}')
    echo "$(date -u +%FT%TZ) $rss $(awk '/MemAvailable/{print $2}' /proc/meminfo) $(awk '/SwapFree/{print $2}' /proc/meminfo) $(pkg)"
  done
) > "mem_$stem.txt" 2>&1 &
sp=$!
/usr/bin/time -v -o "$stem.time" $MPIRUN "$O" "$stem.in" > "$stem.log" 2>&1
rc=$?
kill $sp 2>/dev/null
{
  echo "end $(date -u +%FT%TZ) rc $rc"
  echo "after: load $(cut -d' ' -f1-3 /proc/loadavg) pkg_temp $(pkg)"
  echo "wall $(grep -m1 'Elapsed (wall' "$stem.time" | awk '{print $NF}') maxrss_kB $(grep -m1 'Maximum resident' "$stem.time" | awk '{print $NF}') min_swapfree_kB $(awk 'NR>1 && ($4<m || m=="") {m=$4} END{print m}' "mem_$stem.txt")"
  grep -q 'Calculation completed' "$stem.log" && echo "status: Calculation completed" || echo "status: NOT completed"
} >> "run_meta_$stem.txt"
grep -q 'Calculation completed' "$stem.log" || exit 1
exit $rc
