#!/bin/bash
# p1_step.sh PROGRAM INPUT RUNDIR [SAMPLE_S] -- one step of pilot P1 (G1_DRAFT §G1.5), run by sulfa-queue in the P1
# folder (workdir P = /data/runs/validation/optic_wfk_route/P1_largecount on s4); $MPIRUN comes from the runner.
#   * PROGRAM is a name on PATH (`abinit` = the 10.0.3 env abinit: gs and NSCF, as the SA_ClO4 A4 states) or an absolute
#     path (the ABINIT 10.8.3 abinit of the s4 rebuild, /data/build/abinit1083/abinit-10.8.3/build/src/98_main/abinit:
#     the wfk_ddk steps, Anantha 24 Nov 2026 "ABINIT 10.8.3, 4 ranks"). A program under /data/build/abinit1083/ runs
#     only if the build record ($P1_BUILD_RECORD, default /data/build/abinit1083/build_record.json, written by
#     stage_d2/vm/build_abinit1083.sh) says verdict PASS and names it with the same md5 (else exit 4);
#   * copies INPUT from the repo copy ($SULFA_REPO, default /home/ubuntu/sulfa-nlo; set ${P1_SET:-inputs}, or dry) after
#     checking its md5 against INPUTS_MD5.txt, and checks psp/Si-GGA.psp8 (md5 f4861344..., p1_prepare.sh);
#   * a RUNDIR left by an earlier, interrupted attempt (it holds INPUT.log; P1 jobs are rerun after a Spot preemption)
#     is moved aside to RUNDIR.prev.<UTC> (never deleted), so the gate reads only the complete run;
#   * runs PROGRAM INPUT in RUNDIR under GNU time -v (INPUT.time: wall, max RSS of the largest process = one rank) with
#     stage_d2/vm/memwatch.py sampling every SAMPLE_S s (default 30) the RSS of each rank of THIS job
#     (mem_INPUT.txt, mem_INPUT.summary.json: peak RSS per pid, the input of the P1 memory gate); the ranks are found as
#     descendants of this script by command name (the basename of PROGRAM; MPICH hydra puts every rank in a session of
#     its own);
#   * writes INPUT.run_meta.txt (start/end, host, CPU model, NP, MPIRUN, the line 'binary: PATH md5 MD5 version V' read
#     by stage_d2/vm/p1_gate.py, rc, wall, max RSS, completion).
# Exit 0 only if PROGRAM exited 0 and its log says "Calculation completed".
set -uo pipefail
prog=${1:?PROGRAM}; inp=${2:?INPUT}; dir=${3:?RUNDIR}; samp=${4:-30}
REPO=${SULFA_REPO:-/home/ubuntu/sulfa-nlo}
SRC=$REPO/validation/optic_wfk_route/P1_largecount
SET=${P1_SET:-inputs}
MW=$REPO/stage_d2/vm/memwatch.py
REC=${P1_BUILD_RECORD:-/data/build/abinit1083/build_record.json}
PSPMD5=f4861344137dc89ccaa7f5930949dd50
here=$(pwd -P)
bin=$(command -v "$prog") || { echo "program $prog not found"; exit 4; }
binmd5=$(md5sum < "$bin" | cut -d' ' -f1)
case $bin in
  /data/build/abinit1083/*)
    /usr/bin/python3 -I -c 'import json,sys; r=json.load(open(sys.argv[1]))
sys.exit(0 if r.get("verdict") == "PASS" and r.get("abinit_path") == sys.argv[2] and r.get("abinit_md5") == sys.argv[3] else 1)' \
      "$REC" "$bin" "$binmd5" 2>/dev/null \
      || { echo "$bin (md5 $binmd5) is not the PASS build of $REC (stage_d2/vm/build_abinit1083.sh)"; exit 4; } ;;
esac
binver=$("$bin" --version 2>/dev/null | head -n1 | tr -d ' ')
[ "$(md5sum < "$here/psp/Si-GGA.psp8" 2>/dev/null | cut -d' ' -f1)" = $PSPMD5 ] || { echo "psp/Si-GGA.psp8 missing or md5 != $PSPMD5 (run p1_prepare.sh)"; exit 4; }
want=$(awk -v f="$SET/$inp" '$2==f{print $1}' "$SRC/INPUTS_MD5.txt")
[ -n "$want" ] || { echo "$SET/$inp not in $SRC/INPUTS_MD5.txt"; exit 4; }
if [ -e "$dir/$inp.log" ]; then
  old=$dir.prev.$(date -u +%Y%m%dT%H%M%SZ)
  mv "$dir" "$old" || exit 2
  echo "moved the earlier attempt $dir aside to $old"
fi
mkdir -p "$dir" && cd "$dir" || exit 2
cp -f "$SRC/$SET/$inp" "$inp"
[ "$(md5sum < "$inp" | cut -d' ' -f1)" = "$want" ] || { echo "input md5 of $inp != $want"; exit 4; }
sid=$(ps -o sid= -p $$ | tr -d ' ')
{
  echo "start $(date -u +%FT%TZ) host $(hostname) step $prog $inp in $(pwd -P) set $SET input md5 $want"
  echo "cpu: $(lscpu | awk -F: '/Model name/{gsub(/^ +/,"",$2); print $2}')  NP ${NP:-?}  MPIRUN '${MPIRUN:-}'  session $sid"
  echo "$prog: $bin md5 $binmd5"
  echo "binary: $bin md5 $binmd5 version ${binver:-?}"
  echo "before: MemAvailable $(awk '/MemAvailable/{print $2}' /proc/meminfo) kB, swap used $(awk '/SwapTotal/{t=$2} /SwapFree/{f=$2} END{print t-f}' /proc/meminfo) kB"
} > "$inp.run_meta.txt"
/usr/bin/python3 -I "$MW" --out "mem_$inp.txt" --interval "$samp" --comm "$(basename "$bin")" --root $$ --parent $$ \
  --summary "mem_$inp.summary.json" --log "$inp.log" &
mw=$!
# shellcheck disable=SC2086
/usr/bin/time -v -o "$inp.time" $MPIRUN "$bin" "$inp" > "$inp.log" 2> "$inp.err"
rc=$?
kill "$mw" 2>/dev/null; wait "$mw" 2>/dev/null
{
  echo "end $(date -u +%FT%TZ) rc $rc"
  echo "wall $(grep -m1 'Elapsed (wall' "$inp.time" | awk '{print $NF}') maxrss_kB(largest rank) $(grep -m1 'Maximum resident' "$inp.time" | awk '{print $NF}')"
  grep -q 'Calculation completed' "$inp.log" && echo "status: Calculation completed" || echo "status: NOT completed"
  grep -m3 -iE 'invalid count|negative count|error|abort' "$inp.err" "$inp.log" 2>/dev/null | sed 's/^/err-grep: /'
} >> "$inp.run_meta.txt"
grep -q 'Calculation completed' "$inp.log" || { echo "$inp: no 'Calculation completed' (rc $rc); see $(pwd -P)/$inp.err"; [ "$rc" -ne 0 ] && exit "$rc"; exit 1; }
exit $rc
