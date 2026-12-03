#!/bin/bash
# Shell test of the patched NSCF job command (jobs/SA_SO4@nb6-ab_nscf_ibz.json), with the runner's wrapper structure
# (set -o pipefail; trap TERM; the command in a ( ) subshell; setsid = own process group as sulfa_runner's Popen
# start_new_session). abinit_restart.py and $MPIRUN are replaced by mocks; nothing else in the command is changed.
#   A START, NP=14: ABINIT sees kpt_distrb = the map; the file is gone afterwards
#   B DONE with a stale kpt_distrb left by a SIGKILL: the file is removed, exit 0
#   C START with NP=9: exit 93, no file written
#   D START, NP=14, SIGTERM to the process group while "abinit" runs: the file is removed
# usage: bash test_job_command.sh [JOB_JSON]   (any machine with bash, python3, setsid; writes only in a mktemp dir)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
JOB=${1:-$HERE/jobs/SA_SO4@nb6-ab_nscf_ibz.json}
T=$(mktemp -d); cd "$T" || exit 1
MAP=$(cat "$HERE/kpt_distrb")
python3 -I -c "import json,sys; sys.stdout.write(json.load(open(sys.argv[1]))['restart_command'])" "$JOB" > cmd.raw
python3 -I -c "import json,sys; j=json.load(open(sys.argv[1])); sys.exit(0 if j['commands'][0]==j['restart_command'] else 1)" "$JOB" \
  || { echo "FAIL commands != restart_command"; exit 1; }
sed "s#/usr/bin/python3 -I /data/runs/conv/nb6/SA_SO4/abinit_restart.py#bash $T/helper.sh#g" cmd.raw > cmd.sh
grep -q "/SA_SO4/abinit_restart.py" cmd.sh && { echo "FAIL helper path not replaced"; exit 1; }
cat > helper.sh <<'EOF'
case "$2" in --apply) echo "$MOCK_ANSWER" ;; --clean-stop) exit 1 ;; *) echo "$MOCK_ANSWER" ;; esac
EOF
cat > mpirun.sh <<'EOF'
{ [ -e kpt_distrb ] && echo "seen: $(cat kpt_distrb)" || echo "seen: none"; } >> seen.txt
[ -n "${MOCK_SLEEP:-}" ] && sleep "$MOCK_SLEEP"
exit 0
EOF
{ echo '#!/bin/bash'; echo 'set -o pipefail'; echo "trap 'echo \"[wrapper] SIGTERM received\"' TERM"; echo '('; cat cmd.sh; echo; echo ')'
  echo 'rc=$?'; echo 'echo "[wrapper] rc=$rc"'; echo 'exit $rc'; } > wrapper.sh
export MPIRUN="bash $T/mpirun.sh" SULFA_SEGMENT=0
fails=0
res() { if [ "$1" = ok ]; then echo "PASS $2"; else echo "FAIL $2"; fails=$((fails+1)); fi; }

rm -f seen.txt kpt_distrb; MOCK_ANSWER="START nscf_ibz.abi 03_abinit_optics" NP=14 bash wrapper.sh > A.out 2>&1; rc=$?
[ "$(cat seen.txt)" = "seen: $MAP" ] && [ ! -e kpt_distrb ] && [ $rc -eq 0 ] && r=ok || r=bad
res $r "A: abinit saw '$(cat seen.txt)', file after: $(ls kpt_distrb 2>/dev/null || echo none), rc $rc"

rm -f seen.txt; echo "stale" > kpt_distrb; MOCK_ANSWER="DONE - 03_abinit_optics" NP=14 bash wrapper.sh > B.out 2>&1; rc=$?
[ ! -e kpt_distrb ] && [ ! -e seen.txt ] && [ $rc -eq 0 ] && r=ok || r=bad
res $r "B: DONE, stale file after: $(ls kpt_distrb 2>/dev/null || echo none), abinit not run: $([ -e seen.txt ] && echo no || echo yes), rc $rc"

rm -f seen.txt kpt_distrb; MOCK_ANSWER="START nscf_ibz.abi 03_abinit_optics" NP=9 bash wrapper.sh > C.out 2>&1; rc=$?
[ $rc -eq 93 ] && [ ! -e kpt_distrb ] && [ ! -e seen.txt ] && r=ok || r=bad
res $r "C: NP=9 rc $rc, file: $(ls kpt_distrb 2>/dev/null || echo none), abinit not run: $([ -e seen.txt ] && echo no || echo yes)"

rm -f seen.txt kpt_distrb
MOCK_ANSWER="START nscf_ibz.abi 03_abinit_optics" NP=14 MOCK_SLEEP=20 setsid bash "$T/wrapper.sh" > D.out 2>&1 < /dev/null &
for i in $(seq 100); do [ -s seen.txt ] && break; read -t 0.1 < <(sleep 1) 2>/dev/null; done
during=$(cat kpt_distrb 2>/dev/null || echo none)
pg=$(ps -eo pgid=,args= | awk -v t="$T" '$0 ~ t"/wrapper.sh" {print $1; exit}')
[ -n "$pg" ] && kill -TERM -- -"$pg"
wait
[ "$during" = "$MAP" ] && [ ! -e kpt_distrb ] && grep -q "rc=143" D.out && r=ok || r=bad
res $r "D: during: '$during', SIGTERM to group $pg, file after: $(ls kpt_distrb 2>/dev/null || echo none), $(grep -o 'rc=[0-9]*' D.out)"
echo "test dir $T"
[ $fails -eq 0 ] && echo "ALL PASS" || echo "$fails FAILED"
exit $fails
