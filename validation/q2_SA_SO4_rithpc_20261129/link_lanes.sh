#!/bin/bash
# Link job of SA_SO4 Q2 on rit-hpc (validation/q2_SA_SO4_rithpc_20261129; staged as /data/runs/q2_SA_SO4/_q2/link_lanes.sh,
# run by SA_SO4-dfpt_link_ddk in the main copy after the three DDK jobs). Read-only except for the ddki_* links.
# The SA_Cl package's link_lanes.sh with SA_SO4's paths and DDK file numbers (3*natom+1..3 = 541..543):
#  1. each DDK lane's step is DONE by its own abinit_restart.py (converged, "Calculation completed.");
#  2. in each E-field lane, runs that lane's own link_ddk.sh (unchanged, md5 36eec60b: ddki_1WF541..543 ->
#     ddk_{x,y,z}o_1WF54{1,2,3}, which in a lane are links to the DDK lanes' outputs, LINKS.txt);
#  3. every lane link resolves to a non-empty regular file, the E-field lanes see the same three DDK files (same size
#     and inode), and nscf_halfo_WFK resolves to the main copy's file.
# Last line LINK_LANES_OK (the job's success_if) or LINK_LANES_FAIL.
set -uo pipefail
R=/data/runs/q2_SA_SO4
fail() { echo "LINK_LANES_FAIL: $*"; exit 1; }
fid() { stat -L -c '%d:%i %s' -- "$1" 2>/dev/null; }
main_wfk=$R/SA_SO4/05_abinit_dfpt_eps/nscf_halfo_WFK
[ -f "$main_wfk" ] && [ ! -L "$main_wfk" ] && [ -s "$main_wfk" ] || fail "$main_wfk missing, empty or a link"
declare -A want
for c in x y z; do
  case $c in x) p=541 ;; y) p=542 ;; z) p=543 ;; esac
  L=$R/lanes/dfpt_ddk_$c/SA_SO4
  r=$(/usr/bin/python3 -I $L/abinit_restart.py dfpt_ddk_$c 2>/dev/null) || fail "abinit_restart.py dfpt_ddk_$c failed"
  case "$r" in DONE\ *) ;; *) fail "dfpt_ddk_$c is not DONE in its lane: $r" ;; esac
  f=$L/05_abinit_dfpt_eps/ddk_${c}o_1WF$p
  [ -f "$f" ] && [ ! -L "$f" ] && [ -s "$f" ] || fail "$f missing, empty or a link"
  want[$p]=$(fid "$f")
  echo "dfpt_ddk_$c DONE; ddk_${c}o_1WF$p $(stat -c %s "$f") B"
done
for t in sciss0 hse; do
  for c in x y z; do
    s=dfpt_efield_${c}_$t
    d=$R/lanes/$s/SA_SO4/05_abinit_dfpt_eps
    [ "$(fid "$d/nscf_halfo_WFK")" = "$(fid "$main_wfk")" ] || fail "$s: nscf_halfo_WFK does not resolve to $main_wfk"
    bash "$d/link_ddk.sh" || fail "$s: link_ddk.sh failed"
    for p in 541 542 543; do
      [ "$(fid "$d/ddki_1WF$p")" = "${want[$p]}" ] || fail "$s: ddki_1WF$p does not resolve to the DDK lane's file"
    done
    echo "$s: ddki_1WF541..543 -> DDK lanes ok; nscf_halfo_WFK ok"
  done
done
for c in x y z; do
  d=$R/lanes/dfpt_ddk_$c/SA_SO4/05_abinit_dfpt_eps
  [ "$(fid "$d/nscf_halfo_WFK")" = "$(fid "$main_wfk")" ] || fail "dfpt_ddk_$c lane: nscf_halfo_WFK link changed"
done
echo "LINK_LANES_OK $(date -u +%FT%TZ)"
