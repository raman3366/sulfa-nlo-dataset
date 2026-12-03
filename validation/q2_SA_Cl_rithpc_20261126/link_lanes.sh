#!/bin/bash
# Link job of SA_Cl Q2 on rit-hpc (validation/q2_SA_Cl_rithpc_20261126; staged as /data/runs/q2_SA_Cl/_q2/link_lanes.sh,
# run by SA_Cl-dfpt_link_ddk in the main copy after the three DDK jobs). Read-only except for the ddki_* links.
#  1. each DDK lane's step is DONE by its own abinit_restart.py (converged, "Calculation completed.");
#  2. in each E-field lane, runs that lane's own link_ddk.sh (unchanged, md5 ef938844: ddki_1WF505..507 ->
#     ddk_{x,y,z}o_1WF50{5,6,7}, which in a lane are links to the DDK lanes' outputs, LINKS.txt);
#  3. every lane link resolves to a non-empty regular file, the E-field lanes see the same three DDK files (same size
#     and inode), and nscf_halfo_WFK resolves to the main copy's file.
# Last line LINK_LANES_OK (the job's success_if) or LINK_LANES_FAIL.
set -uo pipefail
R=/data/runs/q2_SA_Cl
fail() { echo "LINK_LANES_FAIL: $*"; exit 1; }
fid() { stat -L -c '%d:%i %s' -- "$1" 2>/dev/null; }
main_wfk=$R/SA_Cl/05_abinit_dfpt_eps/nscf_halfo_WFK
[ -f "$main_wfk" ] && [ ! -L "$main_wfk" ] && [ -s "$main_wfk" ] || fail "$main_wfk missing, empty or a link"
declare -A want
for c in x y z; do
  case $c in x) p=505 ;; y) p=506 ;; z) p=507 ;; esac
  L=$R/lanes/dfpt_ddk_$c/SA_Cl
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
    d=$R/lanes/$s/SA_Cl/05_abinit_dfpt_eps
    [ "$(fid "$d/nscf_halfo_WFK")" = "$(fid "$main_wfk")" ] || fail "$s: nscf_halfo_WFK does not resolve to $main_wfk"
    bash "$d/link_ddk.sh" || fail "$s: link_ddk.sh failed"
    for p in 505 506 507; do
      [ "$(fid "$d/ddki_1WF$p")" = "${want[$p]}" ] || fail "$s: ddki_1WF$p does not resolve to the DDK lane's file"
    done
    echo "$s: ddki_1WF505..507 -> DDK lanes ok; nscf_halfo_WFK ok"
  done
done
for c in x y z; do
  d=$R/lanes/dfpt_ddk_$c/SA_Cl/05_abinit_dfpt_eps
  [ "$(fid "$d/nscf_halfo_WFK")" = "$(fid "$main_wfk")" ] || fail "dfpt_ddk_$c lane: nscf_halfo_WFK link changed"
done
echo "LINK_LANES_OK $(date -u +%FT%TZ)"
