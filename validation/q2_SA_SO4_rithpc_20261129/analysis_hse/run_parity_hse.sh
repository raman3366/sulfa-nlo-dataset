#!/bin/bash
# q2_parity.py (package copy, unchanged) on a read-only symlink view of the keeper archive, SA_SO4 hse steps (run on the
# Pi, repository root). Adapted from ../analysis_sciss0/run_parity_sciss0.sh: the same view, with the hse E-field lanes and
# the imported z_hse leg (computed on s10) mapped as run_parity_sciss0.sh mapped s9's z_sciss0 leg.
#   bash run_parity_hse.sh VIEW_DIR         builds VIEW_DIR/q2tree (must not exist), runs q2_parity.py --json, and copies
#                                          the JSON to results/stage5/SA_SO4/q2_parity_hse.json. Ends with PARITY_HSE_OK.
# View (q2_parity.py's DEST layout):
#   q2tree/SA_SO4/05_abinit_dfpt_eps                  -> autobackup/SA_SO4-dfpt_anaddb_hse/work (main copy: nscf_half,
#                                                        eigcheck json, mrgddb/anaddb hse)
#   q2tree/lanes/dfpt_<step>/SA_SO4/05_abinit_dfpt_eps -> autobackup/SA_SO4-dfpt_<step>/work (ddk_x/y/z, efield_x/y_hse)
#   q2tree/queue/SA_SO4-dfpt_<step>                    -> autobackup/SA_SO4-dfpt_<step>/queue (nscf_half, ddk_*, efield_x/y_hse)
#   efield_z_hse (computed on s10, imported into rit-hpc's lane): the lane folder is a folder of per-file links to
#     autobackup/SA_SO4-dfpt_efield_z_hse/work/* except its two memlogs; its memlog is s10's own file under its s10 name
#     (s10 pull .../q2_z_hse/lane/05_abinit_dfpt_eps/mem_dfpt_efield_z_hse.seg0.txt, md5 = the keeper's
#     mem_dfpt_efield_z_hse.s10.seg0.txt, checked below) and queue/SA_SO4-dfpt_efield_z_hse -> the s10 pull queue (the run
#     that computed the leg). Left out: rit-hpc's own z_hse memlog and queue, which belong to the rit-hpc job that found the
#     imported .abo and exited DONE without computing. Reason: q2_parity.py's memlog regex does not accept the
#     machine-tagged name '.s10.seg0' (re.match returns None -> AttributeError), and the rit-hpc no-op run is not the leg.
# The sciss0 lanes are not in this view (their parity is results/stage5/SA_SO4/q2_parity_sciss0.json).
set -euo pipefail
REPO=/root/workspace/R012_sulfa-nlo; AB=/root/sulfa-nlo-archive/rit-hpc/autobackup
S10=/root/sulfa-nlo-archive/skdt3/s10/results/q2_z_hse
PKG=validation/q2_SA_SO4_rithpc_20261129
V=${1:?usage: run_parity_hse.sh VIEW_DIR}
cd "$REPO"
[ -e "$V/q2tree" ] && { echo "STOP: $V/q2tree exists"; exit 1; }
git diff --quiet HEAD -- "$PKG/q2_parity.py" "$PKG/q2_rithpc_estimates.json" || { echo "STOP: q2_parity.py / estimates differ from HEAD"; exit 1; }
# s10 copies: md5 = their pull lists and = the keeper's imported copies
(cd "$S10/lane" && md5sum -c --quiet MD5SUMS.pull) && (cd "$S10/queue" && md5sum -c --quiet MD5SUMS.pull)
a=$(md5sum < "$S10/lane/05_abinit_dfpt_eps/mem_dfpt_efield_z_hse.seg0.txt" | cut -c1-32)
b=$(awk '$2 == "mem_dfpt_efield_z_hse.s10.seg0.txt" {print $1}' "$AB/SA_SO4-dfpt_efield_z_hse/work/MD5SUMS")
[ "$a" = "$b" ] || { echo "STOP: s10 memlog md5 $a != keeper .s10.seg0 md5 $b"; exit 1; }
for f in efield_z_hse.abo efield_z_hseo_DDB efield_z_hseo_OUT.nc; do
  x=$(md5sum < "$S10/lane/05_abinit_dfpt_eps/$f" | cut -c1-32); y=$(awk -v f=$f '$2 == f {print $1}' "$AB/SA_SO4-dfpt_efield_z_hse/work/MD5SUMS")
  [ "$x" = "$y" ] || { echo "STOP: $f s10 pull $x != keeper $y"; exit 1; }
done
x=$(md5sum < "$S10/lane/05_abinit_dfpt_eps/dfpt_efield_z_hse.seg0.log" | cut -c1-32)
y=$(awk '$2 == "dfpt_efield_z_hse.s10.seg0.log" {print $1}' "$AB/SA_SO4-dfpt_efield_z_hse/work/MD5SUMS")
[ "$x" = "$y" ] || { echo "STOP: s10 log md5 $x != keeper .s10.seg0 log md5 $y"; exit 1; }
echo "s10 pull = its MD5SUMS.pull; memlog, log, .abo, DDB, OUT.nc = the keeper's imported z_hse copies"
T=$V/q2tree; mkdir -p "$T/SA_SO4" "$T/queue"
ln -s "$AB/SA_SO4-dfpt_anaddb_hse/work" "$T/SA_SO4/05_abinit_dfpt_eps"
for s in ddk_x ddk_y ddk_z efield_x_hse efield_y_hse; do
  mkdir -p "$T/lanes/dfpt_$s/SA_SO4"; ln -s "$AB/SA_SO4-dfpt_$s/work" "$T/lanes/dfpt_$s/SA_SO4/05_abinit_dfpt_eps"
done
for s in nscf_half ddk_x ddk_y ddk_z efield_x_hse efield_y_hse; do ln -s "$AB/SA_SO4-dfpt_$s/queue" "$T/queue/SA_SO4-dfpt_$s"; done
Z=$T/lanes/dfpt_efield_z_hse/SA_SO4/05_abinit_dfpt_eps; mkdir -p "$Z"
for f in "$AB"/SA_SO4-dfpt_efield_z_hse/work/*; do
  case "$(basename "$f")" in mem_dfpt_efield_z_hse.seg*.txt|mem_dfpt_efield_z_hse.s10.seg0.txt) ;; *) ln -s "$f" "$Z/";; esac
done
ln -s "$S10/lane/05_abinit_dfpt_eps/mem_dfpt_efield_z_hse.seg0.txt" "$Z/mem_dfpt_efield_z_hse.seg0.txt"
ln -s "$S10/queue" "$T/queue/SA_SO4-dfpt_efield_z_hse"
find "$T" -type d -exec chmod a-w {} +   # the view itself is read-only; the targets are only read
python3 -I "$PKG/q2_parity.py" "$T" --json "$V/parity_hse.json"
cp "$V/parity_hse.json" results/stage5/SA_SO4/q2_parity_hse.json
md5sum "$V/parity_hse.json" results/stage5/SA_SO4/q2_parity_hse.json
echo PARITY_HSE_OK
