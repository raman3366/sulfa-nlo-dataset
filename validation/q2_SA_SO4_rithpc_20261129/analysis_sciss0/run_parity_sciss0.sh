#!/bin/bash
# q2_parity.py (package copy, unchanged) on a read-only symlink view of the keeper archive, SA_SO4 sciss0 steps
# (run on the Pi, repository root; no pull_q2_rithpc.sh tree exists yet, as for SA_Cl sciss0).
#   bash run_parity_sciss0.sh VIEW_DIR      builds VIEW_DIR/q2tree (must not exist), runs q2_parity.py --json, and copies
#                                          the JSON to results/stage5/SA_SO4/q2_parity_sciss0.json. Ends with PARITY_SCISS0_OK.
# View (q2_parity.py's DEST layout):
#   q2tree/SA_SO4/05_abinit_dfpt_eps                  -> autobackup/SA_SO4-dfpt_anaddb_sciss0/work (main copy: nscf_half,
#                                                        eigcheck json, mrgddb/anaddb)
#   q2tree/lanes/dfpt_<step>/SA_SO4/05_abinit_dfpt_eps -> autobackup/SA_SO4-dfpt_<step>/work (ddk_x/y/z, efield_x/y_sciss0)
#   q2tree/queue/SA_SO4-dfpt_<step>                    -> autobackup/SA_SO4-dfpt_<step>/queue (nscf_half, ddk_*, efield_x/y)
#   efield_z_sciss0 (computed on s9, imported into rit-hpc's lane): the lane folder is a folder of per-file links to
#     autobackup/SA_SO4-dfpt_efield_z_sciss0/work/* except its two memlogs; its memlog is s9's own file under its s9 name
#     (s9 pull .../q2_z_sciss0/lane/05_abinit_dfpt_eps/mem_dfpt_efield_z_sciss0.seg0.txt, md5 = the keeper's
#     mem_dfpt_efield_z_sciss0.s9.seg0.txt, checked below) and queue/SA_SO4-dfpt_efield_z_sciss0 -> the s9 pull queue
#     (the run that computed the leg). Left out: rit-hpc's own z_sciss0 memlog and queue, which belong to the rit-hpc job
#     that found the imported .abo and exited DONE in 10 s. Reason: q2_parity.py's memlog regex does not accept the
#     machine-tagged name '.s9.seg0' (re.match returns None -> AttributeError), and the rit-hpc no-op run is not the leg.
set -euo pipefail
REPO=/root/workspace/R012_sulfa-nlo; AB=/root/sulfa-nlo-archive/rit-hpc/autobackup
S9=/root/sulfa-nlo-archive/skdt2/s9/results/q2_z_sciss0
PKG=validation/q2_SA_SO4_rithpc_20261129
V=${1:?usage: run_parity_sciss0.sh VIEW_DIR}
cd "$REPO"
[ -e "$V/q2tree" ] && { echo "STOP: $V/q2tree exists"; exit 1; }
# s9 copies: md5 = their pull lists and = the keeper's imported copies
(cd "$S9/lane" && md5sum -c --quiet MD5SUMS.pull) && (cd "$S9/queue" && md5sum -c --quiet MD5SUMS.pull)
a=$(md5sum < "$S9/lane/05_abinit_dfpt_eps/mem_dfpt_efield_z_sciss0.seg0.txt" | cut -c1-32)
b=$(awk '$2 == "mem_dfpt_efield_z_sciss0.s9.seg0.txt" {print $1}' "$AB/SA_SO4-dfpt_efield_z_sciss0/work/MD5SUMS")
[ "$a" = "$b" ] || { echo "STOP: s9 memlog md5 $a != keeper .s9.seg0 md5 $b"; exit 1; }
for f in efield_z_sciss0.abo efield_z_sciss0o_DDB; do
  x=$(md5sum < "$S9/lane/05_abinit_dfpt_eps/$f" | cut -c1-32); y=$(awk -v f=$f '$2 == f {print $1}' "$AB/SA_SO4-dfpt_efield_z_sciss0/work/MD5SUMS")
  [ "$x" = "$y" ] || { echo "STOP: $f s9 pull $x != keeper $y"; exit 1; }
done
T=$V/q2tree; mkdir -p "$T/SA_SO4" "$T/queue"
ln -s "$AB/SA_SO4-dfpt_anaddb_sciss0/work" "$T/SA_SO4/05_abinit_dfpt_eps"
for s in ddk_x ddk_y ddk_z efield_x_sciss0 efield_y_sciss0; do
  mkdir -p "$T/lanes/dfpt_$s/SA_SO4"; ln -s "$AB/SA_SO4-dfpt_$s/work" "$T/lanes/dfpt_$s/SA_SO4/05_abinit_dfpt_eps"
done
for s in nscf_half ddk_x ddk_y ddk_z efield_x_sciss0 efield_y_sciss0; do ln -s "$AB/SA_SO4-dfpt_$s/queue" "$T/queue/SA_SO4-dfpt_$s"; done
Z=$T/lanes/dfpt_efield_z_sciss0/SA_SO4/05_abinit_dfpt_eps; mkdir -p "$Z"
for f in "$AB"/SA_SO4-dfpt_efield_z_sciss0/work/*; do
  case "$(basename "$f")" in mem_dfpt_efield_z_sciss0.seg0.txt|mem_dfpt_efield_z_sciss0.s9.seg0.txt) ;; *) ln -s "$f" "$Z/";; esac
done
ln -s "$S9/lane/05_abinit_dfpt_eps/mem_dfpt_efield_z_sciss0.seg0.txt" "$Z/mem_dfpt_efield_z_sciss0.seg0.txt"
ln -s "$S9/queue" "$T/queue/SA_SO4-dfpt_efield_z_sciss0"
find "$T" -type d -exec chmod a-w {} +   # the view itself is read-only; the targets are only read
python3 -I "$PKG/q2_parity.py" "$T" --json "$V/parity_sciss0.json"
cp "$V/parity_sciss0.json" results/stage5/SA_SO4/q2_parity_sciss0.json
md5sum "$V/parity_sciss0.json" results/stage5/SA_SO4/q2_parity_sciss0.json
echo PARITY_SCISS0_OK
