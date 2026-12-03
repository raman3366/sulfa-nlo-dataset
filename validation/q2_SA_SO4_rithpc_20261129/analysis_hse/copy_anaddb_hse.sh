#!/bin/bash
# Step 1 of the hse analysis (run on the Pi, repository root): copy anaddb_eps_hse.{abi,abo}, anaddb_eps_hse_anaddb.nc and
# eps_hse_DDB from the keeper copy autobackup/SA_SO4-dfpt_anaddb_hse/work into results/stage5/SA_SO4/ (md5 = the keeper
# MD5SUMS, checked after the copy; existing files are not overwritten), and write rithpc_mrgddb_links_hse.txt: a read-only
# check on rit-hpc (ssh rit-hpc; no write there) of the main-copy DDBs mrgddb_hse.in names (symlinks to the lane files),
# mrgddb_hse.in itself and the md5 of the lane DDBs and the merged DDB / anaddb outputs (the same record as
# ../analysis_sciss0/rithpc_mrgddb_links_sciss0.txt). Ends with COPY_ANADDB_HSE_OK.
set -euo pipefail
REPO=/root/workspace/R012_sulfa-nlo; R5=results/stage5/SA_SO4
W=/root/sulfa-nlo-archive/rit-hpc/autobackup/SA_SO4-dfpt_anaddb_hse/work
H=validation/q2_SA_SO4_rithpc_20261129/analysis_hse; L=$H/rithpc_mrgddb_links_hse.txt
M=/data/runs/q2_SA_SO4/SA_SO4/05_abinit_dfpt_eps
cd "$REPO"
(cd "$W" && md5sum -c --quiet MD5SUMS) && echo "keeper work copy = its MD5SUMS"
for f in anaddb_eps_hse.abi anaddb_eps_hse.abo anaddb_eps_hse_anaddb.nc eps_hse_DDB; do
  [ -e "$R5/$f" ] && { echo "STOP: $R5/$f exists"; exit 1; }
done
for f in anaddb_eps_hse.abi anaddb_eps_hse.abo anaddb_eps_hse_anaddb.nc eps_hse_DDB; do
  cp -p "$W/$f" "$R5/$f"
  a=$(md5sum < "$R5/$f" | cut -c1-32); b=$(awk -v f=$f '$2 == f {print $1}' "$W/MD5SUMS")
  [ "$a" = "$b" ] || { echo "STOP: $R5/$f md5 $a != keeper MD5SUMS $b"; exit 1; }
  echo "$R5/$f $a = keeper MD5SUMS"
done
[ -e "$L" ] && { echo "STOP: $L exists"; exit 1; }
{ echo "# $(TZ=Asia/Kolkata date +'%F %H:%M IST'), read-only on rit-hpc (ssh rit-hpc): the main-copy DDBs mrgddb_hse.in names are symlinks to the lane files; md5 of the lane DDBs and the merged DDB / anaddb outputs on rit-hpc (compare: keeper MD5SUMS, results/stage5/SA_SO4)"
  ssh -o BatchMode=yes rit-hpc "cd $M && for f in efield_x_hseo_DDB efield_y_hseo_DDB efield_z_hseo_DDB; do echo \"$M/\$f -> \$(readlink $M/\$f)\"; done; cat mrgddb_hse.in; md5sum \$(readlink efield_x_hseo_DDB) \$(readlink efield_y_hseo_DDB) \$(readlink efield_z_hseo_DDB) $M/eps_hse_DDB $M/anaddb_eps_hse_anaddb.nc $M/anaddb_eps_hse.abo"
} > "$L"
cat "$L"
for f in eps_hse_DDB anaddb_eps_hse_anaddb.nc anaddb_eps_hse.abo; do
  grep -q "^$(awk -v f=$f '$2 == f {print $1}' "$W/MD5SUMS")  $M/$f\$" "$L" || { echo "STOP: rit-hpc md5 of $f != keeper"; exit 1; }
done
for a in x y z; do
  k=$(awk -v f=efield_${a}_hseo_DDB '$2 == f {print $1}' /root/sulfa-nlo-archive/rit-hpc/autobackup/SA_SO4-dfpt_efield_${a}_hse/work/MD5SUMS)
  grep -q "^$k  /data/runs/q2_SA_SO4/lanes/dfpt_efield_${a}_hse/SA_SO4/05_abinit_dfpt_eps/efield_${a}_hseo_DDB\$" "$L" \
    || { echo "STOP: rit-hpc lane DDB $a md5 != keeper"; exit 1; }
done
echo "rit-hpc md5 of the merged DDB, .nc, .abo and the three lane DDBs = keeper MD5SUMS"
echo COPY_ANADDB_HSE_OK
