#!/usr/bin/env bash
# KDP_b_ice experimental-edge optic analysis on msi (24 Nov 2026; plan 2026-11-17 item 1.9 (d), option A "e712",
# E_exp 7.12 eV), in the work copy W (repo mirror + archive copies). Same method as
# validation/optic1083/sano3_expedge/run_sano3_expedge_msi.sh (SA_NO3, 20 Nov). One core, nice 10, one BLAS thread,
# vmem cap 3 GB (msi's other processes are ph.x jobs). Each step: stdout -> out/<name>.txt, stderr + wall/peak RSS ->
# out/<name>.log.
set -euo pipefail
W=/data/runs/kdpb_expedge_20261124
PY=/data/miniforge3/envs/py/bin/python
D=results/stage3/KDP_b_ice/expedge_ar1083
V=validation/optic1083/kdpb_expedge
RAW=raw/KDP_b_ice_expedge_ar1083_e712
O=$W/out
cd "$W"
mkdir -p "$O/checks" "$O/ident"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -v 3000000
run() {
  local name=$1; shift
  echo "== $name: $(date -u +%FT%TZ) on $(hostname)" > "$O/$name.log"
  /usr/bin/time -f "wall %e s, maxRSS %M kB, exit %x" -a -o "$O/$name.log" nice -n 10 "$PY" -I "$@" > "$O/$name.txt" 2>> "$O/$name.log"
  tail -1 "$O/$name.log"
}
LIN6="11 22 33 23 13 12"; PGM="123 213 312"
# 0. archive md5 (the s5 final snapshot's MD5SUMS lines for this folder; the EVK/GSR are not in it)
( cd $RAW && md5sum --quiet -c MD5SUMS ) > $O/raw_md5.txt 2>&1 && echo "raw md5 OK ($(wc -l < $RAW/MD5SUMS) files)" >> $O/raw_md5.txt
# 1. per-SHG-job plan §3 check (static (R+AR)-2R, text vs OPTIC.nc, log/input consistency); no archive (new scissor)
for c in $PGM; do
  st=optic_expedge_shg$c
  run checks/rerun_$st validation/optic1083/reruns/check_rerun.py --label S5X_KDP_b_ice_e712_$st --run-dir $RAW \
      --stem $st --out $O/checks/rerun_$st.json
done
#    linear jobs: consistency (input, log, OPTIC.nc, one linopt per job) with check_linear_job.py, as P7 optic_hse;
#    linopt vs the 10.0.3 production optic_hse (US scissor) is information only (scissor changed: N/A, not a plan check)
SC=$($PY -I -c "import json; print(json.load(open('validation/kdpb_expedge_s5/inputs/e712/scissor_expedge.json'))['scissor_Ha'])")
for c in $LIN6; do
  st=optic_expedge_lin$c
  run checks/linear_$st validation/optic1083/reruns/check_linear_job.py \
      --label "KDP_b e712 $st (s5, one-component linear job; expedge scissor $SC Ha vs the 10.0.3 archive at the US scissor: linopt vs archive N/A, information only)" \
      --run-dir $RAW --stem $st --archive-dir results/stage3/KDP_b_ice/production --archive-stem optic_hse \
      --out $O/checks/linear_$st.json
done
# 2. merge the 9 one-component jobs into the root optic_expedge (bytes unchanged) and analyse
$PY -I $V/merge_kdpb_expedge.py $RAW $D > $O/merge.txt
cp validation/kdpb_expedge_s5/inputs/e712/{scissor_expedge.json,INPUTS_MD5.txt,INPUTS_DIFF.txt} $D/
logs=(); for c in $LIN6; do logs+=($D/optic_expedge_lin$c.log); done
for c in $PGM; do logs+=($D/optic_expedge_shg$c.log); done
run optic_expedge_analysis_KDP_b_ice scripts/optic_analysis.py $D --root optic_expedge \
    --optic-input $D/optic_expedge_shg123.in --optic-log "${logs[@]}" \
    --system-info systems/KDP_b_ice/system_info.json --structure-abi systems/KDP_b_ice/03_abinit_optics/gs.abi \
    --json $D/optic_expedge_analysis.json
cp $O/optic_expedge_analysis_KDP_b_ice.txt $D/optic_expedge_analysis.txt
# 3. expedge_rows.py with the KDP_b branch: byte identity, original (HEAD 6ef4a442) vs extended, on every earlier use
#    (a) defaults: KDP_a/KDP_c route R (10.0.3) rows, commit 96e43c7 (as sano3_expedge ident/)
#    (b) KDP_a/KDP_c expedge_ar1083 (R+AR)/2 rows at fab8034 = results/summary.csv rows (sano3_expedge/final_rows_KDP.csv)
#    (c) SA_NO3 expedge_ar1083 rows at fab8034 = results/summary.csv rows (sano3_expedge/final_rows_SA_NO3.csv)
I=$O/ident; rm -f $I/*.csv
MK="piserver:/data/runs/ar1083/{sid}/expedge_ar1083, ARM64 optic f311c739, 1 rank; archive /root/sulfa-nlo-archive/piserver/ar1083/{sid}/expedge_ar1083"
RK="piserver (ARM64 10.8.3 rerun, RERUN_CHECKS.md PASS)"
MS="snlo-s2:/data/runs/ar1083/{sid}/expedge_ar1083, optic c038e3cd, 1 rank per component job; archive /root/sulfa-nlo-archive/skdt/s2/runs/ar1083/{sid}/expedge_ar1083"
RS="snlo-s2 (gcp-skdt-1; V2 EVK/GSR of gcp-skdt-2 s3, md5-staged)"
for s in orig new; do
  S=scripts/expedge_rows.py; [ $s = orig ] && S=scripts_orig/expedge_rows.py
  nice -n 10 $PY -I $S 96e43c7 --out $I/a_routeR_$s.csv > $I/a_routeR_$s.txt
  nice -n 10 $PY -I $S fab8034 --dir expedge_ar1083 --date 2026-11-20 --machine "$MK" --runs-on "$RK" \
      --out $I/b_kdp_RAR2_$s.csv > $I/b_kdp_RAR2_$s.txt
  nice -n 10 $PY -I $S fab8034 --dir expedge_ar1083 --ids SA_NO3 --date 2026-11-20 --machine "$MS" --runs-on "$RS" \
      --powder-json validation/optic1083/sano3_expedge/san_powder_expedge.json --out $I/c_sano3_RAR2_$s.csv > $I/c_sano3_RAR2_$s.txt
done
{
  for t in a_routeR b_kdp_RAR2 c_sano3_RAR2; do
    cmp $I/${t}_orig.csv $I/${t}_new.csv && echo "IDENTICAL $t: original vs extended script"
  done
  cmp $I/a_routeR_new.csv validation/optic1083/sano3_expedge/ident/kdp_expedge_routeR_new.csv && echo "IDENTICAL a_routeR = sano3_expedge/ident/kdp_expedge_routeR_new.csv (20 Nov)"
  cmp $I/b_kdp_RAR2_new.csv validation/optic1083/sano3_expedge/final_rows_KDP.csv && echo "IDENTICAL b_kdp_RAR2 = sano3_expedge/final_rows_KDP.csv (= results/summary.csv KDP_a/KDP_c _expedge_RAR2 rows)"
  cmp $I/c_sano3_RAR2_new.csv validation/optic1083/sano3_expedge/final_rows_SA_NO3.csv && echo "IDENTICAL c_sano3_RAR2 = sano3_expedge/final_rows_SA_NO3.csv (= results/summary.csv SA_NO3 _expedge_RAR2 rows)"
  md5sum scripts_orig/expedge_rows.py scripts/expedge_rows.py $I/*.csv
} > $I/RESULT.txt
#    (d) proposed KDP_b rows (commit placeholder COMMIT_TBD: regenerate with the hash after the lead's commit)
rm -f $O/final_rows_KDP_b.csv
nice -n 10 $PY -I scripts/expedge_rows.py COMMIT_TBD --dir expedge_ar1083 --ids KDP_b_ice --date 2026-11-24 \
    --machine "snlo-s5:/data/runs/ar1083/{sid}/expedge_ar1083_e712, optic c038e3cd, 1 rank per component job; archive /root/sulfa-nlo-archive/skdt2/s5/final_20261124/runs/ar1083/{sid}/expedge_ar1083_e712" \
    --runs-on "snlo-s5 (gcp-skdt-2; r1_final EVK/GSR, md5-staged by validation/kdpb_expedge_s5/stage_s5.sh; OPT1083CHK-s5 COMPARE_S5 PASS)" \
    --out $O/final_rows_KDP_b.csv > $O/rows_KDP_b.txt
echo "ALL DONE $(date -u +%FT%TZ)" > $O/DONE
