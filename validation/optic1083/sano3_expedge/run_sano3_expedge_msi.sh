#!/usr/bin/env bash
# SA_NO3 experimental-edge optic analysis on msi (20 Nov 2026), in the work copy W (repo mirror + archive copies).
# One core, nice 10, one BLAS thread, vmem cap 3 GB (msi's other processes are ph.x jobs).
# Each step: stdout -> out/<name>.txt, stderr + wall/peak RSS -> out/<name>.log.
set -euo pipefail
W=/data/runs/validation/optic1083/reruns/analysis_SA_NO3_expedge_ar1083
PY=/data/miniforge3/envs/py/bin/python
D=results/stage3/SA_NO3/expedge_ar1083
V=validation/optic1083/sano3_expedge
O=$W/out
cd "$W"
mkdir -p "$O/checks"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -v 3000000
run() {
  local name=$1; shift
  echo "== $name: $(date -u +%FT%TZ) on $(hostname)" > "$O/$name.log"
  /usr/bin/time -f "wall %e s, maxRSS %M kB, exit %x" -a -o "$O/$name.log" nice -n 10 "$PY" -I "$@" > "$O/$name.txt" 2>> "$O/$name.log"
  tail -1 "$O/$name.log"
}
LIN6="11 22 33 23 13 12"; PGM="111 122 133 113 223 212 311 322 333 313"
# 0. archive md5 (MD5SUMS of the s2 copy; EVK/GSR symlinks not copied)
( cd raw/SA_NO3_expedge_ar1083 && grep -v -e '_EVK.nc' -e '_GSR.nc' MD5SUMS | md5sum --quiet -c - ) > $O/raw_md5.txt 2>&1 && echo "raw md5 OK" >> $O/raw_md5.txt
# 1. per-SHG-job plan §3 check (static (R+AR)-2R, text vs OPTIC.nc, log/input consistency); no archive (new scissor)
for c in $PGM; do
  st=optic_expedge_shg$c
  run checks/rerun_$st validation/optic1083/reruns/check_rerun.py --label S2X_SA_NO3_$st --run-dir raw/SA_NO3_expedge_ar1083 \
      --stem $st --out $O/checks/rerun_$st.json
done
# 2. merge the 16 one-component jobs into the root optic_expedge (bytes unchanged) and analyse
$PY -I $V/merge_sano3_expedge.py raw/SA_NO3_expedge_ar1083 $D > $O/merge.txt
logs=(); for c in $LIN6; do logs+=($D/optic_expedge_lin$c.log); done
for c in $PGM; do logs+=($D/optic_expedge_shg$c.log); done
run optic_expedge_analysis_SA_NO3 scripts/optic_analysis.py $D --root optic_expedge \
    --optic-input $D/optic_expedge_shg111.in --optic-log "${logs[@]}" \
    --system-info systems/SA_NO3/system_info.json --structure-abi systems/SA_NO3/03_abinit_optics/gs.abi \
    --json $D/optic_expedge_analysis.json
cp $O/optic_expedge_analysis_SA_NO3.txt $D/optic_expedge_analysis.txt
# 3. KDP_a / KDP_c expedge_ar1083 (piserver ARM64 10.8.3 runs, one run each, archive copies) for the like-for-like ratio
for m in KDP_a_Fdd2 KDP_c_midH; do
  K=results/stage3/$m/expedge_ar1083
  run optic_expedge_analysis_$m scripts/optic_analysis.py $K/optic_expedge.in \
      --system-info systems/$m/system_info.json --structure-abi systems/$m/03_abinit_optics/gs.abi \
      --json $K/optic_expedge_analysis.json
  cp $O/optic_expedge_analysis_$m.txt $K/optic_expedge_analysis.txt
done
# 4. powder ratio SA_NO3 expedge / KDP_a expedge (script unchanged)
run san_powder_expedge validation/optic1083/s18/san_powder_benchmark.py $D/optic_expedge_analysis.json \
    results/stage3/KDP_a_Fdd2/expedge_ar1083/optic_expedge_analysis.json \
    --out-json $V/san_powder_expedge.json --out-txt $V/san_powder_expedge.txt
# 5. expedge_rows.py: (a) byte identity of the KDP 10.0.3 expedge rows, original vs extended script
mkdir -p $O/ident/orig/results && : > $O/ident/orig/results/summary.csv
( cd $O/ident/orig && ln -sfn $W/results/stage3 results/stage3 && nice -n 10 $PY -I $W/scripts_orig/expedge_rows.py 96e43c7 > ../orig.txt )
rm -f $O/ident/new.csv
nice -n 10 $PY -I scripts/expedge_rows.py 96e43c7 --out $O/ident/new.csv > $O/ident/new.txt
cmp $O/ident/orig/results/summary.csv $O/ident/new.csv && echo "IDENTICAL (KDP expedge, route R)" > $O/ident/RESULT.txt
md5sum $O/ident/orig/results/summary.csv $O/ident/new.csv >> $O/ident/RESULT.txt
#    (b) proposed rows: SA_NO3 expedge_ar1083, KDP_a/KDP_c expedge_ar1083 (route (R+AR)/2 -> _RAR2)
rm -f $V/proposed_rows.csv $V/proposed_rows_kdp_expedge_RAR2.csv
nice -n 10 $PY -I scripts/expedge_rows.py COMMIT_TBD --dir expedge_ar1083 --ids SA_NO3 --date 2026-11-20 \
    --machine "snlo-s2:/data/runs/ar1083/{sid}/expedge_ar1083, optic c038e3cd, 1 rank per component job; archive /root/sulfa-nlo-archive/skdt/s2/runs/ar1083/{sid}/expedge_ar1083" \
    --runs-on "snlo-s2 (gcp-skdt-1; V2 EVK/GSR of gcp-skdt-2 s3, md5-staged)" --powder-json $V/san_powder_expedge.json \
    --out $V/proposed_rows.csv > $O/rows_SA_NO3.txt
nice -n 10 $PY -I scripts/expedge_rows.py COMMIT_TBD --dir expedge_ar1083 --date 2026-11-20 \
    --machine "piserver:/data/runs/ar1083/{sid}/expedge_ar1083, ARM64 optic f311c739, 1 rank; archive /root/sulfa-nlo-archive/piserver/ar1083/{sid}/expedge_ar1083" \
    --runs-on "piserver (ARM64 10.8.3 rerun, RERUN_CHECKS.md PASS)" \
    --out $V/proposed_rows_kdp_expedge_RAR2.csv > $O/rows_KDP.txt
echo "ALL DONE $(date -u +%FT%TZ)" > $O/DONE
