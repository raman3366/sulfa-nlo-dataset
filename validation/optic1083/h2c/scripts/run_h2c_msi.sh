#!/usr/bin/env bash
# H2C analysis on msi (19 Nov 2026), in the work copy W (repo mirror). One core, nice 10, one BLAS thread, vmem cap 3 GB
# (msi's other processes are ph.x jobs). Each step: stdout -> <name>.txt, stderr + wall/peak RSS -> <name>.log.
set -euo pipefail
W=/data/runs/validation/optic1083/reruns/analysis_SA_H2PO4_nb14_h2c
PY=/data/miniforge3/envs/py/bin/python
S=$W/h2c_scripts
D=results/stage3/SA_H2PO4/nb14_ar1083
O=$W/out
cd "$W"
mkdir -p "$O/checks" "$O/repro_check"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -v 3000000
run() {
  local name=$1; shift
  echo "== $name: $(date -u +%FT%TZ) on $(hostname)" > "$O/$name.log"
  /usr/bin/time -f "wall %e s, maxRSS %M kB, exit %x" -a -o "$O/$name.log" nice -n 10 "$PY" -I "$@" > "$O/$name.txt" 2>> "$O/$name.log"
  tail -1 "$O/$name.log"
}
LIN6="11 22 33 23 13 12"; PGM="111 122 133 113 223 212 311 322 333 313"
# 1. per-job checks (plan reports/PLAN_2026-11-16_decisions.md §3): SHG jobs static (R+AR)-2R; linear jobs consistency
#    + linopt vs M4 production optic_hse (continuity only at nbs1012; N/A at 644/1288, different nband_sum)
for n in 644 1012 1288; do
  for c in $PGM; do
    st=optic_hse_nbs${n}_shg$c
    run checks/rerun_$st validation/optic1083/reruns/check_rerun.py --label H2C_SA_H2PO4_$st --run-dir raw/nb14_ar1083 \
        --stem $st --out $O/checks/rerun_$st.json
  done
  for c in $LIN6; do
    st=optic_hse_nbs${n}_lin$c
    run checks/linjob_$st validation/optic1083/reruns/check_linear_job.py --label H2C_SA_H2PO4_$st --run-dir raw/nb14_ar1083 \
        --stem $st --archive-dir ref/M4_production_ar1083 --archive-stem optic_hse --out $O/checks/linjob_$st.json
  done
done
# 2. optic_analysis.py on the merged roots (inputs differ only in the component lines; 16 logs per root)
for n in 644 1012 1288; do
  logs=(); for c in $LIN6; do logs+=($D/optic_hse_nbs${n}_lin$c.log); done
  for c in $PGM; do logs+=($D/optic_hse_nbs${n}_shg$c.log); done
  run optic_hse_nbs${n}_analysis scripts/optic_analysis.py $D --root optic_hse_nbs$n \
      --optic-input $D/optic_hse_nbs${n}_shg111.in --optic-log "${logs[@]}" \
      --system-info results/conv/nb14/SA_H2PO4/system_info.json \
      --structure-abi systems/SA_H2PO4/03_abinit_optics/gs.abi --json $D/optic_hse_nbs${n}_analysis.json
  cp $O/optic_hse_nbs${n}_analysis.txt $D/optic_hse_nbs${n}_analysis.txt
done
# 2b. frame/metadata cross-check: nbs1012 with the production system_info.json (tensors must be identical)
logs=(); for c in $LIN6; do logs+=($D/optic_hse_nbs1012_lin$c.log); done
for c in $PGM; do logs+=($D/optic_hse_nbs1012_shg$c.log); done
run repro_check/optic_hse_nbs1012_prodsysinfo scripts/optic_analysis.py $D --root optic_hse_nbs1012 \
    --optic-input $D/optic_hse_nbs1012_shg111.in --optic-log "${logs[@]}" \
    --system-info systems/SA_H2PO4/system_info.json --json $O/repro_check/optic_hse_nbs1012_prodsysinfo.json
# 2c. reproduction check of the script on M4 production 1012 is not possible here (M4 Chi files not staged); the
#     M4 JSONs are the repo copies.
# 3. scan summaries (existing scripts)
run nband_scan_summary scripts/nband_scan_summary.py SA_H2PO4 --dir nb14_ar1083 --json $D/nband_scan_summary.json
cp $O/nband_scan_summary.txt $D/nband_scan_summary.txt
run scan_doubling validation/optic1083/reruns/scan_doubling.py $D --pairs 644:1288,1012:1288,644:1012 \
    --json $O/scan_SA_H2PO4_nb14_h2c_steps.json
# 4. continuity and combined tables; 5. phase matching (information only)
run h2c_tables $S/h2c_tables.py --nb14 $D --m4 results/stage3/SA_H2PO4/production_ar1083 --json $O/h2c_tables.json
run h2c_pm $S/h2c_pm.py --nb14 $D --json $O/h2c_pm.json
echo "ALL DONE $(date -u +%FT%TZ)" > $O/DONE
