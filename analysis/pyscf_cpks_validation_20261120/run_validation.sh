#!/bin/bash
# Driver on msi (DESIGN.md section 8). Usage:  run_validation.sh smoke | prod | pcm
# Launch the production detached:  nohup nice -n 10 bash scripts/run_validation.sh prod > logs/prod.nohup 2>&1 &
set -u
R=/data/runs/pyscf_cpks_validation_20261120
PY=/data/venvs/pyscfprop_20261120/bin/python
S=$R/scripts/cpks_ff_validate.py
CL=$R/cluster/cluster_rc15.json
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYSCF_TMPDIR=$R/tmp PYSCF_MAX_MEMORY=4500
mkdir -p $R/logs $R/tmp
cd $R
stage=${1:?smoke|prod|pcm}

run() {  # name, then cpks_ff_validate.py args
  local name=$1; shift
  echo "$(date -u +%FT%TZ) start $name" >> $R/logs/driver.log
  $PY -I $S --cluster $CL --outdir $R/$name --label $name "$@" > $R/logs/$name.log 2>&1
  local rc=$?
  echo "$(date -u +%FT%TZ) end $name rc=$rc" >> $R/logs/driver.log
  return $rc
}

case $stage in
smoke)
  run smoke_pc_camb3lyp_def2svp   --basis def2-svp --xc camb3lyp --grid-level 3 --embed pc   --ff --cpks-fd &&
  run smoke_pc_hf_def2svp         --basis def2-svp --xc hf                      --embed pc   --ff --cpks-fd &&
  run smoke_bare_camb3lyp_def2svp --basis def2-svp --xc camb3lyp --grid-level 3 --embed none --cpks-fd
  ;;
prod)
  # 1) the gate: embedded, every route; 2) bare cation, CPKS routes only (embedding effect, info)
  run prod_pc_camb3lyp_augccpvdz   --basis aug-cc-pvdz --xc camb3lyp --grid-level 5 --embed pc --ff --cpks-fd &&
  cp $R/prod_pc_camb3lyp_augccpvdz/verdict.json $R/VERDICT_prod.json
  run prod_bare_camb3lyp_augccpvdz --basis aug-cc-pvdz --xc camb3lyp --grid-level 5 --embed none
  # 3) info only: point charges + the uniform field that matches the tin-foil Ewald potential (DESIGN.md addendum)
  FE=$(/data/miniforge3/envs/py/bin/python -I -c "import json;d=json.load(open('$CL'))['embedding_diagnostic']['radii']['15'];print(','.join(str(-x) for x in d['uniform_field_diff_cluster_minus_ewald_au']))")
  run prod_pcEw_camb3lyp_augccpvdz --basis aug-cc-pvdz --xc camb3lyp --grid-level 5 --embed pc --uniform-field "$FE"
  ;;
pcm)
  run prod_pcm_camb3lyp_augccpvdz  --basis aug-cc-pvdz --xc camb3lyp --grid-level 5 --embed pcm --pcm-eps "${2:?eps}" --ff --cpks-fd
  ;;
esac
echo "$(date -u +%FT%TZ) stage $stage finished" >> $R/logs/driver.log
( cd $R && find . -path ./tmp -prune -o -type f ! -name MD5SUMS -print | sort | xargs md5sum > MD5SUMS )
