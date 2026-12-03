#!/bin/bash
# V4-C comparisons, run as the last V4 job (cwd = /data/runs/v4/<ID>; conda env py: numpy, h5py).
# usage: bash ../run_cmp_v4c.sh NBS_REF PROD_DIR     (SA_Cl: 408 /data/runs/conv/nb6/SA_Cl/03_abinit_optics)
# Writes cmp/V4C_VERDICT.{json,txt}, cmp/optic_*_vs_R.json, cmp/starspread_R.txt, inputs.md5, outputs_small.md5.
set -euo pipefail
NBS=$1; PROD=$2
PY=${PY:-/data/miniforge3/envs/py/bin/python}
B=$(cd .. && pwd)
mkdir -p cmp
# T2's eigenvalue-similarity star grouping, for continuity with T1/T2 (v4c_compare.py check 2 uses the symmetry stars)
$PY -I "$B/starspread.py" run/r_ddk_xo_EVK.nc "$NBS" > cmp/starspread_R.txt
md5sum inputs/* > inputs.md5
# md5 of every output except the wavefunctions (WFK, 1WF: md5 on demand) and the links to the production files
(cd run && find . -maxdepth 1 -type f ! -name '*_WFK' ! -name '*_1WF[0-9]*' -printf '%f\n' | sort | xargs md5sum) \
  > outputs_small.md5
$PY -I "$B/v4c_compare.py" run cmp --nbs "$NBS" --prod-dir "$PROD" | tee cmp/V4C_VERDICT.txt
echo "all V4-C comparisons written"
