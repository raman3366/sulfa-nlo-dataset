#!/bin/bash
# D2 test T2 comparisons, run as the last step of the T2 job (cwd = the T2 workdir; conda env py: numpy, h5py).
# Same comparisons as the T1 section of run_cmp.sh, with nband_sum 440 (production KDP_a).
set -euo pipefail
PY=${PY:-/data/miniforge3/envs/py/bin/python}
B=$(cd .. && pwd); P="$PY -I $B/cmp_routes.py"
q() { "$@" > /dev/null; }
cd run; mkdir -p ../cmp; R=ddk_xo_EVK.nc,ddk_yo_EVK.nc,ddk_zo_EVK.nc; A4=a4_ddk_xo_EVK.nc,a4_ddk_yo_EVK.nc,a4_ddk_zo_EVK.nc
q $P evk $R "a2o_{i}_EVK.nc" --nbs 440 --json ../cmp/evk_A2_vs_R.json
q $P evk $R "a1o_{i}_EVK.nc" --nbs 440 --match --json ../cmp/evk_A1_vs_R.json
q $P evk $R $A4 --nbs 440 --match --json ../cmp/evk_A4_vs_R.json
q $P evk $A4 "a1o_{i}_EVK.nc" --nbs 440 --json ../cmp/evk_A1_vs_A4.json
for t in R_evk A1 A2 A4; do q $P optic optic_R.in optic_$t.in --json ../cmp/optic_${t}_vs_R.json; done
q $P optic optic_R_lin.in optic_A3_lin.in --json ../cmp/optic_A3_lin_vs_R_lin.json
q $P optic optic_A4.in optic_A1.in --json ../cmp/optic_A1_vs_A4.json
q $P optic optic_A3_lin.in optic_A4.in --json ../cmp/optic_A4_vs_A3_lin.json
q $P optic optic_A3_lin.in optic_A1.in --json ../cmp/optic_A1_vs_A3_lin.json
$PY -I $B/starspread.py ddk_xo_EVK.nc 440 > ../cmp/starspread_R.txt
# 16 Nov (s3 job set, t2_s3.py): within-star spreads of the unfolded routes too, md5 of every output except the
# wavefunctions (WFK, 1WF: md5 on demand, T2_RUNBOOK_s3.md), and one verdict table (t2_verdict.py)
$PY -I $B/starspread.py a1o_1_EVK.nc 440 > ../cmp/starspread_A1.txt
$PY -I $B/starspread.py a4_ddk_xo_EVK.nc 440 > ../cmp/starspread_A4.txt
md5sum ../inputs/* > ../inputs.md5
find . -maxdepth 1 -type f ! -name '*_WFK' ! -name '*_1WF[0-9]*' -printf '%f\n' | sort | xargs md5sum > ../outputs_small.md5
$PY -I $B/t2_verdict.py ../cmp | tee ../cmp/T2_VERDICT.txt
echo "all T2 comparisons written"
