#!/bin/bash
# msi: ABINIT 10.0.3 --dry-run of the FINAL Q3 SA_NO3 inputs at 1 and 2 ranks and at the planned rank counts
# (oversubscribed for seconds; --dry-run only validates and prints the per-dataset memory estimates), nice 19.
set -u
B=/data/runs/validation/lf_chi2_pilot/q3_dryrun_20261129
export PATH=/data/miniforge3/envs/abinit/bin:$PATH
echo "abinit md5 $(md5sum < $(command -v abinit) | cut -c1-32); inputs MD5SUMS.txt $(md5sum < $B/inputs_final/MD5SUMS.txt | cut -c1-32)"
run() {  # dir input np
  local d=$1 inp=$2 np=$3 tag=final_${2%.abi}_np$3
  mkdir -p $B/runs/$tag && cd $B/runs/$tag && cp -f $d/$inp . || return
  if [ "$np" = 1 ]; then nice -n 19 /usr/bin/time -v -o dry.time abinit $inp --dry-run > dry.log 2>&1
  else nice -n 19 /usr/bin/time -v -o dry.time mpirun -np $np abinit $inp --dry-run > dry.log 2>&1; fi
  echo "$tag rc=$? est_MB=[$(grep 'P This job should need' dry.log | awk '{printf "%s ", $(NF-3)}')] warnings=$(grep -c 'WARNING' dry.log)"
}
I=$B/inputs_final; P=$I/ipa/SA_NO3/03_abinit_optics
for np in 1 2; do run $I q3_k443_ec48.abi $np; done
run $I q3_k332.abi 5
run $I q3_k443.abi 5; run $I q3_k443.abi 9
run $I q3_k554.abi 14; run $I q3_k554.abi 17
run $I q3_k443_ec48.abi 13
run $P gs.abi 11; run $P gs.abi 17
run $P nscf_ibz.abi 11; run $P nscf_ibz.abi 17
run $P a1.abi 2; run $P a1.abi 3
