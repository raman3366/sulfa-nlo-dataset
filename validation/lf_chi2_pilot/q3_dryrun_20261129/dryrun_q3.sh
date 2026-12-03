#!/bin/bash
# msi: ABINIT 10.0.3 --dry-run of the Q3 SA_NO3 inputs (and the KDP_a step-1 main input for calibration), 1/2(/4) ranks,
# nice 19. Each run validates the input, prints the per-dataset memory estimate and exits (seconds).
set -u
B=/data/runs/validation/lf_chi2_pilot/q3_dryrun_20261129
export PATH=/data/miniforge3/envs/abinit/bin:$PATH
echo "abinit md5 $(md5sum < $(command -v abinit) | cut -c1-32)  mpirun $(command -v mpirun)"
run() {  # dir input np tag
  local d=$1 inp=$2 np=$3 tag=$4
  mkdir -p $B/runs/$tag && cd $B/runs/$tag && cp -f $d/$inp . || return
  if [ "$np" = 1 ]; then nice -n 19 /usr/bin/time -v -o dry.time abinit $inp --dry-run > dry.log 2>&1
  else nice -n 19 /usr/bin/time -v -o dry.time mpirun -np $np abinit $inp --dry-run > dry.log 2>&1; fi
  echo "$tag rc=$? $(grep -c 'P This job should need' dry.log) estimates; $(grep -m1 Elapsed dry.time | awk '{print $NF}')"
}
I=$B/inputs; P=$B/inputs/ipa/SA_NO3/03_abinit_optics; C=$B/calib
for np in 1 2; do
  for l in q3_k332 q3_k443 q3_k554 q3_k443_ec48; do run $I $l.abi $np ${l}_np$np; done
  for l in gs nscf_ibz a1; do run $P $l.abi $np ipa_${l}_np$np; done
done
# 48-Ha default grid: the ec48 input without its ngfft line (scratch copy)
mkdir -p $B/ec48_default && sed '/^ngfft /d' $I/q3_k443_ec48.abi > $B/ec48_default/q3_k443_ec48_noNG.abi
run $B/ec48_default q3_k443_ec48_noNG.abi 1 ec48_default_np1
run $C step1_k6.abi 2 kdpa_k6_np2
run $C step1_k6.abi 4 kdpa_k6_np4
