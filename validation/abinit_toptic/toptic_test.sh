#!/bin/bash
# ABINIT 10.0.3 optic validation (toptic_1 + toptic_2) against the test-suite references, on the reference env
set -euo pipefail
source /data/miniforge3/etc/profile.d/conda.sh; conda activate abinit
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
W=/data/validate/toptic; mkdir -p $W/psp/Pseudodojo_nc_sr_04_pw_largecore_psp8 $W/refs; cd $W
R=https://raw.githubusercontent.com/abinit/abinit/10.0.3/tests
curl -fsSL -o toptic_1.abi $R/tutorespfn/Input/toptic_1.abi
curl -fsSL -o toptic_2.abi $R/tutorespfn/Input/toptic_2.abi
for f in toptic_1.abo toptic_2_0001_0001-linopt.out toptic_2_0001_0002_0003-ChiTotRe.out toptic_2_0001_0002_0003-ChiTotIm.out; do curl -fsSL -o refs/$f $R/tutorespfn/Refs/$f; done
for p in Ga-low.psp8 As.psp8; do curl -fsSL -o psp/Pseudodojo_nc_sr_04_pw_largecore_psp8/$p $R/Psps_for_tests/Pseudodojo_nc_sr_04_pw_largecore_psp8/$p; done
grep -n -E "nstep|nline|prtwf|rfelfd|kptopt" toptic_1.abi | head -20
export ABI_PSPDIR=$W/psp
t0=$(date +%s); mpirun -np 2 abinit toptic_1.abi > log1 2> err1; t1=$(date +%s)
optic toptic_2.abi > log2 2> err2; t2=$(date +%s)
echo "abinit $((t1-t0)) s, optic $((t2-t1)) s"
grep -m1 "etotal" toptic_1.abo | head -1; grep -m1 "etotal" refs/toptic_1.abo | head -1
ls toptic_2_0001_*
