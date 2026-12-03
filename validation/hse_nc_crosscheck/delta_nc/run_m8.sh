#!/bin/bash
# M8 (reports/PLAN_2026-11-16_decisions.md §1 table rows SA_Cl/SA_SO4, §2 M8): direct delta_NC = QE NC PBE gap -
# ABINIT psp8 PBE gap, both with a Gamma-only density, for SA_Cl and SA_SO4. Same recipe as P4 (run_p4.sh): ABINIT 10.0.3
# (conda-forge h56c00c8_2, binary md5 be6b0e90...), 1 MPI rank, paral_kgb 0, /usr/bin/time -v, then the full-precision
# GSR eigenvalues as ncdump text (the delta_NC source of scissor.py --nc). Run by sulfa-queue on s1 (env abinit; the
# runner sets ABI_PSPDIR=/data/pseudo/dojo_nc_pbe_standard, OMP_NUM_THREADS=1 and MPIRUN="mpirun -np 1", pinned to one
# physical core). Inputs: make_m8.py (on the Pi). Own exit codes 81-86 (the runner wrapper uses 95-98).
# usage (job command): bash /data/runs/stage2_nc/delta_nc/run_m8.sh SA_Cl|SA_SO4
set -u -o pipefail
s=${1:?system}
D=/data/runs/stage2_nc/delta_nc
cd "$D/$s" || exit 81
# inputs and psp8 as staged (INPUTS_MD5.txt from the Pi; psp8 md5 = envs/get_pseudos.sh), and the validated binary
( cd "$D" && md5sum -c --quiet INPUTS_MD5.txt ) || { echo "$s: staged input md5 mismatch" >&2; exit 82; }
( cd "${ABI_PSPDIR:?}" && md5sum -c --quiet "$D/PSP8_MD5.txt" ) || { echo "$s: psp8 md5 mismatch" >&2; exit 83; }
[ "$(md5sum < "$(command -v abinit)" | cut -c1-32)" = be6b0e900d8b60270cb2c0eaffdc0d72 ] ||
  { echo "$s: abinit is not the validated 10.0.3 build" >&2; exit 84; }
# outputs of an interrupted earlier attempt are moved aside (nothing is deleted), so ABINIT writes gamma_pbe.abo afresh
old=()
for f in gamma_pbe.abo* gamma_pbe.log gamma_pbe.time gamma_pbeo_* gamma_pbet_* abinit.exit MD5SUMS.out; do
  [ -e "$f" ] && old+=("$f")
done
if [ ${#old[@]} -gt 0 ]; then
  a=attempt.$(date -u +%Y%m%dT%H%M%SZ); mkdir "$a" && mv "${old[@]}" "$a"/ || exit 85
  echo "$s: earlier outputs moved to $a: ${old[*]}"
fi
echo "$(date -u +%FT%TZ) $s start cpus=${SULFA_CPUS:-?} MPIRUN='${MPIRUN:-}'" >> ../m8.log
/usr/bin/time -v -o gamma_pbe.time ${MPIRUN:?} abinit gamma_pbe.abi > gamma_pbe.log 2>&1; rc=$?
echo "$(date -u +%FT%TZ) $s rc=$rc" >> ../m8.log
[ "$rc" -eq 0 ] || exit "$rc"
ncdump -p 9,17 -v reduced_coordinates_of_kpoints,eigenvalues gamma_pbeo_GSR.nc | sed -n '/^data:/,$p' > gamma_pbeo_GSR_eigenvalues.txt ||
  exit 86
md5sum gamma_pbe.abi gamma_pbe.abo gamma_pbe.log gamma_pbe.time gamma_pbeo_EIG gamma_pbeo_GSR.nc \
  gamma_pbeo_GSR_eigenvalues.txt > MD5SUMS.out
exit 0
