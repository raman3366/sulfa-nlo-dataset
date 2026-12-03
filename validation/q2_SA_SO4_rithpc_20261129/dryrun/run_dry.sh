#!/bin/bash
# ABINIT 10.0.3 --dry-run memory estimates for the SA_SO4 Q2 chain (and archived controls), msi, <= 2 MPI ranks,
# OMP_NUM_THREADS=1. A dry run only parses the input, sets up symmetry / k-points / the MPI distribution and prints
# ABINIT's memory estimate; it reads no DEN/WFK/1WF file. Each directory <name>_np<N> runs with N ranks.
set -u
cd "$(dirname "$0")"
source /data/miniforge3/etc/profile.d/conda.sh
conda activate abinit
export ABI_PSPDIR=/data/pseudo/dojo_nc_pbe_standard OMP_NUM_THREADS=1
abinit --version > abinit_version.txt 2>&1
for d in */*_np[12]; do
  np=${d##*_np}
  inp=$(ls "$d"/*.abi)
  ( cd "$d" && /usr/bin/time -v timeout 900 mpirun -np "$np" abinit "$(basename "$inp")" --dry-run > dry.log 2> dry.err; echo "rc=$?" > dry.rc )
  echo "$d $(cat "$d/dry.rc") $(grep -h 'should need less' "$d"/*.abo 2>/dev/null | head -1)"
done
