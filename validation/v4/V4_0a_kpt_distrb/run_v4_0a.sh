#!/bin/bash
# V4-0a (reports/V4_PLAN_DRAFT_2026-11-17.md §4): does ABINIT 10.0.3 honour a kpt_distrb file in the IBZ NSCF without
# changing any result? Reruns T1 KDP_a's nscf_ibz (validation/optic_wfk_route/T1_KDP_a, msi 15 Nov; 8 IBZ k, 108 bands,
# 2 ranks) from T1's own gso_DEN/gso_WFK (read through symlinks, never written) with a permuted, uneven map
# (rank 0: k 2,5,8; rank 1: k 1,3,4,6,7; the default distrb2 block map is 0 0 0 0 1 1 1 1).
# Acceptance (fixed before the run, draft §4): eigenvalues = T1's archived nscf_ibzo_EIG.nc to <= 1e-12 Ha, and the
# run uses the mapped distribution (log evidence). Informational: WFK byte comparison with T1's nscf_ibzo_WFK.
# usage on msi: bash run_v4_0a.sh   (2 ranks, ABINIT 10.0.3 env 'abinit', as T1)
set -euo pipefail
T1=/data/runs/validation/optic_wfk_route/T1_KDP_a/run
W=/data/runs/validation/v4_0a_kpt_distrb
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$W"; cd "$W"
[ -e nscf_ibzo_WFK ] && { echo "V4-0a: $W already has outputs; refusing to overwrite" >&2; exit 2; }
rm -f __ABI_MPIABORTFILE__ nscf_ibz.abi.log nscf_ibz.abi.err nscf_ibz.abi.time nscf_ibz.abo* nscf_ibzo_OUT.nc   # left by a failed or stopped start (no WFK)
cp -f "$T1/nscf_ibz.abi" .
ln -sf "$T1/gso_DEN" gso_DEN; ln -sf "$T1/gso_WFK" gso_WFK
cp -f "$HERE/kpt_distrb" .
md5sum nscf_ibz.abi kpt_distrb > inputs.md5
source /data/miniforge3/etc/profile.d/conda.sh; conda activate abinit
# the job environment of msi's sulfa-runner (/etc/sulfa-runner.json job_env; 1 thread per rank, threads 1), as T1 ran under it
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 ABI_PSPDIR=/data/pseudo/dojo_nc_pbe_standard MPIR_CVAR_ALLREDUCE_POSIX_INTRA_ALGORITHM=mpir \
  MPIR_CVAR_BARRIER_POSIX_INTRA_ALGORITHM=mpir MPIR_CVAR_BCAST_POSIX_INTRA_ALGORITHM=mpir MPIR_CVAR_REDUCE_POSIX_INTRA_ALGORITHM=mpir
echo "$(date -u +%FT%TZ) start (abinit $(abinit --version))"
rc=0; /usr/bin/time -v -o nscf_ibz.abi.time mpirun -np 2 abinit nscf_ibz.abi > nscf_ibz.abi.log 2> nscf_ibz.abi.err || rc=$?
echo "$(date -u +%FT%TZ) end rc=$rc"
