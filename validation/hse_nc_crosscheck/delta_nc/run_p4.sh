#!/bin/bash
# P4 (plan 16 Nov): direct delta_NC = QE NC PBE gap - ABINIT psp8 PBE gap, both with a Gamma-only density. ABINIT 10.0.3 (production env), 1 rank, msi.
source /data/miniforge3/etc/profile.d/conda.sh; conda activate /data/miniforge3/envs/abinit; export ABI_PSPDIR=/data/pseudo/dojo_nc_pbe_standard OMP_NUM_THREADS=1
for s in SA_ClO4 SA_NO3; do cd /data/runs/stage2_nc/delta_nc/$s && /usr/bin/time -v -o gamma_pbe.time mpiexec -n 1 abinit gamma_pbe.abi > gamma_pbe.log 2>&1; echo "$(date -u +%FT%TZ) $s rc=$?" >> ../p4.log; done
