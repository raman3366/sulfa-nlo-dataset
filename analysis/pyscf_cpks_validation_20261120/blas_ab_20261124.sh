#!/bin/bash
# PySCF BLAS-threading A/B on msi (24 Nov 2026): smoke cluster, CAM-B3LYP/def2-SVP grid 3, pc embedding, SCF0 + CPKS alpha + beta_A only.
# A: OPENBLAS 4 (as the 20 Nov gate), B: OPENBLAS 1; OMP 4 in both. Writes a fresh tree; reads the gate's inputs only.
set -u
G=/data/runs/pyscf_cpks_validation_20261120
R=/data/runs/pyscf_blas_ab_20261124
PY=/data/venvs/pyscfprop_20261120/bin/python
mkdir -p $R/tmp $R/logs
for v in A:4 B:1 A2:4 B2:1; do
  n=${v%%:*}; ob=${v##*:}
  echo "$(date -u +%FT%TZ) start $n OPENBLAS=$ob" >> $R/logs/driver.log
  /usr/bin/time -v env OMP_NUM_THREADS=4 MKL_NUM_THREADS=$ob OPENBLAS_NUM_THREADS=$ob PYSCF_TMPDIR=$R/tmp PYSCF_MAX_MEMORY=4500 \
    $PY -I $G/scripts/cpks_ff_validate.py --cluster $G/cluster/cluster_rc15.json --outdir $R/$n --label blas_$n \
    --basis def2-svp --xc camb3lyp --grid-level 3 --embed pc > $R/logs/$n.log 2> $R/logs/$n.time
  echo "$(date -u +%FT%TZ) end $n rc=$?" >> $R/logs/driver.log
done
echo "$(date -u +%FT%TZ) ALL_DONE" >> $R/logs/driver.log
