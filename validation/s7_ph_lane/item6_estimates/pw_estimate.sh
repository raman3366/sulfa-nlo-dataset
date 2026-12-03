#!/usr/bin/env bash
# s7 lane item 6 sizing (18 Nov 2026): pw.x's own memory estimate for the work copy's 04_phonons/scf_ph.in, 1 rank, in
# /data/runs/phE_probe/<ID>/estimate/ (production tmp untouched); pw.x is stopped as soon as the estimate is printed.
set -u
id=${1:?ID}
P=/data/runs/phE_probe/$id/estimate; mkdir -p "$P" && cd "$P" || exit 2
cp /data/runs/$id/04_phonons/scf_ph.in . || exit 2
source /data/miniforge3/etc/profile.d/conda.sh && conda activate qe || exit 2
export ESPRESSO_PSEUDO=/data/pseudo/sssp OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
timeout 900 mpirun -np 1 pw.x -nk 1 -in scf_ph.in > est.out 2>&1 &
p=$!
while kill -0 $p 2>/dev/null; do grep -q "Estimated total dynamical RAM" est.out && break; sleep 2; done
kill -TERM $p 2>/dev/null; wait $p 2>/dev/null
echo "== $id scf_ph.in md5 $(md5sum < scf_ph.in | cut -d' ' -f1)"
grep -E "number of atoms/cell|number of electrons|Kohn-Sham states|number of k points=|FFT dimensions|Estimated|^ +Sum " est.out
