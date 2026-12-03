#!/bin/bash
# Proof test T1 (ph rescue, 19 Nov 2026): fresh (recover=.false.) ph.x run of KDP_c_midH irrep 2 only,
# start_irr=2 > 1 like every rescue chunk; 1 MPI rank, nice 19, no binding; RSS watchdog 1.45 GB.
# Production folders are only read (cp of the pw.x save; hess symlinked, not opened when start_irr>1).
set -u
B=/data/runs/phdiag_20261119/rescue_test
P=/data/runs/KDP_c_midH/04_phonons
W=$B/T1_kdpc_irr2
mkdir -p "$W/tmp" && cd "$W" || exit 9
exec >> t1_driver.log 2>&1
echo "[$(date -u +%FT%TZ)] T1 start host=$(hostname)"
[ -d tmp/KDP_c_midH_ph.save ] || cp -a "$P/tmp/KDP_c_midH_ph.save" tmp/
cp -a "$P/tmp/KDP_c_midH_ph.xml" tmp/
ln -sfn "$P/tmp/KDP_c_midH_ph.hess" tmp/KDP_c_midH_ph.hess
( cd "$P/tmp/KDP_c_midH_ph.save" && md5sum * ) > save_src.md5
( cd tmp/KDP_c_midH_ph.save && md5sum * ) > save_copy.md5
cmp -s save_src.md5 save_copy.md5 && echo "save copy md5 OK ($(wc -l < save_copy.md5) files)" || { echo "save copy md5 MISMATCH"; exit 3; }
cat > ph_irr2.in <<'EOI'
KDP_c_midH rescue proof test T1: fresh irrep 2 only (start_irr = last_irr = 2, recover = .false.)
&inputph
  prefix = 'KDP_c_midH_ph'
  outdir = './tmp'
  fildyn = 'KDP_c_midH_ph.dynG'
  tr2_ph = 1.0d-16
  epsil = .false.
  trans = .true.
  dftd3_hess = 'KDP_c_midH_ph.hess'
  start_irr = 2
  last_irr = 2
  recover = .false.
/
0.0 0.0 0.0
EOI
source /data/miniforge3/etc/profile.d/conda.sh && conda activate qe || exit 8
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 19 /usr/bin/time -v -o ph_irr2.time mpirun -np 1 --bind-to none ph.x -nk 1 -in ph_irr2.in > ph_irr2.out 2>&1 &
TP=$!
# watchdog: kill the test if ph.x RSS exceeds 1.45 GB or msi available memory drops below 1.5 GB
peak=0
while kill -0 $TP 2>/dev/null; do
  pid=$(pgrep -f "ph.x -nk 1 -in ph_irr2.in" | head -1)
  if [ -n "$pid" ]; then
    rss=$(awk '/VmRSS/{print $2}' /proc/$pid/status 2>/dev/null || echo 0)
    [ "${rss:-0}" -gt "$peak" ] && peak=$rss
    avail=$(awk '/MemAvailable/{print $2}' /proc/meminfo)
    if [ "${rss:-0}" -gt 1450000 ] || [ "$avail" -lt 1500000 ]; then
      echo "[$(date -u +%FT%TZ)] WATCHDOG kill: rss=${rss} kB avail=${avail} kB"; pkill -f "ph.x -nk 1 -in ph_irr2.in"; fi
  fi
  sleep 10
done
wait $TP; rc=$?
echo "[$(date -u +%FT%TZ)] T1 ph.x rc=$rc peak_rss_kB=$peak"
( cd tmp/_ph0/KDP_c_midH_ph.phsave && md5sum * ) > phsave_after.md5
echo "[$(date -u +%FT%TZ)] T1 end"
