#!/bin/bash
# S1-8 progress stamps on s1 (copy of the P9 one, s1:/data/runs/ar1083/tools/p9_progress.sh md5 32d123f4): for each S1-8
# stem in run order, append "UTC <line>" whenever the optic log gains a "calculated the component" or "optic : Call"
# line; ends after the last stem's run_meta has its "end" line. Start (on s1, once, after the submit):
#   cd /data/runs/ar1083/SA_NO3/production_ar1083 && nohup bash /data/runs/ar1083/tools/s18_progress.sh >> s18_progress.txt 2>&1 &
cd /data/runs/ar1083/SA_NO3/production_ar1083 || exit 1
for s in optic_hse optic_pbe optic_hse_plus300meV optic_hse_minus300meV; do
  until [ -f $s.log ] && grep -q "^start .*stem $s " run_meta_$s.txt 2>/dev/null; do sleep 20; done
  echo "$(date -u +%FT%TZ) $s started (run_meta: $(head -1 run_meta_$s.txt | cut -c1-30))"
  n=0
  while :; do
    m=$(grep -cE "calculated the component|optic : Call" $s.log 2>/dev/null)
    if [ "${m:-0}" -gt "$n" ]; then grep -E "calculated the component|optic : Call" $s.log | sed -n "$((n+1)),${m}p" | sed "s/^/$(date -u +%FT%TZ) $s /"; n=$m; fi
    grep -q "^end" run_meta_$s.txt 2>/dev/null && { echo "$(date -u +%FT%TZ) $s $(grep -h '^end\|^wall\|^status' run_meta_$s.txt | tr '\n' ' ')"; break; }
    sleep 15
  done
done
