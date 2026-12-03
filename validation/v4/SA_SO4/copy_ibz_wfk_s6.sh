#!/bin/bash
# validation/v4/SA_SO4/copy_ibz_wfk_s6.sh [--dry-run] [--streams N] -- Pi <- s6 copy of the SA_SO4 IBZ WFK before s6 is
# deleted (Anantha 29 Nov 2026, reports/decisions/2026-11-29_DECISIONS.md "SA_SO4 WFK"). Made from
# validation/optic1083/a8/w2/copy_ibz_wfk.sh (A9, SA_ClO4 from s4) by changing only: slot s4 -> s6, SRC/DEST/SIZE/MTIME,
# and the dead-man guard (a hold OR a running job on s6: the Q3 SA_NO3 chain keeps s6 busy). Its header below is the
# original's (s4 read as s6).
# validation/optic1083/a8/w2/copy_ibz_wfk.sh [--dry-run] [--streams N] -- Pi <- s6 copy of the SA_ClO4 2228-band IBZ WFK
# before s6 is deleted (A9; Anantha 25 Nov 2026 ~14:25 IST, PROGRESS row "A9 DECISION": "Copy it to the Pi").
#   source  s6:/data/runs/conv/nb22/SA_ClO4/03_abinit_optics/nscf_ibzo_WFK  45,922,204,184 B, mtime 2026-11-19 13:21:41 UTC
#           (A2 IBZ NSCF output, converged 19 Nov 13:21 UTC; eig_check_ibz PASS; its EIG/GSR/abo are archived in
#           03_abinit_optics_A2). NOT nscf_ibz_prev_WFK (same size, 11:55 UTC: the input of the last chunk).
#           No md5 of it exists anywhere (s6 md5 lists and the Pi archive checked 26 Nov): computed here on s6.
#   dest    /root/sulfa-nlo-archive/skdt/s6/runs/conv/nb22/SA_ClO4/03_abinit_optics_A2/nscf_ibzo_WFK, beside the A2
#           step's archived small outputs; md5 records MD5SUMS.wfk (Pi) and MD5SUMS.wfk.vm (s6) there. The existing
#           MD5SUMS / MD5SUMS.vm of that folder are not touched.
# Checks first: s6 file size and mtime as recorded above; Pi free space >= size + 20 GB.
# Default transfer: rsync --partial --append-verify (resumable: rerun the script after any break; 20 tries in a run).
# --streams N: N parallel ssh byte-range streams of 1-GiB segments written in place (each segment redone whole after a
# break; done markers in DEST/.ibz_wfk_segments/), for the 250-ms RTT path (r1 14 Nov: single stream ~1.3 MB/s, 16-32
# ranges ~12 MB/s; r3 16 Nov: 22.1 GB in 21.6 min with 16). Both: s6 md5 runs in the background during the transfer,
# then the Pi md5; equal -> the file is renamed into place with s6's mtime.
# Read-only on s6. Never deletes on s6. No R2.
# Last line COPY_IBZ_WFK_OK <md5> or COPY_IBZ_WFK_FAIL: reason (--dry-run: DRYRUN_IBZ_WFK ...).
# Test hook (tests/test_copy_ibz_wfk.sh): COPY_TEST_SRC=<local file> COPY_TEST_DEST=<dir> COPY_TEST_SIZE/MTIME replace
# s6 by a local shell.
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); REPO=$(cd "$HERE/../../.." && pwd)   # 3 levels deep (the original is 4)
DRY=0; STREAMS=0
while [ $# -gt 0 ]; do
  case "$1" in --dry-run) DRY=1 ;; --streams) STREAMS=$2; shift ;; *) echo "unknown option $1"; exit 1 ;; esac; shift
done
SRC=${COPY_TEST_SRC:-/data/runs/conv/nb6/SA_SO4/03_abinit_optics/nscf_ibzo_WFK}
DEST=${COPY_TEST_DEST:-/root/sulfa-nlo-archive/skdt3/s6/runs/conv/nb6/SA_SO4/03_abinit_optics_final}
SIZE=${COPY_TEST_SIZE:-69104479288}
MTIME=${COPY_TEST_MTIME:-2026-11-27T06:59:06}       # UTC (TZ=UTC stat on s6, 29 Nov); NOT nscf_ibz_prev_WFK (03:11:12)
NAME=$(basename "$SRC"); OUT=$DEST/$NAME; SEG=${COPY_TEST_SEG:-1073741824}
fail() { echo "COPY_IBZ_WFK_FAIL: $*"; exit 1; }
if [ -n "${COPY_TEST_SRC:-}" ]; then
  r() { bash -c "$*"; }; RSYNC_SRC=$SRC; RSH_OPT=()
else
  read -r -a SSH <<<"$("$REPO/tools/vm_rsync.sh" s6 ssh)" || fail "no ssh command for s6"
  HOST=${SSH[-1]}; unset 'SSH[-1]'
  r() { "${SSH[@]}" "$HOST" "$@"; }; RSYNC_SRC=$HOST:$SRC; RSH_OPT=(-e "${SSH[*]}")
fi
r true || fail "s6 not reachable (stopped? the lead restarts it: python3 tools/gcp_vm.py --slot s6 start --run-limit-h N --yes)"
if [ -z "${COPY_TEST_SRC:-}" ]; then   # VERIFY 26 Nov: without a hold the dead-man powers s6 off 30 min after the queue empties
  held=$(r "python3 -c 'import json, time; h = json.load(open(\"/data/queue/HOLD\")); print(\"held\" if h[\"until\"] > time.time() + 1800 else \"expiring\")' 2>/dev/null || echo not-held")
  echo "s6 queue hold: $held"
  nrun=$(r "sulfa-queue status | awk 'NR>1 && \$2==\"running\"' | wc -l"); echo "s6 running jobs: $nrun"
  [ $DRY = 1 ] || [ "$held" = held ] || [ "${nrun:-0}" -gt 0 ] || fail "no s6 hold and no running job: the dead-man may stop s6 during the copy"
fi
read -r rsz rmt <<<"$(r "TZ=UTC stat -c '%s %Y' $SRC")" || fail "stat $SRC on s6"
[ "$rsz" = "$SIZE" ] || fail "$SRC size $rsz != $SIZE"
[ "$(TZ=UTC date -d "@$rmt" +%FT%T)" = "$MTIME" ] || fail "$SRC mtime $(TZ=UTC date -d "@$rmt" +%FT%T) != $MTIME"
mkdir -p "$DEST" || fail "mkdir $DEST"
avail=$(df -B1 --output=avail "$DEST" | tail -1)
RD=$DEST/.ibz_wfk_rsync
have=0; [ -f "$RD/$NAME" ] && have=$(stat -c %s "$RD/$NAME"); [ -f "$OUT" ] && have=$(stat -c %s "$OUT")
[ "$STREAMS" -gt 0 ] && [ -f "$OUT.partial" ] && have=0      # sparse, full size: count the whole file
need=$((SIZE - have + 20000000000))
echo "source s6:$SRC $SIZE B, mtime $MTIME UTC; dest $OUT; Pi free $((avail / 1000000000)) GB, need $((need / 1000000000)) GB (incl. 20 GB margin)"
[ -n "${COPY_TEST_SRC:-}" ] || [ "$avail" -gt "$need" ] || fail "not enough space on the Pi"
if [ -f "$DEST/MD5SUMS.wfk" ] && [ -f "$OUT" ]; then
  echo "already copied: $(cat "$DEST/MD5SUMS.wfk")"; echo "COPY_IBZ_WFK_OK $(cut -d' ' -f1 "$DEST/MD5SUMS.wfk")"; exit 0
fi
if [ $DRY = 1 ]; then
  echo "mode: $([ "$STREAMS" -gt 0 ] && echo "$STREAMS streams of 1-GiB segments" || echo "rsync --partial --append-verify")"
  echo "estimate: 45.9 GB at 4.07 MB/s (25 Nov s6 -> Pi rsync, 20.03 GB in <= 82 min) = 3.1 h; at 2 MB/s (24 Nov) 6.4 h;"
  echo "          with 8-16 streams at the r1/r3 rates of 12-17 MB/s: 0.75-1.1 h; plus s6 md5 (in parallel) and the Pi md5 (~2-4 min)"
  echo "DRYRUN_IBZ_WFK nothing copied"; exit 0
fi
T=$(mktemp -d); trap 'rm -f "$T"/remote.md5 "$T"/remote.err; rmdir "$T"' EXIT
[ "$STREAMS" -gt 0 ] || mkdir -p "$RD" || fail "mkdir $RD"
t0=$(date +%s)
r "nice -n 10 md5sum $SRC" > "$T/remote.md5" 2> "$T/remote.err" &
MPID=$!
if [ "$STREAMS" -gt 0 ]; then
  # parallel byte ranges written in place into $OUT.partial (sparse, full size), one done marker per verified write
  SD=$DEST/.ibz_wfk_segments; mkdir -p "$SD"
  [ -f "$OUT.partial" ] || truncate -s "$SIZE" "$OUT.partial" || fail "truncate $OUT.partial"
  [ "$(stat -c %s "$OUT.partial")" = "$SIZE" ] || fail "$OUT.partial is not $SIZE B"
  NSEG=$(( (SIZE + SEG - 1) / SEG ))
  worker() {
    local w=$1 i off len try got
    for ((i = w; i < NSEG; i += STREAMS)); do
      [ -f "$SD/seg.$i.done" ] && continue
      off=$((i * SEG)); len=$SEG; [ $((off + len)) -gt "$SIZE" ] && len=$((SIZE - off))
      for try in 1 2 3 4 5; do
        r "dd if=$SRC bs=1M iflag=skip_bytes,count_bytes skip=$off count=$len status=none" \
          | dd of="$OUT.partial" bs=1M seek="$off" oflag=seek_bytes conv=notrunc iflag=fullblock 2> "$SD/seg.$i.err"
        local ps=("${PIPESTATUS[@]}")
        got=$(sed -n 's/^\([0-9]*\) bytes.*/\1/p' "$SD/seg.$i.err" | tail -1)
        if [ "${ps[0]}" = 0 ] && [ "${ps[1]}" = 0 ] && [ "$got" = "$len" ]; then echo "$off $len" > "$SD/seg.$i.done"; break; fi
        echo "  segment $i try $try failed (ssh ${ps[0]}, dd ${ps[1]}, $got of $len B); retry in 20 s"; sleep 20
      done
    done
  }
  for ((w = 0; w < STREAMS; w++)); do worker $w & done
  wait $(jobs -p | grep -vx "$MPID") 2>/dev/null
  nd=$(ls "$SD"/seg.*.done 2>/dev/null | wc -l)
  [ "$nd" = "$NSEG" ] || { wait $MPID; fail "$nd of $NSEG segments done: rerun the script (done segments are kept)"; }
else
  # rsync into a persistent staging folder beside the archive (the partial file survives a break for --append-verify)
  ok=0
  for i in $(seq 1 20); do
    rsync -a --partial --append-verify --timeout=600 "${RSH_OPT[@]}" "$RSYNC_SRC" "$RD/" 2>> "$RD/rsync.err" && { ok=1; break; }
    echo "  rsync attempt $i failed ($(tail -1 "$RD/rsync.err")); retry in 60 s"; sleep 60
  done
  [ $ok = 1 ] && [ -f "$RD/$NAME" ] || { wait $MPID; fail "rsync did not complete after 20 tries (partial kept in $RD: rerun)"; }
  mv "$RD/$NAME" "$OUT.partial" || fail "move into $DEST"
fi
t1=$(date +%s)
wait $MPID || fail "md5sum on s6 failed: $(cat "$T/remote.err")"
rm5=$(cut -d' ' -f1 "$T/remote.md5")
lm5=$(nice -n 10 md5sum "$OUT.partial" | cut -d' ' -f1)
[ ${#rm5} = 32 ] && [ "$rm5" = "$lm5" ] || fail "md5 Pi $lm5 != s6 $rm5 (nothing put in place; with --streams the done markers are kept, so a plain rerun repeats this: move $OUT.partial and $DEST/.ibz_wfk_segments aside, then rerun without --streams)"
touch -d "@$rmt" "$OUT.partial" && chmod 644 "$OUT.partial" && mv "$OUT.partial" "$OUT" || fail "rename into $OUT"
echo "$lm5  $NAME" > "$DEST/MD5SUMS.wfk"; echo "$rm5  $NAME" > "$DEST/MD5SUMS.wfk.vm"
[ "$STREAMS" -gt 0 ] && rm -f "$DEST/.ibz_wfk_segments"/seg.* && rmdir "$DEST/.ibz_wfk_segments"
rm -f "$RD/rsync.err"; rmdir "$RD" 2>/dev/null
dt=$((t1 - t0)); [ $dt -gt 0 ] || dt=1
echo "copied $SIZE B in $dt s ($((SIZE / dt / 1000000)) MB/s transfer); md5 Pi = s6 = $lm5; $OUT (mtime $MTIME UTC)"
echo "COPY_IBZ_WFK_OK $lm5"
