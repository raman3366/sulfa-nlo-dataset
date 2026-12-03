#!/usr/bin/env bash
# Local test of copy_ibz_wfk.sh through its test hook (s4 replaced by a local shell; a 40-MiB random file instead of the
# 45.9-GB WFK): rsync mode, rsync resume from a partial, --streams mode with 3-MiB segments, --streams resume with some
# segments already done, a corrupted 'done' segment caught by the final md5, and the 'already copied' path.
#   bash validation/optic1083/a8/w2/tests/test_copy_ibz_wfk.sh SCRATCH_DIR
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); C=$HERE/../copy_ibz_wfk.sh
SP=${1:?scratch dir}; B=$(mktemp -d "$SP/copytest.XXXX")
mkdir -p "$B/src"; head -c 41943040 /dev/urandom > "$B/src/nscf_ibzo_WFK"; touch -d '2026-11-19 13:21:41 UTC' "$B/src/nscf_ibzo_WFK"
M=$(md5sum < "$B/src/nscf_ibzo_WFK" | cut -d' ' -f1); SZ=$(stat -c %s "$B/src/nscf_ibzo_WFK")
export COPY_TEST_SRC=$B/src/nscf_ibzo_WFK COPY_TEST_SIZE=$SZ COPY_TEST_MTIME=2026-11-19T13:21:41 COPY_TEST_SEG=3145728
pass=0; failn=0
check() { if eval "$2"; then echo "ok   $1"; pass=$((pass + 1)); else echo "FAIL $1"; failn=$((failn + 1)); fi; }
# 1 rsync mode
COPY_TEST_DEST=$B/d1 bash "$C" > "$B/1.out" 2>&1
check "rsync: OK line + md5" "tail -1 $B/1.out | grep -qx 'COPY_IBZ_WFK_OK $M' && [ \"\$(md5sum < $B/d1/nscf_ibzo_WFK | cut -d' ' -f1)\" = $M ]"
check "rsync: mtime kept, records written, staging removed" "[ \"\$(TZ=UTC stat -c %y $B/d1/nscf_ibzo_WFK | cut -c1-19)\" = '2026-11-19 13:21:41' ] && grep -q $M $B/d1/MD5SUMS.wfk && grep -q $M $B/d1/MD5SUMS.wfk.vm && [ ! -e $B/d1/.ibz_wfk_rsync ]"
# 2 'already copied'
COPY_TEST_DEST=$B/d1 bash "$C" > "$B/2.out" 2>&1
check "already copied: OK without a transfer" "grep -q 'already copied' $B/2.out && tail -1 $B/2.out | grep -qx 'COPY_IBZ_WFK_OK $M'"
# 3 rsync resume from a partial (first 17 MiB in the staging folder)
mkdir -p "$B/d3/.ibz_wfk_rsync"; head -c 17825792 "$B/src/nscf_ibzo_WFK" > "$B/d3/.ibz_wfk_rsync/nscf_ibzo_WFK"
COPY_TEST_DEST=$B/d3 bash "$C" > "$B/3.out" 2>&1
check "rsync resume (--append-verify) from a 17-MiB partial" "tail -1 $B/3.out | grep -qx 'COPY_IBZ_WFK_OK $M'"
# 4 streams
COPY_TEST_DEST=$B/d4 bash "$C" --streams 4 > "$B/4.out" 2>&1
check "streams 4 x 3-MiB segments: OK + md5, markers removed" "tail -1 $B/4.out | grep -qx 'COPY_IBZ_WFK_OK $M' && [ ! -e $B/d4/.ibz_wfk_segments ] && [ \"\$(md5sum < $B/d4/nscf_ibzo_WFK | cut -d' ' -f1)\" = $M ]"
# 5 streams resume: segments 0-5 already written and marked done; the rest fetched
mkdir -p "$B/d5/.ibz_wfk_segments"; truncate -s "$SZ" "$B/d5/nscf_ibzo_WFK.partial"
for i in 0 1 2 3 4 5; do dd if="$B/src/nscf_ibzo_WFK" of="$B/d5/nscf_ibzo_WFK.partial" bs=3145728 skip=$i seek=$i count=1 conv=notrunc status=none; echo x > "$B/d5/.ibz_wfk_segments/seg.$i.done"; done
COPY_TEST_DEST=$B/d5 bash "$C" --streams 3 > "$B/5.out" 2>&1
check "streams resume with 6 of 14 segments done" "tail -1 $B/5.out | grep -qx 'COPY_IBZ_WFK_OK $M'"
# 6 a segment marked done but wrong (zeros) -> final md5 FAIL, nothing renamed into place
mkdir -p "$B/d6/.ibz_wfk_segments"; truncate -s "$SZ" "$B/d6/nscf_ibzo_WFK.partial"; echo x > "$B/d6/.ibz_wfk_segments/seg.2.done"
COPY_TEST_DEST=$B/d6 bash "$C" --streams 3 > "$B/6.out" 2>&1
check "corrupt done segment: md5 FAIL, no final file" "tail -1 $B/6.out | grep -q '^COPY_IBZ_WFK_FAIL: md5 Pi' && [ ! -e $B/d6/nscf_ibzo_WFK ]"
# 7 wrong size / mtime on the source -> FAIL before any copy
COPY_TEST_DEST=$B/d7 COPY_TEST_SIZE=123 bash "$C" > "$B/7.out" 2>&1
check "size mismatch refused" "tail -1 $B/7.out | grep -q 'COPY_IBZ_WFK_FAIL: .* size' && [ ! -e $B/d7/nscf_ibzo_WFK ]"
COPY_TEST_DEST=$B/d8 COPY_TEST_MTIME=2026-11-19T11:55:26 bash "$C" > "$B/8.out" 2>&1
check "mtime mismatch refused (the _prev_WFK time)" "tail -1 $B/8.out | grep -q 'COPY_IBZ_WFK_FAIL: .* mtime'"
echo "TEST_COPY_IBZ_WFK $([ $failn = 0 ] && echo PASS || echo FAIL) ($pass passed, $failn failed; $B)"
