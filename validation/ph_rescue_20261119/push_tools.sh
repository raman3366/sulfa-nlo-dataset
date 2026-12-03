#!/bin/bash
# push_tools.sh TARGET   (TARGET = msi, or a gcp_vm.py slot such as s7)
# Copy the rescue tools (stage_rescue.sh, check_fresh.py, assemble_collect.py, verify_collect.py, inputs/, refs/)
# to TARGET:/data/runs/ph_rescue_20261119/tools/ and the job files jobs_TARGET/ to .../jobs/, and compare md5 on
# both sides. Run from the Pi, by the lead. Nothing is submitted.
set -euo pipefail
TARGET=$1
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
DEST=/data/runs/ph_rescue_20261119/tools
FILES=(stage_rescue.sh check_fresh.py assemble_collect.py verify_collect.py)
if [ "$TARGET" = msi ]; then
  SSH=(ssh -o BatchMode=yes); HOST=msi; RSH="ssh -o BatchMode=yes"
else
  read -r -a SSH <<<"$(cd "$REPO/tools" && python3 -c "
import sys, gcp_vm as g
st = g.load(sys.argv[1]); print(' '.join(g.ssh_base(sys.argv[1], st['ip'])))" "$TARGET")"
  HOST=${SSH[-1]}; unset 'SSH[-1]'; RSH="${SSH[*]}"
fi
"${SSH[@]}" "$HOST" "mkdir -p $DEST"
cd "$HERE"
rsync -a -e "$RSH" "${FILES[@]}" inputs refs "$HOST:$DEST/"
LIST=$( { printf '%s\n' "${FILES[@]}"; find inputs refs -type f | LC_ALL=C sort; } )
LOCAL=$(echo "$LIST" | xargs -d '\n' md5sum)
REMOTE=$(echo "$LIST" | "${SSH[@]}" "$HOST" "cd $DEST && xargs -d '\n' md5sum")
if [ "$LOCAL" = "$REMOTE" ]; then echo "MD5 MATCH $(echo "$LIST" | wc -l) files on $TARGET:$DEST"; else
  echo "MD5 MISMATCH"; diff <(echo "$LOCAL") <(echo "$REMOTE") | head; exit 3; fi
if [ -d "jobs_$TARGET" ]; then
  JD=/data/runs/ph_rescue_20261119/jobs
  "${SSH[@]}" "$HOST" "mkdir -p $JD"
  rsync -a -e "$RSH" "jobs_$TARGET/" "$HOST:$JD/"
  (cd "jobs_$TARGET" && md5sum -c --quiet MD5SUMS) && "${SSH[@]}" "$HOST" "cd $JD && md5sum -c --quiet MD5SUMS" \
    && echo "jobs_$TARGET -> $TARGET:$JD md5 OK ($(grep -c . "jobs_$TARGET/ORDER.txt") jobs, order in ORDER.txt)"
fi
