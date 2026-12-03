#!/bin/bash
# s2_insert.sh -- on the Pi, by the lead; placement S2 of README.md section 3 (only if B5 chunks were submitted to
# piserver BEFORE the ARM check + IPA chain, so FIFO would run every queued B5 chunk first).
#   bash s2_insert.sh insert JOB[,JOB...] [--yes]   for each still-queued B5 job: record its depends_on in
#        STATE=/root/sulfa-nlo-archive/logs/ipa_s2_insert_state.tsv, then repoint it to (its deps + LFC2-KDPa1-ipa_check)
#        with queue_submit.py repoint (atomic job.json rewrite + sulfa-queue validate). Dry run without --yes.
#        Name every B5 job that could become ready before the IPA chain ends: with the current build (c02..c16 all
#        depend on b5h_epscheck) that is every queued chunk; with chained chunks (cNN on c(N-1)) the next one only.
#   bash s2_insert.sh guard                        every 10 min: if any ARMCHK-T1A1-* / LFC2-KDPa1-ipa_* job is failed,
#        timeout, cancelled or interrupted, or shows 'blocked:' (ipa_gs fails at its first command on a HOLD placement), restore every recorded B5 job
#        to its recorded depends_on (so B5 never stalls behind a dead IPA chain) and exit; exit quietly once
#        LFC2-KDPa1-ipa_check is done. Run it in tmux; log /root/sulfa-nlo-archive/logs/ipa_s2_guard.log.
#   bash s2_insert.sh restore                      restore the recorded deps now (lead's manual undo).
set -uo pipefail
STATE=/root/sulfa-nlo-archive/logs/ipa_s2_insert_state.tsv
LOG=/root/sulfa-nlo-archive/logs/ipa_s2_guard.log
QP='PATH=/data/runs/b5_gamma/tools/bin:$PATH'
SUB=/data/runs/b5_gamma/tools/queue_submit.py
LAST=LFC2-KDPa1-ipa_check
pis() { ssh -o BatchMode=yes -o ConnectTimeout=20 piserver "$@"; }
log() { echo "$(date -u +%FT%TZ) $*" | tee -a "$LOG"; }
restore() {
  [ -s "$STATE" ] || { log "restore: no recorded jobs"; return 0; }
  while IFS=$'\t' read -r j deps; do
    st=$(pis "python3 -c \"import json; print(json.load(open('/data/queue/$j/status.json'))['state'])\"") || st=unknown
    if [ "$st" = queued ]; then
      pis "$QP python3 $SUB repoint $j $deps --yes" | tee -a "$LOG"
    else
      log "restore: $j is $st, left as it is"
    fi
  done < "$STATE"
  mv "$STATE" "$STATE.restored.$(date -u +%Y%m%dT%H%M%SZ)"
}
case "${1:-}" in
  insert)
    [ -n "${2:-}" ] || { echo "usage: s2_insert.sh insert JOB[,JOB...] [--yes]"; exit 2; }
    [ -e "$STATE" ] && { echo "$STATE exists: restore or remove it first"; exit 2; }
    pis "test -d /data/queue/$LAST" || { echo "$LAST is not in piserver's queue: submit the IPA jobs first"; exit 2; }
    tmp=$(mktemp)
    for j in ${2//,/ }; do
      line=$(pis "python3 -c \"import json; s=json.load(open('/data/queue/$j/status.json')); d=json.load(open('/data/queue/$j/job.json'))['depends_on']; print(s['state'], ','.join(d))\"") \
        || { echo "cannot read $j"; rm -f "$tmp"; exit 1; }
      st=${line%% *}; deps=${line#* }
      [ "$st" = queued ] || { echo "$j is $st, not queued: nothing changed"; rm -f "$tmp"; exit 1; }
      case ",$deps," in *",$LAST,"*) echo "$j already depends on $LAST"; rm -f "$tmp"; exit 1 ;; esac
      printf '%s\t%s\n' "$j" "$deps" >> "$tmp"
      echo "$j: depends_on [$deps] -> [$deps${deps:+,}$LAST]"
    done
    if [ "${3:-}" != --yes ]; then echo "dry run: add --yes"; rm -f "$tmp"; exit 0; fi
    mkdir -p "$(dirname "$STATE")"; mv "$tmp" "$STATE"
    while IFS=$'\t' read -r j deps; do
      pis "$QP python3 $SUB repoint $j $deps${deps:+,}$LAST --yes" | tee -a "$LOG"
    done < "$STATE"
    log "insert: recorded $(wc -l < "$STATE") jobs in $STATE; start 'bash $0 guard' in tmux now" ;;
  guard)
    log "guard started"
    while true; do
      s=$(pis "$QP sulfa-queue status") || { log "status failed (piserver down?); retry in 10 min"; sleep 600; continue; }
      bad=$(echo "$s" | awk '$1 ~ /^(ARMCHK-T1A1-|LFC2-KDPa1-ipa_)/ && ($2 ~ /^(failed|timeout|cancelled|interrupted)$/ || $0 ~ /blocked: /) {print $1 ":" $2}')
      if [ -n "$bad" ]; then log "IPA side stopped ($bad): restoring the B5 jobs"; restore; exit 0; fi
      if echo "$s" | awk -v j=$LAST '$1 == j && $2 == "done" {f=1} END {exit !f}'; then
        log "$LAST done: nothing to restore"; mv "$STATE" "$STATE.done.$(date -u +%Y%m%dT%H%M%SZ)" 2>/dev/null; exit 0
      fi
      sleep 600
    done ;;
  restore) restore ;;
  *) sed -n '2,16p' "$0"; exit 2 ;;
esac
