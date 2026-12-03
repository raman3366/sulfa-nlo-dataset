#!/usr/bin/env bash
# P5: ABINIT 10.8.3 ARM64 optic validation on piserver (same checks as validation/optic1083/RESULT.md on msi). <= 3 ranks.
# lane 1: KDP_c nb160 T (1 rank); lane 2: KDP_c nb160 Fn (1 rank); lane 3: AlP T, then AlP F (1 rank);
# after lanes 2 and 3: AlP F on 2 ranks (beside lane 1 -> 3 ranks at most).
V=/data/runs/validation/optic1083_arm64; R=$V/run_one.sh; L=$V/run_all.log
log(){ echo "$(date -u +%FT%TZ) $*" >> $L; }
log "start; free -m: $(free -m | awk "/Mem:/{print \"avail \" \$7 \" MB\"}")"
( cd $V/KDP_c_nb160 && md5sum -c inputs.md5 > inputs_md5_check.txt 2>&1 ) || { log "KDP_c input md5 check FAILED"; exit 3; }
log "KDP_c inputs md5 ok"
( $R 1 $V/KDP_c_nb160 v1083_T.in; log "KDP_c v1083_T rc=$?" ) &
p1=$!
sleep 20
( $R 1 $V/KDP_c_nb160 v1083_Fn.in; log "KDP_c v1083_Fn rc=$?" ) &
p2=$!
( $R 1 $V/AlP_k6/v1083_T_nb38 v1083_T_nb38.in; log "AlP T rc=$?"; $R 1 $V/AlP_k6/v1083_F_nb38 v1083_F_nb38.in; log "AlP F rc=$?" ) &
p3=$!
wait $p2 $p3
$R 2 $V/AlP_k6/v1083_F_nb38_np2 v1083_F_nb38.in; log "AlP F np2 rc=$?"
wait $p1
log "all done; throttled $(vcgencmd get_throttled); kernel voltage lines $(journalctl -k -b --no-pager 2>/dev/null | grep -ci voltage)"
