#!/usr/bin/env bash
# m1_chain.sh -- the M1 validation runs on msi, one after another (1 rank each; msi has 2 cores / 7 GiB), in the
# order cheapest first. A file $B/STOP ends the chain before the next case. Log: $B/chain.log.
set -u
B=/data/runs/validation/optic1083/m1
KDPC=/data/runs/validation/optic1083/KDP_c_nb160          # md5 122d285e/df57a115/6dffc212/44a4420a (= v1_final)
KDPA=/data/runs/validation/antiresonant_kdpa/ref_in        # md5 1db17455/be86e50e/07399e1a/15c0bbc2 (= v1_final)
CLO4=/data/runs/SA_ClO4_nbscan/03_abinit_optics            # md5 a75d12c0/23207222/7a6f6a05/32211a4c (= r1_c3rit_final)
H2PO4=$B/ref_SA_H2PO4                                      # md5 1b08abc2/f150d243/7333907e/6fcb9cff (= r3-final-20261115)
run() {
  [ -e $B/STOP ] && { echo "$(date -u +%FT%TZ) STOP file: chain ends before $1" >> $B/chain.log; exit 0; }
  echo "$(date -u +%FT%TZ) start $1 np $2" >> $B/chain.log
  bash $B/run_m1.sh "$1" "$2" "$3"
  echo "$(date -u +%FT%TZ) end $1 rc=$?" >> $B/chain.log
}
run a2_kdpa_nb160_T 1 $KDPA
run b2_kdpa_nb160_Fn 1 $KDPA
run b1_kdpc_nb240_Tn 1 $KDPC
run b1_kdpc_nb240_Fn 1 $KDPC
run a1_kdpc_nb440_T 1 $KDPC
run b3_kdpc_nb440_Fn_zxy 1 $KDPC
run d1_clo4_nbs253_Fn 1 $CLO4
run d2_h2po4_nbs253_Fn 1 $H2PO4
echo "$(date -u +%FT%TZ) chain done" >> $B/chain.log
