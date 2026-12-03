#!/usr/bin/env bash
# chain2_kdpc.sh: KDP_c_midH, HSE scissor, ABINIT 10.0.3 optic, 1 MPI rank, one run after another (piserver budget)
# waits for n1 (nlinopt + nonlin2 AR=T at nband_sum 440) to finish, then:
#  nb160_T / nb240_T: nlinopt {xyz,zxy} + nonlin2 {xyz,zxy} do_antiresonant=.TRUE.,  nband_sum 160 / 240
#  nb160_F / nb240_F: nonlin2 {xyz,zxy} do_antiresonant=.FALSE., nband_sum 160 / 240
#  arF_zxy:           nonlin2 {zxy} (d36) do_antiresonant=.FALSE., nband_sum 440 (production)
# a file STOP in $R stops the chain before the next run
set -u
R=/data/runs/antiresonant/KDP_c_midH
until grep -q '^status:' $R/n1/run_meta.txt 2>/dev/null; do sleep 60; done
echo "$(date -u +%FT%TZ) chain2: n1 finished: $(grep '^status:' $R/n1/run_meta.txt)" >> $R/chain.log
for tag in nb160_T nb160_F nb240_T nb240_F arF_zxy; do
  [ -e $R/STOP ] && { echo "$(date -u +%FT%TZ) chain2: STOP file, not starting $tag" >> $R/chain.log; exit 0; }
  d=$R/$tag; mkdir -p $d; cd $d
  for f in ddk_xo_EVK.nc ddk_yo_EVK.nc ddk_zo_EVK.nc nscf_fullbzo_GSR.nc; do ln -sf ../ref_in/$f $f; done
  cp /data/runs/antiresonant/inputs/optic_hse_$tag.in .
  echo "$(date -u +%FT%TZ) chain2: start $tag" >> $R/chain.log
  bash /data/runs/antiresonant/tools/run_optic.sh abinit $d optic_hse_$tag.in
  echo "$(date -u +%FT%TZ) chain2: end $tag: $(grep '^status:' run_meta.txt)" >> $R/chain.log
done
