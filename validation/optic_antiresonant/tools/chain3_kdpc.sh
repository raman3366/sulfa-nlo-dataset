#!/usr/bin/env bash
# chain3_kdpc.sh: KDP_c_midH, ABINIT 10.0.3 optic, 1 MPI rank, one run after another (piserver budget: 1 rank)
# waits for n1 (nlinopt + nonlin2 AR=T at nband_sum 440, HSE scissor) to finish, then runs the input stems below
# (inputs in /data/runs/antiresonant/inputs/<stem>.in, each in KDP_c_midH/<stem>/):
#  optic_hse_nbN_T:      nlinopt {xyz,zxy} + nonlin2 {xyz,zxy}, do_antiresonant=.TRUE.,  nband_sum N, HSE scissor
#  optic_hse_nbN_F:      nonlin2 {xyz,zxy}, do_antiresonant=.FALSE., nband_sum N, HSE scissor 0.0669227 Ha
#  optic_expedge_nbN_*:  the same at the experimental-edge scissor 0.0495013 Ha (KDP_c 7.12 eV)
#  optic_hse_arF_zxy:    nonlin2 {zxy} (d36), do_antiresonant=.FALSE., nband_sum 440 (production)
# a file STOP in KDP_c_midH/ stops the chain before the next run
set -u
R=/data/runs/antiresonant/KDP_c_midH
until grep -q '^status:' $R/n1/run_meta.txt 2>/dev/null; do sleep 60; done
echo "$(date -u +%FT%TZ) chain3: n1 finished: $(grep '^status:' $R/n1/run_meta.txt)" >> $R/chain.log
for stem in optic_hse_nb160_T optic_hse_nb160_F optic_expedge_nb160_T optic_expedge_nb160_F \
            optic_hse_nb240_T optic_hse_nb240_F optic_hse_arF_zxy optic_expedge_nb240_T optic_expedge_nb240_F; do
  [ -e $R/STOP ] && { echo "$(date -u +%FT%TZ) chain3: STOP file, not starting $stem" >> $R/chain.log; exit 0; }
  d=$R/$stem; mkdir -p $d; cd $d
  for f in ddk_xo_EVK.nc ddk_yo_EVK.nc ddk_zo_EVK.nc nscf_fullbzo_GSR.nc; do ln -sf ../ref_in/$f $f; done
  cp /data/runs/antiresonant/inputs/$stem.in .
  echo "$(date -u +%FT%TZ) chain3: start $stem" >> $R/chain.log
  bash /data/runs/antiresonant/tools/run_optic.sh abinit $d $stem.in
  echo "$(date -u +%FT%TZ) chain3: end $stem: $(grep '^status:' run_meta.txt)" >> $R/chain.log
done
