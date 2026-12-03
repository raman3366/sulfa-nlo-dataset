#!/usr/bin/env bash
# chain3r_kdpc.sh: chain3_kdpc.sh restarted after the piserver power loss of 15 Nov 2026 (~16:50 IST; up 16:55 IST).
# Same runs, same run_optic.sh, 1 MPI rank; continues from the run that was cut off (optic_expedge_nb160_F, its partial
# folder kept as optic_expedge_nb160_F.powerloss_20261115). n1 had already finished, so there is no wait. Log lines keep
# the "chain3:" label (with "(chain3r)") so that watchers of chain.log still match.
set -u
R=/data/runs/antiresonant/KDP_c_midH
for stem in optic_expedge_nb160_F \
            optic_hse_nb240_T optic_hse_nb240_F optic_hse_arF_zxy optic_expedge_nb240_T optic_expedge_nb240_F; do
  [ -e $R/STOP ] && { echo "$(date -u +%FT%TZ) chain3: STOP file, not starting $stem (chain3r)" >> $R/chain.log; exit 0; }
  d=$R/$stem; mkdir -p $d; cd $d
  for f in ddk_xo_EVK.nc ddk_yo_EVK.nc ddk_zo_EVK.nc nscf_fullbzo_GSR.nc; do ln -sf ../ref_in/$f $f; done
  cp /data/runs/antiresonant/inputs/$stem.in .
  echo "$(date -u +%FT%TZ) chain3: start $stem (chain3r)" >> $R/chain.log
  bash /data/runs/antiresonant/tools/run_optic.sh abinit $d $stem.in
  echo "$(date -u +%FT%TZ) chain3: end $stem: $(grep "^status:" run_meta.txt) (chain3r)" >> $R/chain.log
done
