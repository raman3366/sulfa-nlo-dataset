#!/usr/bin/env bash
# chain_kdpc.sh: KDP_c_midH, HSE scissor (production), ABINIT 10.0.3 optic, 1 MPI rank, runs one after another
#  n1:      nlinopt {xyz, zxy} + nonlin2 {xyz, zxy}, do_antiresonant = .TRUE.  (nonlin2 resonant-only vs nlinopt)
#  arF_zxy: nonlin2 {zxy} (d36), do_antiresonant = .FALSE.                      (resonant + anti-resonant)
#  arF_xyz: nonlin2 {xyz} (d14), do_antiresonant = .FALSE.
set -u
R=/data/runs/antiresonant/KDP_c_midH
for tag in n1 arF_zxy arF_xyz; do
  d=$R/$tag; mkdir -p $d; cd $d
  for f in ddk_xo_EVK.nc ddk_yo_EVK.nc ddk_zo_EVK.nc nscf_fullbzo_GSR.nc; do ln -sf ../ref_in/$f $f; done
  cp /data/runs/antiresonant/inputs/optic_hse_$tag.in .
  echo "$(date -u +%FT%TZ) start $tag" >> $R/chain.log
  bash /data/runs/antiresonant/tools/run_optic.sh abinit $d optic_hse_$tag.in
  echo "$(date -u +%FT%TZ) end $tag: $(tail -1 run_meta.txt)" >> $R/chain.log
done
