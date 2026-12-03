#!/usr/bin/env bash
# analyse_kdpa.sh (on msi, in /data/runs/validation/antiresonant_kdpa/analysis): KDP_a_Fdd2 anti-resonant test ->
#   kdpa_compare.{txt,json} (compare_shg.py: the 5 mm2 components + the KDP tetragonal-frame d36_t and d14_t),
#   kdpa_spectrum_diffs.txt (nonlin2 .TRUE. vs nlinopt over the whole spectrum, spectrum_diff.py),
#   kdpa_factor_curves.txt (factor_curve.py, F/T vs photon energy, per component),
#   kdpa_tables.md (make_tables_kdpa.py, with KDP_c from kdpc_compare_all.json).
# Inputs: ../nb160_{T,F}, ../nb240_{T,F} (this test; 240 = band check, 16 Nov); prod/KDP_a_Fdd2 = results/stage3/KDP_a_Fdd2/production (rsync copy).
# d36_t = (d31 - d32)/2 and d14_t = (d15 - d24)/2: the exact mm2 relations of scripts/optic_analysis.py
# (kdp_tetragonal, readme_relations; R = rotation_to_reference_frame of systems/KDP_a_Fdd2/system_info.json).
set -eu
cd /data/runs/validation/antiresonant_kdpa/analysis
PY="/data/miniforge3/envs/py/bin/python -I"
C=(--comp "d15 (xxz)=113" --comp "d24 (yyz)=223" --comp "d31 (zxx)=311" --comp "d32 (zyy)=322" --comp "d33 (zzz)=333"
   --combo "d36_t=0.5*d31 (zxx),-0.5*d32 (zyy)" --combo "d14_t=0.5*d15 (xxz),-0.5*d24 (yyz)"
   --frame "KDP_a_Fdd2 calculation frame x || a, y || b, z || c of the Fdd2 cell (a_o, b_o along tetragonal [110], [-110]); d36_t, d14_t in the KDP tetragonal frame")
$PY compare_shg.py "${C[@]}" \
  "hse nlinopt 440=prod/KDP_a_Fdd2:optic_hse:nlin" \
  "hse nlinopt 160=../nb160_T:optic_kdpa_hse_nb160_T:nlin" \
  "hse nonlin2 T 160=../nb160_T:optic_kdpa_hse_nb160_T:nonlin2" \
  "hse nonlin2 F 160=../nb160_F:optic_kdpa_hse_nb160_F:nonlin2" \
  "hse nlinopt 240=../nb240_T:optic_kdpa_hse_nb240_T:nlin" \
  "hse nonlin2 T 240=../nb240_T:optic_kdpa_hse_nb240_T:nonlin2" \
  "hse nonlin2 F 240=../nb240_F:optic_kdpa_hse_nb240_F:nonlin2" \
  --ref "hse nlinopt 440" --json kdpa_compare.json > kdpa_compare.txt
: > kdpa_spectrum_diffs.txt
: > kdpa_factor_curves.txt
for nb in 160 240; do
  T=../nb${nb}_T; F=../nb${nb}_F
  for c in 0001_0001_0003 0002_0002_0003 0003_0001_0001 0003_0002_0002 0003_0003_0003; do
    if [ -e $T/optic_kdpa_hse_nb${nb}_T_$c-ChiSHGTotRe.out ]; then
      echo "== nb${nb}_T $c nonlin2 .TRUE. vs nlinopt" >> kdpa_spectrum_diffs.txt
      $PY spectrum_diff.py $T/optic_kdpa_hse_nb${nb}_T_$c-ChiSHGTotRe.out $T/optic_kdpa_hse_nb${nb}_T_$c-ChiTotRe.out >> kdpa_spectrum_diffs.txt
    fi
    if [ -e $F/optic_kdpa_hse_nb${nb}_F_$c-ChiSHGTotRe.out ]; then
      echo "== $c factor (R+AR)/R vs photon energy, $nb bands (nonlin2 .FALSE. / .TRUE.)" >> kdpa_factor_curves.txt
      $PY factor_curve.py $T/optic_kdpa_hse_nb${nb}_T_$c-ChiSHGTotRe.out $F/optic_kdpa_hse_nb${nb}_F_$c-ChiSHGTotRe.out >> kdpa_factor_curves.txt
    fi
  done
done
$PY make_tables_kdpa.py kdpa_compare.json kdpc_compare_all.json prod/KDP_a_Fdd2/optic_hse_analysis.json > kdpa_tables.md
