#!/bin/bash
# Run scripts/dfpt_eps_lf.py (unchanged, 313ea5b5 = HEAD) on msi (py env) on the repo mirror ~/sulfa-nlo for the
# SA_ClO4 control + SA_SO4 sciss0 + SA_SO4 hse, from the Pi (repository root). Adapted from ../analysis_sciss0/run_lf_msi.sh
# (1 Dec) with the hse inputs added, as ../../q2_SA_Cl_rithpc_20261126/analysis_hse/run_lf_msi.sh added SA_Cl's (30 Nov).
#   bash run_lf_msi.sh          sync the inputs to the mirror (md5 checked), run, copy the outputs to the Pi:
#                               results/stage5/SA_SO4/eps_inf_lf_vs_ipa.{json,txt} and the control output to
#                               results/stage5/SA_SO4/control_SA_ClO4_20261202/ (the sciss0 run's control output stays in
#                               control_SA_ClO4/); then restore the mirror's results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.{json,txt}
#                               (the script rewrites them) from the Pi.
#   bash run_lf_msi.sh --check  the same run, outputs to a temp dir, cmp against the Pi files (reproduction check).
# The script itself stops unless the control reproduces its committed Delta n (0.14690 / 0.12807, config control_delta_n).
set -euo pipefail
REPO=/root/workspace/R012_sulfa-nlo; MIR='~/sulfa-nlo'; PY=/data/miniforge3/envs/py/bin/python
CFG=results/stage5/dfpt_eps_lf_config_SA_SO4_20261201.json
CTL=results/stage5/SA_SO4/control_SA_ClO4_20261202
cd "$REPO"
git diff --quiet HEAD -- scripts/dfpt_eps_lf.py results/stage5/SA_ClO4/ results/stage5/SA_SO4/control_SA_ClO4/ \
  results/stage3/SA_ClO4/production/optic_pbe_analysis.json results/stage3/SA_ClO4/production_ar1083/optic_hse_analysis.json \
  results/stage3/SA_SO4/msi_reruns_ar1083/optic_pbe_analysis.json results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_analysis.json \
  results/stage5/SA_SO4/anaddb_eps_sciss0_anaddb.nc results/stage5/SA_SO4/eps_sciss0_DDB \
  || { echo "STOP: the Pi's script / control inputs / sciss0 inputs / IPA references differ from HEAD"; exit 1; }
IN="$CFG scripts/dfpt_eps_lf.py results/stage5/SA_SO4/emacro_cart.txt results/stage5/SA_SO4/anaddb_eps_sciss0_anaddb.nc
  results/stage5/SA_SO4/eps_sciss0_DDB results/stage5/SA_SO4/anaddb_eps_hse_anaddb.nc results/stage5/SA_SO4/eps_hse_DDB
  results/stage5/SA_ClO4/emacro_cart.txt results/stage5/SA_ClO4/anaddb_eps_sciss0_anaddb.nc results/stage5/SA_ClO4/eps_sciss0_DDB
  results/stage5/SA_ClO4/anaddb_eps_hse_anaddb.nc results/stage5/SA_ClO4/eps_hse_DDB
  results/stage3/SA_ClO4/production/optic_pbe_analysis.json results/stage3/SA_ClO4/production_ar1083/optic_hse_analysis.json
  results/stage3/SA_SO4/msi_reruns_ar1083/optic_pbe_analysis.json results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_analysis.json"
rsync -a --checksum --relative $IN msi:$MIR/
[ "$(ssh -o BatchMode=yes msi "cd $MIR && md5sum $(echo $IN)")" = "$(md5sum $IN)" ] || { echo "STOP: mirror inputs differ from the Pi"; exit 1; }
echo "mirror inputs md5 = Pi ($(echo $IN | wc -w) files)"
ssh -o BatchMode=yes msi "cd $MIR && $PY -I scripts/dfpt_eps_lf.py --config $CFG --root ." > /dev/null
if [ "${1:-}" = --check ]; then O=$(mktemp -d); C=$O/control; trap 'rm -rf "$O"' EXIT; else O=results/stage5/SA_SO4; C=$CTL; fi
mkdir -p "$C"
scp -q -o BatchMode=yes msi:$MIR/results/stage5/SA_SO4/eps_inf_lf_vs_ipa.json msi:$MIR/results/stage5/SA_SO4/eps_inf_lf_vs_ipa.txt "$O/"
scp -q -o BatchMode=yes msi:$MIR/results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.json msi:$MIR/results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.txt "$C/"
git diff --quiet HEAD -- results/stage5/SA_ClO4/ || { echo "STOP: the Pi's results/stage5/SA_ClO4 differs from HEAD"; exit 1; }
rsync -a --checksum results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.json results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.txt msi:$MIR/results/stage5/SA_ClO4/
[ "$(ssh -o BatchMode=yes msi "cd $MIR && md5sum results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.json results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.txt")" = \
  "$(md5sum results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.json results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.txt)" ] && echo "mirror SA_ClO4 restored (md5 = Pi)"
cmp results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.txt "$C/eps_inf_lf_vs_ipa.txt" && echo "control txt byte-identical to results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.txt"
python3 -I - results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.json "$C/eps_inf_lf_vs_ipa.json" <<'PY'
import json, sys
a, b = (json.load(open(p)) for p in sys.argv[1:3])
d = sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))
assert set(d) <= {"config", "note"}, d
print("control json = committed SA_ClO4 json except", d)
PY
if [ "${1:-}" = --check ]; then
  for f in eps_inf_lf_vs_ipa.json eps_inf_lf_vs_ipa.txt; do cmp "$O/$f" results/stage5/SA_SO4/$f && echo "rerun $f = results/stage5/SA_SO4/$f"; done
  for f in eps_inf_lf_vs_ipa.json eps_inf_lf_vs_ipa.txt; do cmp "$C/$f" $CTL/$f && echo "rerun control $f = $CTL/$f"; done
fi
echo RUN_LF_MSI_OK
