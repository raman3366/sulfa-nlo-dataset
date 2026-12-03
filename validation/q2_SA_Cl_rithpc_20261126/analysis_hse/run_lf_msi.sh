#!/bin/bash
# Step 4 of the hse analysis (30 Nov 2026): run scripts/dfpt_eps_lf.py on msi (py env) on the repo mirror
# ~/sulfa-nlo for the SA_ClO4 control + SA_Cl sciss0 + hse, from the Pi (repository root).
#   bash run_lf_msi.sh          sync the inputs to the mirror, run, copy the outputs to the Pi:
#                               results/stage5/SA_Cl/eps_inf_lf_vs_ipa.{json,txt} and the control output to
#                               results/stage5/SA_Cl/control_SA_ClO4_20261130/; then restore the mirror's
#                               results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.{json,txt} (the script rewrites them) from the Pi.
#   bash run_lf_msi.sh --check  the same run, outputs to a temp dir, cmp against the Pi files (reproduction check).
# The script itself stops unless the control reproduces its committed Delta n (0.14690 / 0.12807, config control_delta_n).
set -euo pipefail
REPO=/root/workspace/R012_sulfa-nlo; MIR='~/sulfa-nlo'; PY=/data/miniforge3/envs/py/bin/python
CFG=results/stage5/dfpt_eps_lf_config_SA_Cl_20261129.json
cd "$REPO"
rsync -a --checksum --relative "$CFG" scripts/dfpt_eps_lf.py results/stage5/SA_Cl/emacro_cart.txt \
  results/stage5/SA_Cl/anaddb_eps_sciss0_anaddb.nc results/stage5/SA_Cl/eps_sciss0_DDB \
  results/stage5/SA_Cl/anaddb_eps_hse_anaddb.nc results/stage5/SA_Cl/eps_hse_DDB \
  results/stage5/SA_ClO4/emacro_cart.txt results/stage5/SA_ClO4/anaddb_eps_sciss0_anaddb.nc results/stage5/SA_ClO4/eps_sciss0_DDB \
  results/stage5/SA_ClO4/anaddb_eps_hse_anaddb.nc results/stage5/SA_ClO4/eps_hse_DDB \
  results/stage3/SA_ClO4/production/optic_pbe_analysis.json results/stage3/SA_ClO4/production_ar1083/optic_hse_analysis.json \
  results/stage3/SA_Cl/msi_reruns_ar1083/optic_pbe_analysis.json results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_analysis.json \
  msi:$MIR/
ssh -o BatchMode=yes msi "cd $MIR && $PY -I scripts/dfpt_eps_lf.py --config $CFG --root ." > /dev/null
if [ "${1:-}" = --check ]; then O=$(mktemp -d); C=$O/control; trap 'rm -rf "$O"' EXIT; else O=results/stage5/SA_Cl; C=$O/control_SA_ClO4_20261130; fi
mkdir -p "$C"
scp -q -o BatchMode=yes msi:$MIR/results/stage5/SA_Cl/eps_inf_lf_vs_ipa.json msi:$MIR/results/stage5/SA_Cl/eps_inf_lf_vs_ipa.txt "$O/"
scp -q -o BatchMode=yes msi:$MIR/results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.json msi:$MIR/results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.txt "$C/"
git diff --quiet HEAD -- results/stage5/SA_ClO4/ || { echo "STOP: the Pi's results/stage5/SA_ClO4 differs from HEAD"; exit 1; }
rsync -a --checksum results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.json results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.txt msi:$MIR/results/stage5/SA_ClO4/
[ "$(ssh -o BatchMode=yes msi "cd $MIR && md5sum results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.json results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.txt")" = \
  "$(md5sum results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.json results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.txt)" ] && echo "mirror SA_ClO4 restored (md5 = Pi)"
cmp results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.txt "$C/eps_inf_lf_vs_ipa.txt" && echo "control txt byte-identical to results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.txt"
if [ "${1:-}" = --check ]; then
  for f in eps_inf_lf_vs_ipa.json eps_inf_lf_vs_ipa.txt; do cmp "$O/$f" results/stage5/SA_Cl/$f && echo "rerun $f = results/stage5/SA_Cl/$f"; done
  for f in eps_inf_lf_vs_ipa.json eps_inf_lf_vs_ipa.txt; do cmp "$C/$f" results/stage5/SA_Cl/control_SA_ClO4_20261130/$f && echo "rerun control $f = results/stage5/SA_Cl/control_SA_ClO4_20261130/$f"; done
fi
echo RUN_LF_MSI_OK
