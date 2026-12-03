#!/bin/bash
# stage_a/make_a_inputs.sh : writes stage_a/nb22/SA_ClO4/, the SA_ClO4 inputs at nband 2228 for option A
# (reports/PLAN_A_2026-11-17.md, Revision 1). Runs on the Pi from the repository root with the sulfa venv; writes no
# file outside stage_a/nb22/ (make_inputs.py --root) and never touches systems/SA_ClO4/ (the 1116-band production record).
# It replays the two recorded commands of systems/SA_ClO4/system_info.json "history" (as scripts/make_conv_series.py
# does): the initial run, then the latest --from-relaxed run (13 Nov), with only these changes:
#   --root stage_a/nb22                     tag folder: vm/submit_system.py --tag nb22 --systems-root <repo>/stage_a/nb22
#                                           -> job ids SA_ClO4@nb22-<step>, work copy /data/runs/conv/nb22/SA_ClO4/
#   --nband-factor 22 (was 11)              nband = round_up4(22 x 92) + nbdbuf = 2024 + 204 = 2228 (the plan's A)
#   --optic-nband-sum-scan 1012,1518        optional optic steps for A8 (the 1012 -> 2024 doubling and the 1518 point)
# Kept from the 13 Nov command: --scissor-ha 0.0439566 (US recipe; A8's 10.8.3 inputs set their own scissors later),
# --nscf-nstep 3 (the validated chunked-NSCF rule, validation/nscf_chunk/RESULT.md, 7.2e-14 Ha).
# make_conv_series.py is not used: it drops --nscf-nstep and its nb<F> scan points (224 ... 1288) are not A's.
# Check after writing (17 Nov 2026): gs.abi equals systems/SA_ClO4/03_abinit_optics/gs.abi apart from the generation
# comment, so the archived r1 gso_WFK / gso_DEN (STAGING_MANIFEST.tsv) are this GS; NSCF/DDK inputs differ only in
# nband 1116 -> 2228, nbdbuf 104 -> 204 and their comment line (stage_a/make_a_jobs.py checks both).
# Existing output is never regenerated without --force: new inputs carry a new date, so their md5s change.
set -euo pipefail
cd "$(dirname "$0")/.."
PY=${PY:-/root/.venvs/sulfa/bin/python3}
OUT=stage_a/nb22
if [ -e "$OUT/SA_ClO4" ] && [ "${1:-}" != --force ]; then
  echo "STOP: $OUT/SA_ClO4 exists (pass --force only when no SA_ClO4@nb22 job is queued or running)" >&2; exit 1
fi
PS="--pseudo-dir /root/sulfa-nlo-archive/pseudo/sssp --nc-dir /root/sulfa-nlo-archive/pseudo/dojo_nc_pbe_standard"
$PY scripts/make_inputs.py structures/raw/2238404.cif --name SA_ClO4 $PS --root $OUT
$PY scripts/make_inputs.py results/stage1/SA_ClO4/relax_fixedcell.out --name SA_ClO4 --from-relaxed --hse-kmesh 1 1 1 \
    $PS --nband-factor 22 --scissor-ha 0.0439566 --nscf-nstep 3 --optic-nband-sum-scan 1012,1518 --root $OUT
