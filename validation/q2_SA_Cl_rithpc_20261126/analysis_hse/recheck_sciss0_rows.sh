#!/bin/bash
# Re-make the committed SA_Cl sciss0 rows from the 30 Nov run (sciss0 + hse config) and compare them with summary.csv.
# Runs analysis_sciss0/make_rows_SA_Cl_sciss0.py unchanged except two paths (sed into a temporary copy): its output
# goes to the temp dir, and it reads this run's control output (results/stage5/SA_Cl/control_SA_ClO4_20261130) and
# the formal-pull parity JSON (results/stage5/SA_Cl/q2_parity_vs_s6.json, under the name it expects).
# Pass: every column equal to the committed row except git_commit (HEAD at run time). Ends with SCISS0_ROWS_SAME.
set -euo pipefail
REPO=/root/workspace/R012_sulfa-nlo; cd "$REPO"
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
cp results/stage5/SA_Cl/q2_parity_vs_s6.json "$T/q2_parity_sciss0.json"
sed -e "s#OUT = f\"{REPO}/results/stage5/SA_Cl/candidate_rows_sciss0.csv\"#OUT = \"$T/rows_sciss0.csv\"#" \
    -e "s#results/stage5/SA_Cl/control_SA_ClO4/eps_inf_lf_vs_ipa.json#results/stage5/SA_Cl/control_SA_ClO4_20261130/eps_inf_lf_vs_ipa.json#" \
    validation/q2_SA_Cl_rithpc_20261126/analysis_sciss0/make_rows_SA_Cl_sciss0.py > "$T/make_rows.py"
[ "$(diff validation/q2_SA_Cl_rithpc_20261126/analysis_sciss0/make_rows_SA_Cl_sciss0.py "$T/make_rows.py" | grep -c '^>')" = 2 ] \
  || { echo "STOP: the sed did not change exactly two lines"; exit 1; }
python3 -I "$T/make_rows.py" "$T" > /dev/null
python3 -I - "$T/rows_sciss0.csv" <<'PY'
import csv, sys
new = list(csv.reader(open(sys.argv[1], newline="")))
summ = list(csv.reader(open("results/summary.csv", newline="")))
hdr = summ[0]; gi = hdr.index("git_commit"); ok = True
for r in new[1:]:
    s = [x for x in summ[1:] if x[0] == r[0] and x[1] == r[1]]
    assert len(s) == 1
    d = [h for h, a, b in zip(hdr, r, s[0]) if a != b]
    ok &= d in ([], ["git_commit"])
    print(r[1], r[2], "| columns differing from summary.csv:", d)
print("SCISS0_ROWS_SAME" if ok else "SCISS0_ROWS_DIFFER")
PY
