#!/bin/bash
# Re-make the committed SA_SO4 sciss0 rows from the 2 Dec run (sciss0 + hse config and outputs) and compare them with
# summary.csv (as ../../q2_SA_Cl_rithpc_20261126/analysis_hse/recheck_sciss0_rows.sh did for SA_Cl). Runs the committed
# ../analysis_sciss0/make_rows_SA_SO4_sciss0.py (= HEAD) with --test into a temp dir, unchanged except one path (sed into a
# temporary copy): it reads this run's control output results/stage5/SA_SO4/control_SA_ClO4_20261202 instead of the
# 1 Dec one in control_SA_ClO4/. The script reads only cases[0] (= sciss0) of the JSON and the config.
# Pass: both rows equal the committed rows in every column except git_commit (HEAD at run time). Ends with SCISS0_ROWS_SAME.
set -euo pipefail
REPO=/root/workspace/R012_sulfa-nlo; cd "$REPO"
G=validation/q2_SA_SO4_rithpc_20261129/analysis_sciss0/make_rows_SA_SO4_sciss0.py
git diff --quiet HEAD -- "$G" || { echo "STOP: $G differs from HEAD"; exit 1; }
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
sed -e 's#ctl = json.load(open(f"{REPO}/{R5}/control_SA_ClO4/eps_inf_lf_vs_ipa.json"))#ctl = json.load(open(f"{REPO}/{R5}/control_SA_ClO4_20261202/eps_inf_lf_vs_ipa.json"))#' \
    "$G" > "$T/make_rows.py"
[ "$(diff "$G" "$T/make_rows.py" | grep -c '^>')" = 1 ] || { echo "STOP: the sed did not change exactly one line"; exit 1; }
python3 -I "$T/make_rows.py" --test "$T/rows_sciss0.csv" | head -1
python3 -I - "$T/rows_sciss0.csv" <<'PY'
import csv, sys
new = list(csv.reader(open(sys.argv[1], newline="")))
summ = list(csv.reader(open("results/summary.csv", newline="")))
hdr = summ[0]; assert new[0] == hdr; ok = len(new) == 3
for r in new[1:]:
    s = [x for x in summ[1:] if x[0] == r[0] and x[1] == r[1]]
    assert len(s) == 1
    d = [h for h, a, b in zip(hdr, r, s[0]) if a != b]
    ok &= d in ([], ["git_commit"])
    print(r[1], r[2], "| summary.csv line", summ.index(s[0]) + 1, "| columns differing from summary.csv:", d)
print("SCISS0_ROWS_SAME" if ok else "SCISS0_ROWS_DIFFER")
PY
