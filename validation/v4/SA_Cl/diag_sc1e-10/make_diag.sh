#!/bin/bash
# V4-SA_Cl diagnostic (26 Nov 2026): the five V4-C optic legs re-run with scissor = 1.0E-10 Ha, a numerical
# guard against ABINIT 10.0.3 linopt's unguarded 1/(e1-e2)**2 (m_optic_tools.F90:421). With exactly equal
# eigenvalues of two bands (bitwise tie inside a symmetry doublet: nscf_ibzo k9 bands 55/56, rnscfo k9 bands 357/358)
# the code computes (occ1-occ2)=0 times Inf = NaN, which fills every frequency. With sc > 0, e12 = e1-e2 -/+ sc is never
# 0; sc < tol8 so pmat_renorm leaves pmat untouched. Separate tree: the original V4 run/ and inputs/ are not modified
# (run/ holds symlinks to the original non-optic files; optic_* and cpu_model.log are NOT linked, so nothing is
# written through a link).
set -euo pipefail
S=/data/runs/v4/SA_Cl; T=/data/runs/v4/SA_Cl_sc1e-10
[ -e "$T" ] && { echo "exists: $T"; exit 2; }
mkdir -p "$T/inputs" "$T/run" "$T/jobs"
cp -p "$S"/inputs/* "$T/inputs/"
for f in "$T"/inputs/optic_*.in; do
  sed -i 's/^ scissor    = 0\.0000000000,$/ scissor    = 1.0E-10,/' "$f"
  grep -q '^ scissor    = 1.0E-10,$' "$f" || { echo "scissor edit failed: $f"; exit 3; }
done
(cd "$S/run" && for f in *; do case "$f" in optic_*|cpu_model.log) continue;; esac; ln -s "$S/run/$f" "$T/run/$f"; done)
/data/miniforge3/envs/py/bin/python -I - "$S" "$T" <<'PY'
import json, sys, os
S, T = sys.argv[1:]
legs = ["R", "A3ref", "A1ref", "A3prod_gsr", "A3prod_wfk"]
ids = []
for t in legs:
    j = json.load(open(f"/data/queue/V4-SA_Cl-optic_{t}/job.json"))
    j["job_id"] = jid = f"V4d-SA_Cl-sc10-optic_{t}"
    j["workdir"] = T; j["depends_on"] = []
    j["note"] = f"V4-SA_Cl diagnostic: optic_{t} with scissor 1.0E-10 Ha (NaN guard, linopt 1/(e1-e2)**2); else identical to V4-SA_Cl-optic_{t}"
    json.dump(j, open(f"{T}/jobs/{jid}.json", "w"), indent=1); ids.append(jid)
j = json.load(open("/data/queue/V4-SA_Cl-cmp/job.json"))
j["job_id"] = jid = "V4d-SA_Cl-sc10-cmp"; j["workdir"] = T; j["depends_on"] = ids
j["note"] = "V4-SA_Cl diagnostic: V4-C comparisons on the scissor 1.0E-10 Ha optic legs (same scripts and limits)"
json.dump(j, open(f"{T}/jobs/{jid}.json", "w"), indent=1); ids.append(jid)
print(" ".join(ids))
PY
diff <(cd "$S/inputs" && md5sum optic_*.in) <(cd "$T/inputs" && md5sum optic_*.in) >/dev/null && { echo "inputs unchanged?!"; exit 4; } || true
diff "$S/inputs/optic_R.in" "$T/inputs/optic_R.in" || true
echo "links: $(find "$T/run" -type l | wc -l), regular files in run: $(find "$T/run" -type f | wc -l)"
