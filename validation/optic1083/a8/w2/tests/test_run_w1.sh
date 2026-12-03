#!/usr/bin/env bash
# Pi test of stage_a8w2_msi.sh (--local) + run_a8w2_msi.sh on the archived WAVE-1 roots, before wave 2 exists.
# The run must reproduce the wave-1 records (validation/optic1083/a8/w1/, results/stage3/SA_ClO4/a8_ar1083/) from the
# same raw files: merge maps byte-identical, check_rerun.py JSONs equal (plan + consistency items; hseUS archive items
# are not run by the wave-2 script), static_root.json equal, optic_analysis.py f0726aba results equal to the 564aafe4
# JSONs except 'dir' and the new 'nan_gate' record, and scan_doubling 1012:2024 equal to the wave-1 steps. The 1518 point
# is synthetic (midpoint of the wave-1 1012 and 2024 JSONs, nband_sum 1518), so trend_1518.py must say INSIDE; step 8
# (a9_rows.py) must refuse rows (no pbe/±300 meV roots here) without stopping the run.
# Interpreters: /root/.venvs/sulfa/bin/python (numpy + spglib) for the analysis; /root/aitf-venv/bin/python (h5py; another
# project's venv, read-only, as NAN_GATE.md's tests) for the gate with --require-nc and check_rerun.py. Light: seconds.
#   bash validation/optic1083/a8/w2/tests/test_run_w1.sh SCRATCH_DIR
set -uo pipefail
REPO=$(cd "$(dirname "$0")/../../../../.." && pwd)
SP=${1:?scratch dir}
W2=$REPO/validation/optic1083/a8/w2
W=$(mktemp -d "$SP/w1test.XXXX")
ROOTS="optic_hse_nbs2024 optic_hse_nbs1012 optic_hseUS_nbs1012"
echo "== stage (--local $W)"
bash "$W2/stage_a8w2_msi.sh" --local "$W" --roots "$ROOTS" --raw-md5 MD5SUMS.w1 > "$W.stage.out" 2>&1
tail -3 "$W.stage.out"; tail -1 "$W.stage.out" | grep -qx STAGE_A8W2_OK || { echo "TEST_RUN_W1 FAIL (stage)"; exit 1; }
mkdir -p "$W/synth"
/usr/bin/python3 -I - "$REPO" "$W/synth/optic_hse_nbs1518_analysis.json" <<'EOF'
import copy, json, sys
repo, out = sys.argv[1:3]
sys.path.insert(0, f"{repo}/validation/optic1083/a8/w2/tests")
from test_trend_1518 import blend, res, J1012, J2024
a, b = json.load(open(J1012)), json.load(open(J2024))
d = blend(a, b, 0.5); r = res(d)
r["optic_parameters"] = copy.deepcopy(res(b)["optic_parameters"]); r["optic_parameters"]["nband_sum"] = 1518
json.dump(d, open(out, "w"))
EOF
echo "== run"
W=$W PY=/root/.venvs/sulfa/bin/python PY_H5=/root/aitf-venv/bin/python A8W2_ROOTS="$ROOTS" A8W2_RAW_MD5=MD5SUMS.w1 \
  J1518=$W/synth/optic_hse_nbs1518_analysis.json bash "$W2/run_a8w2_msi.sh" > "$W/run.out" 2>&1
rc=$?; tail -4 "$W/run.out"; echo "run exit $rc"; [ $rc = 0 ] || { echo "TEST_RUN_W1 FAIL (run)"; exit 1; }
echo "== compare with the wave-1 records"
/usr/bin/python3 -I - "$REPO" "$W" "$ROOTS" <<'EOF'
import filecmp, glob, json, os, sys
repo, W, roots = sys.argv[1], sys.argv[2], sys.argv[3].split()
D = "results/stage3/SA_ClO4/a8_ar1083"
bad = []
NUM = [0, 0.0]          # floats equal only within 1e-12 relative (or 1e-14 absolute), and the largest relative gap
def res(p):
    r = json.load(open(p))["results"]; return r[0] if isinstance(r, list) else r
def diff(a, b, path="", skip=()):
    if isinstance(a, dict) and isinstance(b, dict):
        out = []
        for k in sorted(set(a) | set(b)):
            if k in skip: continue
            if k not in a or k not in b: out.append(f"{path}/{k} only in one"); continue
            out += diff(a[k], b[k], f"{path}/{k}", skip)
        return out
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b): return [f"{path} length {len(a)} != {len(b)}"]
        return sum((diff(x, y, f"{path}[{i}]", skip) for i, (x, y) in enumerate(zip(a, b))), [])
    if isinstance(a, float) and isinstance(b, float):      # Pi aarch64 numpy vs msi x86: last-ulp differences
        ok = abs(a - b) <= max(1e-12 * max(abs(a), abs(b)), 1e-14)
        if ok and a != b:
            NUM[0] += 1
            if max(abs(a), abs(b)) > 1e-10:
                NUM[1] = max(NUM[1], abs(a - b) / max(abs(a), abs(b)))
        return [] if ok else [f"{path}: {a!r} != {b!r}"]
    return [] if a == b else [f"{path}: {a!r} != {b!r}"]
for r in roots:
    if not filecmp.cmp(f"{W}/{D}/MERGE_MAP_{r}.tsv", f"{repo}/{D}/MERGE_MAP_{r}.tsv", shallow=False):
        bad.append(f"MERGE_MAP_{r}.tsv differs")
    d = diff(res(f"{W}/{D}/{r}_analysis.json"), res(f"{repo}/{D}/{r}_analysis.json"), skip=("dir", "nan_gate"))
    bad += [f"{r}_analysis.json {x}" for x in d]
    g = res(f"{W}/{D}/{r}_analysis.json").get("nan_gate", {})
    if g.get("status") != "PASS": bad.append(f"{r}: nan_gate {g}")
    print(f"{r}: analysis JSON = wave-1 record except dir/nan_gate: {not d}; nan_gate {g.get('status')} "
          f"{g.get('n_checked')} checked")
keys = ("input_log", "static_RAR_minus_2R", "static_omega_trend_info", "chitot_text_vs_nc_full", "ok_consistency")
n = 0
for p in sorted(glob.glob(f"{W}/out/checks/rerun_*.json")):
    q = f"{repo}/validation/optic1083/a8/w1/checks/{os.path.basename(p)}"
    a, b = json.load(open(p)), json.load(open(q))
    d = sum((diff(a[k], b[k], k) for k in keys), [])
    bad += [f"{os.path.basename(p)} {x}" for x in d]; n += 1
print(f"check_rerun JSONs compared: {n} (keys {', '.join(keys)})")
a = json.load(open(f"{W}/out/static_root.json")); b = json.load(open(f"{repo}/validation/optic1083/a8/w1/static_root.json"))
d = diff(a, b); bad += [f"static_root {x}" for x in d]; print(f"static_root.json = wave 1: {not d}")
a = json.load(open(f"{W}/out/scan_SA_ClO4_a8w2_steps.json")); b = json.load(open(f"{repo}/validation/optic1083/a8/w1/scan_SA_ClO4_a8_steps.json"))
sa = [s for s in a["steps"] if (s["a"], s["b"]) == (1012, 2024)][0]; sb = [s for s in b["steps"] if (s["a"], s["b"]) == (1012, 2024)][0]
d = diff(sa, sb); bad += [f"scan 1012:2024 {x}" for x in d]
print(f"scan_doubling 1012 -> 2024 = wave 1: {not d}; 1064 nm {100 * sa['points']['1064']['rel_change']:+.2f} %")
t = json.load(open(f"{W}/out/trend_1518.json"))
if not (t["trigger"]["inside"] and t["all_quantities"]["inside"]): bad.append("synthetic midpoint not INSIDE")
print(f"trend_1518 (synthetic midpoint): trigger inside {t['trigger']['inside']}, all inside {t['all_quantities']['inside']}")
print(f"floats equal within tolerance but not bitwise: {NUM[0]} (largest relative gap of values above 1e-10: {NUM[1]:.1e}; the rest are ~1e-16 fit residuals; tolerance 1e-12 "
      f"relative or 1e-14 absolute: aarch64 Pi numpy vs the x86 msi numpy of the wave-1 records)")
rt = open(f"{W}/out/run.txt").read()
if "8. NO CANDIDATE ROWS: STOP a9_rows: missing" not in rt or not os.path.exists(f"{W}/out/DONE"):
    bad.append("step 8 (no wave-2 JSONs here) should refuse rows without stopping the run")
print("step 8 without wave-2 roots: rows refused, run DONE: " + str("NO CANDIDATE ROWS" in rt and os.path.exists(f"{W}/out/DONE")))
print("TEST_RUN_W1 " + ("PASS" if not bad else "FAIL\n  " + "\n  ".join(bad[:30])))
EOF
echo "work copy: $W"
