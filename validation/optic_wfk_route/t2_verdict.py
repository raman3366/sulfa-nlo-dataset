#!/usr/bin/env python3
"""D2 test T2: one verdict table from the cmp_routes.py JSON files and starspread.py outputs in CMP_DIR.

usage: python t2_verdict.py CMP_DIR      (writes CMP_DIR/T2_VERDICT.json and prints the table; env py)

Limits (approved by Anantha 14 Nov; his 15 Nov choice option (b): reference and routes all on ngfft 96, the 1e-10 Ha
eigenvalue limit kept): the optic checks of cmp_routes.py (linear <= 1e-6 max|y|, SHG total/inter/intra <= 1e-5 max|y|,
n and Delta n |d| < 1e-5, d_ij relative < 1e-4, powder <d^2> relative < 1e-4) and eigenvalues of bands <= nband_sum 440
<= 1e-10 Ha after matching k with k+G. Route verdicts (RESULT.md): A1, A2, A4 = optic vs R PASS and EVK eigenvalues vs R
<= 1e-10 Ha; A3 (linear only) = optic_A3_lin vs R_lin PASS. R_evk vs R is the 1WF-vs-EVK sanity check (identical in T1).
Additional criterion, EVK level (16 Nov; reported beside the route verdict, which stays as decided): the optic legs
here run optic 10.0.3 on its resonant route, while the salts' production optic is 10.8.3 with do_antiresonant .FALSE.
((R+AR)/2), so the optic comparison speaks for the 10.0.3 route only. What every optic version reads is the EVK
content, so A1, A2 and A4 also get an EVK-level verdict: matrix elements within the T0 criterion 1e-6 (relative; h1
element by element where the k lists are identical, A2 vs R; gauge-invariant block norms over degenerate groups after
k matching, A1/A4 vs R; single precision gives ~3e-8) and eigenvalues within 1e-10 Ha. Reported, not part of any
verdict: the within-star eigenvalue spreads and the diagnostic optic pairs.
Scope: a PASS validates A1-A4 against the DFPT chain on a commensurate 96^3 grid for KDP_a only (T2_RUNBOOK_s3.md §5).
"""
import glob
import json
import os
import re
import sys

EIG = 1e-10
EVK_REL = 1e-6      # T0 criterion for the EVK matrix elements (RESULT.md, T0)
d = sys.argv[1]


def load(name):
    p = os.path.join(d, name)
    return json.load(open(p)) if os.path.exists(p) else None


def optic(name):
    j = load(name)
    if j is None:
        return {"file": name, "verdict": "MISSING"}
    return {"file": name, "verdict": j["verdict"], "missing": j.get("missing"),
            "checks": {k: [v["value"], v["limit"], v["pass_"]] for k, v in j["checks"].items()}}


def evk(name):
    j = load(name)
    if j is None:
        return {"file": name, "verdict": "MISSING"}
    e = j.get("eig_max_abs_diff_nbs")
    out = {"file": name, "eig_max_abs_diff_nbs_Ha": e, "verdict": "PASS" if e is not None and e <= EIG else "FAIL"}
    for k in ("h1_rel_nbs", "blocknorm_rel_nbs", "k_match_residual", "k_points_differing_by_G", "nk_ref", "nk_test"):
        if k in j:
            out[k] = j[k]
    if j.get("nk_ref") != j.get("nk_test"):
        out["verdict"] = "FAIL"
    return out


def evk_level(e):
    """EVK-level criterion: matrix elements (h1_rel_nbs if the k lists are identical, else blocknorm_rel_nbs)
    <= EVK_REL and eigenvalues <= EIG"""
    if e is None:
        return None
    m = "h1_rel_nbs" if "h1_rel_nbs" in e else ("blocknorm_rel_nbs" if "blocknorm_rel_nbs" in e else None)
    v = e.get(m) if m else None
    ok = v is not None and v <= EVK_REL and e.get("verdict") == "PASS"
    return {"metric": m, "value": v, "limit": EVK_REL, "eig_max_abs_diff_nbs_Ha": e.get("eig_max_abs_diff_nbs_Ha"),
            "eig_limit_Ha": EIG, "verdict": "PASS" if ok else ("MISSING" if e.get("verdict") == "MISSING" else "FAIL")}


routes = {
    "A1 wfk_optics_fullbz (IBZ WFK)": (optic("optic_A1_vs_R.json"), evk("evk_A1_vs_R.json")),
    "A2 wfk_ddk (full-BZ WFK)": (optic("optic_A2_vs_R.json"), evk("evk_A2_vs_R.json")),
    "A3 wfk_ddk (IBZ WFK), linear": (optic("optic_A3_lin_vs_R_lin.json"), None),
    "A4 wfk_fullbz + DFPT DDK": (optic("optic_A4_vs_R.json"), evk("evk_A4_vs_R.json")),
    "R_evk (EVK instead of 1WF)": (optic("optic_R_evk_vs_R.json"), None),
}
diag = [optic(n) for n in ("optic_A1_vs_A4.json", "optic_A4_vs_A3_lin.json", "optic_A1_vs_A3_lin.json")]
diag.append(evk("evk_A1_vs_A4.json"))
spread = {}
for f in sorted(glob.glob(os.path.join(d, "starspread_*.txt"))):
    m = re.search(r"within a star \(bands <= \d+\) ([0-9.eE+-]+) Ha", open(f).read())
    spread[os.path.basename(f)] = float(m.group(1)) if m else None
res = {"routes": {}, "diagnostics": diag, "starspread_Ha": spread, "eig_limit_Ha": EIG, "evk_rel_limit": EVK_REL}
for r, (o, e) in routes.items():
    v = "PASS" if o["verdict"] == "PASS" and (e is None or e["verdict"] == "PASS") else "FAIL"
    res["routes"][r] = {"verdict": v, "optic": o, "evk": e, "evk_level": evk_level(e)}
res["T2_verdict"] = {r: x["verdict"] for r, x in res["routes"].items()}
res["T2_evk_level"] = {r: x["evk_level"]["verdict"] for r, x in res["routes"].items() if x["evk_level"]}
res["scope"] = ("A PASS validates the routes against the DFPT chain on a commensurate 96^3 grid for KDP_a only, with "
                "optic 10.0.3 (resonant route) for the optic legs; the EVK-level verdict is the part that carries to "
                "other optic versions. Using the routes for the salts needs a commensurate ngfft in production (a "
                "protocol change for Anantha) or T1's default-grid evidence; A3 for SA_Cl/SA_SO4 still needs the "
                "centrosymmetric check RESULT.md names (T0b section: the size of the kptopt-2 grid artifact there).")
json.dump(res, open(os.path.join(d, "T2_VERDICT.json"), "w"), indent=1, default=float)

print("D2 T2 verdict (limits of 14 Nov, option (b) of 15 Nov; eigenvalues <= 1e-10 Ha, bands <= 440)")
for r, x in res["routes"].items():
    o, e = x["optic"], x["evk"]
    worst = ""
    if "checks" in o:
        k, (val, lim, ok) = max(o["checks"].items(), key=lambda kv: kv[1][0] / kv[1][1])
        worst = f"worst optic check {k} {val:.2e} (limit {lim:.0e})"
    ev = f"; eig {e['eig_max_abs_diff_nbs_Ha']:.2e} Ha" if e and e.get("eig_max_abs_diff_nbs_Ha") is not None else ""
    print(f"  {x['verdict']:5s} {r}: optic {o['verdict']} {worst}{ev}")
print(f"EVK level, additional criterion (what any optic version reads; matrix elements <= {EVK_REL:.0e} relative, "
      f"T0 criterion; eigenvalues <= {EIG:.0e} Ha)")
for r, x in res["routes"].items():
    L = x["evk_level"]
    if L:
        val = "-" if L["value"] is None else f"{L['value']:.2e}"
        eig = L["eig_max_abs_diff_nbs_Ha"]
        print(f"  {L['verdict']:5s} {r}: {L['metric']} {val}; eig {'-' if eig is None else f'{eig:.2e}'} Ha")
for x in diag:
    extra = f" eig {x['eig_max_abs_diff_nbs_Ha']:.2e} Ha, h1 {x.get('h1_rel_nbs', float('nan')):.2e}" \
        if "eig_max_abs_diff_nbs_Ha" in x and x["eig_max_abs_diff_nbs_Ha"] is not None else ""
    print(f"  diag  {x['file']}: {x['verdict']}{extra}")
for k, v in spread.items():
    print(f"  spread {k}: {v if v is None else f'{v:.2e}'} Ha")
print("Scope: " + res["scope"])
