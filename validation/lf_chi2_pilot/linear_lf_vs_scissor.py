#!/usr/bin/env python3
"""Linear analogue of the step-0 scissor question (PLAN.md 6.5 design, DESIGN.md section 4): how much does the
local-field factor of eps change when the gap is opened by the scissor?

R1(scissor) = (Re eps_IPA(w->0) - 1) / (eps_DFPT - 1), per diagonal component in the calculation frame, at scissor 0
and at the HSE scissor, from files already in the repo (no new run):
- eps_DFPT: results/summary.csv rows <sys>,eps_inf_DFPT_xx_yy_zz_xz_{sciss0,hse} (ABINIT 10.0.3 DFPT, PBE, nband nocc,
  dfpt_sciss 0 or the HSE scissor);
- eps_IPA: results/stage3/<sys>/production/optic_{pbe,hse}_analysis.json, results[0].linear.at.lowest_omega.re_eps
  (ABINIT 10.0.3 optic linopt, 0.008163 eV, nband_sum 1012, scissor 0 / HSE).
usage: python3 -I linear_lf_vs_scissor.py [REPO_ROOT]   (prints JSON)
"""
import csv
import json
import sys
from pathlib import Path

ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
SYSTEMS = ["SA_H2PO4", "SA_ClO4"]


def dfpt_rows():
    out = {}
    with open(ROOT / "results" / "summary.csv", newline="", encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            for tag in ("sciss0", "hse"):
                if r.get("system", r.get("System")) in SYSTEMS and r["quantity"] == f"eps_inf_DFPT_xx_yy_zz_xz_{tag}":
                    v = [float(x) for x in r["value"].split("/")]
                    out[(r.get("system", r.get("System")), tag)] = {"xx": v[0], "yy": v[1], "zz": v[2], "xz": v[3],
                                               "level": r["level_of_theory"][:160]}
    return out


def main():
    dft = dfpt_rows()
    res = {}
    for s in SYSTEMS:
        res[s] = {}
        for tag, root in (("sciss0", "optic_pbe"), ("hse", "optic_hse")):
            j = json.load(open(ROOT / "results" / "stage3" / s / "production" / f"{root}_analysis.json"))["results"][0]
            ipa = j["linear"]["at"]["lowest_omega"]["re_eps"]
            d = dft[(s, tag)]
            res[s][tag] = {"optic_scissor_Ha": j["optic_parameters"]["scissor"],
                           "nband_sum": j["optic_parameters"]["nband_sum"],
                           "R1": {c: (ipa[c] - 1.0) / (d[c] - 1.0) for c in ("xx", "yy", "zz")},
                           "eps_IPA": {c: ipa[c] for c in ("xx", "yy", "zz")},
                           "eps_DFPT": {c: d[c] for c in ("xx", "yy", "zz")}, "dfpt_level": d["level"]}
        res[s]["R1_hse_over_R1_sciss0_minus_1"] = {c: res[s]["hse"]["R1"][c] / res[s]["sciss0"]["R1"][c] - 1.0
                                                   for c in ("xx", "yy", "zz")}
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
