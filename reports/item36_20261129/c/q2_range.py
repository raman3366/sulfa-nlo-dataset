#!/usr/bin/env python3
"""q2_range.py -- item 3.6 step C.1 (information only): go/no-go Q2 orientation range of the apparent Delta n of SA_NO3
at 546 nm, with the functions of the go/no-go table builder scripts/gonogo_table.py (98fe3535) imported unchanged:
apparent_dn_range() (plate cut normal to each principal axis, Fibonacci-sampled range over plate normals, optic-axis
angle) and orientation_range_verdict() (owner decision Q2, 29 Nov 2026: pass if the measured 0.112 lies within
+-30 % of the span of attainable apparent values, smallest to largest principal-index difference). The measured value,
the wavelength and the tolerance are parsed by gonogo_table.constants() / decisions() from PLAN.md 6.6, HANDOVER.md
and reports/decisions/2026-11-29_DECISIONS.md, as the table builder does.

Input per run: Re eps at 546 nm of its optic_analysis.py JSON (IPA; calculation frame x || a, y || b, z = x cross y,
Cc, point group m). Control as in gonogo_table.build(): the principal indices recomputed from Re eps must equal the
JSON's n_principal and the n2-axis cut its delta_n (1e-9), and the production span must equal the go/no-go table's
(GONOGO_TABLE.md: 0.01572-0.20372, to 5 decimals).

usage (repo mirror root as cwd): python -I reports/item36_20261129/c/q2_range.py --run LABEL JSON [--run ...] --out-json J --out-txt T
"""
import argparse
import hashlib
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
GT_PATH = os.path.join(REPO, "scripts", "gonogo_table.py")
_spec = importlib.util.spec_from_file_location("gonogo_table", GT_PATH)
gt = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gt)
PROD_SPAN_TABLE = (0.01572, 0.20372)     # reports/gonogo/GONOGO_TABLE.md (production, 546 nm), checked below


def md5(p):
    return hashlib.md5(open(os.path.join(REPO, p), "rb").read()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", nargs=2, action="append", required=True, metavar=("LABEL", "JSON"))
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--out-txt", required=True)
    A = ap.parse_args()
    C = gt.constants(REPO)
    D = gt.decisions(REPO)
    nm, meas, tol = C["san_dn_nm"], C["san_dn_ref"], D["q2_tol_pct"]
    out = dict(script="reports/item36_20261129/c/q2_range.py", gonogo_table=dict(path="scripts/gonogo_table.py",
                                                                                md5=md5("scripts/gonogo_table.py")),
               measured=meas, wavelength_nm=nm, tol_pct=tol, src=[C["src_san_dn"], D["src"] + " Go/no-go Q2"],
               frame="calculation frame x || a, y || b, z = x cross y (Cc, point group m)", status="information only",
               runs={})
    L = [f"Q2 orientation range of the apparent Delta n at {nm} nm (information only); measured {meas} (PLAN 6.6), "
         f"rule: within +-{tol:g} % of the span (decision Q2, {D['src']}); gonogo_table.py {md5('scripts/gonogo_table.py')[:8]}; "
         f"frame {out['frame']}"]
    for lab, js in A.run:
        r = json.load(open(os.path.join(REPO, js)))["results"][0]
        at = r["linear"]["at"][nm]
        e = at["re_eps"]
        eps = [[e["xx"], e["xy"], e["xz"]], [e["xy"], e["yy"], e["yz"]], [e["xz"], e["yz"], e["zz"]]]
        R = gt.apparent_dn_range(eps)
        if max(abs(x - y) for x, y in zip(R["n"], sorted(at["n_principal"]))) > 1e-9 or \
                abs(R["cuts"]["normal || n2 axis: n3 - n1"] - at["delta_n"]) > 1e-9:
            sys.exit(f"[q2_range] STOP: principal indices recomputed from Re eps differ from {js}")
        V = gt.orientation_range_verdict(meas, R["span"], tol)
        rec = dict(json=js, md5=md5(js), n=R["n"], cuts=R["cuts"], span=list(R["span"]), sampled=list(R["sampled"]),
                   n_dirs=R["n_dirs"], Vz_deg=R["Vz_deg"], optic_axis_dn=R["optic_axis_dn"],
                   axes_columns=[[round(float(R["axes"][i, j]), 4) for i in range(3)] for j in range(3)],
                   window=list(V["window"]), ok=V["ok"], inside_span=V["inside_span"], band=list(V["band"]), ok_alt=V["ok_alt"])
        if lab.lower().startswith("prod"):
            rec["span_equals_gonogo_table"] = (round(R["span"][0], 5), round(R["span"][1], 5)) == PROD_SPAN_TABLE
            if not rec["span_equals_gonogo_table"]:
                sys.exit(f"[q2_range] STOP: production span {R['span']} differs from GONOGO_TABLE.md {PROD_SPAN_TABLE}")
        out["runs"][lab] = rec
        L.append(f"{lab}: {js} ({md5(js)[:8]}); n1 n2 n3 = {' '.join(f'{x:.5f}' for x in R['n'])}; cuts " +
                 ", ".join(f"{k} {v:.5f}" for k, v in R["cuts"].items()) +
                 f"; span {R['span'][0]:.5f}-{R['span'][1]:.5f} (sampled {R['sampled'][0]:.5f}-{R['sampled'][1]:.5f}); "
                 f"window [{V['window'][0]:.4f}, {V['window'][1]:.4f}]: {meas} {'inside' if V['ok'] else 'OUTSIDE'} "
                 f"({'PASS' if V['ok'] else 'FAIL'}, information only); inside the span itself {V['inside_span']}; "
                 f"V_z {R['Vz_deg']:.2f} deg" +
                 (f"; = GONOGO_TABLE span {PROD_SPAN_TABLE}" if "span_equals_gonogo_table" in rec else ""))
    json.dump(out, open(A.out_json, "w"), indent=1)
    open(A.out_txt, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
