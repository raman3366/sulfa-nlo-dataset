#!/usr/bin/env python3
"""lin1550.py -- item 3.6 step C.1: principal n and Delta n (IPA, Re eps) at 1550 nm, which scripts/optic_analysis.py
does not report (its LAMBDA_N = 1064, 532, 546 nm).

Method: scripts/optic_analysis.py (HEAD f0726aba, with the NaN/Inf gate) is loaded unchanged as a module and its
analyse() is called with the module constant LAMBDA_N set to (1064, 532, 546, 1550) in this process only. Everything
else is the script's own code (NaN gate, route, linopt reader, linear interpolation on the omega grid, symmetry fill,
eigen-decomposition of the symmetric Re eps tensor, n = sqrt(principal eps), Delta n = n_max - n_min). Control: the
1064, 532, 546 nm and lowest-omega blocks must equal the run's own optic_analysis JSON (REF) exactly; a difference
is a STOP. Frame: calculation frame x || a, y || b, z = x cross y (Cc, point group m); principal values are
frame-independent.

usage (repo mirror root as cwd):
  python -I reports/item36_20261129/c/lin1550.py --run LABEL INPUT SYSTEM_INFO REF_JSON [--run ...] \
      --out-json J --out-txt T
"""
import argparse
import hashlib
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
OA_PATH = os.path.join(REPO, "scripts", "optic_analysis.py")
_spec = importlib.util.spec_from_file_location("optic_analysis", OA_PATH)
oa = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(oa)
oa.LAMBDA_N = (1064.0, 532.0, 546.0, 1550.0)


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", nargs=4, action="append", required=True, metavar=("LABEL", "INPUT", "SYSTEM_INFO", "REF"))
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--out-txt", required=True)
    A = ap.parse_args()
    out = dict(script="reports/item36_20261129/c/lin1550.py", optic_analysis=dict(path="scripts/optic_analysis.py",
                                                                                  md5=md5(OA_PATH)),
               lambda_n=list(oa.LAMBDA_N), hc_eV_nm=oa.HC_EV_NM,
               frame="calculation frame x || a, y || b, z = x cross y (Cc, point group m)", runs={})
    L = [f"Principal n and Delta n at 1550 nm (IPA), scripts/optic_analysis.py {md5(OA_PATH)[:8]} with LAMBDA_N "
         f"{oa.LAMBDA_N}; frame {out['frame']}"]
    for lab, inp, si, ref in A.run:
        res = oa.jsonable(oa.analyse(inp, system_info=si))
        R = json.load(open(ref))["results"][0]
        dev = 0.0
        for k in ("1064", "532", "546", "lowest_omega"):
            a, b = res["linear"]["at"][k], R["linear"]["at"][k]
            for q in ("n_principal", "principal_eps"):
                dev = max(dev, max(abs(x - y) for x, y in zip(a[q], b[q])))
            dev = max(dev, abs(a["delta_n"] - b["delta_n"]), max(abs(a["re_eps"][c] - b["re_eps"][c]) for c in a["re_eps"]))
        if dev != 0.0:
            sys.exit(f"[lin1550] STOP: {lab}: 1064/532/546/lowest-omega blocks differ from {ref} by {dev}")
        b = res["linear"]["at"]["1550"]
        out["runs"][lab] = dict(input=inp, input_md5=md5(inp), system_info=si, ref_json=ref, ref_json_md5=md5(ref),
                                control_max_abs_dev_vs_ref=dev, scissor_Ha=res["optic_parameters"]["scissor"],
                                nband_sum=res["optic_parameters"]["nband_sum"], nan_gate=res["nan_gate"]["status"],
                                at_1550=b)
        L.append(f"{lab}: {inp} (md5 {md5(inp)[:8]}, scissor {res['optic_parameters']['scissor']} Ha, nband_sum "
                 f"{res['optic_parameters']['nband_sum']}); control vs {ref} ({md5(ref)[:8]}): max dev {dev:.1e}")
        L.append(f"   1550 nm ({b['E_eV']:.5f} eV): Re eps " + " ".join(f"{k}={v:.5f}" for k, v in b["re_eps"].items()) +
                 f"; max Im eps_ii {b['im_eps_diag_max']:.1e}; principal n " +
                 " ".join(f"{x:.5f}" for x in b["n_principal"]) + f"; Delta n = {b['delta_n']:.5f}")
    json.dump(out, open(A.out_json, "w"), indent=1)
    open(A.out_txt, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
