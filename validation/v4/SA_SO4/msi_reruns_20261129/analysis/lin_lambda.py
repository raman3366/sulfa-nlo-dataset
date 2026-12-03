#!/usr/bin/env python3
"""Linear n / Delta n of one optic root at extra wavelengths (1550 nm), with scripts/optic_analysis.py's own code.

optic_analysis.py (f0726aba) reports n at LAMBDA_N = 1064, 532, 546 nm and at the lowest omega. The SA_Cl V4 plan
(V4_PLAN_DRAFT_2026-11-17 §5 check 5; track B task) also asks for 1550 nm. This helper loads optic_analysis.py from its
path (md5 checked), sets its module constant LAMBDA_N to (1064, 532, 546, 1550) and calls its analyse() with the same
arguments as the run of record, so the NaN gate, the readers, the symmetry fill and the principal-axis code are the
script's own. Nothing else is changed. The output JSON holds the linear block only, plus the md5 of the script.

usage: python3 lin_lambda.py --script <root>/scripts/optic_analysis.py --input <optic .in> --system-info F
       --structure-abi F [--optic-log LOG] --json OUT
"""
import argparse
import hashlib
import importlib.util
import json
import sys

SCRIPT_MD5 = "f0726aba799e893061f3ff2c8b2d96e2"
LAMBDA_N_EXTRA = (1064.0, 532.0, 546.0, 1550.0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--script", required=True)
    ap.add_argument("--input", required=True)
    ap.add_argument("--system-info", required=True)
    ap.add_argument("--structure-abi", required=True)
    ap.add_argument("--optic-log", nargs="+")
    ap.add_argument("--json", required=True)
    a = ap.parse_args()
    md5 = hashlib.md5(open(a.script, "rb").read()).hexdigest()
    if md5 != SCRIPT_MD5:
        sys.exit(f"[lin_lambda] STOP: {a.script} md5 {md5}, expected {SCRIPT_MD5}")
    spec = importlib.util.spec_from_file_location("optic_analysis", a.script)
    oa = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(oa)
    oa.LAMBDA_N = LAMBDA_N_EXTRA
    res = oa.analyse(a.input, system_info=a.system_info, structure_abi=a.structure_abi, optic_logs=a.optic_log)
    out = dict(script=a.script, script_md5=md5, lambda_n_nm=list(LAMBDA_N_EXTRA), input=a.input,
               system_info=a.system_info, structure_abi=a.structure_abi, frame=res["frame"],
               symmetry=res["symmetry"], optic_parameters=res["optic_parameters"], nan_gate=res["nan_gate"],
               linear=res["linear"])
    with open(a.json, "w") as f:
        json.dump(oa.jsonable(out), f, indent=1)
    at = res["linear"]["at"]["1550"]
    print(f"{a.input}: 1550 nm ({at['E_eV']:.5f} eV) principal n "
          f"{' '.join(f'{x:.5f}' for x in at['n_principal'])}; Delta n {at['delta_n']:.5f}")


if __name__ == "__main__":
    main()
