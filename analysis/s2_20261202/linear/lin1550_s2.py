#!/usr/bin/env python3
"""lin1550_s2.py -- S2 linear track (2 Dec 2026): Re eps tensor, principal n and Delta n (IPA) at 1550 nm for the runs
of record whose optic analysis JSON stops at 546 nm (KDP_a_Fdd2, KDP_b_ice, KDP_c_midH, SA_H2PO4, SA_ClO4 A8 nbs2024),
from the archived linopt files of those runs. SA_NO3, SA_Cl and SA_SO4 are rerun the same way as controls against their
existing 1550 nm JSONs. Post-processing only: no optic, DFT or other new compute.

Method: scripts/optic_analysis.py (md5 f0726aba) is loaded unchanged as a module and its constant LAMBDA_N is set to
(1064, 532, 546, 1550) in this process only (the item 3.6 lin1550.py precedent). It then uses its own code:
  * read_linopt (STOP on NaN/Inf), after the NaN/Inf gate tools/optic_nan_check.py (e0d17c33) has run on every file;
  * component key tuple(sorted(comp)), as in analyse(), inserted in (i, j) order (the order of analyse()'s sorted glob
    over the merged file names);
  * point_group() on the gs.abi that the analysis JSON of record names, with symprec 1e-3 A (x 1.8897259886 for bohr);
  * linear_summary(): linear interpolation in omega at E = 1239.84198 eV nm / lambda, symmetry fill, eigh of the
    symmetric 3x3 Re eps, n = sqrt(principal eps), Delta n = n_max - n_min, principal_axes_columns = V.tolist().
analyse() itself is not called: it also needs the ChiTot files and optic logs for the SHG route, which the linear part
does not use.

Controls (any failure is a STOP):
  1. every staged linopt file's md5 equals its entry in the archive MD5SUMS (listed below; checked again here);
  2. the 1064, 532, 546 nm and lowest-omega blocks equal those of the analysis JSON of record (whole block, JSON round
     trip): same keys, same non-numeric values, every number within CTRL_TOL = 1e-12 absolute (the JSONs of record
     were written on other machines / numpy builds; differences at the 1e-16 level are rounding in eigh and the
     symmetry fill). The largest difference and the differing fields are recorded;
  3. where a 1550 nm block exists already (SA_NO3: reports/item36_20261129/c/c1_lin/lin1550.json runs.prod.at_1550;
     SA_Cl, SA_SO4: results/stage3/<ID>/msi_reruns_ar1083/optic_hse_lin1550.json), it is compared the same way.
  4. the linopt header scissor and broadening equal optic_parameters of the JSON of record.

usage (on piserver, cwd = the staging dir):
  ~/.venvs/sulfa/bin/python -I lin1550_s2.py --repo repo --linopt linopt --out out/lin1550_s2.json
"""
import argparse
import hashlib
import importlib.util
import json
import os
import sys

import numpy as np

# name -> run of record. files: linopt basename -> md5 (archive MD5SUMS); ref: analysis JSON of record;
# ref1550: existing 1550 nm block (json path, key path) or None
SYSTEMS = [
    dict(name="KDP_a_Fdd2", archive="/root/sulfa-nlo-archive/piserver/ar1083/KDP_a_Fdd2/production_ar1083 (MD5SUMS)",
         files={"optic_hse_0001_0001-linopt.out": "30f3dcd3c67a5ec0c7bbf44ed5437686",
                "optic_hse_0001_0002-linopt.out": "c75c20485dfc9723ad4bde9d8d22ed40",
                "optic_hse_0001_0003-linopt.out": "dca0ae2cfd3eb5d14489b6256be76b66",
                "optic_hse_0002_0002-linopt.out": "0e5c792158ebfc4b768e2135444181eb",
                "optic_hse_0002_0003-linopt.out": "f7ba7b1d7b99a4f87eeeb9af497e2098",
                "optic_hse_0003_0003-linopt.out": "ddf8965cdbecc605b29d5606c840aea1"},
         ref="results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json", ref1550=None),
    dict(name="KDP_b_ice", archive="/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083 (MD5SUMS)",
         files={"optic_hse_lin11_0001_0001-linopt.out": "652ea8a64c7d66835d43f73bf8270c84",
                "optic_hse_lin12_0001_0002-linopt.out": "88fda311ab6f0029bcb0e640cf905ce5",
                "optic_hse_lin13_0001_0003-linopt.out": "c7d9a5ed764c1a65dedd04a9b38f35c4",
                "optic_hse_lin22_0002_0002-linopt.out": "86e40918cbb533a726e01ad17324a0a1",
                "optic_hse_lin23_0002_0003-linopt.out": "f7c640327415e324df0738b590a397bb",
                "optic_hse_lin33_0003_0003-linopt.out": "853a219f92836cd2fa612ae8e477e034"},
         ref="results/stage3/KDP_b_ice/production_ar1083/optic_hse_analysis.json", ref1550=None),
    dict(name="KDP_c_midH", archive="/root/sulfa-nlo-archive/piserver/ar1083/KDP_c_midH/production_ar1083 (MD5SUMS)",
         files={"optic_hse_0001_0001-linopt.out": "9fe73097370bb948db7332acbdae72c1",
                "optic_hse_0001_0002-linopt.out": "4b0c8b7d3854dc7f158d6b0ebe920a7a",
                "optic_hse_0001_0003-linopt.out": "2c31b32956a50577cc22763bfbbcf160",
                "optic_hse_0002_0002-linopt.out": "ac40527f2a7183a07f8da130c872212a",
                "optic_hse_0002_0003-linopt.out": "ca2d7abaf1ae190f16abf6408148b6eb",
                "optic_hse_0003_0003-linopt.out": "8865cb854c66be7b6c1abd8b0c340bed"},
         ref="results/stage3/KDP_c_midH/production_ar1083/optic_hse_analysis.json", ref1550=None),
    dict(name="SA_H2PO4", archive="/root/sulfa-nlo-archive/msi/ar1083/SA_H2PO4/production_ar1083 (MD5SUMS)",
         files={"optic_hse_0001_0001-linopt.out": "e88a76bd03d4a033bebb4e61a949be3c",
                "optic_hse_0001_0002-linopt.out": "4a5deb54270ae12f05ee325f1114c08b",
                "optic_hse_0001_0003-linopt.out": "a5bda723026a46c9410d2d325f7f98b7",
                "optic_hse_0002_0002-linopt.out": "f901f816db7bdefecf1aaf73a1c21e0b",
                "optic_hse_0002_0003-linopt.out": "e8b11fb12c1e67d28980ae25622503f3",
                "optic_hse_0003_0003-linopt.out": "f407f9316af277af449cf34b313b251b"},
         ref="results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json", ref1550=None),
    dict(name="SA_ClO4",
         archive="/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024 (../MD5SUMS.w1)",
         files={"optic_hse_nbs2024_shg112_lin22_0002_0002-linopt.out": "b1e2eb972f17f2c290781c2d617c871a",
                "optic_hse_nbs2024_shg123_lin11_0001_0001-linopt.out": "8187f3eed86bbabbc504295fce1b7de9",
                "optic_hse_nbs2024_shg211_lin33_0003_0003-linopt.out": "08c3de2495bf0f62e3fea4b7f5c4ce30",
                "optic_hse_nbs2024_shg213_lin12_0001_0002-linopt.out": "99a7c3aabd9c3d2c157dffb2ddbf548e",
                "optic_hse_nbs2024_shg222_lin23_0002_0003-linopt.out": "42750d789b65e137b7ec16ea690f952d",
                "optic_hse_nbs2024_shg233_lin13_0001_0003-linopt.out": "b4edbbe775dc39ce23674298af1a8e57"},
         ref="results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json", ref1550=None),
    dict(name="SA_NO3", archive="/root/sulfa-nlo-archive/skdt/s1/ar1083/SA_NO3/production_ar1083 (MD5SUMS)",
         files={"optic_hse_0001_0001-linopt.out": "5c9dad76aca238ba53c8789884693547",
                "optic_hse_0001_0002-linopt.out": "82465b1f3fdd699dc49945c7fe00215e",
                "optic_hse_0001_0003-linopt.out": "d5aef8dfeaff9214aed0df7e814a3718",
                "optic_hse_0002_0002-linopt.out": "36a45ffdcabf6b63d93088286ab15219",
                "optic_hse_0002_0003-linopt.out": "41543a0a67f5dc8691f2bb5b2e18545d",
                "optic_hse_0003_0003-linopt.out": "9875e0d9f888abd95e51bcf540533790"},
         ref="results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json",
         ref1550=("reports/item36_20261129/c/c1_lin/lin1550.json", ["runs", "prod", "at_1550"])),
    dict(name="SA_Cl", archive="/root/sulfa-nlo-archive/msi/v4_reruns/SA_Cl/run/optic_hse (../../MD5SUMS)",
         files={"optic_hse_0001_0001-linopt.out": "31c363a1d2533144a5110cdf736733a2",
                "optic_hse_0001_0002-linopt.out": "1b730f648d31e90bb9dc80b0c2273046",
                "optic_hse_0001_0003-linopt.out": "d65ef8439bd20aafdb88f009c7cb7a13",
                "optic_hse_0002_0002-linopt.out": "f5bd5254e143bb3ef7cb70ca3af174b8",
                "optic_hse_0002_0003-linopt.out": "eac940007f4a483c47ae8ca468c23ac1",
                "optic_hse_0003_0003-linopt.out": "ca8e25239a41d5a4a4deb9bd5632a5aa"},
         ref="results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_analysis.json",
         ref1550=("results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_lin1550.json", ["linear", "at", "1550"])),
    dict(name="SA_SO4", archive="/root/sulfa-nlo-archive/msi/v4_reruns/SA_SO4/run/optic_hse (../../MD5SUMS)",
         files={"optic_hse_0001_0001-linopt.out": "b2ff806d8c0c1a640ec177edf6ead14b",
                "optic_hse_0001_0002-linopt.out": "664ccb0c1be6e2f36859a86dba739399",
                "optic_hse_0001_0003-linopt.out": "762b7058dd9835379151cd12c2c352b4",
                "optic_hse_0002_0002-linopt.out": "33ddcda793d94b04a11b7164fb689e87",
                "optic_hse_0002_0003-linopt.out": "908472d70889edb14b9a9b48ab84445e",
                "optic_hse_0003_0003-linopt.out": "12946fa14f31285d1ef128a62ea19bea"},
         ref="results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_analysis.json",
         ref1550=("results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_lin1550.json", ["linear", "at", "1550"])),
]
POINTS = ("1064", "532", "546", "lowest_omega")
SYMPREC_A = 1e-3
CTRL_TOL = 1e-12


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def stop(msg):
    sys.exit(f"[lin1550_s2] STOP: {msg}")


def rt(x):
    """JSON round trip (the form in which the reference JSONs hold the blocks)"""
    return json.loads(json.dumps(x))


def num_dev(a, b):
    """largest absolute difference between the numbers of two JSON trees of the same shape (inf if shapes differ)"""
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            return float("inf")
        return max([num_dev(a[k], b[k]) for k in a] or [0.0])
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return float("inf")
        return max([num_dev(x, y) for x, y in zip(a, b)] or [0.0])
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        return abs(float(a) - float(b))
    return 0.0 if a == b else float("inf")


def diff_paths(a, b, path=""):
    """paths of the leaves whose values differ"""
    if isinstance(a, dict) and isinstance(b, dict) and set(a) == set(b):
        return [q for k in sorted(a) for q in diff_paths(a[k], b[k], f"{path}.{k}" if path else k)]
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        return [q for i, (x, y) in enumerate(zip(a, b)) for q in diff_paths(x, y, f"{path}[{i}]")]
    return [] if a == b else [path]


def compare(a, b):
    dev = num_dev(a, b)
    return dict(identical=(a == b), max_abs_num_dev=dev, differing=diff_paths(a, b), ok=(dev <= CTRL_TOL))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True, help="repo mirror root (scripts/, tools/, systems/, stage_*/, results/)")
    ap.add_argument("--linopt", required=True, help="dir with one sub-dir per system holding the staged linopt files")
    ap.add_argument("--out", required=True)
    A = ap.parse_args()
    repo = os.path.abspath(A.repo)
    oa_path = os.path.join(repo, "scripts", "optic_analysis.py")
    spec = importlib.util.spec_from_file_location("optic_analysis", oa_path)
    oa = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(oa)
    oa.LAMBDA_N = (1064.0, 532.0, 546.0, 1550.0)
    gate = oa.nan_gate()                                         # repo/tools/optic_nan_check.py (oa.NAN_GATE)
    out = dict(script="analysis/s2_20261202/linear/lin1550_s2.py", script_md5=md5(os.path.abspath(__file__)),
               optic_analysis=dict(path="scripts/optic_analysis.py", md5=md5(oa_path)),
               nan_gate_tool=dict(path="tools/optic_nan_check.py", md5=md5(oa.NAN_GATE)),
               numpy=np.__version__, lambda_n_nm=list(oa.LAMBDA_N), hc_eV_nm=oa.HC_EV_NM, symprec_A=SYMPREC_A,
               control_tol_abs=CTRL_TOL,
               systems={})
    for S in SYSTEMS:
        name = S["name"]
        d = os.path.join(A.linopt, name)
        files = []
        for b, m in S["files"].items():
            p = os.path.join(d, b)
            if md5(p) != m:
                stop(f"{name}: {b} md5 {md5(p)} != archive {m}")
            files.append(p)
        g = gate.require_clean(files, what=f"NaN gate {name}")
        refp = os.path.join(repo, S["ref"])
        R = json.load(open(refp))["results"][0]
        sym = R["symmetry"]
        sab = os.path.join(repo, sym["structure"])
        si = os.path.join(repo, R["system_info"])
        lat, xred, numbers, unit = oa.read_abinit_structure(sab)
        sp = SYMPREC_A * (1.8897259886 if unit.startswith("bohr") else 1.0)
        pg, sg, rots = oa.point_group(lat, xred, numbers, sp)
        if (pg, sg, len(rots)) != (sym["pointgroup"], sym["spacegroup"], sym["n_rotations"]):
            stop(f"{name}: symmetry {pg} {sg} {len(rots)} != JSON of record {sym}")
        L = {}
        for p in files:
            Li = oa.read_linopt(p)
            c = tuple(sorted(Li["comp"]))
            if c in L:
                stop(f"{name}: component {c} twice")
            L[c] = Li
        lin = {c: L[c] for c in sorted(L)}                       # (i, j) order = analyse()'s merged-name order
        par = R["optic_parameters"]
        for c, Li in lin.items():
            if Li["scissor"] is None or abs(Li["scissor"] - par["scissor"]) > 5e-7:
                stop(f"{name}: {os.path.basename(Li['path'])} scissor {Li['scissor']} != {par['scissor']}")
            if Li["broadening"] is None or abs(Li["broadening"] - par["broadening"]) > 1e-9:
                stop(f"{name}: {os.path.basename(Li['path'])} broadening {Li['broadening']} != {par['broadening']}")
        res = rt(oa.jsonable(oa.linear_summary(lin, rots)))
        ctrl = {}
        for k in POINTS:
            ctrl[k] = compare(res["at"][k], R["linear"]["at"][k])
            if not ctrl[k]["ok"]:
                stop(f"{name}: block {k} differs from {S['ref']}: {ctrl[k]}")
        if res["computed"] != R["linear"]["computed"]:
            stop(f"{name}: computed components {res['computed']} != {R['linear']['computed']}")
        b1550 = res["at"]["1550"]
        if not b1550.get("in_range") or "delta_n" not in b1550:
            stop(f"{name}: 1550 nm block incomplete: {b1550}")
        arr = [v for v in b1550["re_eps"].values()] + b1550["principal_eps"] + b1550["n_principal"]
        if not np.all(np.isfinite(arr)):
            stop(f"{name}: non-finite 1550 nm values")
        rec = dict(archive=S["archive"], linopt={b: m for b, m in S["files"].items()},
                   nan_gate=dict(status=g["status"], n_checked=g["n_checked"], tool_md5=g["tool_md5"]),
                   ref_json=S["ref"], ref_json_md5=md5(refp), structure_abi=sym["structure"], structure_md5=md5(sab),
                   system_info=R["system_info"], system_info_md5=md5(si), pointgroup=pg, spacegroup=sg,
                   n_rotations=len(rots), scissor_Ha=par["scissor"], broadening_Ha=par["broadening"],
                   nband_sum=par["nband_sum"], frame=R["frame"], control_vs_ref=ctrl, at_1550=b1550)
        if S["ref1550"]:
            p2, keys = S["ref1550"]
            Q = json.load(open(os.path.join(repo, p2)))
            for k in keys:
                Q = Q[k]
            c2 = compare(b1550, rt(Q))
            rec["control_1550_vs_existing"] = dict(json=p2, json_md5=md5(os.path.join(repo, p2)), key=keys, **c2)
            if not c2["ok"]:
                stop(f"{name}: 1550 nm block differs from {p2}: {c2}")
        out["systems"][name] = rec
        cdev = max(c["max_abs_num_dev"] for c in ctrl.values())
        print(f"{name}: {pg} {sg}; control 1064/532/546/lowest max dev {cdev:.1e} "
              f"(identical: {sum(c['identical'] for c in ctrl.values())}/4); 1550 nm Re eps "
              + " ".join(f"{k}={v:.6f}" for k, v in b1550["re_eps"].items())
              + "; n " + " ".join(f"{x:.6f}" for x in b1550["n_principal"]) + f"; Delta n {b1550['delta_n']:.6f}"
              + (f"; vs existing 1550: identical={rec['control_1550_vs_existing']['identical']}, max dev "
                 f"{rec['control_1550_vs_existing']['max_abs_num_dev']:.1e}" if S["ref1550"] else ""))
    os.makedirs(os.path.dirname(os.path.abspath(A.out)), exist_ok=True)
    with open(A.out, "w") as f:
        json.dump(out, f, indent=1)
        f.write("\n")
    print(f"wrote {A.out} md5 {md5(A.out)}")


if __name__ == "__main__":
    main()
