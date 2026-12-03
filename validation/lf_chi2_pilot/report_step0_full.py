#!/usr/bin/env python3
"""PLAN.md 6.5 LF chi(2) pilot, step 0, full-DFPT part (s5 LFC2-KDP0-fulldry + LFC2-KDP0-full): the DESIGN.md section 5
acceptance as written (fixed 17 Nov before any run; not changed here), now with every item, plus the items reported
without a window: full-DFPT d36 and full - PEAD on the same mesh, the 2^3/3^3/4^3 k-series of both routes, s5 DS8 PEAD
against the msi PEAD runs.

usage (msi py env): python -I report_step0_full.py S5_DIR MSI_DIR OUT.json
  S5_DIR  = copy of /root/sulfa-nlo-archive/skdt2/s5/runs/validation/lf_chi2_pilot (full/, fulldry/, each with dfpt/,
            ddb/ and _queue/LFC2-KDP0-<name>/)
  MSI_DIR = copy of /root/sulfa-nlo-archive/msi/validation/lf_chi2_pilot (pead/, peaddry/)
Parsers: analyse_step0.py (md5 4621ed10) and report_step0_pead.py (md5 64e6d7aa) imported unchanged from the directory
given by $STEP0_DIR (default: this file's directory). Only *.abo files are read: the *.abo000N files on s5 are the
partial outputs of attempts stopped by Spot preemption (the runner re-ran the step from the start).
"""
import glob
import hashlib
import json
import os
import re
import sys

sys.path.insert(0, os.environ.get("STEP0_DIR", os.path.dirname(os.path.abspath(__file__))))
import analyse_step0 as A  # noqa: E402
import report_step0_pead as RP  # noqa: E402  (timing(), md5(); its main() is not used)

HALF_ULP = RP.ANADDB_PRINT_HALF_ULP          # anaddb prints the Voigt d with 6 decimals
SYM_TOL = 1e-4                               # DESIGN.md section 5
ALLOWED = [(1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1)]


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def converged_lines(abo):
    """Per dataset: the '=>converged' lines and whether the file ends with 'Calculation completed'."""
    txt = open(abo).read()
    parts = re.split(r"^== DATASET\s+(\d+)\s=+$", txt, flags=re.M)
    out = {}
    for i in range(1, len(parts), 2):
        ds = int(parts[i])
        conv = re.findall(r"At SCF step\s+(\d+)\s+(vres2|max residual)\s*=\s*([0-9.E+-]+)\s*<\s*(tolvrs|tolwfr)=\s*([0-9.E+-]+)\s*=>converged", parts[i + 1])
        nscf = re.findall(r"residm:\s*([0-9.E+-]+)", parts[i + 1])
        out[f"DS{ds}"] = {"n_converged": len(conv),
                          "worst": max((float(c[2]) for c in conv), default=None),
                          "tol": sorted({c[4] for c in conv}),
                          "nscf_residm_max": max((float(x) for x in nscf), default=None)}
    return {"datasets": out, "completed": "Calculation completed." in txt}


def blocks(abo):
    b = A.cart_d_blocks(abo)
    return b


def maxdiff(b1, b2):
    return max(abs(b1[k] - b2[k]) for k in b1)


def run_point(rundir, stem, nk_half, label):
    abo = os.path.join(rundir, "dfpt", f"{stem}.abo")
    bl = blocks(abo)
    assert len(bl) == 2, (abo, len(bl))          # full chain: DS7 full DFPT, DS8 PEAD (DESIGN.md section 3)
    full, pead = bl
    sf, sp = A.summarise(full), A.summarise(pead)
    e = A.eps_block(abo)
    an = {}
    for route in ("full", "pead"):
        f = os.path.join(rundir, "ddb", f"anaddb_{stem}_{route}.abo")
        v = A.voigt(f)
        an[route] = {"file": f, "md5": md5(f), "d14": v[0][3], "d36": v[2][5], "voigt": v}
    t = RP.timing(os.path.join(rundir, "dfpt", f"{stem}.abi.time"), os.path.join(rundir, "dfpt", f"{stem}.abi.log"))
    return {"label": label, "half_BZ_k": nk_half, "abo": abo, "abo_md5": md5(abo),
            "full_DFPT_DS7": sf, "PEAD_DS8": sp,
            "full_minus_pead_rel": full[(3, 1, 2)] / pead[(3, 1, 2)] - 1.0,
            "eps_xx": e[0][0], "eps_yy": e[1][1], "eps_zz": e[2][2],
            "eps_xx_vs_ref_rel": e[0][0] / A.REF["eps_xx"] - 1.0, "eps_zz_vs_ref_rel": e[2][2] / A.REF["eps_zz"] - 1.0,
            "anaddb": an, "convergence": converged_lines(abo), "timing": t,
            "_blocks": {"full": full, "pead": pead}, "_eps": e}


def anaddb_ok(point, route_key, route):
    d = point["_blocks"][route_key]
    v = point["anaddb"][route]["voigt"]
    # Voigt (anaddb) vs Cartesian d_ijk (abinit): every one of the 18 Voigt elements, 6-decimal print
    voigt_pairs = {1: (1, 1), 2: (2, 2), 3: (3, 3), 4: (2, 3), 5: (1, 3), 6: (1, 2)}
    worst = 0.0
    for i in range(3):
        for J in range(6):
            j, k = voigt_pairs[J + 1]
            worst = max(worst, abs(v[i][J] - d[(i + 1, j, k)]))
    return worst <= HALF_ULP, worst


def msi_pead(msi_dir, sub, stem):
    abo = os.path.join(msi_dir, sub, "dfpt", f"{stem}.abo")
    bl = blocks(abo)
    assert len(bl) == 1, (abo, len(bl))
    return {"abo": abo, "abo_md5": md5(abo), "d": bl[0], "eps": A.eps_block(abo)}


def compare_pead(s5_point, m):
    d5, dm = s5_point["_blocks"]["pead"], m["d"]
    big = max(abs(x) for x in dm.values())
    e5, em = s5_point["_eps"], m["eps"]
    return {"msi_abo": m["abo"], "msi_abo_md5": m["abo_md5"],
            "d36_s5_DS8": d5[(3, 1, 2)], "d36_msi": dm[(3, 1, 2)],
            "d36_rel_diff": d5[(3, 1, 2)] / dm[(3, 1, 2)] - 1.0,
            "max_abs_diff_27_elements_rel_to_largest": maxdiff(d5, dm) / big,
            "eps_max_rel_diff": max(abs(e5[i][j] - em[i][j]) / abs(em[i][i]) for i in range(3) for j in range(3))}


def main(s5, msi, out):
    full_dir, dry_dir = os.path.join(s5, "full"), os.path.join(s5, "fulldry")
    # --- analyse_step0.py, unchanged, on the 4^3 reproduction-mesh run (it reads the first *.abo of dfpt/) ---
    r = A.run(full_dir)
    assert os.path.basename(r["run"]) == "full" and set(r["abinit_d"]) == {"full_DFPT_DS7", "PEAD_DS8"}
    pts = [run_point(dry_dir, "step0_full_dry_k2", 8, "2x2x2 x 2 shifts"),
           run_point(dry_dir, "step0_full_dry_k3", 27, "3x3x3 x 2 shifts"),
           run_point(full_dir, "step0_full", 64, "4x4x4 x 2 shifts (reproduction mesh)")]
    p4 = pts[-1]
    assert p4["PEAD_DS8"]["d36_zxy"] == r["abinit_d"]["PEAD_DS8"]["d36_zxy"]
    assert p4["full_DFPT_DS7"]["d36_zxy"] == r["abinit_d"]["full_DFPT_DS7"]["d36_zxy"]

    # --- DESIGN.md section 5 "Pass" items, as written ---
    acc = {}
    acc["d36_PEAD_within_3pct (s5 DS8)"] = r["acceptance"]["d36_PEAD_within_3pct"]
    acc["eps_xx_zz_within_1pct (s5 DS4)"] = r["acceptance"]["eps_xx_zz_within_1pct"]
    acc["d14_eq_d36_and_symmetric_1e-4 (PEAD DS8; analyse_step0)"] = r["acceptance"]["d14_eq_d36_and_symmetric_1e-4"]
    f7 = p4["full_DFPT_DS7"]
    acc["d14_eq_d36_and_symmetric_1e-4 (full DFPT DS7)"] = f7["perm_spread_rel"] <= SYM_TOL and f7["max_forbidden_rel"] <= SYM_TOL
    ok_f, w_f = anaddb_ok(p4, "full", "full")
    ok_p, w_p = anaddb_ok(p4, "pead", "pead")
    acc["anaddb_voigt_eq_abinit_cartesian (full)"] = ok_f
    acc["anaddb_voigt_eq_abinit_cartesian (pead)"] = ok_p

    # --- reported without a window ---
    m_pead = msi_pead(msi, "pead", "step0_pead")
    m_k2 = msi_pead(msi, "peaddry", "step0_pead_dry_k2")
    m_k3 = msi_pead(msi, "peaddry", "step0_pead_dry_k3")
    s5_vs_msi = {"4^3": compare_pead(p4, m_pead), "3^3": compare_pead(pts[1], m_k3), "2^3": compare_pead(pts[0], m_k2)}
    series = []
    for p in pts:
        series.append({k: v for k, v in p.items() if not k.startswith("_")})
    for i in (1, 2):
        series[i]["full_d36_change_from_previous_mesh_rel"] = (pts[i]["full_DFPT_DS7"]["d36_zxy"] /
                                                               pts[i - 1]["full_DFPT_DS7"]["d36_zxy"] - 1.0)
        series[i]["pead_d36_change_from_previous_mesh_rel"] = (pts[i]["PEAD_DS8"]["d36_zxy"] /
                                                               pts[i - 1]["PEAD_DS8"]["d36_zxy"] - 1.0)
    gate_log = os.path.join(dry_dir, "_queue", "LFC2-KDP0-fulldry", "logs", "step10.seg12.log")
    gate = next(json.loads(l) for l in open(gate_log) if l.startswith('{"peak_kB"'))
    partial = sorted(os.path.basename(f) for f in glob.glob(os.path.join(s5, "*", "dfpt", "*.abo0*")))
    doc = {
        "what": "PLAN.md 6.5 LF chi(2) pilot, step 0 (Trinquet et al. KDP mp-696752 reproduction), full-DFPT chain on s5",
        "code": "ABINIT 10.0.3 (env abinit), optdriver 5; DS7 usepead 0 (full DFPT, rf2_dkdk DS5 + rf2_dkde DS6), DS8 "
                "usepead 1 (PEAD) in the same run; LDA (ixc -1012), PseudoDojo NC-SR LDA v0.3, ecut 44 Ha, nband 40 = "
                "nocc, no scissor; s5 (snlo-s5, gcp-skdt-2, t2d-standard-4 Spot), 4 ranks",
        "frame": "x || a_conv, y || b_conv, z || c_conv (DESIGN.md section 3); |d36| is compared",
        "reference": {"source": "Trinquet et al., Sci. Data 11, 757 (2024), nlodb.json entry mp-696752",
                      "d36_pm_per_V": A.REF["d36_pm_per_V"], "eps_xx": A.REF["eps_xx"], "eps_zz": A.REF["eps_zz"]},
        "analyse_step0_on_full": r,
        "acceptance_section5_pass_items": acc,
        "anaddb_worst_abs_diff": {"full": w_f, "pead": w_p, "print_half_ulp": HALF_ULP},
        "verdict_section5": "PASS" if all(acc.values()) else "FAIL",
        "reported_without_window": {
            "full_DFPT_d36_4cubed": p4["full_DFPT_DS7"]["d36_zxy"],
            "full_DFPT_d36_vs_ref_rel": p4["full_DFPT_DS7"]["d36_vs_ref_rel"],
            "full_minus_PEAD_rel_4cubed": p4["full_minus_pead_rel"],
            "s5_DS8_PEAD_vs_msi_PEAD": s5_vs_msi},
        "k_series_both_routes": series,
        "memory_gate": {"mem_extrapolate": gate, "source": gate_log,
                        "measured_summed_rss_peak_kB_4cubed": p4["timing"]["summed_rss_peak_kB"]},
        "preempted_partial_outputs_not_read": partial,
        "script_md5": {"report_step0_full.py": md5(os.path.abspath(__file__)),
                       "analyse_step0.py": md5(A.__file__), "report_step0_pead.py": md5(RP.__file__)},
    }
    with open(out, "w") as f:
        json.dump(doc, f, indent=1, default=str)
    print(json.dumps({"verdict_section5": doc["verdict_section5"], "acceptance": acc,
                      "anaddb_worst": doc["anaddb_worst_abs_diff"],
                      "full_d36_4": p4["full_DFPT_DS7"]["d36_zxy"], "pead_d36_4": p4["PEAD_DS8"]["d36_zxy"],
                      "full_minus_pead": [(p["half_BZ_k"], p["full_minus_pead_rel"]) for p in pts],
                      "series": [(p["half_BZ_k"], p["full_DFPT_DS7"]["d36_zxy"], p["PEAD_DS8"]["d36_zxy"], p["eps_xx"],
                                  p["eps_zz"]) for p in pts],
                      "s5_vs_msi": {k: (v["d36_rel_diff"], v["max_abs_diff_27_elements_rel_to_largest"],
                                        v["eps_max_rel_diff"]) for k, v in s5_vs_msi.items()}}, indent=1))


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
