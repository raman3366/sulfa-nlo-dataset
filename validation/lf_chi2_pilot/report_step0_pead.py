#!/usr/bin/env python3
"""PLAN.md 6.5 step 0, PEAD part: one JSON with the reproduction numbers, the DESIGN.md section 5 acceptance as far as
the PEAD chain allows, the PEAD k-series (2^3 / 3^3 from LFC2-KDP0-peaddry, 4^3 from LFC2-KDP0-pead) and the timings.

usage (msi py env): python -I report_step0_pead.py PILOT_DIR OUT.json
  PILOT_DIR = msi:/data/runs/validation/lf_chi2_pilot (pead/ and peaddry/, each with dfpt/ and ddb/)
Numbers come from analyse_step0.py (imported unchanged: run() for the 4^3 reproduction, its block parsers for the
k-series). Acceptance windows are DESIGN.md section 5 (fixed 17 Nov before any run), not changed here. The full-DFPT
items of section 5 (full-DFPT d36, full - PEAD, s5 DS8 vs msi PEAD) wait for s5's LFC2-KDP0-full.
"""
import hashlib
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyse_step0 as A  # noqa: E402

ANADDB_PRINT_HALF_ULP = 5e-7     # anaddb prints the Voigt d with 6 decimals
GATE_LOG = "/data/queue/LFC2-KDP0-peaddry/logs/step6.seg6.log"     # mem_extrapolate.py output of the peaddry gate


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def timing(time_file, log_file):
    t = open(time_file).read()
    wall = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", t).group(1)
    rss = int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", t).group(1))
    m = re.search(r"summed_rss_peak_kB=(\d+)", t)
    ds = re.findall(r"dataset: (\d+) , wall: (\S+) \[(\w+)\]", open(log_file).read())
    return {"wall": wall, "max_rss_kB": rss, "summed_rss_peak_kB": int(m.group(1)) if m else None,
            "dataset_wall": {f"DS{d}": f"{w} {u}" for d, w, u in ds}}


def kpoint(rundir, stem, label, nk_half):
    abo = os.path.join(rundir, "dfpt", f"{stem}.abo")
    blocks = A.cart_d_blocks(abo)
    assert len(blocks) == 1, (abo, len(blocks))
    s = A.summarise(blocks[0])
    e = A.eps_block(abo)
    an = os.path.join(rundir, "ddb", f"anaddb_{stem}_pead.abo")
    v = A.voigt(an)
    return {"label": label, "half_BZ_k": nk_half, "abo": abo, "abo_md5": md5(abo), "anaddb_abo": an,
            "anaddb_abo_md5": md5(an), "d36_zxy": s["d36_zxy"], "d14_xyz": s["d14_xyz"],
            "d36_vs_ref_rel": s["d36_vs_ref_rel"], "perm_spread_rel": s["perm_spread_rel"],
            "max_forbidden_rel": s["max_forbidden_rel"], "eps_xx": e[0][0], "eps_yy": e[1][1], "eps_zz": e[2][2],
            "eps_xx_vs_ref_rel": e[0][0] / A.REF["eps_xx"] - 1.0, "eps_zz_vs_ref_rel": e[2][2] / A.REF["eps_zz"] - 1.0,
            "anaddb_d14": v[0][3], "anaddb_d36": v[2][5],
            "timing": timing(os.path.join(rundir, "dfpt", f"{stem}.abi.time"),
                             os.path.join(rundir, "dfpt", f"{stem}.abi.log"))}


def main(pilot, out):
    pead = os.path.join(pilot, "pead")
    r = A.run(pead)                                   # analyse_step0.py, unchanged
    p = r["abinit_d"]["PEAD_DS5"]
    an = r["anaddb"]["pead"]
    anaddb_ok = (abs(an["d14"] - p["d14_xyz"]) <= ANADDB_PRINT_HALF_ULP
                 and abs(an["d36"] - p["d36_zxy"]) <= ANADDB_PRINT_HALF_ULP)
    acc = dict(r["acceptance"])
    acc["anaddb_voigt_eq_abinit_cartesian"] = anaddb_ok
    series = [kpoint(os.path.join(pilot, "peaddry"), "step0_pead_dry_k2", "2x2x2 x 2 shifts", 8),
              kpoint(os.path.join(pilot, "peaddry"), "step0_pead_dry_k3", "3x3x3 x 2 shifts", 27),
              kpoint(pead, "step0_pead", "4x4x4 x 2 shifts (reproduction)", 64)]
    assert series[-1]["d36_zxy"] == p["d36_zxy"]
    gate = next(json.loads(l) for l in open(GATE_LOG) if l.startswith('{"peak_kB"'))
    doc = {
        "what": "PLAN.md 6.5 LF chi(2) pilot, step 0 (Trinquet et al. KDP mp-696752 reproduction), PEAD chain",
        "code": "ABINIT 10.0.3 (env abinit, abinit md5 be6b0e90), optdriver 5, usepead 1 (default), LDA (ixc -1012), "
                "PseudoDojo NC-SR LDA v0.3, ecut 44 Ha, nband 40 = nocc, no scissor; msi 1 rank",
        "frame": "x || a_conv, y || b_conv, z || c_conv (DESIGN.md section 3); the sign of d14/d36 depends on the "
                 "choice of x among the two a axes, so |d36| is compared",
        "reference": {"source": "Trinquet et al., Sci. Data 11, 757 (2024), nlodb.json entry mp-696752 "
                                "(validation/lf_chi2_pilot/source/nlodb_KDP_entries.json)",
                      "d36_pm_per_V": A.REF["d36_pm_per_V"], "eps_xx": A.REF["eps_xx"], "eps_zz": A.REF["eps_zz"]},
        "analyse_step0": r,
        "analyse_step0_md5": md5(os.path.join(os.path.dirname(os.path.abspath(__file__)), "analyse_step0.py")),
        "acceptance_section5_available_now": acc,
        "acceptance_windows": {"d36_PEAD": "|d36| within 3 % of 0.5579264 pm/V (0.5412-0.5747)",
                               "eps_inf": "xx and zz within 1 % of 2.466252 / 2.335742",
                               "symmetry": "d14 = d36 and d_ijk permutation-symmetric to 1e-4 relative; forbidden "
                                           "elements < 1e-4 of the largest",
                               "anaddb": "anaddb Voigt d14/d36 equal to abinit's Cartesian d_ijk (to anaddb's "
                                         f"6-decimal print, |diff| <= {ANADDB_PRINT_HALF_ULP})"},
        "verdict_PEAD_part": "PASS" if all(acc.values()) else "FAIL",
        "pending_full_DFPT_s5": ["full-DFPT d36 and full - PEAD on the same 4^3 mesh (reported without a window)",
                                 "full-DFPT 2^3/3^3/4^3 k-series (fulldry + full)",
                                 "s5 DS8 PEAD vs msi PEAD (expected equal to ~1e-6)"],
        "k_series_PEAD": series,
        "memory_gate": {"mem_extrapolate": gate,
                        "measured_summed_rss_peak_kB": series[-1]["timing"]["summed_rss_peak_kB"],
                        "source": GATE_LOG},
        "archive": "/root/sulfa-nlo-archive/msi/validation/lf_chi2_pilot/{pead,peaddry} (MD5SUMS = MD5SUMS.vm)",
    }
    with open(out, "w") as f:
        json.dump(doc, f, indent=1)
    print(json.dumps({"verdict": doc["verdict_PEAD_part"], "acceptance": acc,
                      "k_series_d36": [(s["half_BZ_k"], s["d36_zxy"], s["eps_xx"], s["eps_zz"]) for s in series]},
                     indent=1))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
