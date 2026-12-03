#!/usr/bin/env python3
"""LF chi(2) pilot step 1, KDP_a: apply Anantha's G4 decision (25 Nov 2026, G4_review_20261124/DECISION.md) to the
analyse_step1.py result. Light text parsing; runs on msi (numpy) at nice 10.

  python -I apply_g4_mm2_step1.py RUNS_DIR RESULT_step1_KDPa.json OUT.json [--repo REPO]

The decision (REVIEW.md section 4, option (a)): the R_LF numerator is the full-DFPT route (usepead 0) after a Cartesian
projection onto mm2 (the group average over the four Fdd2 point operations); G4 and its 1e-4 limit are NOT rewritten
(recorded "FAIL as written" with the artefact size); PEAD stays as R4. analyse_step1.py (9f41f842) is not changed.

What this script does, all from files (nothing typed):
 1. Re-reads the 27-element Cartesian d of DS7 (full) and DS8 (PEAD) of every step-1 DFPT run with the step-0 parser
    (analyse_step0.cart_d_blocks), and the symrel / lattice of each .abo with g4_review.py's parsers; builds the
    Cartesian operations O = R^T S (R^T)^-1 and projects d -> (1/4) sum_O O.O.O d. Records the forbidden part and the
    change of the allowed components, and checks the allowed components against RESULT_step1_KDPa.json.
 2. Re-parses the IPA optic ChiTotRe files with its own reader (static d = (2 chi(w1) - chi(2 w1))/2, column 3, pm/V;
    DESIGN_step1.md 2.1) and checks them against RESULT_step1_KDPa.json; IPA forbidden part and its projection.
 3. R_LF with the projected numerator, for nband_sum 440 (R_LF of record) and 330 / 220 (G10 band trend):
    per Fdd2 component, tetragonal-frame tensors (R, theta = -45 deg about c, from system_info.json) with d36, d14 and
    the other Voigt components, and R_LF,KP = (<d_par^2>_DFPT / <d_par^2>_IPA)^1/2 (scripts/optics_tools.powder).
    Same with the PEAD numerator (R4) and with the unprojected full tensor (as analyse_step1.py computes it).
 4. Sign check over every mm2 component >= 10 % of the largest of EITHER tensor (information beside G11, which
    analyse_step1.py applies to components >= 10 % of the DFPT largest, as DESIGN_step1.md 5 is implemented).
Frame: Fdd2 calculation frame x || a_o, y || b_o, z || c (polar); tetragonal frame d_t = R R R d_o.
"""
import hashlib
import importlib.util
import itertools
import json
import os
import sys

import numpy as np

PINNED = {  # repo-relative -> md5 (all fatal)
    "validation/lf_chi2_pilot/analyse_step1.py": "9f41f842a89e62fe0dd3359aed6c7563",
    "validation/lf_chi2_pilot/analyse_step0.py": "4621ed1003f020b656282122c5a4c533",
    "validation/lf_chi2_pilot/G4_review_20261124/g4_review.py": "0277cfef7da5fa98c7b0c0dcf0702596",
    "scripts/optics_tools.py": "1196a3febe8477ecc1b953755cdfc899",
    "systems/KDP_a_Fdd2/system_info.json": "6a781aaa43daf9916e8f69f4b0380b85",
}
RUNS = {"k3": ("dry", "step1_k3"), "k4": ("dry", "step1_k4"), "k6": ("main", "step1_k6"),
        "k4_ec48": ("ec48", "step1_k4_ec48")}
MM2 = ["113", "223", "311", "322", "333"]
ALL18 = ["111", "122", "133", "123", "113", "112", "211", "222", "233", "223", "213", "212",
         "311", "322", "333", "323", "313", "312"]
IDX = list(itertools.product(range(3), repeat=3))
SEL = 0.10
VOIGT = {1: (0, 0), 2: (1, 1), 3: (2, 2), 4: (1, 2), 5: (0, 2), 6: (0, 1)}


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def key(i, j, k):
    return f"{i + 1}{j + 1}{k + 1}"


def tensor_from_block(b):
    d = np.zeros((3, 3, 3))
    for (i, j, k), v in b.items():
        d[i - 1, j - 1, k - 1] = v
    return d


def rot3(O, d):
    return np.einsum("ia,jb,kc,abc->ijk", O, O, O, d)


def project(d, ops):
    return sum(rot3(O, d) for O in ops) / len(ops)


def voigt(d):
    return {f"d{i + 1}{J}": float(d[i, VOIGT[J][0], VOIGT[J][1]]) for i in range(3) for J in range(1, 7)}


def chitotre_static(path):
    rows = []
    for line in open(path):
        s = line.split()
        if not s or s[0].startswith("#"):
            continue
        rows.append([float(x) for x in s])
        if len(rows) == 2:
            break
    (e1, _, c1), (e2, _, c2) = rows
    return (2.0 * c1 - c2) / 2.0, [e1, e2]


def ipa_tensor(rd, nbs, comps):
    dd, rows = {}, None
    for c in comps:
        p = os.path.join(rd, f"optic_ipa_nbs{nbs}_{int(c[0]):04d}_{int(c[1]):04d}_{int(c[2]):04d}-ChiTotRe.out")
        dd[c], rows = chitotre_static(p)
    d = np.zeros((3, 3, 3))
    for c, v in dd.items():
        i, j, k = (int(x) - 1 for x in c)
        d[i, j, k] = d[i, k, j] = v
    return dd, d, rows


def main():
    a = sys.argv[1:]
    repo = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
    if "--repo" in a:
        i = a.index("--repo")
        repo = os.path.abspath(a[i + 1])
        a = a[:i] + a[i + 2:]
    if len(a) != 3:
        sys.exit(__doc__)
    runs, resf, out = a
    got = {}
    for rel_, want in PINNED.items():
        m = md5(os.path.join(repo, rel_))
        if m != want:
            sys.exit(f"STOP: {rel_} md5 {m} != pinned {want}")
        got[rel_] = m
    A = load("analyse_step0", os.path.join(repo, "validation/lf_chi2_pilot/analyse_step0.py"))
    G4 = load("g4_review", os.path.join(repo, "validation/lf_chi2_pilot/G4_review_20261124/g4_review.py"))
    OT = load("optics_tools", os.path.join(repo, "scripts/optics_tools.py"))
    si = json.load(open(os.path.join(repo, "systems/KDP_a_Fdd2/system_info.json")))
    Rt = np.array(si["frame"]["rotation_to_reference_frame"]["R"])
    res = json.load(open(resf))
    doc = {"what": "G4 decision applied (Anantha 25 Nov 2026, DECISION.md): full-route d projected onto mm2; R_LF with "
                   "the projected numerator; G4 as written unchanged",
           "frame": "Fdd2 calculation frame x || a_o, y || b_o, z || c (polar axis); tetragonal frame d_t = R R R d_o, "
                    "R = rotation by -45 deg about c (system_info.json frame.rotation_to_reference_frame)",
           "inputs": {"analyse_step1_result": resf, "analyse_step1_result_md5": md5(resf),
                      "analyse_step1_verdict": res["verdict"], "runs_dir": runs},
           "pinned_md5": got, "script_md5": md5(os.path.abspath(__file__))}

    # 1. DFPT side: operations, projection, forbidden part
    dfpt, ops_ref = {}, None
    for k_, (job, label) in RUNS.items():
        abo = os.path.join(runs, job, "dfpt", f"{label}.abo")
        txt = open(abo).read()
        head, ds = G4.sections(txt)
        ov = G4.outvars_block(txt)
        nsym = G4.ints_after(ov, "nsym", 1)[0]
        syms = G4.symrels(ov, nsym)
        R, _, _ = G4.parse_lattice(ds[7])
        ops = [R.T @ S @ np.linalg.inv(R.T) for S in syms]
        orth = max(float(np.abs(O @ O.T - np.eye(3)).max()) for O in ops)
        offdiag = max(float(np.abs(O - np.diag(np.diag(O))).max()) for O in ops)
        diags = sorted(tuple(int(round(x)) for x in np.diag(O)) for O in ops)
        if k_ == "k6":
            ops_ref = ops
        full_b, pead_b = A.cart_d_blocks(abo)
        r = {"abo": abo, "abo_md5": md5(abo), "nsym": nsym, "cartesian_ops_diagonals": diags,
             "cartesian_ops_orthogonality_maxdev": orth, "cartesian_ops_offdiag_max": offdiag}
        for route, b in (("full", full_b), ("pead", pead_b)):
            d = tensor_from_block(b)
            P = project(d, ops)
            big = float(np.abs(d).max())
            forb = d - P
            allowed = [t for t in IDX if abs(P[t]) > 1e-9 * big]
            r[route] = {"largest_abs_pm_per_V": big,
                        "forbidden_part_max_abs_pm_per_V": float(np.abs(forb).max()),
                        "forbidden_part_max_rel_to_largest": float(np.abs(forb).max() / big),
                        "forbidden_nonzero_pm_per_V": {key(*t): float(forb[t]) for t in IDX if forb[t] != 0},
                        "allowed_change_by_projection_max_abs": float(max(abs(P[t] - d[t]) for t in allowed)),
                        "allowed_elements": sorted(key(*t) for t in allowed),
                        "d_mm2_projected": {c: float(P[int(c[0]) - 1, int(c[1]) - 1, int(c[2]) - 1]) for c in MM2},
                        "_d": d, "_P": P}
        rp = res["dfpt_points"][k_]
        r["printed_allowed_equal_RESULT_json_exactly"] = all(
            float(r[rt]["_d"][int(c[0]) - 1, int(c[1]) - 1, int(c[2]) - 1]) == rp[f][c]
            for rt, f in (("full", "d_full_DS7"), ("pead", "d_pead_DS8")) for c in MM2)
        r["projected_allowed_minus_RESULT_json_max_abs"] = max(
            abs(r[rt]["d_mm2_projected"][c] - rp[f][c]) for rt, f in (("full", "d_full_DS7"), ("pead", "d_pead_DS8"))
            for c in MM2)
        r["G4_as_written_RESULT_json"] = {"full": rp["sym_full"], "pead": rp["sym_pead"]}
        dfpt[k_] = r
    doc["dfpt_projection"] = {k_: {kk: ({x: y for x, y in v.items() if not x.startswith("_")} if isinstance(v, dict) and
                                        "_d" in v else v) for kk, v in r.items()} for k_, r in dfpt.items()}

    # 2. IPA side: own parse, checks against the analyse_step1 result
    rd = os.path.join(runs, "ipa", "run")
    ipa = {}
    for nbs in (440, 330, 220):
        comps = ALL18 if nbs == 440 else MM2
        dd, d, rows = ipa_tensor(rd, nbs, comps)
        ref = res["ipa"]["optic"][str(nbs)]["d_static"]
        P = project(d, ops_ref)
        ipa[nbs] = {"d_static_pm_per_V": dd, "row_energies_eV": rows,
                    "max_abs_diff_vs_analyse_step1": float(max(abs(dd[c] - ref[c]) for c in comps)),
                    "forbidden_part_max_abs": float(np.abs(d - P).max()), "_d": d}
    doc["ipa_reparse"] = {str(n): {x: y for x, y in v.items() if not x.startswith("_")} for n, v in ipa.items()}

    # 3. R_LF
    def rlf_block(dnum, dipa, label):
        big_num = float(np.abs(dnum).max())
        big_ipa = float(np.abs(dipa).max())
        comp = {}
        for c in MM2:
            t = tuple(int(x) - 1 for x in c)
            comp[c] = {"d_num": float(dnum[t]), "d_IPA": float(dipa[t]), "R_LF": float(dnum[t] / dipa[t]),
                       "num_rel_to_num_largest": float(abs(dnum[t]) / big_num),
                       "ipa_rel_to_ipa_largest": float(abs(dipa[t]) / big_ipa)}
        tD, tI = rotate(dnum), rotate(dipa)
        vD, vI = voigt(tD), voigt(tI)
        tet = {v: {"d_num": vD[v], "d_IPA": vI[v], "R_LF": (vD[v] / vI[v]) if abs(vI[v]) > 1e-12 else None}
               for v in vD if abs(vD[v]) > 1e-9 or abs(vI[v]) > 1e-9}
        pD, pI = OT.powder(dnum)[0], OT.powder(dipa)[0]
        return {"numerator": label, "per_component_Fdd2": comp, "tetragonal_voigt": tet,
                "R_LF_d36": tet["d36"]["R_LF"], "R_LF_d14": tet["d14"]["R_LF"],
                "dpar2_num": pD, "dpar2_IPA": pI, "R_LF_KP": float((pD / pI) ** 0.5)}

    def rotate(d):
        return np.einsum("il,jm,kn,lmn->ijk", Rt, Rt, Rt, d)

    k6 = dfpt["k6"]
    RL = {}
    for nbs in (440, 330, 220):
        RL[str(nbs)] = {"full_mm2_projected": rlf_block(k6["full"]["_P"], ipa[nbs]["_d"], "full DFPT, mm2-projected"),
                        "full_unprojected": rlf_block(k6["full"]["_d"], ipa[nbs]["_d"], "full DFPT as printed"),
                        "pead": rlf_block(k6["pead"]["_d"], ipa[nbs]["_d"], "PEAD (R4)")}
    doc["R_LF"] = RL
    rec = RL["440"]["full_mm2_projected"]
    sel_num = [c for c in MM2 if rec["per_component_Fdd2"][c]["num_rel_to_num_largest"] >= SEL]
    doc["R_LF_of_record"] = {
        "nband_sum": 440, "numerator": "full DFPT (usepead 0) 6^3, mm2-projected", "selected_components_G11": sel_num,
        "R_LF_Fdd2": {c: rec["per_component_Fdd2"][c]["R_LF"] for c in sel_num},
        "R_LF_d36": rec["R_LF_d36"], "R_LF_d14": rec["R_LF_d14"], "R_LF_KP": rec["R_LF_KP"],
        "band_trend_220_330_440": {q: [RL[n]["full_mm2_projected"][q] for n in ("220", "330", "440")]
                                   for q in ("R_LF_d36", "R_LF_d14", "R_LF_KP")},
        "band_trend_per_component": {c: [RL[n]["full_mm2_projected"]["per_component_Fdd2"][c]["R_LF"]
                                         for n in ("220", "330", "440")] for c in MM2},
        "KP_projected_minus_unprojected_rel": rec["R_LF_KP"] / RL["440"]["full_unprojected"]["R_LF_KP"] - 1.0,
        "analyse_step1_values_equal": {
            "R1": all(abs(rec["per_component_Fdd2"][c]["R_LF"] -
                          res["reported"]["R1_R_LF_per_component_Fdd2_frame"][c]["R_LF"]) < 1e-12 for c in sel_num),
            "d36_d14": abs(rec["R_LF_d36"] - res["reported"]["R2_tetragonal_and_KP"]["R_LF_d36"]) < 1e-12 and
            abs(rec["R_LF_d14"] - res["reported"]["R2_tetragonal_and_KP"]["R_LF_d14"]) < 1e-12,
            "KP_unprojected": abs(RL["440"]["full_unprojected"]["R_LF_KP"] -
                                  res["reported"]["R2_tetragonal_and_KP"]["R_LF_KP"]) < 1e-12}}

    # 4. sign over components >= 10 % of either tensor's largest
    sg = {}
    for c in MM2:
        v = rec["per_component_Fdd2"][c]
        if v["num_rel_to_num_largest"] >= SEL or v["ipa_rel_to_ipa_largest"] >= SEL:
            sg[c] = {"sign_num_ipa": [int(np.sign(v["d_num"])), int(np.sign(v["d_IPA"]))],
                     "same": bool(np.sign(v["d_num"]) == np.sign(v["d_IPA"])),
                     "num_rel": v["num_rel_to_num_largest"], "ipa_rel": v["ipa_rel_to_ipa_largest"]}
    doc["sign_check_either_tensor_10pct"] = {"components": sg, "all_same": all(x["same"] for x in sg.values()),
                                             "note": "information beside G11 (G11 as implemented selects on the DFPT "
                                                     "largest only and passes)"}
    k6f = dfpt["k6"]["full"]
    doc["G4_record"] = {
        "G4_as_written": res["gates"]["G4_dfpt_tensor"]["pass"],
        "k6_full_forbidden_rel": k6f["forbidden_part_max_rel_to_largest"],
        "k6_full_forbidden_max_abs_pm_per_V": k6f["forbidden_part_max_abs_pm_per_V"],
        "k6_forbidden_over_allowed": {c: k6f["forbidden_part_max_abs_pm_per_V"] / abs(k6f["d_mm2_projected"][c])
                                      for c in ("113", "223", "333")},
        "k6_pead_forbidden_rel": dfpt["k6"]["pead"]["forbidden_part_max_rel_to_largest"],
        "projection_allowed_change_max_abs_all_runs": max(dfpt[k_][r]["allowed_change_by_projection_max_abs"]
                                                          for k_ in dfpt for r in ("full", "pead")),
        "decision": "Anantha 25 Nov 2026 ~14:25 IST: 'Yes, symmetrise (Recommended)'; G4 full route FAIL as written; "
                    "explained ABINIT usepead-0 artefact; mm2-projected tensor used (allowed components unchanged)"}
    gates = {k_: v.get("pass") for k_, v in res["gates"].items() if k_ != "G10_ipa_bands_reported"}
    others = {k_: v for k_, v in gates.items() if k_ != "G4_dfpt_tensor"}
    doc["step1_verdict_under_decision"] = (
        "PASS under the G4 decision: G1-G3, G5-G9, G11 pass; G4 FAIL as written, mm2-projected numerator used "
        "(decided); G10 reported" if all(v is True for v in others.values()) and gates["G4_dfpt_tensor"] is False
        else "NOT PASS: " + json.dumps(gates))
    with open(out, "w") as f:
        json.dump(doc, f, indent=1)
    print(json.dumps({"verdict_analyse_step1": res["verdict"], "step1_verdict_under_decision":
                      doc["step1_verdict_under_decision"], "R_LF_of_record": doc["R_LF_of_record"],
                      "sign_check_either_tensor_10pct": doc["sign_check_either_tensor_10pct"],
                      "G4_record": doc["G4_record"],
                      "ipa_reparse_max_diff": {n: v["max_abs_diff_vs_analyse_step1"] for n, v in doc["ipa_reparse"].items()},
                      "ipa_forbidden": {n: v["forbidden_part_max_abs"] for n, v in doc["ipa_reparse"].items()},
                      "printed_allowed_equal_RESULT_json_exactly": {
                          k_: v["printed_allowed_equal_RESULT_json_exactly"] for k_, v in dfpt.items()},
                      "projected_allowed_minus_RESULT_json_max_abs": {
                          k_: v["projected_allowed_minus_RESULT_json_max_abs"] for k_, v in dfpt.items()},
                      "forbidden_rel_per_run": {k_: [v["full"]["forbidden_part_max_rel_to_largest"],
                                                     v["pead"]["forbidden_part_max_rel_to_largest"]]
                                                for k_, v in dfpt.items()}},
                     indent=1))


if __name__ == "__main__":
    main()
