#!/usr/bin/env python3
"""Convergence and robustness tests T1-T7 of DESIGN.md section 9, criteria fixed before results (owner: "As
recommended", 26 Nov 2026, incl. the reviewer's absolute floor for the beta radius test). Reads results.json files of
the gate script / cpks_prod.py; NaN-safe (bare Cl-: beta = 0, ratio fields 0/0). Writes one verdict JSON per call.

T1 (R_c 15 vs 20 A, production charges + E2; relative to the 20 A value):
   alpha_iso <= 0.5 %, each principal alpha <= 1 %;
   cation: |beta_vec| <= 2 %, |beta|_F <= 3 %, angle(beta_vec) <= 3 deg, each beta criterion also passing when the
           absolute difference (|beta_vec| and |beta|_F: |d|; angle: the vector difference |d beta_vec|) is <= 1 % of the
           bare cation's |beta_vec| (P5; owner decision: "an absolute floor for the beta radius test (1 % of bare beta)");
   anion: |beta|_F <= 3 % (not gated for Cl-, whose beta is field-induced only: alpha only).
   Fail -> run 25 A (P6/A6), report the largest radius, flag the salt (the driver does the follow-up).
T2 (basis: aug-cc-pVDZ -> d-aug-cc-pVDZ and -> aug-cc-pVTZ, each vs aug-cc-pVDZ):
   alpha_iso and each principal alpha < 2 %; cation |beta_vec| and |beta|_F < 10 %; anions alpha only (beta reported).
T2b ((D+d) vs aug-cc-pVDZ): as T2.   T3 (wB97X-D vs CAM-B3LYP): no pass/fail; flag |d|beta_vec||/|beta_vec| > 25 % or
d alpha_iso > 5 %.   T5 (grid 6 vs 5): alpha_iso <= 0.1 %; |beta_vec|, |beta|_F <= 0.5 %.   T6 (DF vs conventional,
def2-SVP bare): alpha_iso and each principal alpha <= 0.1 %, |beta_vec| and |beta|_F <= 0.5 %.   T7 (point vs Gaussian
MM 1.0 A; 0.5 A reported): alpha_iso <= 1 %, |beta_vec| (cation) or |beta|_F (anion) <= 5 %.
TD-4 control (aug-cc-pVDZ with the ETB auxiliary set, optional): reported with T2/T2b.

usage: t_tests.py t1 --runs runs/SA_NO3 --salt SA_NO3 --json verdicts/T1_SA_NO3.json [--radius-pair 20,25]
       t_tests.py methods --runs runs --json verdicts/T_methods.json
       t_tests.py anions --runs runs --json verdicts/T_anions_basis.json
"""
import argparse, json, math, os, sys
import numpy as np


def load(path):
    if not os.path.exists(path):
        return None
    r = json.load(open(path))
    al = np.array(r["cpks"]["alpha_pkg"]["tensor_au"])
    al = 0.5 * (al + al.T)
    be = np.array(r["cpks"]["beta_A"]["tensor_au"])
    v = (np.einsum("ijj->i", be) + np.einsum("jij->i", be) + np.einsum("jji->i", be)) / 3
    return {"path": path, "alpha_iso": float(np.trace(al) / 3), "alpha_principal": np.linalg.eigvalsh(al).tolist(),
            "beta_vec": v.tolist(), "beta_vec_norm": float(np.linalg.norm(v)), "beta_frob": float(np.linalg.norm(be)),
            "label": r["meta"].get("label")}


def rel(x, ref):
    return None if ref == 0 or not math.isfinite(ref) else abs(x - ref) / abs(ref)


def angle(u, v):
    u, v = np.array(u), np.array(v)
    nu, nv = np.linalg.norm(u), np.linalg.norm(v)
    if nu == 0 or nv == 0:
        return None
    return float(np.degrees(np.arccos(np.clip(u @ v / (nu * nv), -1, 1))))


def compare(test, ref, kind, lim, floor=None):
    """Generic deltas of `test` vs `ref` with limits lim = dict(alpha_iso, alpha_principal, beta_vec, beta_frob,
    angle_deg) (None = not gated). floor: absolute beta floor (a.u.) or None."""
    d = {"ref": ref["path"], "test": test["path"],
         "alpha_iso_rel": rel(test["alpha_iso"], ref["alpha_iso"]),
         "alpha_principal_rel": [rel(t, r) for t, r in zip(test["alpha_principal"], ref["alpha_principal"])],
         "beta_vec_norm": [test["beta_vec_norm"], ref["beta_vec_norm"]],
         "beta_vec_norm_rel": rel(test["beta_vec_norm"], ref["beta_vec_norm"]),
         "beta_frob_rel": rel(test["beta_frob"], ref["beta_frob"]),
         "beta_vec_angle_deg": angle(test["beta_vec"], ref["beta_vec"]),
         "beta_vec_abs_diff": abs(test["beta_vec_norm"] - ref["beta_vec_norm"]),
         "beta_frob_abs_diff": abs(test["beta_frob"] - ref["beta_frob"]),
         "beta_vec_vector_diff": float(np.linalg.norm(np.array(test["beta_vec"]) - np.array(ref["beta_vec"])))}
    ok = {}

    def le(x, l):
        return None if l is None else (x is not None and x <= l)
    ok["alpha_iso"] = le(d["alpha_iso_rel"], lim.get("alpha_iso"))
    if lim.get("alpha_principal") is not None:
        ok["alpha_principal"] = all(x is not None and x <= lim["alpha_principal"] for x in d["alpha_principal_rel"])
    if kind == "cation" or lim.get("beta_frob_anion") is not None:
        for key, lk, absk in (("beta_vec", "beta_vec", "beta_vec_abs_diff"), ("beta_frob", "beta_frob",
                                                                               "beta_frob_abs_diff")):
            l = lim.get(lk) if kind == "cation" else (lim.get("beta_frob_anion") if key == "beta_frob" else None)
            if l is None:
                continue
            r_ = d[f"{key}_norm_rel" if key == "beta_vec" else "beta_frob_rel"]
            v = le(r_, l)
            if floor is not None and not v:
                v = d[absk] <= floor
                d[f"{key}_passed_by_floor"] = bool(v)
            ok[key] = v
        if kind == "cation" and lim.get("angle_deg") is not None:
            v = le(d["beta_vec_angle_deg"], lim["angle_deg"])
            if floor is not None and not v:
                v = d["beta_vec_vector_diff"] <= floor
                d["angle_passed_by_floor"] = bool(v)
            ok["angle"] = v
    d["checks"] = ok
    d["pass"] = all(v for v in ok.values() if v is not None)
    return d


T1_LIM_CAT = dict(alpha_iso=0.005, alpha_principal=0.01, beta_vec=0.02, beta_frob=0.03, angle_deg=3.0)
T1_LIM_AN = dict(alpha_iso=0.005, alpha_principal=0.01, beta_frob_anion=0.03)
T1_LIM_CL = dict(alpha_iso=0.005, alpha_principal=0.01)
T2_LIM_CAT = dict(alpha_iso=0.02, alpha_principal=0.02, beta_vec=0.10, beta_frob=0.10)
T2_LIM_AN = dict(alpha_iso=0.02, alpha_principal=0.02)
T5_LIM = dict(alpha_iso=0.001, beta_vec=0.005, beta_frob=0.005)
T6_LIM = dict(alpha_iso=0.001, alpha_principal=0.001, beta_vec=0.005, beta_frob=0.005)
T7_LIM_CAT = dict(alpha_iso=0.01, beta_vec=0.05)
T7_LIM_AN = dict(alpha_iso=0.01, beta_frob_anion=0.05)
# recorded with every methods/anions verdict (owner "As recommended" 26 Nov incl. the TD-4 caveat; DESIGN.md 13, 16)
NOTES = {
    "TD-4_caveat": "d-aug-cc-pVDZ (T2) and aug-cc-pV(D+d)Z (T2b) runs use PySCF's even-tempered (ETB) auxiliary set "
                   "(no JKFIT exists; cation naux 2822 / 2253 vs aug-cc-pVDZ-JKFIT 1276; the anions likewise), so their "
                   "deltas include the DF-basis change; T6 bounds the DF error only at def2-SVP; the optional TD-4 "
                   "control (TD4: aug-cc-pVDZ + ETB) isolates it",
    "T2_reading": "d-aug and aug-cc-pVTZ each compared with aug-cc-pVDZ (not sequentially); anions: alpha gated, beta "
                  "reported (DESIGN.md 9; reviewer items (c), (d) settled as written)",
    "follow_up": "a T2/T2b/T5 failure is recorded here and stops nothing; the 'if it fails' actions of DESIGN.md 9 (OD-8 "
                 "by cause, (D+d) or grid 6 throughout) need new production runs: the lead's decision"}


def t1(a):
    R = lambda rid: load(os.path.join(a.runs, rid, "results.json"))
    lo, hi = [float(x) for x in a.radius_pair.split(",")]
    ids = {(15.0, 20.0): ("P2", "P1", "A2", "A1"), (20.0, 25.0): ("P1", "P6", "A1", "A6")}[(lo, hi)]
    bare = R("P5")
    floor = 0.01 * bare["beta_vec_norm"] if bare else None
    out = {"salt": a.salt, "radii_A": [lo, hi], "reference_radius_A": hi if (lo, hi) == (20.0, 25.0) else 20.0,
           "floor_au": floor, "floor_rule": "1 % of the bare cation |beta_vec| (P5)"}
    pc, rc, pa, ra = (R(x) for x in ids)
    if (lo, hi) == (15.0, 20.0):
        out["cation"] = compare(pc, rc, "cation", T1_LIM_CAT, floor) if pc and rc else None
        out["anion"] = compare(pa, ra, "anion", T1_LIM_CL if a.salt == "SA_Cl" else T1_LIM_AN) if pa and ra else None
    else:   # 20 vs 25: reference = 25 A
        out["cation"] = compare(pc, rc, "cation", T1_LIM_CAT, floor) if pc and rc else None
        out["anion"] = compare(pa, ra, "anion", T1_LIM_CL if a.salt == "SA_Cl" else T1_LIM_AN) if pa and ra else None
    out["cation_pass"] = None if out["cation"] is None else out["cation"]["pass"]
    out["anion_pass"] = None if out["anion"] is None else out["anion"]["pass"]
    have = [x for x in (out["cation"], out["anion"]) if x is not None]
    need_both = (lo, hi) == (15.0, 20.0)
    out["pass"] = bool(out["cation_pass"] is not False and out["anion_pass"] is not False and
                       (len(have) == 2 if need_both else len(have) >= 1))
    json.dump(out, open(a.json, "w"), indent=1)
    print(f"T1 {a.salt} {lo:g}-{hi:g} cation {out['cation_pass']} anion {out['anion_pass']}")
    return 0


def methods(a):
    R = lambda rid: load(os.path.join(a.runs, "SA_NO3", rid, "results.json"))
    P1 = R("P1")
    out = {"T2": {}, "T2b": {}, "T3": {}, "T5": {}, "T6": {}, "T7": {}, "TD4_control": {}}
    for k, rid in (("d-aug embedded (M1)", "M1"), ("aug-cc-pVTZ embedded (M3)", "M3")):
        t = R(rid)
        out["T2"][k] = compare(t, P1, "cation", T2_LIM_CAT) if t and P1 else None
    bare, m2 = R("P5"), R("M2")
    out["T2"]["d-aug bare vs aug-cc-pVDZ bare (M2 vs P5)"] = compare(m2, bare, "cation", T2_LIM_CAT) \
        if m2 and bare else None
    t = R("M4")
    out["T2b"]["(D+d) cation (M4)"] = compare(t, P1, "cation", T2_LIM_CAT) if t and P1 else None
    t = R("M7")
    if t and P1:
        d = compare(t, P1, "cation", {})
        d["flag"] = bool((d["beta_vec_norm_rel"] or 0) > 0.25 or (d["alpha_iso_rel"] or 0) > 0.05)
        d["pass"] = None
        out["T3"]["wB97X-D vs CAM-B3LYP (M7)"] = d
    t = R("M5")
    out["T5"]["grid 6 vs 5 (M5)"] = compare(t, P1, "cation", T5_LIM) if t and P1 else None
    df_, cv = R("M9_df"), R("M9_conv")
    out["T6"]["conventional vs DF, def2-SVP bare (M9)"] = compare(cv, df_, "cation", T6_LIM) if cv and df_ else None
    for salt, kind, pre in (("SA_NO3", "cation", "P1"), ("SA_SO4", "anion", "A1"), ("SA_H2PO4", "anion", "A1")):
        ref = load(os.path.join(a.runs, salt, pre, "results.json"))
        for r_ in ("0.5", "1.0"):
            t = load(os.path.join(a.runs, salt, f"M8_{kind}_r{r_}", "results.json"))
            if t and ref:
                d = compare(t, ref, kind, T7_LIM_CAT if kind == "cation" else T7_LIM_AN)
                if r_ == "0.5":
                    d["pass_info_only"] = d.pop("pass")
                out["T7"][f"{salt} {kind} point vs Gaussian {r_} A"] = d
    t = R("TD4")
    if t and P1:
        d = compare(t, P1, "cation", {})
        d["pass"] = None
        out["TD4_control"]["aug-cc-pVDZ ETB aux vs JKFIT"] = d
    out["summary"] = {k: {n: (None if v is None else v.get("pass", v.get("pass_info_only"))) for n, v in sec.items()}
                      for k, sec in out.items()}
    out["notes"] = NOTES          # after the summary (strings, not verdicts)
    json.dump(out, open(a.json, "w"), indent=1)
    print(json.dumps(out["summary"], indent=1))
    return 0


def anions(a):
    out = {"T2": {}, "T2b": {}}
    for salt in ("SA_Cl", "SA_SO4", "SA_NO3", "SA_H2PO4", "SA_ClO4"):
        ref = load(os.path.join(a.runs, salt, "A1", "results.json"))
        for b, sec in (("daug", "T2"), ("tz", "T2"), ("dpdz", "T2b")):
            t = load(os.path.join(a.runs, salt, f"M10_{b}", "results.json"))
            if t is None:
                continue
            d = compare(t, ref, "anion", T2_LIM_AN) if ref else None
            out[sec][f"{salt} anion {b} vs aug-cc-pVDZ"] = d
    out["summary"] = {k: {n: (None if v is None else v["pass"]) for n, v in sec.items()} for k, sec in out.items()}
    out["notes"] = NOTES
    json.dump(out, open(a.json, "w"), indent=1)
    print(json.dumps(out["summary"], indent=1))
    return 0


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("t1")
    p.add_argument("--runs", required=True)
    p.add_argument("--salt", required=True)
    p.add_argument("--json", required=True)
    p.add_argument("--radius-pair", default="15,20")
    p = sp.add_parser("methods")
    p.add_argument("--runs", required=True)
    p.add_argument("--json", required=True)
    p = sp.add_parser("anions")
    p.add_argument("--runs", required=True)
    p.add_argument("--json", required=True)
    a = ap.parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(a.json)), exist_ok=True)
    sys.exit({"t1": t1, "methods": methods, "anions": anions}[a.cmd](a))


if __name__ == "__main__":
    main()
