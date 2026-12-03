#!/usr/bin/env python3
"""delta_geom.py -- item 3.6 step C.1 (DESIGN.md §6 outputs 5-6, §7 G8 and "How the result is read"): the geometry
sensitivity delta_geom(X) = X(optB88) / X(PBE-D3(BJ)) - 1 of every C.1 quantity, twice:
  O1 vs production: protocol-identical (optB88 NC scissor 0.0600998 Ha recomputed on the optB88 geometry);
  O2 vs production: geometry only (production NC scissor 0.0597507 Ha on the optB88 bands);
plus G8 (band check O3 -> O1, 462 -> 924, from validation/optic1083/reruns/scan_doubling.py) and the §7 reading.
Every number is read from a JSON named in the output (path + md5); nothing is typed here except the §7 limits
(5.0 = upper end of the x2 window around the measured 2.5 x KDP; G8 limit 5 %).

Frame: tensors in the calculation frame x || a, y || b, z = x cross y (Cc, point group m); d in pm/V, max|d| =
modulus of the complex d; Re d per component; n, Delta n = n_max - n_min (IPA, no local fields); SHG ratios to KDP
with the same protocol (ABINIT 10.8.3 optic (R+AR)/2, NC scissor); KDP keeps its PBE-D3(BJ) geometry.

usage (repo mirror root as cwd): python -I reports/item36_20261129/c/delta_geom.py --out-json J --out-txt T
"""
import argparse
import hashlib
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
C = "reports/item36_20261129/c"
F = dict(
    prod="results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json",
    prod_p300="results/stage3/SA_NO3/production_ar1083/optic_hse_plus300meV_analysis.json",
    prod_m300="results/stage3/SA_NO3/production_ar1083/optic_hse_minus300meV_analysis.json",
    O1="results/stage3/SA_NO3/optb88_ar1083/optic_hse_analysis.json",
    O2="results/stage3/SA_NO3/optb88_ar1083/optic_hse_prodsc_analysis.json",
    O3="results/stage3/SA_NO3/optb88_ar1083/optic_hse_nbs462_analysis.json",
    lin=f"{C}/c1_lin/lin1550.json",
    sc_prod="results/stage2/SA_NO3/scissor_nc.json", sc_opt="conv/optb88/SA_NO3/scissor_nc.json",
    pw_prod="validation/optic1083/s18/san_powder_benchmark.json",
    pw_O1=f"{C}/c1_powder/san_powder_benchmark_O1.json", pw_O2=f"{C}/c1_powder/san_powder_benchmark_O2.json",
    kb_prod="validation/optic1083/p6/kdpb_benchmarks.json", kb=f"{C}/c1_powder/powder_kdpb.json",
    pm_prod="validation/optic1083/s18/san_phase_matched.json",
    pm_O1=f"{C}/c1_pm/san_phase_matched_O1.json", pm_O2=f"{C}/c1_pm/san_phase_matched_O2.json",
    lf_prod="validation/optic1083/s18/san_pm_lf.json", lf=f"{C}/c1_pm/pm_lf_optb88.json",
    q2=f"{C}/c1_q2/q2_range.json",
    g8=f"{C}/c1_g8/scan_SA_NO3_optb88_steps.json", g8_prod="validation/optic1083/reruns/scan_SA_NO3_ar1083_steps.json",
)
PTS = [("1064", "1064 nm"), ("1550", "1550 nm"), ("static", "lowest omega 0.008163 eV")]
LIN = ["532", "546", "1064", "1550", "lowest_omega"]
COMP = ["d11", "d12", "d13", "d15", "d24", "d26", "d31", "d32", "d33", "d35"]
WIN_HI = 5.0


def md5(p):
    return hashlib.md5(open(os.path.join(REPO, p), "rb").read()).hexdigest()


def J(p):
    return json.load(open(os.path.join(REPO, p)))


def res(p):
    return J(p)["results"][0]


def dl(x, ref):
    return x / ref - 1 if ref else None


def blk(r, key):
    return r["chi2"]["static"] if key == "static" else r["chi2"]["at"][key]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--out-txt", required=True)
    A = ap.parse_args()
    R = {k: res(F[k]) for k in ("prod", "prod_p300", "prod_m300", "O1", "O2", "O3")}
    for k in ("O1", "O2", "O3"):
        if R[k]["system"]["name"] != "SA_NO3" or R[k]["chi2"]["route"] != "(R+AR)/2":
            raise SystemExit(f"STOP: {F[k]} is not the SA_NO3 (R+AR)/2 analysis")
    LN = J(F["lin"])["runs"]
    rows = []      # (group, quantity, prod, O1, O2, unit, source of prod)

    def add(group, q, p, o1, o2, unit, src):
        rows.append(dict(group=group, quantity=q, production=p, O1=o1, O2=o2, unit=unit, production_source=src,
                         delta_O1=dl(o1, p) if o1 is not None else None, delta_O2=dl(o2, p) if o2 is not None else None))

    # 1. Gamma gaps (scissor_nc.json; geometry property: O2 shares the optB88 bands, its scissor is production's)
    sp, so = J(F["sc_prod"]), J(F["sc_opt"])
    for k, lab in (("gap_pbe_eV", "E_g(PBE, QE NC, Gamma)"), ("gap_abinit_kopt_eV", "E_g(PBE, ABINIT psp8, Gamma)"),
                   ("gap_hse_eV", "E_g(HSE06, QE NC, Gamma)"), ("delta_hse_eV", "Delta_HSE^NC = HSE - PBE"),
                   ("delta_nc_eV", "delta_NC (|raw| < 0.0005 eV -> 0)"), ("scissor_eV", "scissor_NC (eV)"),
                   ("scissor_Ha", "scissor_NC (Ha) used in the optic input")):
        o2 = sp[k] if k.startswith("scissor") else so[k]
        add("gaps", lab, sp[k], so[k], o2, "eV" if k != "scissor_Ha" else "Ha", F["sc_prod"])
    # 2. d tensor
    for key, lab in PTS:
        bp, b1, b2 = blk(R["prod"], key), blk(R["O1"], key), blk(R["O2"], key)
        add("d", f"max|d| {lab}", bp["max_abs_d_pm_V"], b1["max_abs_d_pm_V"], b2["max_abs_d_pm_V"], "pm/V", F["prod"])
        rows[-1]["components"] = [bp["max_abs_d_component"], b1["max_abs_d_component"], b2["max_abs_d_component"]]
        for c in COMP:
            add(f"d_{key}", f"Re {c} {lab}", bp["d_pm_V"][c][0], b1["d_pm_V"][c][0], b2["d_pm_V"][c][0], "pm/V", F["prod"])
    # 3. Kleinman spreads at the lowest omega
    kl = {k: {x["voigt"]: x["spread"] for x in R[k]["chi2"]["kleinman_lowest_omega"] if x["status"] == "ok"}
          for k in ("prod", "O1", "O2")}
    for v in kl["prod"]:
        add("kleinman", f"Kleinman spread {v} (lowest omega)", kl["prod"][v], kl["O1"][v], kl["O2"][v], "fraction", F["prod"])
    # 4. principal n and Delta n
    for key in LIN:
        if key == "1550":
            ap_, a1, a2 = LN["prod"]["at_1550"], LN["O1"]["at_1550"], LN["O2"]["at_1550"]
            src = F["lin"] + " (lin1550.py on the archived production linopt, s1 archive)"
        else:
            ap_, a1, a2 = (R[k]["linear"]["at"][key] for k in ("prod", "O1", "O2"))
            src = F["prod"]
        lab = "static (lowest omega)" if key == "lowest_omega" else f"{key} nm"
        for i in range(3):
            add("n", f"n{i + 1} {lab}", ap_["n_principal"][i], a1["n_principal"][i], a2["n_principal"][i], "", src)
        add("dn", f"Delta n {lab}", ap_["delta_n"], a1["delta_n"], a2["delta_n"], "", src)
    # 5. powder (non-PM) vs KDP_a and KDP_b
    pp, p1, p2 = J(F["pw_prod"])["points"], J(F["pw_O1"])["points"], J(F["pw_O2"])["points"]
    kbp = J(F["kb_prod"])
    kb = J(F["kb"])["samples"]
    for key, lab in PTS:
        add("powder", f"<d_par^2> SA_NO3 {lab}", pp[key]["SA_NO3"]["d_par2"], p1[key]["SA_NO3"]["d_par2"],
            p2[key]["SA_NO3"]["d_par2"], "(pm/V)^2", F["pw_prod"])
        add("powder", f"powder ratio x KDP_a {lab}", pp[key]["powder_ratio"], p1[key]["powder_ratio"],
            p2[key]["powder_ratio"], "x KDP_a", F["pw_prod"])
        add("powder", f"powder ratio x KDP_b {lab}", kbp["powder_ratio"]["SA_NO3/KDP_b_ice"]["points"][key]["powder_ratio"],
            kb["O1"]["vs_KDP_b_ice"][key]["powder_ratio"], kb["O2"]["vs_KDP_b_ice"][key]["powder_ratio"], "x KDP_b",
            F["kb_prod"])
        add("powder", f"max|d| / d36(KDP_a) {lab}", pp[key]["max_abs_d_over_d36"], p1[key]["max_abs_d_over_d36"],
            p2[key]["max_abs_d_over_d36"], "", F["pw_prod"])
        add("powder", f"max|d| / d36(KDP_b) {lab}", kbp["max_abs_d_over_d36"]["SA_NO3/KDP_b_ice"]["points"][key]["ratio"],
            kb["O1"]["vs_KDP_b_ice"][key]["max_abs_d_over_d36"], kb["O2"]["vs_KDP_b_ice"][key]["max_abs_d_over_d36"], "",
            F["kb_prod"])
    # 6. PM ratios (information)
    mp, m1, m2 = J(F["pm_prod"])["ratios"], J(F["pm_O1"])["ratios"], J(F["pm_O2"])["ratios"]
    for k in ("SA_NO3/KDP_a_Fdd2", "SA_NO3/KDP_a_42m", "SA_NO3/KDP_a_42m_nexp", "SA_NO3/KDP_exp"):
        add("pm", f"PM ratio IPA {k}", mp[k]["total"], m1[k]["total"], m2[k]["total"], "x KDP", F["pm_prod"])
    lp, lo = J(F["lf_prod"])["ratios"], J(F["lf"])["samples"]
    for form in ("mul", "add"):
        add("pm", f"PM ratio LF{form} SA_NO3/KDP_a_Fdd2 (DFPT axes, main; production LF factors reused)",
            lp[f"LF{form} SA_NO3/KDP_a_Fdd2"]["total"],
            lo["O1"]["ratios"][f"LF{form} (dfpt axes)/KDP_a_Fdd2 LF{form}"]["total"],
            lo["O2"]["ratios"][f"LF{form} (dfpt axes)/KDP_a_Fdd2 LF{form}"]["total"], "x KDP_a", F["lf_prod"])
        add("pm", f"PM ratio LF{form} SA_NO3/KDP_a_Fdd2 (own IPA axes; production LF factors reused)",
            lp[f"LF{form} SA_NO3(IPA axes)/KDP_a_Fdd2"]["total"],
            lo["O1"]["ratios"][f"LF{form} (ipa axes)/KDP_a_Fdd2 LF{form}"]["total"],
            lo["O2"]["ratios"][f"LF{form} (ipa axes)/KDP_a_Fdd2 LF{form}"]["total"], "x KDP_a", F["lf_prod"])
    # 7. Q2 span (information)
    q = J(F["q2"])["runs"]
    for i, lab in enumerate(("lower end (smallest principal cut)", "upper end (n_max - n_min)")):
        add("q2", f"Q2 apparent Delta n span at 546 nm, {lab}", q["prod"]["span"][i], q["O1"]["span"][i],
            q["O2"]["span"][i], "", F["q2"] + " (production row recomputed = GONOGO_TABLE span)")
    # G8
    g8 = J(F["g8"])
    st = next(s for s in g8["steps"] if (s["a"], s["b"]) == (462, 924))
    g8p = next(s for s in J(F["g8_prod"])["steps"] if (s["a"], s["b"]) == (462, 924))
    G8 = dict(files=g8["files"], scissor_note="O3 and O1 share the optB88 NC scissor 0.0600998 Ha", points={})
    for p in ("1064", "1550", "static"):
        v = st["points"][p]
        G8["points"][p] = dict(max_abs_d_462=v["max_abs_d_a"], comp_462=v["comp_a"], max_abs_d_924=v["max_abs_d_b"],
                               comp_924=v["comp_b"], rel_change=v["rel_change"], meets_5pct=v["meets_5pct"],
                               worst_component=v["worst_component"],
                               worst_component_change_of_max=v["worst_component_change_of_max_b"],
                               re_sign_changes=v["re_sign_changes"], production_rel_change=g8p["points"][p]["rel_change"])
    G8["verdict"] = "PASS" if all(v["meets_5pct"] for v in G8["points"].values()) else "FAIL"
    # scissor +-0.3 eV sensitivity of production (comparison scale for the error budget)
    sc = {}
    for key, lab in PTS:
        b0 = blk(R["prod"], key)["max_abs_d_pm_V"]
        sc[f"max|d| {lab}"] = dict(plus300=dl(blk(R["prod_p300"], key)["max_abs_d_pm_V"], b0),
                                   minus300=dl(blk(R["prod_m300"], key)["max_abs_d_pm_V"], b0))
    for key in ("1064", "532", "546", "lowest_omega"):
        b0 = R["prod"]["linear"]["at"][key]["delta_n"]
        sc[f"Delta n {key}"] = dict(plus300=dl(R["prod_p300"]["linear"]["at"][key]["delta_n"], b0),
                                    minus300=dl(R["prod_m300"]["linear"]["at"][key]["delta_n"], b0))
    # §7 reading
    byq = {r["quantity"]: r for r in rows}
    ra1, rb1 = byq["powder ratio x KDP_a 1064 nm"], byq["powder ratio x KDP_b 1064 nm"]
    reading = dict(
        powder_1064_KDP_a=dict(production=ra1["production"], O1=ra1["O1"], O2=ra1["O2"], above_5_O1=ra1["O1"] > WIN_HI,
                               above_5_O2=ra1["O2"] > WIN_HI),
        powder_1064_KDP_b=dict(production=rb1["production"], O1=rb1["O1"], O2=rb1["O2"], above_5_O1=rb1["O1"] > WIN_HI,
                               above_5_O2=rb1["O2"] > WIN_HI))
    if ra1["O1"] > WIN_HI and rb1["O1"] > WIN_HI:
        reading["branch"] = ("SAN powder ratio stays above 5.0 x KDP_a (and x KDP_b): geometry is not the reason SAN lies "
                             "outside x2; the Q1 caveats stand as written")
    elif ra1["O1"] <= WIN_HI:
        reading["branch"] = ("ratio falls to 5.0 or below vs KDP_a: both values reported; the benchmark is geometry-sensitive "
                             "at the window's scale (information to Anantha)")
    else:
        reading["branch"] = ("above 5.0 vs KDP_a but 5.0 or below vs KDP_b: both values reported (geometry-sensitive "
                             "against KDP_b at the window's scale)")
    budget = {}
    for q_ in ("max|d| 1064 nm", "max|d| 1550 nm", "max|d| lowest omega 0.008163 eV", "Delta n 1064 nm", "Delta n 532 nm",
               "Delta n 546 nm", "Delta n 1550 nm", "Delta n static (lowest omega)", "powder ratio x KDP_a 1064 nm",
               "powder ratio x KDP_b 1064 nm", "<d_par^2> SA_NO3 1064 nm"):
        budget[q_] = dict(abs_delta_O1=abs(byq[q_]["delta_O1"]), delta_O1=byq[q_]["delta_O1"],
                          delta_O2=byq[q_]["delta_O2"])
    reading["error_budget_geometry_entry"] = budget
    reading["scissor_pm_0p3eV_production"] = sc
    out = dict(script="reports/item36_20261129/c/delta_geom.py",
               definition="delta_geom(X) = X(optB88) / X(PBE-D3(BJ) production) - 1; O1 = optB88 NC scissor "
                          "(protocol-identical), O2 = production scissor (geometry only)",
               frame="calculation frame x || a, y || b, z = x cross y (Cc, point group m); SHG ratios to KDP same protocol; "
                     "KDP geometry = production PBE-D3(BJ)",
               files={k: dict(path=v, md5=md5(v)) for k, v in F.items()}, rows=rows, G8=G8, reading=reading)
    json.dump(out, open(A.out_json, "w"), indent=1)

    def f(x, u=""):
        if x is None:
            return "-"
        return f"{x:.6g}"
    L = ["delta_geom = X(optB88)/X(production PBE-D3(BJ)) - 1; O1 protocol-identical (optB88 NC scissor), O2 geometry only "
         "(production scissor); frame: " + out["frame"],
         "files: " + "; ".join(f"{k} {v['path']} ({v['md5'][:8]})" for k, v in out["files"].items()), ""]
    L.append(f"{'quantity':<62} {'production':>12} {'O1':>12} {'O2':>12} {'d_O1 %':>9} {'d_O2 %':>9}")
    for r in rows:
        d1 = f"{100 * r['delta_O1']:+.2f}" if r["delta_O1"] is not None else "-"
        d2 = f"{100 * r['delta_O2']:+.2f}" if r["delta_O2"] is not None else "-"
        L.append(f"{r['quantity']:<62} {f(r['production']):>12} {f(r['O1']):>12} {f(r['O2']):>12} {d1:>9} {d2:>9}" +
                 (f"  [{'/'.join(r['components'])}]" if r.get("components") else ""))
    L += ["", f"G8 band check O3 (nbs462) -> O1 (nbs924), (max|d|_924 - max|d|_462)/max|d|_924, limit 5 %: {G8['verdict']}"]
    for p, v in G8["points"].items():
        L.append(f"  {p:>6}: {v['max_abs_d_462']:.4f} ({v['comp_462']}) -> {v['max_abs_d_924']:.4f} ({v['comp_924']}) "
                 f"{100 * v['rel_change']:+.2f} % (production {100 * v['production_rel_change']:+.2f} %); worst component "
                 f"{v['worst_component']} {100 * v['worst_component_change_of_max']:.1f} % of max; Re sign changes "
                 f"{', '.join(v['re_sign_changes']) or 'none'}")
    L += ["", "§7 reading: " + reading["branch"],
          f"  powder x KDP_a 1064 nm: production {ra1['production']:.4f}, O1 {ra1['O1']:.4f}, O2 {ra1['O2']:.4f}; "
          f"x KDP_b: production {rb1['production']:.4f}, O1 {rb1['O1']:.4f}, O2 {rb1['O2']:.4f} (limit 5.0)",
          "  geometry error-budget entry |delta_geom| (O1; O2 in brackets): " + "; ".join(
              f"{k} {100 * v['abs_delta_O1']:.2f} % [{100 * v['delta_O2']:+.2f} %]" for k, v in budget.items()),
          "  scale: production scissor +-0.3 eV: " + "; ".join(
              f"{k} {100 * v['minus300']:+.1f} / {100 * v['plus300']:+.1f} % (-0.3 / +0.3 eV)" for k, v in sc.items())]
    open(A.out_txt, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
