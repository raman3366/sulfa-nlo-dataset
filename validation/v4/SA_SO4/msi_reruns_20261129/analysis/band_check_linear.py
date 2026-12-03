#!/usr/bin/env python3
"""SA_SO4 V4 linear optics: band-convergence check of the msi 10.8.3 band scan (732 / 912 / 1368 / 1824 at the NC
scissor; and the PBE guard scan, information), plus the variant table, from the optic_analysis.py (f0726aba) JSONs of
record and their lin_lambda.py 1550-nm companions in results/stage3/SA_SO4/msi_reruns_ar1083/.

Copy of validation/v4/SA_Cl/msi_reruns_20261126/analysis/band_check_linear.py (md5 16128421) with SA_SO4 constants,
plus the HANDOVER Stage-3 band rule as the criterion of record (the rule of Anantha's ruling 2A for SA_Cl, 29 Nov 2026,
reports/decisions/2026-11-27_rulings_SA_ClO4_phonons_SA_Cl_bands.md item 2 / 2026-11-29 decisions), applied as
written, never loosened. Every difference is listed in DIFFS_vs_SA_Cl.txt.

Criterion of record (HANDOVER.md Stage 3 "Convergence": raise nband ~1.3x until Re eps at 1064/532 nm changes by < 1 %):
  last band step 1368 -> 1824 (x 1.333 = 4.5 -> 6 x nocc 304): max over xx, yy, zz of |rel. change of Re eps_ii| < 1 %
  at 1064 nm and at 532 nm (eps diagonal by symmetry, mmm); the last-step change of Delta n is quoted as the band
  uncertainty (ruling 2A). The ruling was given for SA_Cl: if SA_SO4 fails this rule the verdict is FAIL and the
  rows become an owner question (never extended to a failing case).
Information only, as for SA_Cl (reports/V4_PLAN_DRAFT_2026-11-17.md §5, proposed there 'to be confirmed by Anantha',
never confirmed; not adopted by ruling 2A): over the last doubling 912 -> 1824 (3 -> 6 x nocc):
    |Delta(Delta n)| < 0.002 and |Delta n_i| < 0.003 at 532 nm, 1064 nm and static, and eps_inf < 0.5 %.
Also (information): the rerun (i) leg (10.8.3, 456 bands, guard 1e-10) against the guarded VM 10.0.3 legs (V4-C check
5 limit |Delta| < 1e-5), the VM routes against R, the scissor variants at 1824 and the PBE guard band scan.

usage: python3 band_check_linear.py DIR [--json OUT] [--txt OUT]   (DIR = results/stage3/SA_SO4/msi_reruns_ar1083)
"""
import argparse
import hashlib
import json
import os
import sys

NOCC = 304
SCISSOR_NC = 0.0512653                          # results/stage2/SA_SO4/scissor_nc.json scissor_Ha
GUARD = 1.0e-10
LIM = dict(ddn=0.002, dn_i=0.003, eps_rel=0.005)  # V4 draft §5 (information)
HANDOVER_LIM = 0.01                             # HANDOVER Stage 3: Re eps at 1064/532 nm < 1 % (criterion of record)
KEYS = ("1064", "532", "lowest_omega")          # V4 draft points
HKEYS = ("1064", "532")                         # HANDOVER points
INFO_KEYS = ("1550", "546")
SCAN = {732: "optic_hse_nbs732", 912: "optic_hse_nbs912", 1368: "optic_hse_nbs1368", 1824: "optic_hse"}
PSCAN = {732: "optic_pbe_nbs732", 912: "optic_pbe_nbs912", 1368: "optic_pbe_nbs1368", 1824: "optic_pbe"}
LAST, PREV, HALF = 1824, 1368, 912
VARIANTS = ["optic_hse", "optic_hse_plus300meV", "optic_hse_minus300meV", "optic_pbe", "optic_A3prod_gsr"]
VM = ["vm_optic_A3prod_gsr", "vm_optic_A3prod_wfk", "vm_optic_R", "vm_optic_A3ref", "vm_optic_A1ref"]
DIAG = ("xx", "yy", "zz")
OFFD = ("yz", "xz", "xy")


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def load(d, stem):
    a = os.path.join(d, f"{stem}_analysis.json")
    b = os.path.join(d, f"{stem}_lin1550.json")
    ra = json.load(open(a))["results"][0]
    rb = json.load(open(b))
    at = dict(ra["linear"]["at"])
    for k in INFO_KEYS:
        at[k] = rb["linear"]["at"][k]
    for k in KEYS:                                   # the helper must reproduce the run of record exactly
        if at[k]["n_principal"] != rb["linear"]["at"][k]["n_principal"]:
            sys.exit(f"STOP: {b} differs from {a} at {k}")
    if ra["nan_gate"]["status"] != "PASS" or rb["nan_gate"]["status"] != "PASS":
        sys.exit(f"STOP: NaN gate not PASS for {stem}")
    op = ra["optic_parameters"]
    return dict(stem=stem, analysis_json=a, analysis_md5=md5(a), lin1550_json=b, lin1550_md5=md5(b),
                nband_sum=op["nband_sum"], scissor_Ha=op["scissor"], broadening_Ha=op["broadening"],
                optic_version=ra["shg_normalisation"]["optic_version"], nan_gate=ra["nan_gate"],
                pointgroup=ra["symmetry"]["pointgroup"], spacegroup=ra["symmetry"]["spacegroup"],
                frame=ra["frame"]["definition"], frame_source=ra["frame"]["source"], system=ra["system"], at=at)


def axes(at):
    """principal axis of each sorted principal value, as a Cartesian label (mmm: the axes are x, y, z)"""
    V = at["principal_axes_columns"]
    lab = []
    for j in range(3):
        col = [abs(V[i][j]) for i in range(3)]
        i = max(range(3), key=lambda i: col[i])
        lab.append("xyz"[i] + ("" if col[i] > 1 - 1e-9 else f"(~{col[i]:.6f})"))
    return lab


def step(a, b, key):
    """changes from run a to run b at one point"""
    A, B = a["at"][key], b["at"][key]
    dn_i = [B["n_principal"][i] - A["n_principal"][i] for i in range(3)]
    eps = [(B["principal_eps"][i] - A["principal_eps"][i]) / A["principal_eps"][i] for i in range(3)]
    re = {c: (B["re_eps"][c] - A["re_eps"][c]) / A["re_eps"][c] for c in DIAG}
    return dict(n_from=A["n_principal"], n_to=B["n_principal"], dn_i=dn_i, max_abs_dn_i=max(abs(x) for x in dn_i),
                delta_n_from=A["delta_n"], delta_n_to=B["delta_n"], d_delta_n=B["delta_n"] - A["delta_n"],
                d_delta_n_rel=(B["delta_n"] - A["delta_n"]) / A["delta_n"],
                eps_from=A["principal_eps"], eps_to=B["principal_eps"], eps_rel=eps,
                max_abs_eps_rel=max(abs(x) for x in eps),
                re_eps_diag_rel=re, max_abs_re_eps_diag_rel=max(abs(x) for x in re.values()),
                axes_from=axes(A), axes_to=axes(B))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dir")
    ap.add_argument("--json")
    ap.add_argument("--txt")
    a = ap.parse_args()
    R = {s: load(a.dir, s) for s in sorted(set(list(SCAN.values()) + list(PSCAN.values()) + VARIANTS + VM))}
    for nb, s in SCAN.items():
        if R[s]["nband_sum"] != nb or abs(R[s]["scissor_Ha"] - SCISSOR_NC) > 1e-12:
            sys.exit(f"STOP: {s}: nband_sum {R[s]['nband_sum']}, scissor {R[s]['scissor_Ha']}")
    for nb, s in PSCAN.items():
        if R[s]["nband_sum"] != nb or abs(R[s]["scissor_Ha"] - GUARD) > 1e-22:
            sys.exit(f"STOP: {s}: nband_sum {R[s]['nband_sum']}, scissor {R[s]['scissor_Ha']}")
    if R["optic_hse"]["system"]["nocc"] != NOCC or R["optic_hse"]["pointgroup"] != "mmm":
        sys.exit("STOP: nocc / point group")
    out = dict(script=os.path.basename(__file__), script_md5=md5(__file__), nocc=NOCC,
               criterion_of_record=dict(source="HANDOVER.md Stage 3 'Convergence' (nband ~1.3x: Re eps at 1064/532 nm "
                                               "< 1 %); the rule of Anantha's ruling 2A for SA_Cl (29 Nov 2026)",
                                        step=f"{PREV}->{LAST}", ratio=LAST / PREV, limit_rel=HANDOVER_LIM,
                                        points=list(HKEYS)),
               limits_v4_draft_information=LIM,
               v4_draft_source="reports/V4_PLAN_DRAFT_2026-11-17.md §5 'Band convergence' (proposed there 'to be "
                               "confirmed by Anantha', never confirmed; not adopted: ruling 2A uses the HANDOVER rule)",
               frame=R["optic_hse"]["frame"], frame_source=R["optic_hse"]["frame_source"],
               pointgroup=R["optic_hse"]["pointgroup"], spacegroup=R["optic_hse"]["spacegroup"],
               runs={s: {k: v for k, v in r.items() if k != "at"} for s, r in R.items()})
    # ---- table of values
    tab = {}
    for s, r in R.items():
        tab[s] = {k: dict(E_eV=r["at"][k]["E_eV"], re_eps=r["at"][k]["re_eps"], n_principal=r["at"][k]["n_principal"],
                          principal_axes=axes(r["at"][k]), delta_n=r["at"][k]["delta_n"],
                          principal_eps=r["at"][k]["principal_eps"],
                          forbidden_max_rel=r["at"][k]["symmetry"]["forbidden_computed_max_rel"],
                          im_eps_diag_max=r["at"][k]["im_eps_diag_max"])
                  for k in KEYS + INFO_KEYS}
    out["values"] = tab
    # ---- band scans
    pairs = ((PREV, LAST), (HALF, LAST), (732, LAST), (732, 912), (912, 1368))
    steps = {f"{lo}->{hi}": {k: step(R[SCAN[lo]], R[SCAN[hi]], k) for k in KEYS + INFO_KEYS} for lo, hi in pairs}
    psteps = {f"{lo}->{hi}": {k: step(R[PSCAN[lo]], R[PSCAN[hi]], k) for k in KEYS + INFO_KEYS} for lo, hi in pairs}
    out["band_steps"] = steps
    out["band_steps_pbe_information"] = psteps
    # criterion of record: HANDOVER Stage 3 on the last ~1.3x step
    hs = steps[f"{PREV}->{LAST}"]
    hchecks = [dict(point=k, quantity="max |rel. change of Re eps_ii| (xx, yy, zz)",
                    per_component=hs[k]["re_eps_diag_rel"], value=hs[k]["max_abs_re_eps_diag_rel"], limit=HANDOVER_LIM,
                    verdict="PASS" if hs[k]["max_abs_re_eps_diag_rel"] < HANDOVER_LIM else "FAIL") for k in HKEYS]
    out["criterion_handover_1368_1824"] = hchecks
    out["band_verdict_handover"] = "PASS" if all(c["verdict"] == "PASS" for c in hchecks) else "FAIL"
    out["band_uncertainty_last_step"] = {k: dict(d_delta_n=hs[k]["d_delta_n"], max_abs_dn_i=hs[k]["max_abs_dn_i"],
                                                 max_abs_eps_rel=hs[k]["max_abs_eps_rel"])
                                         for k in KEYS + INFO_KEYS}
    out["handover_information_other_points"] = {k: hs[k]["max_abs_re_eps_diag_rel"] for k in ("lowest_omega",) + INFO_KEYS}
    ps = psteps[f"{PREV}->{LAST}"]
    out["handover_pbe_scan_information"] = {k: dict(value=ps[k]["max_abs_re_eps_diag_rel"],
                                                    verdict="PASS" if ps[k]["max_abs_re_eps_diag_rel"] < HANDOVER_LIM
                                                    else "FAIL", d_delta_n=ps[k]["d_delta_n"])
                                            for k in HKEYS}
    # information: V4 draft §5 on the last doubling 912 -> 1824
    ld = steps[f"{HALF}->{LAST}"]
    checks = []
    for k in KEYS:
        checks.append(dict(point=k, quantity="|Delta(Delta n)|", value=abs(ld[k]["d_delta_n"]), limit=LIM["ddn"],
                           verdict="PASS" if abs(ld[k]["d_delta_n"]) < LIM["ddn"] else "FAIL"))
        checks.append(dict(point=k, quantity="max |Delta n_i|", value=ld[k]["max_abs_dn_i"], limit=LIM["dn_i"],
                           verdict="PASS" if ld[k]["max_abs_dn_i"] < LIM["dn_i"] else "FAIL"))
    checks.append(dict(point="lowest_omega", quantity="max |rel. change of principal eps_inf|",
                       value=ld["lowest_omega"]["max_abs_eps_rel"], limit=LIM["eps_rel"],
                       verdict="PASS" if ld["lowest_omega"]["max_abs_eps_rel"] < LIM["eps_rel"] else "FAIL"))
    out["v4_draft_last_doubling_912_1824_information"] = checks
    out["v4_draft_verdict_information"] = "PASS" if all(c["verdict"] == "PASS" for c in checks) else "FAIL"
    # principal-axis order at every band count, scissor and wavelength
    orders = {s: {k: "/".join(tab[s][k]["principal_axes"]) for k in KEYS + INFO_KEYS} for s in R}
    out["principal_axis_order"] = orders
    out["principal_axis_order_same_everywhere_msi"] = len({v for s in R if not s.startswith("vm_")
                                                           for v in orders[s].values()}) == 1
    # ---- (i) msi 10.8.3 vs VM 10.0.3 (same input, 456 bands, guard); and VM routes
    def diff(sa, sb):
        o = {}
        for k in KEYS + INFO_KEYS:
            A, B = R[sa]["at"][k], R[sb]["at"][k]
            o[k] = dict(max_abs_n=max(abs(A["n_principal"][i] - B["n_principal"][i]) for i in range(3)),
                        abs_delta_n=abs(A["delta_n"] - B["delta_n"]))
        o["worst"] = max(max(v["max_abs_n"], v["abs_delta_n"]) for v in o.values())
        return o
    out["rerun_i_vs_vm"] = dict(pair="optic_A3prod_gsr (msi 10.8.3) vs vm_optic_A3prod_gsr (s6 10.0.3)", limit=1e-5,
                                **diff("optic_A3prod_gsr", "vm_optic_A3prod_gsr"))
    out["rerun_i_vs_vm_wfk"] = dict(pair="optic_A3prod_gsr (msi 10.8.3) vs vm_optic_A3prod_wfk (s6 10.0.3, the "
                                         "comparator's reference leg)", limit=1e-5,
                                    **diff("optic_A3prod_gsr", "vm_optic_A3prod_wfk"))
    out["vm_routes_vs_R"] = {s: diff(s, "vm_optic_R")["worst"] for s in VM if s != "vm_optic_R"}
    # ---- PBE (guard) 456 -> 1824, same optic version (information)
    out["pbe_456_1824_info"] = {k: step(R["optic_A3prod_gsr"], R["optic_pbe"], k) for k in KEYS + INFO_KEYS}
    # ---- scissor variants at 1824
    out["scissor_variants_1824"] = {s: {k: dict(delta_n=R[s]["at"][k]["delta_n"], n=R[s]["at"][k]["n_principal"])
                                        for k in KEYS + INFO_KEYS}
                                    for s in ("optic_hse", "optic_hse_plus300meV", "optic_hse_minus300meV", "optic_pbe")}
    # ---- symmetry: forbidden off-diagonal components, worst over every run and point
    out["forbidden_max_rel_all"] = max(tab[s][k]["forbidden_max_rel"] for s in R for k in KEYS + INFO_KEYS)
    # ---- text
    L = []
    p = L.append
    sysi = R["optic_hse"]["system"]
    p(f"SA_SO4 V4 linear optics, msi ABINIT optic 10.8.3 (A3 production EVK; k {'x'.join(map(str, sysi['k_optics']))}; "
      f"ecut {sysi['ecut_Ha']} Ha; broadening 0.002 Ha)")
    p(f"Frame: {out['frame']} (source {out['frame_source']}); point group {out['pointgroup']} ({out['spacegroup']}): "
      f"eps diagonal, principal axes = x || a, y || b, z || c; forbidden eps_yz/xz/xy max "
      f"{out['forbidden_max_rel_all']:.1e} of the largest component (all runs, all points)")
    p(f"script {out['script']} md5 {out['script_md5']}; inputs: optic_analysis.py f0726aba JSONs + lin_lambda.py 1550 nm")
    p("")
    p("Values (principal n ascending, axis of each; Delta n = n_max - n_min):")
    for s in ["optic_hse_nbs732", "optic_hse_nbs912", "optic_hse_nbs1368", "optic_hse", "optic_hse_plus300meV",
              "optic_hse_minus300meV", "optic_pbe_nbs732", "optic_pbe_nbs912", "optic_pbe_nbs1368", "optic_pbe",
              "optic_A3prod_gsr"] + VM:
        r = R[s]
        p(f"  {s:24s} nband_sum {r['nband_sum']:5d} scissor {r['scissor_Ha']:.10g} Ha optic {r['optic_version']}")
        for k in ("1064", "532", "546", "1550", "lowest_omega"):
            t = tab[s][k]
            p(f"     {k:>12s} ({t['E_eV']:.5f} eV): n " + " ".join(f"{x:.5f}" for x in t['n_principal']) +
              f" along {'/'.join(t['principal_axes'])}; Delta n {t['delta_n']:.5f}; Re eps xx/yy/zz "
              + "/".join(f"{t['re_eps'][c]:.5f}" for c in DIAG) + f"; forbidden eps max {t['forbidden_max_rel']:.1e} of max")
    p("")
    p(f"Band check of record (HANDOVER Stage 3, ruling-2A rule): last step {PREV} -> {LAST} (x {LAST / PREV:.3f}; "
      f"{PREV / NOCC:g} -> {LAST / NOCC:g} x nocc {NOCC}), |rel. change of Re eps_ii| < 1 % at 1064 and 532 nm:")
    for c in hchecks:
        p(f"  {c['verdict']}  {c['point']:>6s} nm: " + ", ".join(f"{k} {v * 100:+.3f} %" for k, v in
                                                            c["per_component"].items()) +
          f"; max {c['value'] * 100:.3f} % (limit 1 %)")
    p(f"  BAND VERDICT (HANDOVER rule): {out['band_verdict_handover']}")
    p("  information, same step: static " + f"{out['handover_information_other_points']['lowest_omega'] * 100:.3f} %, "
      f"1550 nm {out['handover_information_other_points']['1550'] * 100:.3f} %, 546 nm "
      f"{out['handover_information_other_points']['546'] * 100:.3f} %")
    p("  band uncertainty (last-step change of Delta n): " +
      "; ".join(f"{k} {v['d_delta_n']:+.5f} (n_i up to {v['max_abs_dn_i']:.5f})"
                for k, v in out["band_uncertainty_last_step"].items()))
    p("  PBE scan, same rule (information): " + "; ".join(f"{k} nm {v['value'] * 100:.3f} % {v['verdict']} "
                                                          f"(dDelta n {v['d_delta_n']:+.5f})"
                                                          for k, v in out["handover_pbe_scan_information"].items()))
    p("")
    p(f"V4 draft §5 limits (information; never confirmed; last doubling {HALF} -> {LAST} = 3 -> 6 x nocc):")
    for c in checks:
        p(f"  {c['verdict']}  {c['point']:>12s} {c['quantity']}: {c['value']:.5f} (limit {c['limit']})")
    p(f"  V4 draft verdict (information): {out['v4_draft_verdict_information']}")
    p("Steps (information), Delta(Delta n) and max |Delta n_i|, at 1064 / 532 / 1550 nm / static, and eps_inf rel.:")
    for name, st in steps.items():
        p(f"  hse {name:>10s}: " + "; ".join(f"{k} {st[k]['d_delta_n']:+.5f} / {st[k]['max_abs_dn_i']:.5f}"
                                              for k in ("1064", "532", "1550", "lowest_omega")) +
          f"; eps_inf {st['lowest_omega']['max_abs_eps_rel'] * 100:.2f} %")
    for name, st in psteps.items():
        p(f"  pbe {name:>10s}: " + "; ".join(f"{k} {st[k]['d_delta_n']:+.5f} / {st[k]['max_abs_dn_i']:.5f}"
                                              for k in ("1064", "532", "1550", "lowest_omega")) +
          f"; eps_inf {st['lowest_omega']['max_abs_eps_rel'] * 100:.2f} %")
    p(f"Principal-axis order the same for every msi run and point: {out['principal_axis_order_same_everywhere_msi']} "
      f"({orders['optic_hse']['1064']})")
    p("")
    ri, rw = out["rerun_i_vs_vm"], out["rerun_i_vs_vm_wfk"]
    p(f"Rerun (i) msi 10.8.3 vs VM 10.0.3 (456 bands, guard): worst |Delta n| or |Delta(Delta n)| {ri['worst']:.2e} vs "
      f"gsr leg, {rw['worst']:.2e} vs wfk leg (V4-C limit 1e-5)")
    p("VM routes vs R (456 bands, guard), worst n / Delta n difference: " +
      ", ".join(f"{k} {v:.2e}" for k, v in out["vm_routes_vs_R"].items()))
    pb = out["pbe_456_1824_info"]
    p("PBE (guard) 456 -> 1824 (information; 1.5 x -> 6 x nocc): " +
      "; ".join(f"{k} dDn {pb[k]['d_delta_n']:+.5f}, max|dn_i| {pb[k]['max_abs_dn_i']:.5f}"
                for k in ("1064", "532", "1550", "lowest_omega")))
    txt = "\n".join(L) + "\n"
    sys.stdout.write(txt)
    if a.json:
        with open(a.json, "w") as f:
            json.dump(out, f, indent=1)
    if a.txt:
        with open(a.txt, "w") as f:
            f.write(txt)


if __name__ == "__main__":
    main()
