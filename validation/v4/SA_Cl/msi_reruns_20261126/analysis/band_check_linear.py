#!/usr/bin/env python3
"""SA_Cl V4 linear optics: band-convergence check of the msi 10.8.3 band scan (656 / 816 / 1224 / 1632 at the NC
scissor), plus the variant table, from the optic_analysis.py (f0726aba) JSONs of record and their lin_lambda.py
1550-nm companions in results/stage3/SA_Cl/msi_reruns_ar1083/.

Criterion (reports/V4_PLAN_DRAFT_2026-11-17.md §5 "Band convergence", the one written for SA_Cl's 6 x nocc scan,
PLAN §6.2 / §6.3), applied as written, never loosened:
  over the last doubling, 3 x -> 6 x nocc (nband_sum 816 -> 1632, nocc 272):
    |Delta(Delta n)| < 0.002 and |Delta n_i| < 0.003 (each principal n) at 532 nm, 1064 nm and static (lowest omega),
    and eps_inf (principal eps at the lowest omega) changes < 0.5 % (relative, each principal value);
  if it fails, the result is reported, and more bands is Anantha's decision.
The 1224 -> 1632 and 656 -> 1632 steps and 1550 nm are reported for information only.
Also (information): the rerun (i) leg (10.8.3, 408 bands, guard 1e-10) against the guarded VM 10.0.3 legs, n and Delta n
at 532/1064/1550 nm and static (V4-C check 5 limit |Delta| < 1e-5), and the scissor variants at 1632.

usage: python3 band_check_linear.py DIR [--json OUT] [--txt OUT]   (DIR = results/stage3/SA_Cl/msi_reruns_ar1083)
"""
import argparse
import hashlib
import json
import os
import sys

NOCC = 272
LIM = dict(ddn=0.002, dn_i=0.003, eps_rel=0.005)
KEYS = ("1064", "532", "lowest_omega")          # criterion points
INFO_KEYS = ("1550", "546")
SCAN = {656: "optic_hse_nbs656", 816: "optic_hse_nbs816", 1224: "optic_hse_nbs1224", 1632: "optic_hse"}
VARIANTS = ["optic_hse", "optic_hse_plus300meV", "optic_hse_minus300meV", "optic_pbe", "optic_A3prod_gsr"]
VM = ["vm_optic_A3prod_gsr", "vm_optic_A3prod_wfk", "vm_optic_R", "vm_optic_A3ref", "vm_optic_A1ref"]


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
                frame=ra["frame"]["definition"], frame_source=ra["frame"]["source"], at=at)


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
    return dict(n_from=A["n_principal"], n_to=B["n_principal"], dn_i=dn_i, max_abs_dn_i=max(abs(x) for x in dn_i),
                delta_n_from=A["delta_n"], delta_n_to=B["delta_n"], d_delta_n=B["delta_n"] - A["delta_n"],
                d_delta_n_rel=(B["delta_n"] - A["delta_n"]) / A["delta_n"],
                eps_from=A["principal_eps"], eps_to=B["principal_eps"], eps_rel=eps,
                max_abs_eps_rel=max(abs(x) for x in eps))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dir")
    ap.add_argument("--json")
    ap.add_argument("--txt")
    a = ap.parse_args()
    R = {s: load(a.dir, s) for s in sorted(set(list(SCAN.values()) + VARIANTS + VM))}
    for nb, s in SCAN.items():
        if R[s]["nband_sum"] != nb or abs(R[s]["scissor_Ha"] - 0.051269) > 1e-12:
            sys.exit(f"STOP: {s}: nband_sum {R[s]['nband_sum']}, scissor {R[s]['scissor_Ha']}")
    out = dict(script=os.path.basename(__file__), script_md5=md5(__file__), nocc=NOCC, limits=LIM,
               criterion_source="reports/V4_PLAN_DRAFT_2026-11-17.md §5 'Band convergence' (proposed there 'to be "
                                "confirmed by Anantha'; PLAN §6.2 SA_Cl/SA_SO4 density row, §6.3 thresholds)",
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
    # ---- band scan
    steps = {}
    for lo, hi in ((816, 1632), (1224, 1632), (656, 1632), (656, 816), (816, 1224)):
        steps[f"{lo}->{hi}"] = {k: step(R[SCAN[lo]], R[SCAN[hi]], k) for k in KEYS + INFO_KEYS}
    out["band_steps"] = steps
    ld = steps["816->1632"]
    checks = []
    for k in KEYS:
        checks.append(dict(point=k, quantity="|Delta(Delta n)|", value=abs(ld[k]["d_delta_n"]), limit=LIM["ddn"],
                           verdict="PASS" if abs(ld[k]["d_delta_n"]) < LIM["ddn"] else "FAIL"))
        checks.append(dict(point=k, quantity="max |Delta n_i|", value=ld[k]["max_abs_dn_i"], limit=LIM["dn_i"],
                           verdict="PASS" if ld[k]["max_abs_dn_i"] < LIM["dn_i"] else "FAIL"))
    checks.append(dict(point="lowest_omega", quantity="max |rel. change of principal eps_inf|",
                       value=ld["lowest_omega"]["max_abs_eps_rel"], limit=LIM["eps_rel"],
                       verdict="PASS" if ld["lowest_omega"]["max_abs_eps_rel"] < LIM["eps_rel"] else "FAIL"))
    out["criterion_last_doubling_816_1632"] = checks
    out["band_verdict"] = "PASS" if all(c["verdict"] == "PASS" for c in checks) else "FAIL"
    # information: the same checks on 1224 -> 1632
    info = []
    s2 = steps["1224->1632"]
    for k in KEYS:
        info.append(dict(point=k, d_delta_n=s2[k]["d_delta_n"], max_abs_dn_i=s2[k]["max_abs_dn_i"],
                         max_abs_eps_rel=s2[k]["max_abs_eps_rel"]))
    out["info_1224_1632"] = info
    # ---- (i) msi 10.8.3 vs VM 10.0.3 (same input, 408 bands, guard); and VM routes
    def diff(sa, sb):
        o = {}
        for k in KEYS + INFO_KEYS:
            A, B = R[sa]["at"][k], R[sb]["at"][k]
            o[k] = dict(max_abs_n=max(abs(A["n_principal"][i] - B["n_principal"][i]) for i in range(3)),
                        abs_delta_n=abs(A["delta_n"] - B["delta_n"]))
        o["worst"] = max(max(v["max_abs_n"], v["abs_delta_n"]) for v in o.values())
        return o
    out["rerun_i_vs_vm"] = dict(pair="optic_A3prod_gsr (msi 10.8.3) vs vm_optic_A3prod_gsr (s3 10.0.3)", limit=1e-5,
                                **diff("optic_A3prod_gsr", "vm_optic_A3prod_gsr"))
    out["vm_routes_vs_R"] = {s: diff(s, "vm_optic_R")["worst"] for s in VM if s != "vm_optic_R"}
    # ---- PBE (guard) 408 -> 1632, same optic version (information)
    out["pbe_408_1632_info"] = {k: step(R["optic_A3prod_gsr"], R["optic_pbe"], k) for k in KEYS + INFO_KEYS}
    # ---- scissor variants at 1632
    out["scissor_variants_1632"] = {s: {k: dict(delta_n=R[s]["at"][k]["delta_n"], n=R[s]["at"][k]["n_principal"])
                                        for k in KEYS + INFO_KEYS}
                                    for s in ("optic_hse", "optic_hse_plus300meV", "optic_hse_minus300meV", "optic_pbe")}
    # ---- text
    L = []
    p = L.append
    p(f"SA_Cl V4 linear optics, msi ABINIT optic 10.8.3 (A3 production EVK; k 5x4x1; ecut 42 Ha; broadening 0.002 Ha)")
    p(f"Frame: {out['frame']} (source {out['frame_source']}); point group {out['pointgroup']} ({out['spacegroup']}): "
      f"eps diagonal, principal axes = x || a, y || b, z || c")
    p(f"script {out['script']} md5 {out['script_md5']}; inputs: optic_analysis.py f0726aba JSONs + lin_lambda.py 1550 nm")
    p("")
    p("Values (principal n ascending, axis of each; Delta n = n_max - n_min):")
    for s in ["optic_hse_nbs656", "optic_hse_nbs816", "optic_hse_nbs1224", "optic_hse", "optic_hse_plus300meV",
              "optic_hse_minus300meV", "optic_pbe", "optic_A3prod_gsr"] + VM:
        r = R[s]
        p(f"  {s:24s} nband_sum {r['nband_sum']:5d} scissor {r['scissor_Ha']:.10g} Ha optic {r['optic_version']}")
        for k in ("1064", "532", "1550", "lowest_omega"):
            t = tab[s][k]
            p(f"     {k:>12s} ({t['E_eV']:.5f} eV): n " + " ".join(f"{x:.5f}" for x in t['n_principal']) +
              f" along {'/'.join(t['principal_axes'])}; Delta n {t['delta_n']:.5f}; forbidden eps max "
              f"{t['forbidden_max_rel']:.1e} of max")
    p("")
    p(f"Band check (criterion of record, last doubling 816 -> 1632 = {816 / NOCC:g} x -> {1632 / NOCC:g} x nocc):")
    for c in checks:
        p(f"  {c['verdict']}  {c['point']:>12s} {c['quantity']}: {c['value']:.5f} (limit {c['limit']})")
    p(f"  BAND VERDICT: {out['band_verdict']}")
    p("Steps (information), Delta(Delta n) and max |Delta n_i|, at 1064 / 532 / 1550 nm / static, and eps_inf rel.:")
    for name, st in steps.items():
        p(f"  {name:>10s}: " + "; ".join(f"{k} {st[k]['d_delta_n']:+.5f} / {st[k]['max_abs_dn_i']:.5f}"
                                          for k in ("1064", "532", "1550", "lowest_omega")) +
          f"; eps_inf {st['lowest_omega']['max_abs_eps_rel'] * 100:.2f} %")
    p("")
    ri = out["rerun_i_vs_vm"]
    p(f"Rerun (i) msi 10.8.3 vs VM 10.0.3 (408 bands, guard): worst |Delta n| or |Delta(Delta n)| {ri['worst']:.2e} "
      f"(V4-C limit 1e-5)")
    p("VM routes vs R (408 bands, guard), worst n / Delta n difference: " +
      ", ".join(f"{k} {v:.2e}" for k, v in out["vm_routes_vs_R"].items()))
    pb = out["pbe_408_1632_info"]
    p("PBE (guard) 408 -> 1632 (information; 1.5 x -> 6 x nocc): " +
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
