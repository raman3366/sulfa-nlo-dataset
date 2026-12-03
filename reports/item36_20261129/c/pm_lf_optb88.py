#!/usr/bin/env python3
"""pm_lf_optb88.py -- item 3.6 step C.1: phase-matched (PM) large-particle powder ratio S_PM(SA_NO3)/S_PM(KDP_a_Fdd2)
at 1064 nm for the optB88-geometry runs, IPA and with the PRODUCTION static local-field (LF) factors.
INFORMATION ONLY (the plan criterion is the non-PM <d_par^2> ratio, PLAN.md 6.6).

LABEL: "production DFPT LF ratio reused, not recomputed on the optB88 geometry". No DFPT eps_inf(LF) exists on the
optB88 geometry (DESIGN.md §4 "Not in this item"). The per-axis static LF factors of production SA_NO3 (DFPT eps_inf
with local fields / IPA eps(0), both at the NC scissor 0.0597507 Ha, results/stage5/SA_NO3/eps_inf_lf_vs_ipa.json)
are applied to the optB88 IPA eps(w) exactly as validation/optic1083/s18/san_pm_lf.py (a87e936a) applies them to
production:
  form (i)  mul: eps_LF,ii(w) = A_ii(w) * r_i,  r_i = L_ii / A0_ii (production)
  form (ii) add: eps_LF,ii(w) = A_ii(w) + s_i,  s_i = L_ii - A0_ii (production)
  per principal axis i, via san_pm_lf.lf_tensor() imported unchanged, with
  axes "DFPT" (main, as production): U = production DFPT LF principal axes; the optB88 static IPA off-diagonal in
      that frame is replaced by 0 (= production's treatment: static axes rotated onto the production LF axes);
  axes "own IPA" (sensitivity): U = the optB88 run's own static IPA principal axes, with the production factors
      of its "IPA axes" variant, matched axis by axis (column overlap >= 0.99 with production's IPA axes, else STOP).
The target eps0_LF handed to lf_tensor is U diag(l) U^T with l = A0'_ii r_i (mul) or A0'_ii + s_i (add), A0' =
U^T eps_IPA,optB88(0) U; applied to production itself this reproduces san_pm_lf.json (control below). d(-2w;w,w) stays
the IPA (R+AR)/2 d(1064) of the run (no LF on d), as in production. KDP_a_Fdd2 (reference) is unchanged from
production (KDP not re-relaxed): its LF crystals are rebuilt exactly as san_pm_lf.py does and must reproduce
san_pm_lf.json.

Machinery: validation/optic1083/s18/san_phase_matched.py (abeb0eb3; biaxial eigenmodes, d_eff with E vectors,
Fibonacci + meridian locus integrals, S_PM = 3/8 J_I + 1/2 J_II, ratio()), loaded through san_pm_lf.py ->
analysis/quality_2026-11-17/pm_tables.py, all unchanged; same numerics (Fibonacci N 2,000,000, meridian nphi 2880).

Controls (STOP above 1e-9 relative on S_PM, J_I, J_II, max|d_eff|): self-test; production SA_NO3 IPA and
KDP_a_Fdd2 IPA vs san_phase_matched.json; KDP_a_Fdd2 LF (mul, add) vs san_pm_lf.json; production SA_NO3 LF through
this script's factor transfer (mul/add x DFPT/own-IPA axes) vs san_pm_lf.json SA_NO3_LF{mul,add}[_ipaaxes]; the
production ratios LF{mul,add} SA_NO3/KDP_a_Fdd2 vs san_pm_lf.json. Per sample: the IPA crystal must equal the
san_phase_matched.py CLI output for that sample (S_PM, J, max|d_eff|; 1e-12).

Frames: SA_NO3 calculation frame x || a, y || b, z = x cross y (Cc, point group m); KDP_a Fdd2 calculation frame.

usage (repo mirror root as cwd):
  python -I reports/item36_20261129/c/pm_lf_optb88.py --sample O1 JSON SPM_CLI_JSON [--sample O2 ...] \
      --out-json J --out-txt T
"""
import argparse
import hashlib
import importlib.util
import json
import math
import os
import platform
import sys
import time
from types import SimpleNamespace

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
SPL_PATH = os.path.join(REPO, "validation", "optic1083", "s18", "san_pm_lf.py")
_spec = importlib.util.spec_from_file_location("san_pm_lf", SPL_PATH)
spl = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(spl)
spm = spl.spm
REF_LF = "validation/optic1083/s18/san_pm_lf.json"
REF_SPM = "validation/optic1083/s18/san_phase_matched.json"
FRAME_S = "calculation frame x || a, y || b, z = x cross y (Cc, point group m)"
FRAME_K = "Fdd2 calculation frame x || a_o, y || b_o, z || c"
TOL = 1e-9
LABEL = "production DFPT LF ratio reused, not recomputed on the optB88 geometry"


def md5(p):
    return hashlib.md5(open(os.path.join(REPO, p), "rb").read()).hexdigest()


def stop(msg):
    sys.exit(f"[pm_lf_optb88] STOP: {msg}")


def base_of(r):
    L = r["linear"]["at"]
    d = r["chi2"]["at"]["1064"]["d_pm_V"]
    return dict(eps1=spm.eps_matrix(L["1064"]["re_eps"]), eps2=spm.eps_matrix(L["532"]["re_eps"]),
                eps0=spm.eps_matrix(L["lowest_omega"]["re_eps"]), d=spm.d_from_voigt({k: v[0] for k, v in d.items()}),
                d_im=spm.d_from_voigt({k: v[1] for k, v in d.items()}))


def regress(a, b):
    return spl.regress(a, b)


def angle(u, v):
    return math.degrees(math.acos(min(1.0, abs(float(np.dot(u, v))))))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", nargs=3, action="append", required=True, metavar=("LABEL", "JSON", "SPM_CLI_JSON"))
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--out-txt", required=True)
    ap.add_argument("--nfib", type=int, default=2000000)
    ap.add_argument("--chunk", type=int, default=100000)
    ap.add_argument("--nphi", type=int, default=2880)
    A = ap.parse_args()
    NA = SimpleNamespace(nfib=A.nfib, chunk=A.chunk, nphi=A.nphi)
    t0 = time.time()
    st = spm.selftest(min(A.nfib, 1000000), A.chunk)
    if not st["ok"]:
        stop("san_phase_matched self-test failed")
    rlf = json.load(open(os.path.join(REPO, REF_LF)))
    rspm = json.load(open(os.path.join(REPO, REF_SPM)))
    LFI = {k: spl.lf_inputs(k) for k in ("SA_NO3", "KDP_a_Fdd2")}      # production; md5/consistency checks inside
    P, K = base_of(LFI["SA_NO3"]["r"]), base_of(LFI["KDP_a_Fdd2"]["r"])
    li, lk = LFI["SA_NO3"], LFI["KDP_a_Fdd2"]
    # ---- production per-axis factors (as san_pm_lf.lf_tensor computes them)
    fac = {}
    for mode, U in (("dfpt", li["U_lf"]), ("ipa", li["U_ipa"])):
        A0, Lm = U.T @ li["eps0_ipa"] @ U, U.T @ li["eps0_lf"] @ U
        fac[mode] = dict(U=U, a0=np.diag(A0), l=np.diag(Lm), r=np.diag(Lm) / np.diag(A0), s=np.diag(Lm) - np.diag(A0))

    def transfer(b, form, mode):
        if mode == "dfpt":
            U = fac["dfpt"]["U"]
            match = None
        else:
            w, U = np.linalg.eigh(b["eps0"])
            match = [angle(U[:, k], fac["ipa"]["U"][:, k]) for k in range(3)]
            if any(abs(float(np.dot(U[:, k], fac["ipa"]["U"][:, k]))) < 0.99 for k in range(3)):
                stop(f"own IPA axes do not match production IPA axes one to one: {match} deg")
        a0 = np.diag(U.T @ b["eps0"] @ U)
        lv = a0 * fac[mode]["r"] if form == "mul" else a0 + fac[mode]["s"]
        e0lf = U @ np.diag(lv) @ U.T
        e1 = spl.lf_tensor(b["eps1"], b["eps0"], e0lf, U, form, mode)
        e2 = spl.lf_tensor(b["eps2"], b["eps0"], e0lf, U, form, mode)
        e0 = spl.lf_tensor(b["eps0"], b["eps0"], e0lf, U, form, mode)
        ipa_ax = np.linalg.eigh(b["eps0"])[1]
        info = dict(form=spl.FORMS[form], axes=("production DFPT LF principal axes" if mode == "dfpt" else
                                                "own static IPA principal axes (production 'IPA axes' factors)"),
                    axes_columns=[[round(float(x), 6) for x in U[:, k]] for k in range(3)],
                    own_ipa_axes_vs_production_lf_axes_deg=[angle(ipa_ax[:, k], li["U_lf"][:, k]) for k in range(3)],
                    own_ipa_axes_vs_production_ipa_axes_deg=[angle(ipa_ax[:, k], li["U_ipa"][:, k]) for k in range(3)],
                    axis_match_deg=match, a0=a0.tolist(), factor=fac[mode]["r"].tolist(), shift=fac[mode]["s"].tolist(),
                    eps_lf0_target=lv.tolist(), check_w0=float(np.max(np.abs(e0 - e0lf))),
                    eps_1064=e1.tolist(), eps_532=e2.tolist(), **spl.eps_report(e1, e2))
        return e1, e2, info

    def run(name, b, e1, e2, frame, note):
        cr = spm.crystal(name, e1, e2, b["d"], b["d_im"], frame=frame, note=note)
        S = spl.run_crystal(cr, NA, planes=False)
        print(f"{name}: S_PM {S['S_PM']:.6e} ({time.time() - t0:.0f} s)", flush=True)
        return S

    res, info, control = {}, {}, {}
    # ---- controls
    res["KDP_a_Fdd2"] = run("KDP_a_Fdd2", K, K["eps1"], K["eps2"], FRAME_K, "IPA (control)")
    control["KDP_a_Fdd2 IPA vs san_phase_matched.json"] = regress(res["KDP_a_Fdd2"], rspm["crystals"]["KDP_a_Fdd2"])
    res["SA_NO3_prod"] = run("SA_NO3_prod", P, P["eps1"], P["eps2"], FRAME_S, "production IPA (control)")
    control["SA_NO3 production IPA vs san_phase_matched.json"] = regress(res["SA_NO3_prod"], rspm["crystals"]["SA_NO3"])
    for form in spl.FORMS:
        e1 = spl.lf_tensor(K["eps1"], lk["eps0_ipa"], lk["eps0_lf"], lk["U_lf"], form, "dfpt")
        e2 = spl.lf_tensor(K["eps2"], lk["eps0_ipa"], lk["eps0_lf"], lk["U_lf"], form, "dfpt")
        t = f"KDP_a_Fdd2_LF{form}"
        res[t] = run(t, K, e1, e2, FRAME_K, f"LF {spl.FORMS[form]} (production, unchanged)")
        info[t] = dict(form=spl.FORMS[form], **spl.eps_report(e1, e2))
        control[f"{t} vs san_pm_lf.json"] = regress(res[t], rlf["crystals"][t])
        for mode in ("dfpt", "ipa"):
            t = f"SA_NO3_prod_LF{form}_{mode}"
            e1, e2, info[t] = transfer(P, form, mode)
            res[t] = run(t, P, e1, e2, FRAME_S, f"control: factor transfer onto production itself ({mode} axes)")
            ref = rlf["crystals"][f"SA_NO3_LF{form}" + ("" if mode == "dfpt" else "_ipaaxes")]
            control[f"{t} vs san_pm_lf.json SA_NO3_LF{form}{'' if mode == 'dfpt' else '_ipaaxes'}"] = regress(res[t], ref)
        r_now = spm.ratio(res[f"SA_NO3_prod_LF{form}_dfpt"], res[f"KDP_a_Fdd2_LF{form}"])["total"]
        r_ref = rlf["ratios"][f"LF{form} SA_NO3/KDP_a_Fdd2"]["total"]
        control[f"ratio LF{form} SA_NO3/KDP_a_Fdd2 vs san_pm_lf.json"] = abs(r_now / r_ref - 1)
    r_now = spm.ratio(res["SA_NO3_prod"], res["KDP_a_Fdd2"])["total"]
    control["ratio IPA SA_NO3/KDP_a_Fdd2 vs san_phase_matched.json"] = abs(
        r_now / rspm["ratios"]["SA_NO3/KDP_a_Fdd2"]["total"] - 1)
    if max(control.values()) > TOL:
        stop(f"controls failed: {control}")
    print(f"controls PASS, max rel dev {max(control.values()):.1e}", flush=True)
    # ---- samples
    samples = {}
    for lab, js, cli in A.sample:
        r = spm.load(os.path.join(REPO, js), "SA_NO3")
        b = base_of(r)
        t = f"SA_NO3_{lab}"
        res[t] = run(t, b, b["eps1"], b["eps2"], FRAME_S, f"{lab} IPA")
        C = json.load(open(os.path.join(REPO, cli)))
        dcli = regress(res[t], C["crystals"]["SA_NO3"])
        if dcli > 1e-12:
            stop(f"{lab}: IPA crystal differs from the san_phase_matched.py CLI output {cli} by {dcli}")
        samples[lab] = dict(json=js, md5=md5(js), scissor_Ha=r["optic_parameters"]["scissor"],
                            nband_sum=r["optic_parameters"]["nband_sum"], cli_json=cli, cli_md5=md5(cli),
                            ipa_vs_cli_max_rel_dev=dcli, ratios={})
        rr = spm.ratio(res[t], res["KDP_a_Fdd2"])
        samples[lab]["ratios"]["IPA/KDP_a_Fdd2 IPA"] = rr
        for form in spl.FORMS:
            for mode in ("dfpt", "ipa"):
                tt = f"SA_NO3_{lab}_LF{form}_{mode}"
                e1, e2, info[tt] = transfer(b, form, mode)
                res[tt] = run(tt, b, e1, e2, FRAME_S, f"{lab}: {LABEL}; {spl.FORMS[form]}; {mode} axes")
                samples[lab]["ratios"][f"LF{form} ({mode} axes)/KDP_a_Fdd2 LF{form}"] = spm.ratio(
                    res[tt], res[f"KDP_a_Fdd2_LF{form}"])
    prod_ratios = {"IPA/KDP_a_Fdd2 IPA": spm.ratio(res["SA_NO3_prod"], res["KDP_a_Fdd2"])}
    for form in spl.FORMS:
        for mode in ("dfpt", "ipa"):
            prod_ratios[f"LF{form} ({mode} axes)/KDP_a_Fdd2 LF{form}"] = spm.ratio(
                res[f"SA_NO3_prod_LF{form}_{mode}"], res[f"KDP_a_Fdd2_LF{form}"])
    keep = ("total", "type_I", "type_II", "total_meridian", "total_D_vectors", "total_with_Im", "total_x_fresnel",
            "vs_measured", "within_factor_2", "factors_type_I", "factors_type_II")

    def slim(d):
        return {k: d[k] for k in keep}
    out = dict(script="reports/item36_20261129/c/pm_lf_optb88.py", label=LABEL,
               status="INFORMATION ONLY, APPROXIMATE (static LF, production factors transferred; IPA d unchanged)",
               reused=dict(san_pm_lf=dict(path="validation/optic1083/s18/san_pm_lf.py", md5=md5(
                   "validation/optic1083/s18/san_pm_lf.py")),
                   san_phase_matched=dict(path="validation/optic1083/s18/san_phase_matched.py",
                                          md5=md5("validation/optic1083/s18/san_phase_matched.py")),
                   pm_tables=dict(path="analysis/quality_2026-11-17/pm_tables.py",
                                  md5=md5("analysis/quality_2026-11-17/pm_tables.py")),
                   ref=dict(san_pm_lf_json=dict(path=REF_LF, md5=md5(REF_LF)),
                            san_phase_matched_json=dict(path=REF_SPM, md5=md5(REF_SPM)))),
               production_lf_inputs={k: dict(json=v["json"], json_md5=v["json_md5"], lf_json=v["lf_json"],
                                             lf_json_md5=v["lf_json_md5"], lf_case=v["lf_case"], scissor_Ha=v["scissor_Ha"])
                                     for k, v in LFI.items()},
               production_factors={m: dict(axes=[[round(float(x), 6) for x in f["U"][:, k]] for k in range(3)],
                                           factor=f["r"].tolist(), shift=f["s"].tolist()) for m, f in fac.items()},
               numerics=dict(nfib=A.nfib, nphi=A.nphi, chunk=A.chunk, host=platform.node(), python=sys.version.split()[0],
                             numpy=np.__version__, runtime_s=None),
               selftest=st, control=dict(max_rel_dev=control, limit=TOL, ok=True),
               frames=dict(SA_NO3=FRAME_S, KDP_a_Fdd2=FRAME_K), lf_crystals=info,
               crystals={k: {kk: v[kk] for kk in ("S_PM", "S_PM_complex", "n_principal_1064", "n_principal_532",
                                                   "delta_n_1064", "two_VX_deg_1064", "X_axis_calc_frame", "note")} |
                         {t: {kk: v[t][kk] for kk in ("J", "A", "d_PM_rms", "max_abs_d", "inv_nnn_eff")} for t in ("I", "II")}
                         for k, v in res.items()},
               production_ratios={k: slim(v) for k, v in prod_ratios.items()},
               samples={k: {**{kk: vv for kk, vv in v.items() if kk != "ratios"},
                            "ratios": {rk: slim(rv) for rk, rv in v["ratios"].items()}} for k, v in samples.items()},
               measured=dict(value=spm.MEASURED, window=[spm.MEASURED / spm.FACTOR, spm.MEASURED * spm.FACTOR],
                             source="Zhang et al., Chem. Sci. 2026, 17, 9930, Fig. 5c"))
    out["numerics"]["runtime_s"] = round(time.time() - t0, 1)
    json.dump(out, open(A.out_json, "w"), indent=1, default=float)
    L = [f"SAN PM powder ratio S_PM(SA_NO3)/S_PM(KDP_a_Fdd2), large-particle limit, 1064 nm; INFORMATION ONLY; LF rows: "
         f"'{LABEL}'",
         f"machinery san_phase_matched.py {md5('validation/optic1083/s18/san_phase_matched.py')[:8]}, san_pm_lf.py "
         f"{md5('validation/optic1083/s18/san_pm_lf.py')[:8]} (lf_tensor, run_crystal, lf_inputs), unchanged; Fibonacci "
         f"{A.nfib}, meridian nphi {A.nphi}; {out['numerics']['runtime_s']} s on {platform.node()}",
         f"self-test {'PASS' if st['ok'] else 'FAIL'} ({st['max_rel_dev']:.1e}); controls vs {REF_LF} "
         f"({md5(REF_LF)[:8]}) and {REF_SPM} ({md5(REF_SPM)[:8]}): max rel dev {max(control.values()):.1e} (limit {TOL:g}): PASS",
         "production per-axis LF factors (mul r_i, add s_i): " + "; ".join(
             f"{m} axes r {', '.join(f'{x:.6f}' for x in f['r'])} s {', '.join(f'{x:+.6f}' for x in f['s'])}"
             for m, f in fac.items()),
         "frames: SA_NO3 " + FRAME_S + "; KDP_a " + FRAME_K, ""]
    for lab, s in [("production (control)", dict(ratios=prod_ratios))] + list(samples.items()):
        hdr = lab if lab.startswith("production") else (f"{lab}: {s['json']} ({s['md5'][:8]}; scissor {s['scissor_Ha']} Ha); "
                                                       f"IPA crystal = CLI {s['cli_json']} (dev {s['ipa_vs_cli_max_rel_dev']:.1e})")
        L.append(hdr)
        for k, v in s["ratios"].items():
            L.append(f"  {k:<42} {v['total']:.4f} (x{v['vs_measured']:.3f} of 2.5; window 1.25-5.0 "
                     f"{'inside' if v['within_factor_2'] else 'OUTSIDE'}); type I {v['type_I']:.3f}, type II "
                     f"{v['type_II']:.3f}, meridian {v['total_meridian']:.4f}")
    L.append("")
    L.append("corrected index ellipsoids (n principal 1064 nm; dn(1064); own IPA axes vs production LF axes, deg):")
    for k, v in info.items():
        L.append(f"  {k:<28} n(1064) {', '.join(f'{x:.4f}' for x in v['n_1064'])}; dn {v['delta_n_1064']:.4f}" +
                 (f"; own IPA vs prod LF axes {', '.join(f'{x:.3f}' for x in v['own_ipa_axes_vs_production_lf_axes_deg'])}"
                  if "own_ipa_axes_vs_production_lf_axes_deg" in v else ""))
    open(A.out_txt, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
