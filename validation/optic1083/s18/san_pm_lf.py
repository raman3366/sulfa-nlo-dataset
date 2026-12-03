#!/usr/bin/env python3
"""Phase-matched (PM) powder SHG ratio SA_NO3/KDP_a (and SA_H2PO4/KDP_a) at 1064 nm with a STATIC local-field (LF)
correction of the dispersive IPA eps(w) (18 Nov 2026). INFORMATION ONLY and APPROXIMATE: the plan's acceptance stays
the non-phase-matched <d_par^2> powder ratio (PLAN.md 6.6); nothing in san_phase_matched.py, pm_tables.py or their
outputs is changed.

What is reused unchanged
------------------------
validation/optic1083/s18/san_phase_matched.py (biaxial eigenmodes, d_eff, Fibonacci and meridian locus integrals,
summary(), ratio(), self-test, load()) and analysis/quality_2026-11-17/pm_tables.py (principal_planes()), both imported
as modules (pm_tables loads san_phase_matched itself; that one module instance is used here). Same numerics as
san_phase_matched.json (Fibonacci N 2,000,000, meridian nphi 2880 x nth 1801, delta 0.04 of the f range).

Control (stop on failure)
-------------------------
The uncorrected SA_NO3, KDP_a_Fdd2 and KDP_a_42m crystals are rebuilt exactly as in san_phase_matched.main() and must
reproduce san_phase_matched.json (S_PM, J_I, J_II, max|d_eff|; rel. dev. <= 1e-9) and SA_NO3/KDP_a_Fdd2 = 0.700; the
uncorrected SA_H2PO4 must reproduce pm_tables.json (same quantities; SA_H2PO4/KDP_a_Fdd2 = 0.186), and the SA_NO3
principal-plane PM angles must reproduce pm_tables.json.

LF inputs
---------
Static eps_inf with local fields from DFPT (results/stage5/<sys>/.../eps_inf_lf_vs_ipa.json, scripts/dfpt_eps_lf.py):
the case whose scissor equals the optic run's scissor (NC HSE scissor on both sides: SA_NO3 0.0597507 Ha, KDP_a
0.0665493 Ha, SA_H2PO4 0.044926 Ha), checked here. IPA eps(0) = Re eps at the lowest optic frequency (0.00816 eV,
results[0].linear.at.lowest_omega of the same optic_hse_analysis.json that feeds the PM inputs; its md5 and values must
equal the 'ipa' block of the LF JSON). Off-diagonal DFPT elements below 1e-12 (numerical noise, symmetry-forbidden)
are set to 0 and the DFPT tensor is symmetrised.

Correction (per principal axis i of the DFPT LF tensor, each crystal in its own calculation frame)
------------------------------------------------------------------------------------------------
U = principal axes (columns) of eps_LF(0). In that frame A(w) = U^T eps_IPA(w) U, A0 = U^T eps_IPA(0) U,
L = U^T eps_LF(0) U (diagonal). Two bracketing forms, applied at 1064 nm and 532 nm:
  (i)  multiplicative  eps_LF,ii(w) = A_ii(w) * L_ii / A0_ii                 (off-diagonal: x sqrt(r_i r_j))
  (ii) additive        eps_LF,ii(w) = A_ii(w) - [A0_ii - L_ii]               (off-diagonal: unchanged)
Axis treatment ("DFPT axes", main): before the per-axis step the static IPA off-diagonal in the DFPT frame,
offdiag(A0), is replaced by offdiag(L) (= 0), i.e. the static IPA principal axes are rotated onto the DFPT LF axes
(SA_NO3 0.63 deg, SA_H2PO4 0.47 deg, KDP_a 0: mm2 fixes the axes), while the IPA's own frequency dependence of the
off-diagonal (axis dispersion between 0 and w) is kept. At w = 0 both forms give eps_LF(0) exactly (checked); form (ii)
is then identical to the full-tensor eps_IPA(w) - [eps_IPA(0) - eps_LF(0)].
Sensitivity ("IPA axes"): the same per-axis step on the static IPA principal axes with L = diag(U_IPA^T eps_LF(0)
U_IPA), i.e. the LF axis rotation ignored. KDP_a: both treatments coincide.
d(-2w;w,w) stays the IPA (R+AR)/2 tensor (no LF correction of d). The LF effect is static: its frequency dependence
between 0, 1.165 eV and 2.33 eV is not known and is bracketed only by the two forms.

usage (msi py env, repo mirror root as cwd):
  python -I validation/optic1083/s18/san_pm_lf.py --out-json validation/optic1083/s18/san_pm_lf.json \
      --out-txt validation/optic1083/s18/san_pm_lf.txt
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

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
PMT_PATH = os.path.join(REPO, "analysis", "quality_2026-11-17", "pm_tables.py")
_spec = importlib.util.spec_from_file_location("pm_tables", PMT_PATH)
pmt = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(pmt)
spm = pmt.spm            # validation/optic1083/s18/san_phase_matched.py, loaded once by pm_tables

S3 = "results/stage3"
S5 = "results/stage5"
SYS = {  # name: (system, optic analysis JSON, LF JSON, frame)
    "SA_NO3": ("SA_NO3", f"{S3}/SA_NO3/production_ar1083/optic_hse_analysis.json",
               f"{S5}/SA_NO3/eps_inf_lf_vs_ipa.json", "calculation frame x || a, y || b, z = x cross y (Cc, point group m)"),
    "KDP_a_Fdd2": ("KDP_a_Fdd2", f"{S3}/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json",
                   f"{S5}/KDP_a_Fdd2/s5_nc/eps_inf_lf_vs_ipa.json", "Fdd2 calculation frame x || a_o, y || b_o, z || c"),
    "SA_H2PO4": ("SA_H2PO4", f"{S3}/SA_H2PO4/production_ar1083/optic_hse_analysis.json",
                 f"{S5}/SA_H2PO4/hse_nc/eps_inf_lf_vs_ipa.json",
                 "calculation frame x || a, y || b, z = x cross y (Pc, point group m)"),
}
REF_SPM = "validation/optic1083/s18/san_phase_matched.json"
REF_PMT = "analysis/quality_2026-11-17/pm_tables.json"
FORMS = {"mul": "(i) multiplicative eps_IPA(w) * eps_LF(0)/eps_IPA(0) per axis",
         "add": "(ii) additive eps_IPA(w) - [eps_IPA(0) - eps_LF(0)] per axis"}
TOL = 1e-9


def stop(msg):
    sys.exit(f"[san_pm_lf] STOP: {msg}")


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def rp(p):
    return os.path.join(REPO, p)


def offd(M):
    return M - np.diag(np.diag(M))


def lf_tensor(eps_w, eps0_ipa, eps0_lf, U, form, axes_mode):
    """LF-corrected eps(w) in the calculation frame; per principal axis (columns of U)"""
    A = U.T @ eps_w @ U
    A0 = U.T @ eps0_ipa @ U
    L = U.T @ eps0_lf @ U
    At = A - offd(A0) + offd(L) if axes_mode == "dfpt" else A.copy()
    a0, lv = np.diag(A0), np.diag(L)
    if form == "mul":
        r = lv / a0
        B = np.sqrt(np.outer(r, r)) * At
    else:
        B = At - np.diag(a0 - lv)
    E = U @ B @ U.T
    return 0.5 * (E + E.T)


def xz_angle(v):
    """angle (deg) of an in-xz-plane axis from +x toward +z, folded to (-90, 90]"""
    a = math.degrees(math.atan2(v[2], v[0]))
    while a <= -90.0:
        a += 180.0
    while a > 90.0:
        a -= 180.0
    return a


def axis_angle(u, v):
    return math.degrees(math.acos(min(1.0, abs(float(np.dot(u, v))))))


def lf_inputs(name):
    system, js, lfj, frame = SYS[name]
    r = spm.load(rp(js), system)
    sc = float(r["optic_parameters"]["scissor"])
    lo = r["linear"]["at"]["lowest_omega"]
    e0_ipa = spm.eps_matrix(lo["re_eps"])
    J = json.load(open(rp(lfj)))
    cases = [c for c in J["cases"] if abs(float(c["scissor_Ha"]) - sc) < 5e-8]
    if len(cases) != 1:
        stop(f"{lfj}: no unique LF case with the optic scissor {sc} Ha")
    c = cases[0]
    if c["ipa"]["json"] != js or c["ipa"]["json_md5"] != md5(rp(js)):
        stop(f"{lfj}: IPA reference {c['ipa']['json']} / {c['ipa']['json_md5']} is not {js} / {md5(rp(js))}")
    dev_ipa = max(abs(float(c["ipa"]["eps_cart"][k]) - float(lo["re_eps"][k])) for k in lo["re_eps"])
    if dev_ipa > 1e-12:
        stop(f"{lfj}: IPA eps_cart differs from {js} lowest_omega by {dev_ipa}")
    M = np.array(c["dfpt"]["eps_matrix"], float)
    M = 0.5 * (M + M.T)
    M[np.abs(M) < 1e-12] = 0.0
    w, U = np.linalg.eigh(M)
    wi, Ui = np.linalg.eigh(e0_ipa)
    # match axes by largest overlap, report the rotation of each LF axis from the nearest IPA axis
    rot = [axis_angle(U[:, k], Ui[:, int(np.argmax(np.abs(Ui.T @ U[:, k])))]) for k in range(3)]
    return dict(r=r, json=js, json_md5=md5(rp(js)), lf_json=lfj, lf_json_md5=md5(rp(lfj)), lf_case=c["case"],
                scissor_Ha=sc, lf_scissor_Ha=float(c["scissor_Ha"]), lf_scissor_note=c["scissor_note"],
                E0_eV=lo["E_eV"], eps0_ipa=e0_ipa, eps0_lf=M, U_lf=U, U_ipa=Ui, lf_eig=w, ipa_eig=wi,
                lf_axis_rotation_deg=rot, frame=frame, ddb_md5=c["dfpt"]["ddb_md5"],
                anaddb_nc_md5=c["dfpt"]["anaddb_nc_md5"], lf_delta_n_pct=c["lf_change_pct"]["delta_n"],
                lf_eps_minus_1_mean_pct=c["lf_change_pct"]["eps_minus_1_mean"])


def eps_report(eps1, eps2):
    w1, v1 = np.linalg.eigh(eps1)
    w2 = np.linalg.eigvalsh(eps2)
    n1, n2 = np.sqrt(w1), np.sqrt(w2)
    return dict(n_1064=n1.tolist(), n_532=n2.tolist(), delta_n_1064=float(n1[2] - n1[0]),
                delta_n_532=float(n2[2] - n2[0]), X_axis_1064=[round(float(x), 6) for x in v1[:, 0]])


def run_crystal(cr, A, planes=True):
    fib = spm.fib_integrals(cr, A.nfib, A.chunk, use_E=True)
    fibD = spm.fib_integrals(cr, A.nfib // 4, A.chunk, use_E=False)
    mer = spm.meridian(cr, nphi=A.nphi, use_E=True)
    S = spm.summary(cr, fib, mer, fibD)
    # f_I, f_II along the three principal axes (1064 nm) and along the frame axes
    ax = np.stack([cr["X"], cr["Y"], cr["Z"], np.eye(3)[0], np.eye(3)[1], np.eye(3)[2]])
    ev = spm.evaluate(cr, ax, True)
    S["f_along_axes"] = {lab: dict(f_I=float(ev["I"]["f"][k]), f_II=float(ev["II"]["f"][k]))
                         for k, lab in enumerate(("X", "Y", "Z", "frame_x", "frame_y", "frame_z"))}
    if planes:
        S["principal_planes"] = [dict(type=p["type"], plane=p["plane"], theta_deg=p["theta_deg"], phi_deg=p["phi_deg"],
                                      abs_d_eff=p["abs_d_eff"], s_calc_frame=p["s_calc_frame"],
                                      rho_max_deg=p["rho_max_deg"],
                                      angle_to_frame_z_deg=p["angle_to_frame_z_deg"])
                                 for p in pmt.principal_planes(cr)]
    return S


def regress(a, b):
    devs = [abs(a["S_PM"] / b["S_PM"] - 1)] + [abs(a[t]["J"] / b[t]["J"] - 1) for t in ("I", "II")] + \
           [abs(a[t]["max_abs_d"]["value"] / b[t]["max_abs_d"]["value"] - 1) for t in ("I", "II")]
    return max(devs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--out-txt", required=True)
    ap.add_argument("--nfib", type=int, default=2000000)
    ap.add_argument("--chunk", type=int, default=100000)
    ap.add_argument("--nphi", type=int, default=2880)
    A = ap.parse_args()
    t0 = time.time()
    st = spm.selftest(min(A.nfib, 1000000), A.chunk)
    if not st["ok"]:
        stop("san_phase_matched self-test failed")
    ref_spm = json.load(open(rp(REF_SPM)))
    ref_pmt = json.load(open(rp(REF_PMT)))
    for k, p in (("SA_NO3", ref_spm["inputs"]["SA_NO3"]), ("KDP_a_Fdd2", ref_spm["inputs"]["KDP_a"])):
        if p["md5"] != md5(rp(SYS[k][1])):
            stop(f"{SYS[k][1]} md5 differs from the input of san_phase_matched.json")
    if ref_pmt["inputs"]["SA_H2PO4"]["json_md5"] != md5(rp(SYS["SA_H2PO4"][1])):
        stop(f"{SYS['SA_H2PO4'][1]} md5 differs from the input of pm_tables.json")

    LFI = {k: lf_inputs(k) for k in SYS}

    def uni(e):   # as san_phase_matched.main
        o = 0.5 * (e[0, 0] + e[1, 1])
        return np.diag([o, o, e[2, 2]])

    base = {}
    for k, li in LFI.items():
        L = li["r"]["linear"]["at"]
        d = li["r"]["chi2"]["at"]["1064"]["d_pm_V"]
        base[k] = dict(eps1=spm.eps_matrix(L["1064"]["re_eps"]), eps2=spm.eps_matrix(L["532"]["re_eps"]),
                       d=spm.d_from_voigt({kk: v[0] for kk, v in d.items()}),
                       d_im=spm.d_from_voigt({kk: v[1] for kk, v in d.items()}))
    kt = LFI["KDP_a_Fdd2"]["r"]["chi2"]["at"]["1064"]["kdp"]
    d42 = spm.d_from_voigt({"d14": kt["d14_t"][0], "d25": kt["d25_t"][0], "d36": kt["d36_t"][0]})
    d42i = spm.d_from_voigt({"d14": kt["d14_t"][1], "d25": kt["d25_t"][1], "d36": kt["d36_t"][1]})
    no1, ne1 = spm.zernike(1.064)
    no2, ne2 = spm.zernike(0.532)

    def make(name, sysk, eps1, eps2, note):
        b = base[sysk]
        return spm.crystal(name, eps1, eps2, b["d"], b["d_im"], frame=SYS[sysk][3], note=note)

    def make42(name, eps1, eps2, note):
        return spm.crystal(name, uni(eps1), uni(eps2), d42, d42i, frame="KDP tetragonal frame x_t || a_t, y_t || b_t, z || c",
                           note=note)

    # ---------------- control: uncorrected, must reproduce the recorded results
    res, crs, lfinfo = {}, {}, {}
    crs["SA_NO3"] = make("SA_NO3", "SA_NO3", base["SA_NO3"]["eps1"], base["SA_NO3"]["eps2"], "IPA (control)")
    crs["KDP_a_Fdd2"] = make("KDP_a_Fdd2", "KDP_a_Fdd2", base["KDP_a_Fdd2"]["eps1"], base["KDP_a_Fdd2"]["eps2"],
                             "IPA (control)")
    crs["KDP_a_42m"] = make42("KDP_a_42m", base["KDP_a_Fdd2"]["eps1"], base["KDP_a_Fdd2"]["eps2"],
                              "IPA -42m projection (control)")
    crs["SA_H2PO4"] = make("SA_H2PO4", "SA_H2PO4", base["SA_H2PO4"]["eps1"], base["SA_H2PO4"]["eps2"], "IPA (control)")
    crs["KDP_exp"] = spm.crystal("KDP_exp", np.diag([no1 ** 2, no1 ** 2, ne1 ** 2]), np.diag([no2 ** 2, no2 ** 2, ne2 ** 2]),
                                 spm.d_from_voigt({"d14": spm.KDP_D36_EXP, "d25": spm.KDP_D36_EXP, "d36": spm.KDP_D36_EXP}),
                                 frame="KDP tetragonal frame", note="experimental: d36 = d14 = 0.39 pm/V, Zernike n")
    for name in ("SA_NO3", "KDP_a_Fdd2", "KDP_a_42m", "SA_H2PO4", "KDP_exp"):
        res[name] = run_crystal(crs[name], A, planes=name in ("SA_NO3", "KDP_a_Fdd2", "SA_H2PO4"))
        print(f"{name}: done ({time.time() - t0:.0f} s)", flush=True)
    control = {}
    for name in ("SA_NO3", "KDP_a_Fdd2", "KDP_a_42m", "KDP_exp"):
        control[f"{name} vs san_phase_matched.json"] = regress(res[name], ref_spm["crystals"][name])
    for name in ("SA_H2PO4", "KDP_a_Fdd2"):
        control[f"{name} vs pm_tables.json"] = regress(res[name], ref_pmt["crystals"][name])
    r0 = spm.ratio(res["SA_NO3"], res["KDP_a_Fdd2"])["total"]
    r0_ref = ref_spm["ratios"]["SA_NO3/KDP_a_Fdd2"]["total"]
    control["ratio SA_NO3/KDP_a_Fdd2 vs san_phase_matched.json"] = abs(r0 / r0_ref - 1)
    for kk, rf in (("KDP_a_42m", "KDP_a_42m"), ("KDP_exp", "KDP_exp")):
        control[f"ratio SA_NO3/{kk} vs san_phase_matched.json"] = abs(
            spm.ratio(res["SA_NO3"], res[kk])["total"] / ref_spm["ratios"][f"SA_NO3/{rf}"]["total"] - 1)
    rh = spm.ratio(res["SA_H2PO4"], res["KDP_a_Fdd2"])["total"]
    rh_ref = ref_pmt["ratio_table"]["SA_H2PO4"]["vs_KDP_a_Fdd2"]
    control["ratio SA_H2PO4/KDP_a_Fdd2 vs pm_tables.json"] = abs(rh / rh_ref - 1)
    pp_dev = 0.0
    for nm in ("SA_NO3", "SA_H2PO4", "KDP_a_Fdd2"):
        a, b = res[nm]["principal_planes"], ref_pmt["crystals"][nm]["principal_planes"]
        if len(a) != len(b):
            stop(f"control principal planes {nm}: {len(a)} roots vs {len(b)} in pm_tables.json")
        for p, q in zip(a, b):
            if (p["type"], p["plane"]) != (q["type"], q["plane"]):
                stop(f"control principal planes {nm}: order differs from pm_tables.json")
            pp_dev = max(pp_dev, abs(p["theta_deg"] - q["theta_deg"]), abs(p["phi_deg"] - q["phi_deg"]),
                         abs(p["abs_d_eff"] - q["abs_d_eff"]))
    control["principal planes SA_NO3/SA_H2PO4/KDP_a_Fdd2 vs pm_tables.json (max abs deg or pm/V)"] = pp_dev
    if max(control.values()) > TOL or round(r0, 3) != 0.700:
        stop(f"control failed: {control}; SA_NO3/KDP_a_Fdd2 = {r0}")
    print(f"control PASS: SA_NO3/KDP_a_Fdd2 {r0:.6f} (recorded {r0_ref:.6f}); SA_H2PO4/KDP_a_Fdd2 {rh:.6f} "
          f"(recorded {rh_ref:.6f}); max dev {max(control.values()):.1e}", flush=True)

    # ---------------- LF-corrected crystals
    for sysk in ("SA_NO3", "KDP_a_Fdd2", "SA_H2PO4"):
        li, b = LFI[sysk], base[sysk]
        modes = ("dfpt", "ipa") if sysk != "KDP_a_Fdd2" else ("dfpt",)
        for mode in modes:
            U = li["U_lf"] if mode == "dfpt" else li["U_ipa"]
            for form in FORMS:
                e1 = lf_tensor(b["eps1"], li["eps0_ipa"], li["eps0_lf"], U, form, mode)
                e2 = lf_tensor(b["eps2"], li["eps0_ipa"], li["eps0_lf"], U, form, mode)
                e0 = lf_tensor(li["eps0_ipa"], li["eps0_ipa"], li["eps0_lf"], U, form, mode)
                tag = f"{sysk}_LF{form}" + ("" if mode == "dfpt" else "_ipaaxes")
                A0 = U.T @ li["eps0_ipa"] @ U
                Lm = U.T @ li["eps0_lf"] @ U
                A1 = U.T @ b["eps1"] @ U
                A2 = U.T @ b["eps2"] @ U
                w1, v1 = np.linalg.eigh(e1)
                lfinfo[tag] = dict(
                    system=sysk, form=FORMS[form], axes=("DFPT LF principal axes (static IPA off-diagonal in that frame "
                                                         "replaced by the LF one)" if mode == "dfpt" else
                                                         "static IPA principal axes (LF axis rotation ignored)"),
                    axes_columns=[[round(float(x), 6) for x in U[:, k]] for k in range(3)],
                    per_axis=[dict(eps_ipa_0=float(A0[k, k]), eps_lf_0=float(Lm[k, k]),
                                   factor=float(Lm[k, k] / A0[k, k]), shift=float(Lm[k, k] - A0[k, k]),
                                   eps_ipa_1064=float(A1[k, k]), eps_ipa_532=float(A2[k, k]),
                                   eps_corr_1064=float((U.T @ e1 @ U)[k, k]), eps_corr_532=float((U.T @ e2 @ U)[k, k]))
                              for k in range(3)],
                    check_w0_vs_eps_lf=float(np.max(np.abs(e0 - li["eps0_lf"]))),
                    eps_1064=e1.tolist(), eps_532=e2.tolist(),
                    X_axis_1064_vs_lf_X_deg=axis_angle(v1[:, 0], li["U_lf"][:, 0]),
                    **eps_report(e1, e2))
                crs[tag] = make(tag, sysk, e1, e2, f"LF {FORMS[form]}; {lfinfo[tag]['axes']}; d = IPA")
                res[tag] = run_crystal(crs[tag], A, planes=(mode == "dfpt"))
                print(f"{tag}: done ({time.time() - t0:.0f} s)", flush=True)
                if sysk == "KDP_a_Fdd2":
                    t42 = f"KDP_a_42m_LF{form}"
                    crs[t42] = make42(t42, e1, e2, f"-42m projection of KDP_a_Fdd2_LF{form}")
                    res[t42] = run_crystal(crs[t42], A, planes=False)
                    print(f"{t42}: done ({time.time() - t0:.0f} s)", flush=True)
    # ---------------- ratios
    keep = ("total", "type_I", "type_II", "total_meridian", "total_D_vectors", "total_with_Im", "total_x_fresnel",
            "factors_type_I", "factors_type_II", "type_I_share", "vs_measured", "within_factor_2")
    pairs = {  # key: (sample, reference, basis label)
        "control SA_NO3/KDP_a_Fdd2": ("SA_NO3", "KDP_a_Fdd2", "IPA both (= san_phase_matched.json 0.700)"),
        "control SA_NO3/KDP_a_42m": ("SA_NO3", "KDP_a_42m", "IPA both"),
        "control SA_NO3/KDP_exp": ("SA_NO3", "KDP_exp", "IPA sample vs experimental KDP"),
        "control SA_H2PO4/KDP_a_Fdd2": ("SA_H2PO4", "KDP_a_Fdd2", "IPA both (= pm_tables.json 0.186)"),
        "control SA_H2PO4/KDP_a_42m": ("SA_H2PO4", "KDP_a_42m", "IPA both"),
    }
    for f in FORMS:
        pairs[f"LF{f} SA_NO3/KDP_a_Fdd2"] = (f"SA_NO3_LF{f}", f"KDP_a_Fdd2_LF{f}", f"LF form {f} on both (MAIN)")
        pairs[f"LF{f} SA_NO3/KDP_a_42m"] = (f"SA_NO3_LF{f}", f"KDP_a_42m_LF{f}", f"LF form {f} on both; KDP -42m projection")
        pairs[f"LF{f} SA_NO3/KDP_exp"] = (f"SA_NO3_LF{f}", "KDP_exp", f"LF form {f} sample vs experimental KDP")
        pairs[f"LF{f} SA_NO3(IPA axes)/KDP_a_Fdd2"] = (f"SA_NO3_LF{f}_ipaaxes", f"KDP_a_Fdd2_LF{f}",
                                                      f"LF form {f} on both; SA_NO3 LF axis rotation ignored")
        pairs[f"LF{f} SA_NO3 only/KDP_a_Fdd2 IPA"] = (f"SA_NO3_LF{f}", "KDP_a_Fdd2",
                                                      "decomposition: LF on the sample only (NOT like-for-like)")
        pairs[f"LF{f} SA_NO3 IPA/KDP_a_Fdd2 LF only"] = ("SA_NO3", f"KDP_a_Fdd2_LF{f}",
                                                         "decomposition: LF on the reference only (NOT like-for-like)")
        pairs[f"LF{f} SA_H2PO4/KDP_a_Fdd2"] = (f"SA_H2PO4_LF{f}", f"KDP_a_Fdd2_LF{f}", f"LF form {f} on both")
        pairs[f"LF{f} SA_H2PO4/KDP_a_42m"] = (f"SA_H2PO4_LF{f}", f"KDP_a_42m_LF{f}",
                                              f"LF form {f} on both; KDP -42m projection")
        pairs[f"LF{f} SA_H2PO4(IPA axes)/KDP_a_Fdd2"] = (f"SA_H2PO4_LF{f}_ipaaxes", f"KDP_a_Fdd2_LF{f}",
                                                        f"LF form {f} on both; SA_H2PO4 LF axis rotation ignored")
    ratios = {}
    for k, (a, b, lab) in pairs.items():
        r = spm.ratio(res[a], res[b])
        ratios[k] = dict(sample=a, reference=b, basis=lab, **{kk: r[kk] for kk in keep})
    nonpm = ref_spm.get("nonpm_ratio_1064")

    def lfi_out(li):
        return {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in li.items() if k != "r"}
    out = dict(script="validation/optic1083/s18/san_pm_lf.py", script_md5=md5(os.path.abspath(__file__)),
               status=("INFORMATION ONLY, APPROXIMATE: static LF correction of the IPA eps(w) (no dispersion of the LF "
                       "effect), IPA d unchanged; the plan criterion (PLAN.md 6.6 non-PM <d_par^2> ratio) is unchanged"),
               reused=dict(san_phase_matched=dict(path="validation/optic1083/s18/san_phase_matched.py",
                                                  md5=md5(rp("validation/optic1083/s18/san_phase_matched.py"))),
                           pm_tables=dict(path="analysis/quality_2026-11-17/pm_tables.py", md5=md5(PMT_PATH)),
                           ref_json=dict(san_phase_matched=dict(path=REF_SPM, md5=md5(rp(REF_SPM))),
                                         pm_tables=dict(path=REF_PMT, md5=md5(rp(REF_PMT))))),
               method=__doc__.split("usage")[0].strip(),
               numerics=dict(nfib=A.nfib, nfib_D_vectors=A.nfib // 4, nphi=A.nphi, host=platform.node(),
                             python=sys.version.split()[0], numpy=np.__version__, runtime_s=None),
               selftest=st, control=dict(max_rel_dev=control, SA_NO3_over_KDP_a_Fdd2=r0, recorded=r0_ref,
                                         SA_H2PO4_over_KDP_a_Fdd2=rh, recorded_SA_H2PO4=rh_ref, ok=True),
               lf_inputs={k: lfi_out(v) for k, v in LFI.items()}, lf_crystals=lfinfo,
               crystals=res, ratios=ratios, nonpm_ratio_1064_unchanged=nonpm,
               measured=dict(value=spm.MEASURED, source="Zhang et al., Chem. Sci. 2026, 17, 9930, Fig. 5c"))
    out["numerics"]["runtime_s"] = round(time.time() - t0, 1)
    json.dump(out, open(A.out_json, "w"), indent=1, default=float)

    # ---------------- text
    L = ["SAN PM powder ratio with a STATIC local-field correction of the IPA eps(w) (18 Nov 2026; INFORMATION ONLY, "
         "APPROXIMATE; PLAN 6.6 non-PM criterion unchanged)",
         "PM machinery: san_phase_matched.py and pm_tables.py functions imported unchanged; S_PM = 3/8 J_I + 1/2 J_II, "
         "large-particle limit; d = IPA (R+AR)/2 d(1064) unchanged; frames: each crystal's own calculation frame",
         "LF correction per principal axis of the DFPT eps_inf(LF) tensor, same NC scissor on both sides: (i) "
         "eps(w) * eps_LF(0)/eps_IPA(0); (ii) eps(w) - [eps_IPA(0) - eps_LF(0)]; IPA eps(0) = lowest optic frequency "
         "0.00816 eV",
         f"self-test {('PASS' if st['ok'] else 'FAIL')} (max dev {st['max_rel_dev']:.1e}); control (no correction): "
         f"SA_NO3/KDP_a_Fdd2 {r0:.6f} = san_phase_matched.json {r0_ref:.6f}; SA_H2PO4/KDP_a_Fdd2 {rh:.6f} = "
         f"pm_tables.json {rh_ref:.6f}; max rel dev of S_PM, J, max|d_eff|, ratios {max(control.values()):.1e}; "
         f"principal-plane roots max dev {pp_dev:.1e}: PASS",
         f"numerics: Fibonacci {A.nfib}, meridian nphi {A.nphi}; {out['numerics']['runtime_s']} s on {platform.node()}",
         ""]
    L.append("LF inputs (DFPT eps_inf with local fields, static):")
    for k, li in LFI.items():
        L.append(f"  {k}: {li['lf_json']} case '{li['lf_case']}' (scissor {li['lf_scissor_Ha']} Ha = optic "
                 f"{li['scissor_Ha']} Ha); IPA {li['json']} (md5 {li['json_md5']}); principal eps IPA(0) "
                 f"{', '.join(f'{x:.5f}' for x in li['ipa_eig'])} -> LF {', '.join(f'{x:.5f}' for x in li['lf_eig'])}; "
                 f"LF axis rotation from IPA axes {', '.join(f'{x:.3f}' for x in li['lf_axis_rotation_deg'])} deg; "
                 f"recorded LF change of Delta n(0) {li['lf_delta_n_pct']:+.1f} %")
    L.append("")
    L.append("Corrected index ellipsoids (n principal at 1064 / 532 nm; Delta n = n_max - n_min):")
    order = ["SA_NO3", "SA_NO3_LFmul", "SA_NO3_LFadd", "SA_NO3_LFmul_ipaaxes", "SA_NO3_LFadd_ipaaxes",
             "KDP_a_Fdd2", "KDP_a_Fdd2_LFmul", "KDP_a_Fdd2_LFadd", "KDP_a_42m", "KDP_a_42m_LFmul", "KDP_a_42m_LFadd",
             "SA_H2PO4", "SA_H2PO4_LFmul", "SA_H2PO4_LFadd", "SA_H2PO4_LFmul_ipaaxes", "SA_H2PO4_LFadd_ipaaxes",
             "KDP_exp"]
    for nm in order:
        S = res[nm]
        extra = ""
        if nm in lfinfo:
            li = lfinfo[nm]
            fac = ", ".join("%.4f" % p["factor"] for p in li["per_axis"])
            sft = ", ".join("%+.4f" % p["shift"] for p in li["per_axis"])
            extra = (f"; per-axis factor {fac}, shift {sft}; check eps(0) = eps_LF(0) "
                     f"{li['check_w0_vs_eps_lf']:.1e}; X(1064) vs LF X axis {li['X_axis_1064_vs_lf_X_deg']:.3f} deg")
        L.append(f"  {nm:<24} n(1064) {', '.join(f'{x:.4f}' for x in S['n_principal_1064'])}; n(532) "
                 f"{', '.join(f'{x:.4f}' for x in S['n_principal_532'])}; dn(1064) {S['delta_n_1064']:.4f}; "
                 f"2V_X {S['two_VX_deg_1064']:.1f} deg; X {S['X_axis_calc_frame']}" + extra)
    L.append("")
    L.append("PM loci (type: present?, theta from X range/mean, acceptance A, d_PM rms pm/V, 1/(n1n2n3), J; "
             "f_I/f_II along X, Y, Z):")
    for nm in order:
        S = res[nm]
        parts = []
        for t in ("I", "II"):
            q = S[t]
            if not q["pm"] or not q["J"]:
                parts.append(f"type {t}: no PM")
                continue
            kp = q["KP68"]
            parts.append(f"type {t}: th {kp['theta_pm_spread_deg'][0]:.1f}-{kp['theta_pm_spread_deg'][1]:.1f} "
                         f"(mean {kp['theta_pm_mean_deg']:.1f}; roots/meridian {kp['roots_per_meridian_upper']}) A "
                         f"{q['A']:.3f} d_rms {q['d_PM_rms']:.4f} 1/nnn {q['inv_nnn_eff']:.4f} J {q['J']:.4e}")
        fa = S["f_along_axes"]
        L.append(f"  {nm:<24} " + "; ".join(parts) + f"; S_PM {S['S_PM']:.4e}; f_I X/Y/Z "
                 f"{fa['X']['f_I']:+.4f}/{fa['Y']['f_I']:+.4f}/{fa['Z']['f_I']:+.4f}, f_II "
                 f"{fa['X']['f_II']:+.5f}/{fa['Y']['f_II']:+.5f}/{fa['Z']['f_II']:+.5f}")
    L.append("")
    L.append("Principal-plane PM directions (pm_tables.principal_planes; theta from Z, phi from X toward Y, in each "
             "crystal's own 1064-nm principal axes; |d_eff| pm/V):")
    for nm in order:
        if "principal_planes" not in res[nm]:
            continue
        pp = res[nm]["principal_planes"]
        L.append(f"  {nm:<24} " + "; ".join(f"{p['type']} {p['plane']} th {p['theta_deg']:.2f} ph {p['phi_deg']:.2f} "
                                            f"|d| {p['abs_d_eff']:.3f}" for p in pp))
    L.append("")
    L.append("PM ratios S_PM(sample)/S_PM(reference) (large-particle limit) vs measured 2.5 x KDP (SAN only):")
    for k, r in ratios.items():
        fI, fII = r["factors_type_I"], r["factors_type_II"]
        L.append(f"  {k:<40} {r['total']:.3f}  [{r['basis']}] type I {r['type_I']:.3f}, type II {r['type_II']:.3f}, "
                 f"meridian {r['total_meridian']:.3f}, D vectors {r['total_D_vectors']:.3f}, x Fresnel "
                 f"{r['total_x_fresnel']:.3f}; I: d^2 {fI['d_PM2']:.3f} x acc {fI['acceptance']:.3f} x 1/nnn "
                 f"{fI['inv_nnn']:.3f}; II: d^2 {fII['d_PM2']:.3f} x acc {fII['acceptance']:.3f} x 1/nnn "
                 f"{fII['inv_nnn']:.3f}")
    if nonpm is not None:
        L.append(f"Context: non-PM <d_par^2> ratio (PLAN 6.6 criterion) {nonpm:.3f}, unchanged (d is not LF-corrected and "
                 f"the non-PM ratio does not use eps)")
    open(A.out_txt, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
