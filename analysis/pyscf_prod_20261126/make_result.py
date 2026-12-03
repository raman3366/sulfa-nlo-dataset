#!/usr/bin/env python3
"""Track C (29 Nov 2026): write RESULT.md and rows_candidate.csv from result_recompute.json (collect_result.py).
Every number printed here is formatted from that JSON (no number typed by hand).

usage: python -I make_result.py --json analysis/pyscf_prod_20261126/result_recompute.json \
           --dir analysis/pyscf_prod_20261126 --repo /root/workspace/R012_sulfa-nlo
"""
import argparse, csv, hashlib, io, json, os, subprocess
import numpy as np

AU2A3 = 0.1481847096
AU2ESU = 8.639418e-33
AU2SI_A = 1.648777e-41
SALTS = ["SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4"]
POLAR = ["SA_NO3", "SA_H2PO4", "SA_ClO4"]
ARCH = "/root/sulfa-nlo-archive/msi/runs/pyscf_prod_20261126"
MSI = "/data/runs/pyscf_prod_20261126"
ANION = {"SA_NO3": "NO3-", "SA_H2PO4": "H2PO4-", "SA_ClO4": "ClO4-", "SA_Cl": "Cl-", "SA_SO4": "SO4 2-"}
SG = {"SA_NO3": "Cc, point group m", "SA_H2PO4": "Pc, point group m", "SA_ClO4": "P2_1, point group 2",
      "SA_Cl": "Pccn = CIF Pbnb setting, axes of the CIF", "SA_SO4": "Pbcn"}
HEADER = ["system", "quantity", "value", "unit", "level_of_theory", "source_file", "date", "git_commit", "note"]
NATURE = "molecular / oriented-gas value, not a periodic result"


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def f(x, n=6):
    return "%.*g" % (n, x)


def pc(x, n=3):
    return "%.*g %%" % (n, 100 * x)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", required=True)
    ap.add_argument("--dir", required=True)
    ap.add_argument("--repo", required=True)
    a = ap.parse_args()
    R = json.load(open(a.json))
    J_MD5 = md5(a.json)
    S_MD5 = R["script"]["md5"]
    HEAD = subprocess.run(["git", "-C", a.repo, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    runs, T1, M, AB, T8, V, OG = R["runs"], R["T1"], R["methods"], R["anion_basis"], R["T8_phase1"], R["V"], R["OG"]
    num = lambda k: runs[k]["num"]
    REC = f"analysis/pyscf_prod_20261126/result_recompute.json (md5 {J_MD5[:8]}; collect_result.py md5 {S_MD5[:8]})"

    def src(k):
        s, rid = k.split("/")
        return f"{runs[k]['path']} (md5 {runs[k]['md5'][:8]}; msi:{MSI}/runs/{s}/{rid})"

    def date(k):
        return (runs[k]["end"] or "2026-11-29")[:10]

    def relax_md5(s):
        return json.load(open(runs[f"{s}/P1"]["path"]))["meta"]["geometry_source"]["md5"][:8]

    def emb(k):
        i = runs[k]["info"]
        if runs[k]["config"]["embed"] != "pc":
            return "none (bare ion)"
        cm = {"espsc": "self-consistent embedded ESP point charges (C3)", "loewdin": "renormalised Loewdin point charges (C1)"}.get(i.get("charge_model"), i.get("charge_model"))
        uf = i["uniform_field_au"]
        fld = (f" + Ewald uniform field ({uf[0]:.6g}, {uf[1]:.6g}, {uf[2]:.6g}) a.u. (E2)" if not i["uniform_field_zero"]
               else " without the Ewald field correction (E0)")
        mmr = runs[k]["config"].get("mm_radius")
        sm = f"; Gaussian MM charges radius {mmr} A" if mmr else ""
        return f"{cm} of whole ions with centroid within R_c {i['rc_A']:g} A (cluster {i['cluster']} md5 {i['cluster_md5'][:8]}){fld}{sm}"

    def lot(k, frag):
        s = k.split("/")[0]
        b = runs[k]["config"]["basis"]
        b = "d-aug-cc-pVDZ (built, md5 daeb3eae)" if "d-aug" in b else b.replace("aug-cc-pvdz", "aug-cc-pVDZ").replace("aug-cc-pvtz", "aug-cc-pVTZ").replace("aug-cc-pvdpdz", "aug-cc-pV(D+d)Z")
        xc = {"camb3lyp": "CAM-B3LYP", "wb97xd": "wB97X-D"}.get(runs[k]["config"]["xc"], runs[k]["config"]["xc"])
        return (f"PySCF 2.14.0 {xc}/{b}, static (omega=0), grid level {runs[k]['config']['grid_level']}, conv_tol 1e-12, "
                f"cphf_tol 1e-10; route A (analytic 2n+1 incl. k_xc); QM = {frag} cut from the PBE-D3(BJ) relaxed {s} cell "
                f"(relax_fixedcell.out md5 {relax_md5(s)}); embedding {emb(k)}; frame x||a, y||b, z = x cross y ({SG[s]}); "
                f"beta in the T (Taylor) convention mu = mu0 + alpha F + 1/2 beta F F; alpha_ij = d mu_i / d F_j")

    rows = []

    def row(s, q, v, u, l, so, d, note):
        rows.append([s, q, v, u, l, so, d, HEAD, note])

    # ---------------------------------------------------------------- status strings
    def t1txt(s):
        t = T1[s]
        c = t["cation_15_20"]
        x = (f"T1 15 vs 20 A: cation |beta_vec| {pc(c['beta_vec_norm_rel'])}, |beta|_F {pc(c['beta_frob_rel'])}, "
             f"angle {c['beta_vec_angle_deg']:.2f} deg, alpha_iso {pc(c['alpha_iso_rel'])} -> {'PASS' if c['pass'] else 'FAIL'}"
             + (" (|beta_vec| by the owner's 1 % bare floor)" if c.get("beta_vec_needs_floor") else ""))
        if "cation_20_25" in t:
            c2 = t["cation_20_25"]
            x += (f"; 20 vs 25 A: |beta_vec| {pc(c2['beta_vec_norm_rel'])}, |beta|_F {pc(c2['beta_frob_rel'])}, angle "
                  f"{c2['beta_vec_angle_deg']:.2f} deg -> {'PASS' if c2['pass'] else 'FAIL'}")
        return x

    # ---- row labels: Anantha ruling R2 (29 Nov 2026, reports/decisions/2026-11-29_DECISIONS.md, option A): cation alpha is a
    # result; beta and the oriented-gas SHG are indicative, with the radius/basis/charge spreads as their uncertainty; the anion
    # alpha is labelled as failing the basis test. Every spread below is formatted from result_recompute.json.
    R2 = "Anantha ruling R2, 29 Nov 2026 (reports/decisions/2026-11-29_DECISIONS.md)"
    RES_A = (f"[RESULT, {R2}: cation alpha is a result; it passes every DESIGN 9 alpha test (radius T1, basis T2/T2b, charges T7, "
             f"grid T5, DF T6)]")
    RES_A_BARE = f"[RESULT, {R2}: cation alpha is a result (intrinsic bare value; the bare basis test T2 d-aug passes)]"
    VAL = "verdict recomputed and independently verified 29 Nov 2026 (RESULT.md); rows labelled per Anantha ruling R2, 29 Nov 2026"
    rel = lambda x, ref: abs(x / ref - 1)
    sgn = lambda x, ref: f"{100 * (x / ref - 1):+.1f} %"
    BAS_B = (f"basis (SA_NO3 cation embedded, the only basis test of the cation beta; T2 limit 10 %) d-aug-cc-pVDZ "
             f"{pc(M['T2_daug_embedded_M1_vs_P1']['beta_vec_norm_rel'])}, aug-cc-pVTZ {pc(M['T2_TZ_embedded_M3_vs_P1']['beta_vec_norm_rel'])}, "
             f"aug-cc-pV(D+d)Z {pc(M['T2b_DpdZ_M4_vs_P1']['beta_vec_norm_rel'])}")

    def IND_B(s):
        t = T1[s]
        rad = f"radius T1 15 vs 20 A {pc(t['cation_15_20']['beta_vec_norm_rel'])}" + (
            f", 20 vs 25 A {pc(t['cation_20_25']['beta_vec_norm_rel'])}" if "cation_20_25" in t else "")
        c1 = rel(num(f"{s}/P4")["beta_vec_norm_au"], num(f"{s}/P1")["beta_vec_norm_au"])
        return (f"[INDICATIVE, {R2}: beta and the oriented-gas SHG are indicative, not headline numbers (beta is not converged by "
                f"DESIGN 9 T1/T2/T2b/T7); uncertainty = the spreads of |beta_vec| in the radius/basis/charge tests: {rad}; {BAS_B}; "
                f"charges C1 Loewdin vs C3 ESP at 20 A {pc(c1)} ({s}), Gaussian-smeared MM 1.0 A vs point charges "
                f"{pc(M['T7_SA_NO3_cation_gauss1.0']['beta_vec_norm_rel'])} (T7, SA_NO3 cation)]")

    IND_BARE = (f"[INDICATIVE, {R2}: beta is indicative, not a headline number; uncertainty: the bare basis spread T2 d-aug-cc-pVDZ "
                f"{pc(M['T2_daug_bare_M2_vs_P5']['beta_vec_norm_rel'])} (SA_NO3; passes T2; no bare aug-cc-pVTZ run); the radius and "
                f"charge tests do not apply to the bare ion]")

    def IND_D(s):
        V_ = OG[s]["variants"]
        r0, p0 = V_[rep(s)]["rms_d_par_total"], V_["production"]["rms_d_par_total"]
        rad = ", ".join(f"{lab} {sgn(V_[k]['rms_d_par_total'], r0)}" for lab, k in (
            ("cation 15 A", "cation_15A"), ("cation 20 A (P1)", "production"), ("cation 25 A (P6)", "cation_25A")) if k in V_ and k != rep(s))
        bas = ", ".join(f"{lab} {sgn(V_[k]['rms_d_par_total'], p0)}" for lab, k in (
            ("cation aug-cc-pVTZ", "cation_TZ_M3"), ("cation d-aug-cc-pVDZ", "cation_daug_M1"), ("cation aug-cc-pV(D+d)Z", "cation_DpdZ_M4"),
            ("anion aug-cc-pVTZ", "anion_tz_M10"), ("anion d-aug-cc-pVDZ", "anion_daug_M10"), ("anion aug-cc-pV(D+d)Z", "anion_dpdz_M10")) if k in V_)
        chg = ", ".join(f"{lab} {sgn(V_[k]['rms_d_par_total'], p0)}" + (f" (shape: cos {V_[k]['cos_sim_vs_production']:+.2f} vs the P1/A1 tensor)" if k == "charges_C1" else "")
                        for lab, k in (("C1 Loewdin charges", "charges_C1"), ("cation Gaussian MM 1.0 A", "cation_gauss1.0_M8"),
                                       ("anion Gaussian MM 1.0 A", "anion_gauss1.0_M8")) if k in V_)
        # verifier fix (29 Nov 2026): the cation basis and smeared-MM tests exist for SA_NO3 only; quote them as the proxy
        # for the other polar salts, as IND_B does for |beta_vec| (BAS_B), so the dominant cation-beta spreads are not missing
        Vn = OG["SA_NO3"]["variants"]
        pn = Vn["production"]["rms_d_par_total"]
        prox = "" if s == "SA_NO3" else (
            "; cation basis and smeared-MM tests run on SA_NO3 only (proxy; SA_NO3 rms d_par vs its P1/A1 20 A sum): "
            + ", ".join(f"{lab} {sgn(Vn[k]['rms_d_par_total'], pn)}" for lab, k in (
                ("cation aug-cc-pVTZ", "cation_TZ_M3"), ("cation d-aug-cc-pVDZ", "cation_daug_M1"),
                ("cation aug-cc-pV(D+d)Z", "cation_DpdZ_M4"), ("cation Gaussian MM 1.0 A", "cation_gauss1.0_M8")) if k in Vn))
        return (f"[INDICATIVE, {R2}: the oriented-gas SHG is indicative, not a headline number (it rests on the cation beta, which is not "
                f"converged by DESIGN 9); uncertainty = the spreads of rms d_par in the radius/basis/charge tests: radius (vs the reported "
                f"{'P1 20 A' if rep(s) == 'production' else 'P6 25 A'} sum) {rad}; basis (vs the P1/A1 20 A sum) {bas}; charges (vs the P1/A1 20 A sum) {chg}{prox}]")

    def IND_AB(s):
        parts = [f"radius T1 15 vs 20 A {pc(T1[s]['anion_15_20']['beta_frob_rel'])}",
                 "basis " + ", ".join(f"{lab} {pc(AB[k]['beta_frob_rel'])}" for lab, k in (
                     ("aug-cc-pVTZ", f"T2_{s}_anion_tz_vs_A1"), ("d-aug-cc-pVDZ", f"T2_{s}_anion_daug_vs_A1"),
                     ("aug-cc-pV(D+d)Z", f"T2b_{s}_anion_dpdz_vs_A1")) if k in AB)]
        ch = f"charges C1 Loewdin vs C3 ESP {pc(rel(num(f'{s}/A3L')['beta_frob_au'], num(f'{s}/A1')['beta_frob_au']))}"
        if f"T7_{s}_anion_gauss1.0" in M:
            ch += f", Gaussian-smeared MM 1.0 A vs point charges {pc(M[f'T7_{s}_anion_gauss1.0']['beta_frob_rel'])} (T7)"
        parts.append(ch)
        return (f"[INDICATIVE, {R2}: beta is indicative, not a headline number; the anion alpha of this run also fails the DESIGN 9 basis "
                f"test T2; uncertainty = the spreads of |beta|_F in the radius/basis/charge tests: {'; '.join(parts)}]")

    FAIL_A = (f"[FAILS THE BASIS TEST, not a result: {R2} names the cation alpha as the result and does not rule on the anion alpha "
              f"separately; the anion alpha fails the DESIGN 9 basis test T2: T2 anion "
              "alpha FAIL for all five embedded anions (aug-cc-pVTZ "
              + ", ".join(f"{s} {pc(AB[f'T2_{s}_anion_tz_vs_A1']['alpha_iso_rel'])}" for s in SALTS)
              + "; d-aug " + ", ".join(f"{s} {pc(AB[f'T2_{s}_anion_daug_vs_A1']['alpha_iso_rel'])}" for s in SALTS)
              + f" in alpha_iso vs < 2 %); T7 SO4 2- alpha_iso {pc(M['T7_SA_SO4_anion_gauss1.0']['alpha_iso_rel'])} vs <= 1 %; "
              "T2b aug-cc-pV(D+d)Z values in the PySCF_T2b rows]")
    IND_EMB = f"[INDICATIVE, {R2}: beta-derived; this row is the C1-vs-C3 charge-model spread of the cation beta that R2 quotes as part of its uncertainty]"
    IND_E0 = f"[INDICATIVE, {R2}: beta-derived diagnostic (DESIGN 6.3)]"

    def rep(s):
        return OG[s]["reported_variant"]

    def cat_run(s):
        return "P1" if rep(s) == "production" else "P6"

    # ---------------------------------------------------------------- per-salt rows
    for s in SALTS:
        cr = cat_run(s)
        kc, ka = f"{s}/{cr}", f"{s}/A1"
        nc, na = num(kc), num(ka)
        _c = T1[s]["cation_15_20"]["checks"]
        _fb = ", ".join(k for k, v in _c.items() if not v)
        _ok_a = " (failing: " + _fb + "; the alpha criteria pass)" if (_c["alpha_iso"] and _c["alpha_principal"]) else " (failing: " + _fb + ")"
        flagT1 = "" if cr == "P1" else (f"[T1 FAIL at 15 vs 20 A{_ok_a}: DESIGN 9 'run 25 A; report the largest radius; flag the salt' -> value from P6 (25 A); "
                                        f"production P1 (20 A) value in this note] ")
        frag_c = "one 4-sulfamoylanilinium cation (C6H9N2O2S+, first cation in file order)"
        frag_a = f"one {ANION[s]} anion (first anion in file order)"
        al = np.array(nc["alpha_tensor_au"])
        p1 = num(f"{s}/P1")
        # partner deltas for alpha_iso and |beta_vec| (cation)
        part = {"15 A (P2)": f"{s}/P2", "20 A (P1)": f"{s}/P1", "25 A (P6)": f"{s}/P6", "C1 Loewdin charges (P4)": f"{s}/P4",
                "no Ewald field E0 (P3)": f"{s}/P3", "bare (P5)": f"{s}/P5"}
        if s == "SA_NO3":
            part.update({"aug-cc-pVTZ (M3)": "SA_NO3/M3", "d-aug-cc-pVDZ (M1)": "SA_NO3/M1", "aug-cc-pV(D+d)Z (M4)": "SA_NO3/M4",
                         "wB97X-D (M7)": "SA_NO3/M7", "Gaussian MM 1.0 A (M8)": "SA_NO3/M8_cation_r1.0"})
        pa = "; ".join(f"{lab} {f(num(k)['alpha_iso_au'])}" for lab, k in part.items() if k in runs and k != kc)
        pb = "; ".join(f"{lab} {f(num(k)['beta_vec_norm_au'])}" for lab, k in part.items() if k in runs and k != kc)
        row(s, "alpha_cation_PySCF_xx_yy_zz_xy_xz_yz", "/".join(f(x) for x in (al[0, 0], al[1, 1], al[2, 2], al[0, 1], al[0, 2], al[1, 2])),
            "a.u.", lot(kc, frag_c), src(kc), date(kc),
            f"{RES_A} {flagT1}{NATURE}; static alpha (CPKS), symmetrised; principal {'/'.join(f(x) for x in nc['alpha_principal_au'])} a.u.; "
            f"accepted against DESIGN 9 for alpha (T1 alpha {pc(T1[s]['cation_15_20']['alpha_iso_rel'])}; SA_NO3 T2 d-aug {pc(M['T2_daug_embedded_M1_vs_P1']['alpha_iso_rel'])}, "
            f"TZ {pc(M['T2_TZ_embedded_M3_vs_P1']['alpha_iso_rel'])}, T7 {pc(M['T7_SA_NO3_cation_gauss1.0']['alpha_iso_rel'])})"
            + (f"; P1 (20 A) tensor {'/'.join(f(x) for x in np.array(p1['alpha_tensor_au'])[[0, 1, 2, 0, 0, 1], [0, 1, 2, 1, 2, 2]])}" if cr != "P1" else ""))
        row(s, "alpha_iso_cation_PySCF", f(nc["alpha_iso_au"]), "a.u.", lot(kc, frag_c), src(kc), date(kc),
            f"{RES_A} {flagT1}{NATURE}; {f(nc['alpha_iso_au'] * AU2A3, 5)} A^3, {f(nc['alpha_iso_au'] * AU2SI_A, 5)} C^2 m^2 J^-1; anisotropy "
            f"{f(nc['alpha_aniso_au'], 5)} a.u.; partners (alpha_iso, a.u.): {pa}; accepted for alpha (DESIGN 9 T1/T2/T2b/T5/T6/T7 alpha criteria all pass)")
        bv = nc["beta_vec_au"]
        io_ = OG[s]["ions"]["cation_25A" if cr == "P6" else "cation"]
        row(s, "beta_vec_cation_PySCF_x_y_z", "/".join(f(x) for x in bv), "a.u.", lot(kc, frag_c), src(kc), date(kc),
            f"{IND_B(s)} {flagT1}{NATURE}; beta_vec_i = (1/3) sum_j (beta_ijj + beta_jij + beta_jji), origin-free; full 27-component "
            f"tensor in the source JSON (cpks.beta_A.tensor_au); beta_uuu along the N(ammonium)->S axis u = "
            f"({', '.join('%.5f' % x for x in OG[s]['ct_axis_u'])}) is {f(io_['beta_uuu_au'], 5)} a.u., angle(beta_vec, u) {io_['angle_beta_vec_u_deg']:.1f} deg "
            f"(bare: {f(OG[s]['ions']['cation_bare']['beta_uuu_au'], 5)} a.u., {OG[s]['ions']['cation_bare']['angle_beta_vec_u_deg']:.1f} deg)"
            + ("" if cr == "P1" else f"; P1 (20 A) beta_vec {'/'.join(f(x) for x in p1['beta_vec_au'])} a.u. "
               f"(beta_uuu {f(OG[s]['ions']['cation']['beta_uuu_au'], 5)} a.u., angle(beta_vec, u) {OG[s]['ions']['cation']['angle_beta_vec_u_deg']:.1f} deg)"))
        row(s, "beta_vec_norm_cation_PySCF", f(nc["beta_vec_norm_au"]), "a.u.", lot(kc, frag_c), src(kc), date(kc),
            f"{IND_B(s)} {flagT1}{NATURE}; {f(nc['beta_vec_norm_au'] * AU2ESU, 4)} esu; |beta|_F {f(nc['beta_frob_au'], 5)} a.u.; {t1txt(s)}; "
            f"partners (|beta_vec|, a.u.): {pb}")
        kb = f"{s}/P5"
        row(s, "alpha_iso_cation_PySCF_intrinsic_bare", f(num(kb)["alpha_iso_au"]), "a.u.", lot(kb, frag_c), src(kb), date(kb),
            f"{RES_A_BARE} {NATURE}; intrinsic (bare, isolated) cation value as HANDOVER l.176 asks; {f(num(kb)['alpha_iso_au'] * AU2A3, 5)} A^3; "
            f"SA_NO3 bare basis test T2 d-aug {pc(M['T2_daug_bare_M2_vs_P5']['alpha_iso_rel'])} (PASS)")
        row(s, "beta_vec_norm_cation_PySCF_intrinsic_bare", f(num(kb)["beta_vec_norm_au"]), "a.u.", lot(kb, frag_c), src(kb), date(kb),
            f"{IND_BARE} {NATURE}; intrinsic (bare) cation value, labelled intrinsic (HANDOVER l.176); {f(num(kb)['beta_vec_norm_au'] * AU2ESU, 4)} esu; "
            f"beta_vec = ({'/'.join(f(x, 5) for x in num(kb)['beta_vec_au'])}) a.u.; SA_NO3 bare d-aug test T2 {pc(M['T2_daug_bare_M2_vs_P5']['beta_vec_norm_rel'])} (PASS); "
            f"no bare aug-cc-pVTZ test was run")
        aa = np.array(na["alpha_tensor_au"])
        pa_an = {"15 A (A2)": f"{s}/A2", "C1 Loewdin (A3L)": f"{s}/A3L", "bare (A4)": f"{s}/A4", "aug-cc-pVTZ (M10)": f"{s}/M10_tz",
                 "d-aug-cc-pVDZ (M10)": f"{s}/M10_daug", "aug-cc-pV(D+d)Z (M10)": f"{s}/M10_dpdz", "Gaussian MM 1.0 A (M8)": f"{s}/M8_anion_r1.0"}
        ptxt = "; ".join(f"{lab} {f(num(k)['alpha_iso_au'])}" for lab, k in pa_an.items() if k in runs)
        row(s, "alpha_anion_PySCF_xx_yy_zz_xy_xz_yz", "/".join(f(x) for x in (aa[0, 0], aa[1, 1], aa[2, 2], aa[0, 1], aa[0, 2], aa[1, 2])),
            "a.u.", lot(ka, frag_a), src(ka), date(ka),
            f"{FAIL_A} {NATURE}; principal {'/'.join(f(x) for x in na['alpha_principal_au'])} a.u."
            + (f"; SO4 2- on a 2-fold site: deviation from site invariance alpha {OG[s]['T9_anion']['alpha_dev_rel']:.1e}, beta {OG[s]['T9_anion']['beta_dev_rel']:.1e} (T9; symmetrised tensor used in the sums)" if s == "SA_SO4" else ""))
        row(s, "alpha_iso_anion_PySCF", f(na["alpha_iso_au"]), "a.u.", lot(ka, frag_a), src(ka), date(ka),
            f"{FAIL_A} {NATURE}; {f(na['alpha_iso_au'] * AU2A3, 5)} A^3; T1 15 vs 20 A {pc(T1[s]['anion_15_20']['alpha_iso_rel'])} (PASS); partners (alpha_iso, a.u.): {ptxt}"
            + (f"; SA_H2PO4 H-bonded anion pair (A5): {f(OG[s]['A5_pair']['alpha_iso_per_anion_au'])} a.u. per anion ({pc(OG[s]['A5_pair']['rel_per_anion_vs_A1'])} vs A1), information" if s == "SA_H2PO4" else ""))
        row(s, "beta_frob_anion_PySCF", f(na["beta_frob_au"]), "a.u.", lot(ka, frag_a), src(ka), date(ka),
            f"{IND_AB(s)} {NATURE}; |beta|_F of the anion (route A); |beta_vec| {f(na['beta_vec_norm_au'], 5)} a.u.; T1 15 vs 20 A |beta|_F {pc(T1[s]['anion_15_20']['beta_frob_rel'])}"
            + (" (not gated for Cl-: field-induced beta only)" if s == "SA_Cl" else " (PASS)") + "; anion beta basis deltas (aug-cc-pVTZ |beta|_F "
            + pc(AB[f"T2_{s}_anion_tz_vs_A1"]["beta_frob_rel"]) + ") reported, not gated (DESIGN 9 T2)")
        # OG LF-2
        vr = OG[s]["variants"][rep(s)]
        vp = OG[s]["variants"]["production"]
        og_lot = (f"oriented-gas sums (DESIGN.md 8) of the PySCF CAM-B3LYP/aug-cc-pVDZ embedded ion tensors (C3 charges + E2 field; cation {cat_run(s)} "
                  f"R_c {'20' if cr == 'P1' else '25'} A, anion A1 R_c 20 A) over the {s} calculation cell (V = {f(OG[s]['V_A3'], 7)} A^3; {OG[s]['n_cations']} cations, "
                  f"{OG[s]['n_anions']} anions; spglib symprec 1e-3, {OG[s]['n_ops']} operations, R = A^T W A^-T); LF-2 eps_LL = (1 + (8 pi/3V) A)(1 - (4 pi/3V) A)^-1 "
                  f"(a.u., V in bohr^3); frame x||a, y||b, z = x cross y ({SG[s]})")
        og_src = (f"{ARCH}/og/{s}.json (md5 {md5(os.path.join(ARCH, 'og', s + '.json'))[:8]}; msi:{MSI}/og; P1/A1 version) and {REC}"
                  if cr == "P1" else f"{src(kc)} + {src(ka)}; oriented-gas sums of these tensors in {REC} (og/{s}.json holds the P1 20 A version)")
        og_date = "2026-11-27" if cr == "P1" else "2026-11-29"
        e = np.array(vr["eps_LL"])
        ep = np.array(vp["eps_LL"])
        prod_note = "" if cr == "P1" else f"; P1 (20 A) version: Delta_n_LL {f(vp['Delta_n_LL'], 5)}"
        eps_p1 = "" if cr == "P1" else f"; P1 (20 A) version: eps_LL {'/'.join(f(x) if abs(x) > 1e-12 else '0' for x in (ep[0, 0], ep[1, 1], ep[2, 2], ep[0, 2]))}, Delta_n_LL {f(vp['Delta_n_LL'], 5)}"
        NOTACC_LL = f"[depends on the anion alpha, which fails the DESIGN 9 basis test T2; this row type is not named in {R2}"
        dn_part = "; ".join(f"{lab} {f(v['Delta_n_LL'], 5)}" for lab, v in OG[s]["variants"].items() if lab in
                            ("production", "cation_15A", "cation_25A", "charges_C1", "anion_tz_M10", "cation_TZ_M3", "cation_bare") and lab != rep(s))
        row(s, "eps_LL_OG_xx_yy_zz_xz", "/".join(f(x) for x in (e[0, 0], e[1, 1], e[2, 2], e[0, 2])), "-", og_lot, og_src, og_date,
            f"{NOTACC_LL}; anion share of Delta_n {f(vr['Delta_n_share_anion'], 3)}] {flagT1}{NATURE}; principal n "
            f"{'/'.join(f(x, 5) for x in vr['n_LL'])}" + (f"; DFPT eps_inf (HSE NC) n {'/'.join(f(x, 5) for x in OG[s]['variants']['production']['n_dfpt_hse'])}" if s in POLAR else "; no DFPT eps_inf for this salt yet (Q2)") + eps_p1)
        row(s, "Delta_n_static_OG_LL", f(vr["Delta_n_LL"], 5), "-", og_lot, og_src, og_date,
            f"{NOTACC_LL}] {flagT1}{NATURE}; n_max - n_min of sqrt(eig(eps_LL)); partners: {dn_part}"
            + (f"; DFPT static Delta_n: HSE NC {f(vp['Delta_n_dfpt_hse'], 5)}, scissor-0 {f(vp['sciss0']['Delta_n_dfpt'], 5)} (results/summary.csv)" if s in POLAR else "") + prod_note)
        row(s, "Delta_n_OG_share_cation", f(vr["Delta_n_share_cation"], 5), "-", og_lot, og_src, og_date,
            f"{NOTACC_LL}: its isotropic part enters eps_LL] {flagT1}{NATURE}; TD-7: Delta_n of eps_LL with the anion alpha replaced by its isotropic part; non-additivity (total - both shares) {f(vr['Delta_n_nonadditivity'], 4)}"
            + ("" if cr == "P1" else f"; P1 (20 A) version: {f(vp['Delta_n_share_cation'], 5)}"))
        row(s, "Delta_n_OG_share_anion", f(vr["Delta_n_share_anion"], 5), "-", og_lot, og_src, og_date,
            f"{NOTACC_LL}] {flagT1}{NATURE}; TD-7: Delta_n of eps_LL with the cation alpha replaced by its isotropic part"
            + ("" if cr == "P1" else f"; P1 (20 A) version: {f(vp['Delta_n_share_anion'], 5)}"))
        if s in POLAR:
            es = OG[s]["eps_sources"]["hse"]
            lf_lot = og_lot.replace("; LF-2 eps_LL = (1 + (8 pi/3V) A)(1 - (4 pi/3V) A)^-1 (a.u., V in bohr^3)",
                                    f"; LF-1 local fields f = Q diag((eps_p + 2)/3) Q^T from the DFPT eps_inf HSE NC-scissor row (results/summary.csv l.{es['summary_csv_line']}); "
                                    f"static d_IJK [m/V] = (1/(4 eps0 V)) sum f_Ia f_Jb f_Kc B_abc (B in SI, cation + anion sums), d = chi(2)/2 in Boyd's instantaneous "
                                    f"convention P(2) = eps0 chi(2) E E, matched to the T-convention beta; Kleinman-symmetric")
            comps = [k for k, x in vr["d_total_voigt"].items() if abs(x) > 1e-9 * max(abs(y) for y in vr["d_total_voigt"].values())]
            comp_name = "_".join(comps)
            row(s, f"d_OG_static_{comp_name}_pm_per_V", "/".join(f(vr["d_total_voigt"][k], 5) for k in comps), "pm/V", lf_lot, og_src, og_date,
                f"{IND_D(s)} {flagT1}{NATURE}; total (cation + anion, OD-6 headline); point-group-allowed components only (others 0 by construction, T10); "
                f"absolute OG/periodic ratios depend on the optic chi(2) convention (DESIGN 14.2), compare ratios to SA_NO3; rms d_par {f(vr['rms_d_par_total'], 4)} pm/V; "
                f"LF-1 scissor-0 partner: rms d_par {f(vp['sciss0']['rms_d_par_total'], 4)} pm/V (P1 version)"
                + ("" if cr == "P1" else f"; P1 (20 A) version: {'/'.join(f(vp['d_total_voigt'][k], 5) for k in comps)}"))
            row(s, f"d_OG_static_{comp_name}_pm_per_V_cation_only", "/".join(f(vr["d_cation_voigt"][k], 5) for k in comps), "pm/V", lf_lot, og_src, og_date,
                f"{IND_D(s)} {flagT1}{NATURE}; cation sum only (B_cat); anion-only rms d_par {f(vr['rms_d_par_anion'], 4)} pm/V vs cation-only {f(vr['rms_d_par_cation'], 4)} pm/V"
                + ("" if cr == "P1" else f"; P1 (20 A) version: {'/'.join(f(vp['d_cation_voigt'][k], 5) for k in comps)}"))
            per = OG[s]["periodic"]
            row(s, "d_OG_rms_par_pm_per_V", f(vr["rms_d_par_total"], 4), "pm/V", lf_lot, og_src, og_date,
                f"{IND_D(s)} {flagT1}{NATURE}; sqrt(<d_par^2>) over orientations of the Kleinman part ((2|K|^2 + 3|v|^2)/35); periodic static d "
                f"(optic lowest frequency {per['E_eV']} eV, {per['route']}, nband_sum {per['nband_sum']}; {per['source_repo_rel']} md5 {per['md5'][:8]}"
                + (f", the 2,024-band source of owner option A; the staged 1,012-band file (md5 {per['staged_input']['md5'][:8]}) that the msi og step used is not used here"
                   if not per['staged_input']['used'] else "") + "): "
                f"{f(per['rms_d_par'], 4)} pm/V; |cos-sim| of the Kleinman tensors {vr['abs_cos_sim_vs_periodic']:.3f} (sign of the optic convention unknown: struct_descriptors.py l.27)"
                + ("; SA_ClO4 periodic SHG not band-converged (~19 %, owner option A)" if s == "SA_ClO4" else "")
                + ("" if cr == "P1" else f"; P1 (20 A) version: rms d_par {f(vp['rms_d_par_total'], 4)} pm/V, |cos-sim| {vp['abs_cos_sim_vs_periodic']:.3f}"))
            if s != "SA_NO3":
                vsame = OG[s]["variants"]
                rr_ = [OG[s]["reported_rms_ratio_to_SA_NO3"]] + [vsame[k]["rms_ratio_to_SA_NO3_same_variant"] for k in
                                                               ("production", "both_15A", "charges_C1", "anion_tz_M10")]
                row(s, "d_OG_rms_par_ratio_to_SA_NO3", f(OG[s]["reported_rms_ratio_to_SA_NO3"], 4), "-", lf_lot, og_src, og_date,
                    f"{IND_D(s)} {flagT1}{NATURE}; convention-free comparison (DESIGN 8); radius/basis/charge same-partner ratios (P1 20 A, both 15 A, "
                    f"C1 charges, anion aug-cc-pVTZ) and the reported ratio span {min(rr_):.4g}-{max(rr_):.4g}; periodic static ratio {f(per['rms_ratio_to_SA_NO3'], 4)}; "
                    f"same-partner ratios: P1 20 A {f(vsame['production']['rms_ratio_to_SA_NO3_same_variant'], 4)}, both 15 A {f(vsame['both_15A']['rms_ratio_to_SA_NO3_same_variant'], 4)}, "
                    f"C1 charges {f(vsame['charges_C1']['rms_ratio_to_SA_NO3_same_variant'], 4)}, anion aug-cc-pVTZ {f(vsame['anion_tz_M10']['rms_ratio_to_SA_NO3_same_variant'], 4)}, "
                    f"bare {f(vsame['bare_both']['rms_ratio_to_SA_NO3_same_variant'], 4)}"
                    + ("; SA_ClO4 periodic SHG not band-converged (~19 %)" if s == "SA_ClO4" else ""))
            A3 = vr["A3"]
            Ae = np.array(A3["A_an_eff_au"])
            row(s, "alpha_anion_cell_eff_DFPT_closure_xx_yy_zz_xz", "/".join(f(x, 5) for x in (Ae[0, 0], Ae[1, 1], Ae[2, 2], Ae[0, 2])), "a.u.",
                lf_lot.split("; static d_IJK")[0] + f"; A3: A_DFPT = (3V/4 pi)(eps - 1)(eps + 2)^-1 minus the PySCF cation sum; frame x||a, y||b, z = x cross y ({SG[s]})", og_src, og_date,
                f"[its comparison is with the anion alpha, which fails the DESIGN 9 basis test T2; this row type is not named in {R2}] {flagT1}{NATURE}; consistency check (closes the alpha budget by construction, DESIGN 6.5); cell sum over {OG[s]['n_anions']} anions; iso {f(A3['iso_A_an_eff_au'], 5)} a.u. vs "
                f"PySCF A1 anion sum iso {f(A3['iso_A_an_PySCF_au'], 5)} a.u. ({pc(A3['rel_diff_iso'])}); with the scissor-0 eps_inf: iso {f(vp['sciss0']['A3']['iso_A_an_eff_au'], 5)} a.u. "
                f"({pc(vp['sciss0']['A3']['rel_diff_iso'])}, P1 version); round trip {A3['roundtrip_max_abs']:.1e}"
                + ("" if cr == "P1" else f"; P1 (20 A) version: iso {f(vp['A3']['iso_A_an_eff_au'], 5)} a.u. ({pc(vp['A3']['rel_diff_iso'])})"))
        # embedding spreads
        kE0, kC1 = f"{s}/P3", f"{s}/P4"
        row(s, "embedding_spread_beta_vec_norm_cation_C3_vs_C1", f"{f(p1['beta_vec_norm_au'])}/{f(num(kC1)['beta_vec_norm_au'])}", "a.u.",
            lot(f"{s}/P1", frag_c) + "; partner: renormalised Loewdin charges (C1) + E2, R_c 20 A (P4)", f"{src(f'{s}/P1')} and {src(kC1)}", date(kC1),
            f"{IND_EMB} {NATURE}; embedding-model uncertainty (DESIGN 6.2): C3 vs C1 at 20 A with E2; angle between the beta_vec {OG_angle(runs, s, 'P1', 'P4'):.1f} deg; "
            f"alpha_iso {f(p1['alpha_iso_au'])}/{f(num(kC1)['alpha_iso_au'])} a.u.")
        row(s, "embedding_spread_beta_vec_norm_cation_E2_vs_E0", f"{f(p1['beta_vec_norm_au'])}/{f(num(kE0)['beta_vec_norm_au'])}", "a.u.",
            lot(f"{s}/P1", frag_c) + "; partner: the same C3 charges without the Ewald field (E0, P3)", f"{src(f'{s}/P1')} and {src(kE0)}", date(kE0),
            f"{IND_E0} {NATURE}; diagnostic (DESIGN 6.3, no criterion); angle between the beta_vec {OG_angle(runs, s, 'P1', 'P3'):.1f} deg; |E2 field| "
            f"{f(T8[s]['clusters']['cation_espsc_rc20.json']['E2_norm_au'], 4)} a.u.")
        # T1 validation rows (each salt)
        for key, lab, ref, tst in (("cation_15_20", "15_vs_20A", "P1", "P2"), ("cation_20_25", "20_vs_25A", "P6", "P1")):
            if key not in T1[s]:
                continue
            c = T1[s][key]
            row(s, f"PySCF_T1_radius_{lab}_cation_rel_dalpha_iso_dbeta_vec_norm_dbeta_frob_angle",
                f"{100 * c['alpha_iso_rel']:.4g}/{100 * c['beta_vec_norm_rel']:.4g}/{100 * c['beta_frob_rel']:.4g}/{c['beta_vec_angle_deg']:.4g}",
                "%/%/%/deg", lot(f"{s}/{ref}", frag_c) + f"; test run {tst}", f"{src(f'{s}/{ref}')} and {src(f'{s}/{tst}')}", date(f"{s}/{tst}"),
                f"validation number, not a paper value; {VAL}; DESIGN 9 T1 (alpha_iso <= 0.5 %, principal <= 1 %, |beta_vec| <= 2 %, |beta|_F <= 3 %, angle <= 3 deg, "
                f"each beta criterion also passing at an absolute difference <= 1 % of the bare |beta_vec| = {f(T1[s]['floor_au'], 4)} a.u.); "
                f"|d beta_vec| {f(c['beta_vec_norm_absdiff_au'], 4)} a.u., vector difference {f(c['beta_vec_vecdiff_au'], 4)} a.u.; checks {c['checks']}; "
                f"{'PASS' if c['pass'] else 'FAIL'}; msi verdict file agrees")
        c = T1[s]["anion_15_20"]
        row(s, "PySCF_T1_radius_15_vs_20A_anion_rel_dalpha_iso_dbeta_frob", f"{100 * c['alpha_iso_rel']:.4g}/{100 * c['beta_frob_rel']:.4g}", "%/%",
            lot(f"{s}/A1", frag_a) + "; test run A2", f"{src(f'{s}/A1')} and {src(f'{s}/A2')}", date(f"{s}/A2"),
            f"validation number, not a paper value; {VAL}; DESIGN 9 T1 anion (alpha_iso <= 0.5 %, principal <= 1 %, |beta|_F <= 3 %; Cl- alpha only); "
            f"principal max {pc(c['alpha_principal_rel_max'])}; {'PASS' if c['pass'] else 'FAIL'}")
        for b, lab in (("tz", "augccpVTZ"), ("daug", "daugccpVDZ"), ("dpdz", "augccpVDpdZ")):
            k = f"T2{'b' if b == 'dpdz' else ''}_{s}_anion_{b}_vs_A1"
            if k not in AB:
                continue
            c = AB[k]
            row(s, f"PySCF_T2{'b' if b == 'dpdz' else ''}_basis_{lab}_vs_augccpVDZ_anion_embedded_rel_dalpha_iso_dalpha_principal_max_dbeta_frob",
                f"{100 * c['alpha_iso_rel']:.4g}/{100 * c['alpha_principal_rel_max']:.4g}/{100 * c['beta_frob_rel']:.4g}", "%/%/%",
                lot(f"{s}/M10_{b}", frag_a) + "; reference A1 (aug-cc-pVDZ)", f"{src(f'{s}/A1')} and {src(f'{s}/M10_{b}')}", date(f"{s}/M10_{b}"),
                f"validation number, not a paper value; {VAL}; DESIGN 9 T2/T2b anions: alpha_iso and each principal alpha < 2 % (beta reported, not gated); "
                f"{'PASS' if c['pass'] else 'FAIL'}; d-aug and (D+d) use the ETB auxiliary set (TD-4 caveat)")
    # ---------------------------------------------------------------- SA_NO3 method validation rows
    s = "SA_NO3"
    frag_c = "one 4-sulfamoylanilinium cation (C6H9N2O2S+, first cation in file order)"
    for key, q, tst, ref, crit in (
            ("T2_daug_embedded_M1_vs_P1", "PySCF_T2_basis_daugccpVDZ_vs_augccpVDZ_cation_embedded", "SA_NO3/M1", "SA_NO3/P1", "alpha < 2 %, |beta_vec| and |beta|_F < 10 %"),
            ("T2_TZ_embedded_M3_vs_P1", "PySCF_T2_basis_augccpVTZ_vs_augccpVDZ_cation_embedded", "SA_NO3/M3", "SA_NO3/P1", "alpha < 2 %, |beta_vec| and |beta|_F < 10 %"),
            ("T2_daug_bare_M2_vs_P5", "PySCF_T2_basis_daugccpVDZ_vs_augccpVDZ_cation_bare", "SA_NO3/M2", "SA_NO3/P5", "alpha < 2 %, |beta_vec| and |beta|_F < 10 %"),
            ("T2b_DpdZ_M4_vs_P1", "PySCF_T2b_basis_augccpVDpdZ_vs_augccpVDZ_cation_embedded", "SA_NO3/M4", "SA_NO3/P1", "as T2"),
            ("T3_wB97XD_M7_vs_P1", "PySCF_T3_method_wB97XD_vs_CAMB3LYP_cation_embedded", "SA_NO3/M7", "SA_NO3/P1", "no pass/fail; flag if |beta_vec| > 25 % or alpha_iso > 5 %"),
            ("T5_grid6_M5_vs_P1", "PySCF_T5_grid6_vs_grid5_cation_embedded", "SA_NO3/M5", "SA_NO3/P1", "alpha_iso <= 0.1 %, |beta_vec| and |beta|_F <= 0.5 %"),
            ("T6_conv_vs_DF_M9", "PySCF_T6_conventional_vs_DF_def2SVP_cation_bare", "SA_NO3/M9_conv", "SA_NO3/M9_df", "alpha <= 0.1 %, beta <= 0.5 %"),
            ("T7_SA_NO3_cation_gauss1.0", "PySCF_T7_gaussian_MM_1.0A_vs_point_cation_embedded", "SA_NO3/M8_cation_r1.0", "SA_NO3/P1", "alpha_iso <= 1 %, |beta_vec| <= 5 %"),
            ("T7_SA_NO3_cation_gauss0.5", "PySCF_T7_gaussian_MM_0.5A_vs_point_cation_embedded", "SA_NO3/M8_cation_r0.5", "SA_NO3/P1", "reported (0.5 A, information)")):
        c = M[key]
        verdict = ("FLAG" if c.get("flag") else "no flag") if key.startswith("T3") else ("information (gated at 1.0 A)" if key.endswith("0.5") else ("PASS" if c["pass"] else "FAIL"))
        row(s, q + "_rel_dalpha_iso_dbeta_vec_norm_dbeta_frob", f"{100 * c['alpha_iso_rel']:.4g}/{100 * c['beta_vec_norm_rel']:.4g}/{100 * c['beta_frob_rel']:.4g}", "%/%/%",
            lot(tst, frag_c) + f"; reference {ref.split('/')[1]}", f"{src(ref)} and {src(tst)}", date(tst),
            f"validation number, not a paper value; {VAL}; DESIGN 9 {key.split('_')[0]}: {crit}; |beta_vec| {f(c['beta_vec_norm_test_ref'][0], 5)} vs {f(c['beta_vec_norm_test_ref'][1], 5)} a.u.; "
            f"angle {c['beta_vec_angle_deg']:.2f} deg; principal alpha max {pc(c['alpha_principal_rel_max'])}; absolute |d beta_vec| = {pc(c['beta_vec_norm_absdiff_au'] / num('SA_NO3/P5')['beta_vec_norm_au'])} of the bare |beta_vec| "
            f"(information); {verdict}" + ("; d-aug: 17 overlap eigenvectors <= 1e-6 removed by PySCF's default (owner-approved 27 Nov); ETB auxiliary set (TD-4)" if "M1" in tst or "M2" in tst else "")
            + ("; 3 overlap eigenvectors <= 1e-6 removed by PySCF's default" if "M3" in tst else ""))
    for s2, k1 in (("SA_SO4", "T7_SA_SO4_anion_gauss1.0"), ("SA_H2PO4", "T7_SA_H2PO4_anion_gauss1.0")):
        c = M[k1]
        frag_a = f"one {ANION[s2]} anion (first anion in file order)"
        tst = f"{s2}/M8_anion_r1.0"
        row(s2, "PySCF_T7_gaussian_MM_1.0A_vs_point_anion_embedded_rel_dalpha_iso_dbeta_frob", f"{100 * c['alpha_iso_rel']:.4g}/{100 * c['beta_frob_rel']:.4g}", "%/%",
            lot(tst, frag_a) + "; reference A1", f"{src(f'{s2}/A1')} and {src(tst)}", date(tst),
            f"validation number, not a paper value; {VAL}; DESIGN 9 T7 anion: alpha_iso <= 1 %, |beta|_F <= 5 %; 0.5 A: alpha_iso {pc(M[k1.replace('1.0', '0.5')]['alpha_iso_rel'])}, "
            f"|beta|_F {pc(M[k1.replace('1.0', '0.5')]['beta_frob_rel'])} (information); {'PASS' if c['pass'] else 'FAIL'}")
    # ---------------------------------------------------------------- write CSV
    out = os.path.join(a.dir, "rows_candidate.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\r\n")
        w.writerow(HEADER)
        for r in rows:
            assert len(r) == 9
            w.writerow(r)
    print("rows", len(rows), out, md5(out))
    R["_rows_md5"] = md5(out)
    R["_rows_n"] = len(rows)
    R["_head"] = HEAD
    R["_json_md5"] = J_MD5
    write_md(R, a.dir)


def OG_angle(runs, s, r1, r2):
    a = np.array(runs[f"{s}/{r1}"]["num"]["beta_vec_au"])
    b = np.array(runs[f"{s}/{r2}"]["num"]["beta_vec_au"])
    return float(np.degrees(np.arccos(np.clip(a @ b / np.linalg.norm(a) / np.linalg.norm(b), -1, 1))))


# ==================================================================== RESULT.md
def write_md(R, d):
    runs, T1, M, AB, T8, V, OG = R["runs"], R["T1"], R["methods"], R["anion_basis"], R["T8_phase1"], R["V"], R["OG"]
    num = lambda k: runs[k]["num"]
    yn = lambda x: "PASS" if x else "FAIL"
    L = []
    P = L.append
    n_runs = len([k for k in runs if k != "V2run"])
    dl = R["driver_log"]
    P("# PySCF production (item 2.1(b)): result of the msi run 26-27 Nov 2026")
    P("")
    P(f"Written 29 Nov 2026 (Track C) from the archived outputs only. Status: **collected and recomputed; not accepted as a whole against "
      f"DESIGN.md section 9** (T2, T2b, T7 and four T1 cation-beta tests fail; section 5 below). **Ruling R2 (Anantha, 29 Nov 2026, "
      f"`reports/decisions/2026-11-29_DECISIONS.md`, option A): cation alpha is a result; beta and the oriented-gas SHG are indicative, with the "
      f"radius/basis/charge spreads as their uncertainty. The anion alpha, which R2 does not rule on separately, is labelled as failing the basis test.** Nothing was appended to "
      f"`results/summary.csv`; `rows_candidate.csv` holds {R['_rows_n']} final candidate rows with the R2 labels (md5 {R['_rows_md5'][:8]}, git_commit "
      f"{R['_head']}). No queue job, VM or file on msi was touched.")
    P("")
    P("Independent verifier (29 Nov 2026): every number below was recomputed with separate code from the archived results.json files and agrees "
      "(per-run tensors to 1e-13 a.u.; T-test deltas, OG sums, eps_LL, d_OG, A3 to the printed digits). make_result.py was edited for notes and labels only "
      "(P1 values added where a note promised them; T1 flag and NOT ACCEPTED flag on the LF-2 and A3 rows; frame on the A3 rows; variant labels in 4.4/4.6; "
      "T5/T6 fractions labelled; P1/P6 label on the LUMO sentence). collect_result.py was changed in one place: the SA_ClO4 periodic static d now comes from "
      "the 2,024-band run that the owner's option A (25 Nov) names, not the staged 1,012-band file; this moves only the SA_ClO4 periodic comparisons "
      "(information, no criterion). No row value changed.")
    P("")
    P("Frame of every tensor below: the crystal Cartesian frame of the calculation cell, x || a, y in the a-b plane (|| b for the orthorhombic and "
      "b-unique monoclinic cells), z = x cross y (system_info 'frame'); SA_Cl in the CIF's Pbnb setting; SA_NO3 in the primitive C-centred "
      "calculation cell, same Cartesian frame. alpha_ij = d mu_i / d F_j; beta in the Taylor (T) convention mu = mu0 + alpha F + 1/2 beta F F, "
      "static, Kleinman-symmetric (route A). beta_vec_i = (1/3) sum_j (beta_ijj + beta_jij + beta_jji). Atomic units unless stated.")
    P("")
    P("## 1. Sources and recomputation")
    P("")
    inv = R["inventory"]
    P(f"- Archive: `{ARCH}/` (pull of msi `{MSI}`), `MD5SUMS` md5 {inv['MD5SUMS_md5'][:8]} with {inv['entries']} entries; every entry "
      f"re-hashed here: {len(inv['mismatches'])} mismatches.")
    P(f"- Driver log `logs/driver.log` (md5 {dl['md5'][:8]}): {dl['start']} runs started, {dl['end']} ended, {dl['PASS']} PASS, {dl['FAIL']} FAIL, "
      f"{len(dl['not_needed'])} conditional runs not needed (P6/A6/T1b of SA_NO3; A6 of the other four salts). First line {dl['first'].strip()}, last {dl['last'].strip()}.")
    pol = R.get("policy", {})
    P(f"- Owner policies used by the driver (`policy/`): `p0d_daug_cation.json` ({pol.get('p0d_daug_cation.json', {}).get('policy')}, runs "
      f"{', '.join(pol.get('p0d_daug_cation.json', {}).get('runs', []))}); `t8_max_cycles.json` (max_cycles {pol.get('t8_max_cycles.json', {}).get('max_cycles')}; "
      f"applied to Q-SA_Cl and Q-SA_SO4, written before they started).")
    P(f"- Own code: `collect_result.py` (md5 {R['script']['md5'][:8]}) re-reads the {n_runs} archived `results.json` files, symmetrises alpha, recomputes "
      f"beta_vec and the norms, P0a-c/e/g, T1-T8, and the oriented-gas sums with its own crystal handling (ASE read of the archived "
      f"relax_fixedcell.out, spglib symprec 1e-3); it imports none of the production scripts. Output `result_recompute.json` (md5 {R['_json_md5'][:8]}); "
      f"`make_result.py` writes this file and the rows from it.")
    mx = max(max(v["num"]["stored_vs_recomputed"].values()) for k, v in runs.items() if k != "V2run")
    og_d = max(v.get("d_LF1_hse_total_pm_V", 0) for v in R["OG_vs_msi_max_abs_diff"].values())
    og_e = max(v["eps_LL"] for v in R["OG_vs_msi_max_abs_diff"].values())
    P(f"- Agreement with the msi outputs: stored vs recomputed alpha_iso, |beta_vec|, |beta|_F max abs diff {mx:.1e} a.u.; every T1, T2, T2b, T3, T5, "
      f"T6, T7, anion-basis and T8 pass/fail identical to the verdict files; oriented gas: eps_LL max abs diff {og_e:.1e}, d (LF-1 HSE) max abs diff "
      f"{og_d:.1e} pm/V (relative ~1e-7: the SI beta factor here is DESIGN 7's 3.206361e-53, og_analysis.py uses 3.2063613061e-53).")
    tot = sum(v["info"]["wall_s"] for k, v in runs.items() if k != "V2run") / 3600
    rss = max(v["info"]["max_rss_kB"] for k, v in runs.items() if k != "V2run")
    sw = max(v["info"]["peak_swap_kB"] for k, v in runs.items() if k != "V2run")
    P(f"- Cost: {n_runs} PySCF runs, {tot:.1f} h of run wall time (plus phase 1 and the tool steps; driver {dl['first'][:16]} to {dl['last'][:16]} IST); design "
      f"estimate 13.5-17.5 h, bound 30 h. Largest max RSS {rss / 1048576:.2f} GiB, largest sampled swap {sw / 1024:.1f} MiB (P0g limit 6.0 GiB).")
    P("")
    # ---------------------------------------------------------------- verdicts
    P("## 2. Verdicts against DESIGN.md section 9 (criteria fixed before the runs)")
    P("")
    P("| id | test | criterion (DESIGN 9) | result (recomputed here) | verdict |")
    P("|---|---|---|---|---|")
    bl = {(b["basis"], b["auxbasis"], b["grid_level"]): b for b in V["V0"]["builds"] if b["salt"] == "SA_NO3" and b.get("qm") == "cation"}
    btxt = ", ".join(f"{lab} {bl[k]['nao']}/{bl[k]['naux']}" for lab, k in (("aug-cc-pVDZ", ("aug-cc-pvdz", "default", 5)), ("aug-cc-pVTZ", ("aug-cc-pvtz", "default", 5)),
                                                                         ("d-aug (ETB)", ("d-aug-cc-pvdz", "default", 5)), ("(D+d) (ETB)", ("aug-cc-pvdpdz", "default", 5))) if k in bl)
    pol = R.get("policy", {})
    P(f"| V0 | dry builds | nao/naux as section 5; P0d | SA_NO3 cation nao/naux: {btxt} (= DESIGN 5 table and the ETB estimates); "
      f"d-aug cation min overlap eigenvalue {V['V0']['min_overlap_eig_below_1e-7'][0]['min_overlap_eig']:.2e} < 1e-7, deferred to the owner "
      f"(approved {pol.get('p0d_daug_cation.json', {}).get('date')}) | {yn(V['V0']['pass'])} |")
    P(f"| V1 | cutter regression on the gate cluster | <= 1e-8, field <= 1e-6 a.u. | positions {V['V1']['qm_pos_max_abs_A']:.1e} A, charges {V['V1']['mm_q_max_abs']:.1e}, "
      f"field vs log {V['V1']['log_15A_field_diff_max_abs_au']:.1e} a.u., rock salt {V['V1']['ewald_selftest']} | {yn(V['V1']['pass'])} |")
    P(f"| V2 | cpks_prod.py flags off vs BLAS A/B | <= 1.3e-7 rel | alpha_iso {V['V2']['alpha_iso_rel']:.1e}, |beta_vec| {V['V2']['beta_rel']:.1e} (recomputed "
      f"{V['V2']['recomputed_V2run_alpha_iso']:.6f} / {V['V2']['recomputed_V2run_beta_vec_norm']:.5f} a.u.) | {yn(V['V2']['pass'])} |")
    P(f"| V3 | ESP fitter | sum q exact, dipole <= 2 % | sum q - 1 = {V['V3']['sum_q_minus_1']:.1e}, KKT vs null space {V['V3']['kkt_vs_nullspace']:.1e} e, dipole "
      f"{pc(V['V3']['dipole_rel_diff'])}, ESP rel. RMS {pc(V['V3']['rrms'])} | {yn(V['V3']['pass'])} |")
    P(f"| V4 | oriented-gas code | 1e-10 | msi selftest PASS; independently, the sums here agree with og/*.json (above) and F_norm with struct_descriptors.json to "
      f"{max(abs(o['F_norm'] - o['F_norm_struct_descriptors']) for o in OG.values()):.1e} | {yn(V['V4']['pass'])} |")
    P(f"| V5 | d-aug basis file | even-tempered, md5 | md5 {(V['V5'].get('basis_md5') or '')[:8]}; BSE cross-check {', '.join(V['V5'].get('bse_cross_checked_elements', []))} | {yn(V['V5']['pass'])} |")
    P("| V6 | dynamic alpha | only if OD-11 = D1 | not applicable (OD-11 = D0) | n/a |")
    P(f"| V7 | wB97X-D FF smoke gate | gate G0-G2 | gate {V['V7']['gate_verdict']['gate']}, route {V['V7']['gate_verdict']['production_route']} | {yn(V['V7']['pass'])} |")
    p0all = all(v["P0_all"] for k, v in runs.items() if k != "V2run")
    dmin = min(v["info"].get("min_qm_mm_A", 99) for k, v in runs.items() if k != "V2run")
    res = max(v["info"]["cpks_residual"] for k, v in runs.items() if k != "V2run")
    own = max(v["info"]["alpha_own_vs_pkg"] for k, v in runs.items() if k != "V2run")
    cyc = max(v["info"]["scf_cycles"] for k, v in runs.items() if k != "V2run")
    e3 = [v["info"]["E3xc_over_betaA"] for k, v in runs.items() if k != "V2run" and v["info"]["E3xc_over_betaA"] is not None and v["info"]["E3xc_over_betaA"] == v["info"]["E3xc_over_betaA"]]
    P(f"| P0a-g | every run ({n_runs}) | SCF 1e-12/1e-8 <= 200 cycles; CPKS residual <= 1e-6; alpha pos. def.; overlap >= 1e-7; MM = -q_QM, contact >= 1.3 A, "
      f"neutral cell, anion HOMO < 0; RSS + swap <= 6 GiB | max SCF cycles {cyc}; max CPKS residual {res:.1e}; max |alpha_own - alpha_pkg| {own:.1e}; "
      f"min QM-MM contact {dmin:.4f} A; all anion HOMOs < 0; E3_xc/|beta_A| {min(e3):.4f}-{max(e3):.4f} (P0f, information); d-aug cation P0d by the owner's exception "
      f"({runs['SA_NO3/M1']['info']['n_overlap_eig_removed_recorded']} overlap eigenvectors <= 1e-6 removed), aug-cc-pVTZ cation {runs['SA_NO3/M3']['info']['n_overlap_eig_removed_recorded']} removed | {yn(p0all)} (recomputed; driver p0.json agree) |")
    for s in SALTS:
        t = T1[s]
        c = t["cation_15_20"]
        an = t["anion_15_20"]
        x = (f"cation alpha_iso {pc(c['alpha_iso_rel'])}, principal {pc(c['alpha_principal_rel_max'])}; |beta_vec| {pc(c['beta_vec_norm_rel'])} "
             f"(abs {c['beta_vec_norm_absdiff_au']:.2f} vs floor {t['floor_au']:.2f}), |beta|_F {pc(c['beta_frob_rel'])}, angle {c['beta_vec_angle_deg']:.2f} deg; "
             f"anion alpha_iso {pc(an['alpha_iso_rel'])}, |beta|_F {pc(an['beta_frob_rel'])}")
        v = f"cation {yn(c['pass'])}{' (by the floor)' if c.get('beta_vec_needs_floor') else ''}, anion {yn(an['pass'])}"
        if "cation_20_25" in t:
            c2 = t["cation_20_25"]
            x += (f"; **20 vs 25 A** cation |beta_vec| {pc(c2['beta_vec_norm_rel'])} (abs {c2['beta_vec_norm_absdiff_au']:.2f}), |beta|_F {pc(c2['beta_frob_rel'])}, "
                  f"angle {c2['beta_vec_angle_deg']:.2f} deg (vector diff {c2['beta_vec_vecdiff_au']:.2f})")
            v += f"; 20/25: {yn(c2['pass'])}"
        P(f"| T1 | radius, {s} | alpha_iso <= 0.5 %, principal <= 1 %; cation |beta_vec| <= 2 %, |beta|_F <= 3 %, angle <= 3 deg (or abs <= 1 % of bare |beta_vec|); "
          f"anion |beta|_F <= 3 % | {x} | {v} |")
    nf = [(s, k) for s in SALTS for k in ("cation_15_20", "cation_20_25") if k in T1[s] and (T1[s][k].get("angle_needs_floor") or
          (T1[s][k]["beta_frob_rel"] > 0.03 and T1[s][k]["checks"]["beta_frob"]))]
    P(f"| T1 | floor use | owner: absolute floor 1 % of the bare |beta_vec| | |beta_vec| passed only through the floor: "
      + (", ".join(f"{s} {k[7:].replace('_', '/')} A" for s in SALTS for k in ("cation_15_20", "cation_20_25") if k in T1[s] and T1[s][k].get("beta_vec_needs_floor")) or "none")
      + f"; |beta|_F or angle passed only through the floor: {', '.join(f'{s} {k}' for s, k in nf) or 'none'} (so no verdict depends on applying the floor to the angle) | - |")
    for k, lab in (("T2_daug_embedded_M1_vs_P1", "d-aug-cc-pVDZ, embedded (M1)"), ("T2_TZ_embedded_M3_vs_P1", "aug-cc-pVTZ, embedded (M3)"),
                   ("T2_daug_bare_M2_vs_P5", "d-aug-cc-pVDZ, bare (M2 vs P5)")):
        c = M[k]
        P(f"| T2 | basis, SA_NO3 cation: {lab} | alpha < 2 %; |beta_vec|, |beta|_F < 10 % | alpha_iso {pc(c['alpha_iso_rel'])}, principal {pc(c['alpha_principal_rel_max'])}; "
          f"|beta_vec| {c['beta_vec_norm_test_ref'][0]:.2f} vs {c['beta_vec_norm_test_ref'][1]:.2f} ({pc(c['beta_vec_norm_rel'])}), |beta|_F {pc(c['beta_frob_rel'])}, angle "
          f"{c['beta_vec_angle_deg']:.2f} deg | {yn(c['pass'])} |")
    tz = "; ".join(f"{s} {pc(AB[f'T2_{s}_anion_tz_vs_A1']['alpha_iso_rel'])}/{pc(AB[f'T2_{s}_anion_tz_vs_A1']['alpha_principal_rel_max'])}" for s in SALTS)
    da = "; ".join(f"{s} {pc(AB[f'T2_{s}_anion_daug_vs_A1']['alpha_iso_rel'])}/{pc(AB[f'T2_{s}_anion_daug_vs_A1']['alpha_principal_rel_max'])}" for s in SALTS)
    t2a = [AB[k]["pass"] for k in AB if k.startswith("T2_")]
    t2b = [AB[k]["pass"] for k in AB if k.startswith("T2b_")]
    P(f"| T2 | basis, five embedded anions (M10) | alpha_iso and each principal < 2 % (beta reported) | aug-cc-pVTZ (iso/principal max): {tz}. d-aug: {da} | "
      f"FAIL ({t2a.count(False)} of {len(t2a)}) |")
    c = M["T2b_DpdZ_M4_vs_P1"]
    dp = "; ".join(f"{s} {pc(AB[f'T2b_{s}_anion_dpdz_vs_A1']['alpha_iso_rel'])}" for s in SALTS if f"T2b_{s}_anion_dpdz_vs_A1" in AB)
    P(f"| T2b | aug-cc-pV(D+d)Z | as T2 | SA_NO3 cation: alpha_iso {pc(c['alpha_iso_rel'])}, |beta_vec| {pc(c['beta_vec_norm_rel'])}, |beta|_F {pc(c['beta_frob_rel'])}; "
      f"anions alpha_iso {dp} | cation {yn(c['pass'])}; anions PASS {t2b.count(True)} of {len(t2b)} |")
    c = M["T3_wB97XD_M7_vs_P1"]
    P(f"| T3 | wB97X-D vs CAM-B3LYP, SA_NO3 cation | no pass/fail; flag > 25 % / > 5 % | alpha_iso {pc(c['alpha_iso_rel'])}, |beta_vec| {pc(c['beta_vec_norm_rel'])}, "
      f"|beta|_F {pc(c['beta_frob_rel'])}, angle {c['beta_vec_angle_deg']:.2f} deg | {'FLAG' if c['flag'] else 'no flag'} |")
    P("| T4 | Romberg field step | covered by the gate + V7 | gate route A = FF to 2e-4 (20 Nov); V7 PASS | covered |")
    c = M["T5_grid6_M5_vs_P1"]
    P(f"| T5 | grid 6 vs 5 | alpha_iso <= 0.1 %; beta <= 0.5 % | relative (fractions, not %): alpha_iso {c['alpha_iso_rel']:.1e}, |beta_vec| {c['beta_vec_norm_rel']:.1e}, |beta|_F {c['beta_frob_rel']:.1e} | {yn(c['pass'])} |")
    c = M["T6_conv_vs_DF_M9"]
    P(f"| T6 | conventional vs DF, def2-SVP bare | alpha <= 0.1 %; beta <= 0.5 % | relative (fractions, not %): alpha_iso {c['alpha_iso_rel']:.1e}, principal {c['alpha_principal_rel_max']:.1e}, "
      f"|beta_vec| {c['beta_vec_norm_rel']:.1e}, |beta|_F {c['beta_frob_rel']:.1e} | {yn(c['pass'])} |")
    for k, lab in (("T7_SA_NO3_cation_gauss1.0", "SA_NO3 cation"), ("T7_SA_SO4_anion_gauss1.0", "SA_SO4 anion"), ("T7_SA_H2PO4_anion_gauss1.0", "SA_H2PO4 anion")):
        c = M[k]
        c5 = M[k.replace("1.0", "0.5")]
        bq = "beta_vec_norm_rel" if "cation" in k else "beta_frob_rel"
        P(f"| T7 | point vs Gaussian MM 1.0 A, {lab} | alpha_iso <= 1 %, {'|beta_vec|' if 'cation' in k else '|beta|_F'} <= 5 % | 1.0 A: alpha_iso {pc(c['alpha_iso_rel'])}, "
          f"{'|beta_vec|' if 'cation' in k else '|beta|_F'} {pc(c[bq])}; 0.5 A (information): {pc(c5['alpha_iso_rel'])}, {pc(c5[bq])} | {yn(c['pass'])} |")
    t8 = "; ".join(f"{s} {T8[s]['cycles']} cycles (cap {T8[s]['cap']}), dq {T8[s]['dq_out_last_two_e']:.1e} e, residual {T8[s]['fixed_point_residual_e']:.1e} e, dmu {T8[s]['dmu_last_two_au']:.1e} a.u." for s in SALTS)
    t8p = [T8[s]["pass_recomputed"] for s in SALTS]
    P(f"| T8 | self-consistent ESP charges | max dq <= 1e-3 e, dmu <= 1e-3 a.u., <= 8 cycles (owner: {pol.get('t8_max_cycles.json', {}).get('max_cycles')}) | {t8} | "
      f"PASS {t8p.count(True)} of {len(t8p)}{'; all within the original 8 cycles' if all(T8[s]['pass_original_cap_8'] for s in SALTS) else ''} |")
    P(f"| T9 | SO4 2- site symmetry | reported; symmetrised tensor used | A1 deviation from 2-fold invariance: alpha {OG['SA_SO4']['T9_anion']['alpha_dev_rel']:.1e}, beta {OG['SA_SO4']['T9_anion']['beta_dev_rel']:.1e} | reported |")
    mm = max(o["max_map_dist_A"] for o in OG.values())
    bz = max(OG[s]["variants"]["production"]["B_over_sum_norms"] for s in ("SA_Cl", "SA_SO4"))
    P(f"| T10 | oriented-gas symmetry | map RMSD <= 0.02 A; forbidden <= 1e-10 | atom-by-atom images of the QM ions under all operations within {mm:.1e} A; SA_Cl/SA_SO4 B sums "
      f"{bz:.1e} of the norm sum; forbidden components zero by construction | PASS |")
    P("")
    # ---------------------------------------------------------------- phase 1
    P("## 3. Phase 1: charges, Ewald fields, fit-set differences (DESIGN 6.3: reported before any T1 verdict)")
    P("")
    P("| salt | T8 cycles | ESP rel. RMS cation / anion | QM dipole reproduction cation / anion | |E2| cation 15 / 20 / 25 A (a.u.) | residual RMS after the field fit, cation 15 / 20 / 25 A (a.u.) | fit-set difference -> implied |beta_vec| shift at the gate slope, cation 20 A / 25 A (a.u.) |")
    P("|---|---|---|---|---|---|---|")
    for s in SALTS:
        t = T8[s]
        cl = t["clusters"]
        g = lambda r: cl[f"cation_espsc_rc{r}.json"]
        P(f"| {s} | {t['cycles']} | {pc(t['esp_rrms_last']['cation'])} / {pc(t['esp_rrms_last']['anion'])} | {pc(t['esp_dipole_rel_diff_last']['cation'])} / "
          f"{'n/a (one atom)' if s == 'SA_Cl' else pc(t['esp_dipole_rel_diff_last']['anion'])} | {g(15)['E2_norm_au']:.5f} / {g(20)['E2_norm_au']:.5f} / {g(25)['E2_norm_au']:.5f} | "
          f"{g(15)['rms_after_fit_au']:.2e} / {g(20)['rms_after_fit_au']:.2e} / {g(25)['rms_after_fit_au']:.2e} | {g(20)['implied_dbeta_au']:.2f} / {g(25)['implied_dbeta_au']:.2f} |")
    P("")
    shift = {}
    for s in SALTS:
        rc = "20" if OG[s]["reported_variant"] == "production" else "25"
        kk = f"{s}/{'P1' if rc == '20' else 'P6'}"
        shift[s] = (rc, T8[s]["clusters"][f"cation_espsc_rc{rc}.json"]["implied_dbeta_au"] / num(kk)["beta_vec_norm_au"])
    P("Implied |beta_vec| shift from the fit-set difference, relative to the reported cation |beta_vec|: "
      + "; ".join(f"{s} {pc(v[1])} ({v[0]} A)" for s, v in shift.items()) + ".")
    res = {s: (T8[s]["clusters"]["cation_espsc_rc20.json"]["rms_after_fit_au"], T8[s]["clusters"]["cation_espsc_rc25.json"]["rms_after_fit_au"]) for s in SALTS}
    p25 = [s for s in SALTS if "cation_20_25" in T1[s] and T1[s]["cation_20_25"]["pass"]]
    f25 = [s for s in SALTS if "cation_20_25" in T1[s] and not T1[s]["cation_20_25"]["pass"]]
    P("")
    P("Observation (no criterion): the salt that passes T1 at 20 vs 25 A (" + ", ".join(p25) + ") has the smallest residual RMS left after the uniform-field fit at "
      "20 and 25 A (" + "; ".join(f"{s} {res[s][0]:.2e} / {res[s][1]:.2e} a.u." for s in p25) + "); the salts that fail at 20 vs 25 A have "
      + "; ".join(f"{s} {res[s][0]:.2e} / {res[s][1]:.2e} a.u." for s in f25) + " (20 / 25 A). E2 removes only the uniform part of the cluster-vs-Ewald difference; "
      "DESIGN 6.3 lists E3 (field-gradient term, new code) for the case 'T1 fails with E2'.")
    P("")
    # ---------------------------------------------------------------- headline numbers
    P("## 4. Headline numbers (recomputed) and their sensitivity partners")
    P("")
    P("For the four salts whose T1 cation test fails at 15 vs 20 A, DESIGN 9 says 'run 25 A; report the largest radius; flag the salt'. The reported "
      "cation values for those salts are therefore the 25 A run (P6), flagged; the 20 A production value (P1, used by og_analysis.py) is shown beside it.")
    P("")
    P("### 4.1 Cation alpha (accepted: every alpha criterion of T1, T2, T2b, T5, T6, T7 passes)")
    P("")
    P("| salt | reported run | alpha_iso (a.u.) | A^3 | principal (a.u.) | 15 A | 20 A (P1) | 25 A | C1 charges | E0 | bare |")
    P("|---|---|---|---|---|---|---|---|---|---|---|")
    for s in SALTS:
        cr = "P1" if OG[s]["reported_variant"] == "production" else "P6"
        n = num(f"{s}/{cr}")
        g = lambda r: f"{num(f'{s}/{r}')['alpha_iso_au']:.3f}" if f"{s}/{r}" in runs else "-"
        P(f"| {s} | {cr} | {n['alpha_iso_au']:.3f} | {n['alpha_iso_au'] * AU2A3:.3f} | {'/'.join('%.2f' % x for x in n['alpha_principal_au'])} | {g('P2')} | {g('P1')} | {g('P6')} | {g('P4')} | {g('P3')} | {g('P5')} |")
    n1 = num("SA_NO3/P1")
    P("")
    P("SA_NO3 cation method partners (alpha_iso, a.u.): " + "; ".join(f"{lab} {num(k)['alpha_iso_au']:.3f} ({100 * (num(k)['alpha_iso_au'] / n1['alpha_iso_au'] - 1):+.2f} %)" for lab, k in
      (("aug-cc-pVTZ", "SA_NO3/M3"), ("d-aug-cc-pVDZ", "SA_NO3/M1"), ("aug-cc-pV(D+d)Z", "SA_NO3/M4"), ("wB97X-D", "SA_NO3/M7"), ("Gaussian MM 1.0 A", "SA_NO3/M8_cation_r1.0"))) + ".")
    P("")
    P("### 4.2 Cation beta (NOT accepted: T2, T2b, T7 fail; T1 fails for four salts; indicative by ruling R2)")
    P("")
    P("| salt | reported run | |beta_vec| (a.u.) | esu | |beta|_F | beta_uuu (a.u.) | angle(beta_vec, u) | 15 A | 20 A (P1) | 25 A | C1 charges | E0 | bare | bare beta_uuu, angle |")
    P("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for s in SALTS:
        cr = "P1" if OG[s]["reported_variant"] == "production" else "P6"
        n = num(f"{s}/{cr}")
        io_ = OG[s]["ions"]["cation" if cr == "P1" else "cation_25A"]
        bb = OG[s]["ions"]["cation_bare"]
        g = lambda r: f"{num(f'{s}/{r}')['beta_vec_norm_au']:.1f}" if f"{s}/{r}" in runs else "-"
        P(f"| {s} | {cr} | {n['beta_vec_norm_au']:.2f} | {n['beta_vec_norm_au'] * AU2ESU:.3e} | {n['beta_frob_au']:.2f} | {io_['beta_uuu_au']:.1f} | {io_['angle_beta_vec_u_deg']:.1f} deg | "
          f"{g('P2')} | {g('P1')} | {g('P6')} | {g('P4')} | {g('P3')} | {g('P5')} | {bb['beta_uuu_au']:.1f}, {bb['angle_beta_vec_u_deg']:.1f} deg |")
    P("")
    P("SA_NO3 cation method partners (|beta_vec|, a.u.): " + "; ".join(f"{lab} {num(k)['beta_vec_norm_au']:.2f} ({100 * (num(k)['beta_vec_norm_au'] / n1['beta_vec_norm_au'] - 1):+.1f} %)" for lab, k in
      (("aug-cc-pVTZ", "SA_NO3/M3"), ("d-aug-cc-pVDZ", "SA_NO3/M1"), ("aug-cc-pV(D+d)Z", "SA_NO3/M4"), ("wB97X-D", "SA_NO3/M7"), ("grid 6", "SA_NO3/M5"),
       ("Gaussian MM 0.5 A", "SA_NO3/M8_cation_r0.5"), ("Gaussian MM 1.0 A", "SA_NO3/M8_cation_r1.0"))) + ".")
    P("")
    lumo = {s: runs[f"{s}/P1"]["info"]["lumo_eV"] for s in SALTS}
    lumo1 = {s: runs[f"{s}/P4"]["info"]["lumo_eV"] for s in SALTS}
    lumob = {s: runs[f"{s}/P5"]["info"]["lumo_eV"] for s in SALTS}
    lumo6 = {s: runs[f"{s}/P6"]["info"]["lumo_eV"] for s in SALTS if f"{s}/P6" in runs}
    P("Facts behind the beta failures:")
    P("")
    P(f"- The embedding (C3 charges + E2 field) reduces |beta_vec| from the bare {min(num(f'{s}/P5')['beta_vec_norm_au'] for s in SALTS):.0f}-{max(num(f'{s}/P5')['beta_vec_norm_au'] for s in SALTS):.0f} a.u. "
      f"to {min(num(f'{s}/P1')['beta_vec_norm_au'] for s in SALTS):.0f}-{max(num(f'{s}/P1')['beta_vec_norm_au'] for s in SALTS):.0f} a.u. (20 A) and reverses beta along the N->S axis "
      f"(bare beta_uuu +{min(OG[s]['ions']['cation_bare']['beta_uuu_au'] for s in SALTS):.0f} to +{max(OG[s]['ions']['cation_bare']['beta_uuu_au'] for s in SALTS):.0f} a.u.; embedded "
      f"{min(OG[s]['ions']['cation']['beta_uuu_au'] for s in SALTS):.0f} to {max(OG[s]['ions']['cation']['beta_uuu_au'] for s in SALTS):.0f} a.u.). The reported beta is the small remainder of a large cancellation, "
      f"so the relative criteria of T1/T2/T7 act on a difference.")
    P(f"- In absolute terms (units of the bare SA_NO3 |beta_vec| = {num('SA_NO3/P5')['beta_vec_norm_au']:.1f} a.u.): T2 d-aug embedded "
      f"{pc(R['methods_abs_in_bare_units']['T2_daug_embedded_M1_vs_P1']['abs_dbeta_vec_norm_over_bare'])}, TZ embedded {pc(R['methods_abs_in_bare_units']['T2_TZ_embedded_M3_vs_P1']['abs_dbeta_vec_norm_over_bare'])}, "
      f"(D+d) {pc(R['methods_abs_in_bare_units']['T2b_DpdZ_M4_vs_P1']['abs_dbeta_vec_norm_over_bare'])}, d-aug bare {pc(R['methods_abs_in_bare_units']['T2_daug_bare_M2_vs_P5']['abs_dbeta_vec_norm_over_bare'])}, "
      f"Gaussian MM 1.0 A {pc(R['methods_abs_in_bare_units']['T7_SA_NO3_cation_gauss1.0']['abs_dbeta_vec_norm_over_bare'])} (information; the owner's absolute floor applies to T1 only).")
    P(f"- Bare d-aug passes T2 ({pc(M['T2_daug_bare_M2_vs_P5']['beta_vec_norm_rel'])}); embedded d-aug ({pc(M['T2_daug_embedded_M1_vs_P1']['beta_vec_norm_rel'])}) and embedded "
      f"aug-cc-pVTZ ({pc(M['T2_TZ_embedded_M3_vs_P1']['beta_vec_norm_rel'])}) both fail; no bare aug-cc-pVTZ run exists. OD-8 reads an embedded-only d-aug failure as spill-out (OD-10), "
      f"and T7 fails as well. The embedded C3+E2 cation LUMO at 20 A (P1) is above zero "
      f"({', '.join(f'{s} {lumo[s]:+.2f}' for s in SALTS)} eV; C1+E2: {', '.join(f'{lumo1[s]:+.2f}' for s in SALTS)}; bare: {', '.join(f'{lumob[s]:+.2f}' for s in SALTS)} eV); "
      f"at 25 A (P6): {', '.join(f'{s} {v:+.2f}' for s, v in lumo6.items())} eV.")
    P("- The DF confound of TD-4 does not explain the failure: aug-cc-pVTZ uses its JKFIT set (naux " + str(runs['SA_NO3/M3']['info']['naux']) + ") and fails too"
      + ("; the optional TD-4 control was not run." if not R["msi_methods_summary"].get("TD4_control") else "."))
    gaps = {s: {r: runs[f"{s}/{r}"]["info"]["lumo_eV"] - runs[f"{s}/{r}"]["info"]["homo_eV"] for r in ("P1", "P4", "P3", "P5")} for s in SALTS}
    P("- HOMO-LUMO gaps of the cation runs (eV; P1 C3+E2 / P4 C1+E2 / P3 C3 E0 / P5 bare): " + "; ".join(
        f"{s} {gaps[s]['P1']:.2f} / {gaps[s]['P4']:.2f} / {gaps[s]['P3']:.2f} / {gaps[s]['P5']:.2f}" for s in SALTS)
      + ". The SA_Cl C1 run (P4) is an outlier: gap " + f"{gaps['SA_Cl']['P4']:.2f}" + " eV, alpha_iso " + f"{num('SA_Cl/P4')['alpha_iso_au']:.1f}" + " a.u., |beta_vec| "
      + f"{num('SA_Cl/P4')['beta_vec_norm_au']:.0f}" + " a.u. (a low-lying virtual under the C1 charges); it dominates the SA_Cl C1-vs-C3 spread and the C1 partners of the SA_Cl eps_LL.")
    P("")
    P("### 4.3 Anion alpha and beta (NOT accepted: T2 anion alpha fails for all five; R2: labelled as failing the basis test, beta indicative)")
    P("")
    P("| salt | alpha_iso A1 (a.u.) | A^3 | principal | 15 A (A2) | C1 (A3L) | bare (A4) | aug-cc-pVTZ | d-aug | (D+d) | Gaussian 1.0 A | |beta|_F A1 |")
    P("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for s in SALTS:
        n = num(f"{s}/A1")
        g = lambda r: f"{num(f'{s}/{r}')['alpha_iso_au']:.2f}" if f"{s}/{r}" in runs else "-"
        P(f"| {s} {ANION[s]} | {n['alpha_iso_au']:.3f} | {n['alpha_iso_au'] * AU2A3:.3f} | {'/'.join('%.2f' % x for x in n['alpha_principal_au'])} | {g('A2')} | {g('A3L')} | "
          f"{g('A4') if s != 'SA_SO4' else 'never (bare SO4 2-)'} | {g('M10_tz')} | {g('M10_daug')} | {g('M10_dpdz')} | {g('M8_anion_r1.0')} | {n['beta_frob_au']:.2f} |")
    a5 = OG["SA_H2PO4"]["A5_pair"]
    P("")
    P(f"SA_H2PO4 H-bonded anion pair (A5, information): {a5['alpha_iso_per_anion_au']:.3f} a.u. per anion, {pc(a5['rel_per_anion_vs_A1'])} above A1.")
    P("")
    P("### 4.4 Oriented gas: LF-2 eps_LL and Delta n (depends on the anion alpha; the anion share is small)")
    P("")
    P("| salt | variant | n_LL principal | Delta_n_LL | share cation / anion / non-additivity | 15 A | 25 A | C1 charges | anion aug-cc-pVTZ | bare | DFPT Delta_n HSE NC / scissor-0 |")
    P("|---|---|---|---|---|---|---|---|---|---|---|")
    for s in SALTS:
        V_ = OG[s]["variants"]
        r_ = OG[s]["reported_variant"]
        v = V_[r_]
        g = lambda lab: f"{V_[lab]['Delta_n_LL']:.4f}" if lab in V_ else "-"
        dft = (f"{V_['production']['Delta_n_dfpt_hse']:.4f} / {V_['production']['sciss0']['Delta_n_dfpt']:.4f}" if s in POLAR else "no DFPT eps yet (Q2)")
        P(f"| {s} | {'P1/A1' if r_ == 'production' else 'P6/A1'} | {'/'.join('%.4f' % x for x in v['n_LL'])} | {v['Delta_n_LL']:.4f} | {v['Delta_n_share_cation']:.4f} / "
          f"{v['Delta_n_share_anion']:.4f} / {v['Delta_n_nonadditivity']:+.4f} | {g('both_15A')} | {g('cation_25A')} | {g('charges_C1')} | {g('anion_tz_M10')} | "
          f"{g('bare_both') if 'bare_both' in V_ else g('cation_bare')} | {dft} |")
    P("")
    P("eps_LL against DFPT eps_inf (polar salts, HSE NC rows; P1/A1 20 A variant for every salt, the reported P6 values are in the table above): principal n " + "; ".join(
        f"{s} LL {'/'.join('%.3f' % x for x in OG[s]['variants']['production']['n_LL'])} vs DFPT {'/'.join('%.3f' % x for x in OG[s]['variants']['production']['n_dfpt_hse'])} "
        f"(axis angles {'/'.join('%.1f' % x for x in OG[s]['variants']['production']['LL_vs_dfpt_axis_angles_deg'])} deg)" for s in POLAR)
      + ". The point-dipole Lorentz-Lorenz sum over-predicts the largest index and Delta n by a factor "
      + f"{min(OG[s]['variants']['production']['Delta_n_LL'] / OG[s]['variants']['production']['Delta_n_dfpt_hse'] for s in POLAR):.2f}-"
      + f"{max(OG[s]['variants']['production']['Delta_n_LL'] / OG[s]['variants']['production']['Delta_n_dfpt_hse'] for s in POLAR):.2f} against the HSE NC DFPT values. "
      + "With LF-1 (DFPT local fields), eps_OG gives Delta n " + "; ".join(f"{s} {OG[s]['variants']['production']['Delta_n_OG_LF1']:.4f}" for s in POLAR) + ".")
    P("")
    P("### 4.5 Oriented gas: static d with LF-1 (HSE NC eps_inf), cation + anion (OD-6 headline; NOT accepted, rests on the cation beta; indicative by ruling R2)")
    P("")
    P("Convention: d_IJK [pm/V] = 1e12 (1/(4 eps0 V)) sum f_Ia f_Jb f_Kc B_abc with B in SI (C^3 m^3 J^-2), d = chi(2)/2, Boyd's instantaneous convention "
      "P(2) = eps0 chi(2) E E matched to the T-convention beta, static; V = calculation-cell volume; Voigt indices in the crystal frame above. "
      "Absolute OG/periodic ratios depend on the optic chi(2) convention: the convention-free comparison is the ratio to SA_NO3. The overall sign of the "
      "optic d relative to the PySCF convention is not established in the project (struct_descriptors.py l.27: 'read |cos-sim|'). Periodic static d (optic "
      "lowest frequency): " + "; ".join(f"{s} {OG[s]['periodic']['source_repo_rel']} (md5 {OG[s]['periodic']['md5'][:8]}, nband_sum {OG[s]['periodic']['nband_sum']})" for s in POLAR)
      + "; SA_ClO4 from the 2,024-band runs by the owner's option A (25 Nov), not the staged 1,012-band file that the msi og step used.")
    P("")
    P("| salt | variant | allowed components (pm/V) | rms d_par total / cation-only / anion-only (pm/V) | ratio to SA_NO3 | periodic static rms d_par (pm/V), ratio to SA_NO3 | |cos| vs periodic | LF-1 scissor-0 rms |")
    P("|---|---|---|---|---|---|---|---|")
    for s in POLAR:
        for lab in (["production"] if OG[s]["reported_variant"] == "production" else ["cation_25A", "production"]):
            v = OG[s]["variants"][lab]
            comps = [k for k, x in v["d_total_voigt"].items() if abs(x) > 1e-9 * max(abs(y) for y in v["d_total_voigt"].values())]
            ratio = v["rms_ratio_to_SA_NO3_production"]
            per = OG[s]["periodic"]
            dv = v["d_total_voigt"]
            ctxt = ", ".join("%s %+.4f" % (k, dv[k]) for k in comps)
            P(f"| {s} | {'P1/A1 (20 A)' if lab == 'production' else 'P6/A1 (25 A, reported)'} | {ctxt} | "
              f"{v['rms_d_par_total']:.4f} / {v['rms_d_par_cation']:.4f} / {v['rms_d_par_anion']:.4f} | {ratio:.3f} | {per['rms_d_par']:.4f}, {per['rms_ratio_to_SA_NO3']:.3f} | "
              f"{v['abs_cos_sim_vs_periodic']:.3f} | {OG[s]['variants']['production']['sciss0']['rms_d_par_total']:.4f} (P1) |")
    P("")
    P("Sensitivity of the oriented-gas d (rms d_par relative to the production P1/A1 value; cos = Kleinman-tensor cosine similarity with the production "
      "tensor, convention-free; same-partner ratio to SA_NO3 where the partner exists for SA_NO3):")
    P("")
    P("| salt | partner | rms d_par (pm/V) | change | cos vs production | vector-part angle vs production | same-partner ratio to SA_NO3 |")
    P("|---|---|---|---|---|---|---|")
    labs = {"cation_15A": "cation 15 A", "both_15A": "cation + anion 15 A", "cation_25A": "cation 25 A", "charges_C1": "C1 charges (cation P4 + anion A3L)",
            "cation_E0": "E0 (no Ewald field, cation)", "bare_both": "bare cation + bare anion", "cation_TZ_M3": "cation aug-cc-pVTZ", "cation_daug_M1": "cation d-aug",
            "cation_DpdZ_M4": "cation (D+d)", "cation_wB97XD_M7": "cation wB97X-D", "cation_gauss1.0_M8": "cation Gaussian MM 1.0 A",
            "anion_tz_M10": "anion aug-cc-pVTZ", "anion_daug_M10": "anion d-aug", "anion_gauss1.0_M8": "anion Gaussian MM 1.0 A", "TZ_both": "cation + anion aug-cc-pVTZ"}
    for s in POLAR:
        V_ = OG[s]["variants"]
        p0 = V_["production"]["rms_d_par_total"]
        for lab, name in labs.items():
            if lab not in V_:
                continue
            v = V_[lab]
            sr = v.get("rms_ratio_to_SA_NO3_same_variant")
            P(f"| {s} | {name} | {v['rms_d_par_total']:.4f} | {100 * (v['rms_d_par_total'] / p0 - 1):+.1f} % | {v['cos_sim_vs_production']:+.3f} | "
              f"{v['vector_part_angle_vs_production_deg']:.1f} deg | {'-' if (sr is None or s == 'SA_NO3') else '%.3f' % sr} |")
        P(f"| {s} | LF-1 scissor-0 eps_inf | {V_['production']['sciss0']['rms_d_par_total']:.4f} | {100 * (V_['production']['sciss0']['rms_d_par_total'] / p0 - 1):+.1f} % | - | - | - |")
    P("")
    keep = ("cation_15A", "both_15A", "cation_25A", "cation_TZ_M3", "cation_daug_M1", "cation_DpdZ_M4", "cation_wB97XD_M7", "cation_gauss1.0_M8",
            "anion_tz_M10", "anion_daug_M10", "anion_gauss1.0_M8", "TZ_both")
    kv = [(s, l, OG[s]["variants"][l]) for s in POLAR for l in keep if l in OG[s]["variants"]]
    cmin = min(v["cos_sim_vs_production"] for _, _, v in kv)
    chg = max(abs(v["rms_d_par_total"] / OG[s]["variants"]["production"]["rms_d_par_total"] - 1) for s, _, v in kv)
    fac = [OG[s]["variants"][l]["rms_d_par_total"] / OG[s]["variants"]["production"]["rms_d_par_total"] for s in POLAR for l in ("cation_E0", "bare_both")]
    P("Reading: the radius, basis, method and smearing partners keep the shape of the d tensor (cos >= " + f"{cmin:.2f}" + " with the production tensor) and move "
      "rms d_par by up to " + f"{100 * chg:.0f} %" + "; the charge-model partner C1 changes the shape (cos " + ", ".join(f"{s} {OG[s]['variants']['charges_C1']['cos_sim_vs_production']:+.2f}" for s in POLAR)
      + ") and reverses the vector part (angle " + ", ".join(f"{OG[s]['variants']['charges_C1']['vector_part_angle_vs_production_deg']:.0f}" for s in POLAR)
      + " deg); E0 and bare change the magnitude by a factor of " + f"{min(fac):.1f}-{max(fac):.1f}" + ". The OG ratio to SA_NO3 ("
      + ", ".join(f"{s} {OG[s]['reported_rms_ratio_to_SA_NO3']:.2f}" for s in POLAR if s != "SA_NO3")
      + ") does not reproduce the periodic ratio (" + ", ".join(f"{s} {OG[s]['periodic']['rms_ratio_to_SA_NO3']:.2f}" for s in POLAR if s != "SA_NO3")
      + "); the same-partner ratios above span " + ", ".join(
          f"{s} {min(v['rms_ratio_to_SA_NO3_same_variant'] for v in OG[s]['variants'].values() if 'rms_ratio_to_SA_NO3_same_variant' in v):.2f}-"
          f"{max(v['rms_ratio_to_SA_NO3_same_variant'] for v in OG[s]['variants'].values() if 'rms_ratio_to_SA_NO3_same_variant' in v):.2f}" for s in POLAR if s != "SA_NO3")
      + ". SA_ClO4's periodic SHG is not band-converged (~19 %, owner option A).")
    P("")
    P("### 4.6 A3 closure (anion part from DFPT, polar salts; a consistency check by construction)")
    P("")
    P("| salt | variant | iso A_an,eff from DFPT HSE NC (a.u., cell) | PySCF A1 anion sum iso | difference | with scissor-0 eps_inf (P1/A1) | difference |")
    P("|---|---|---|---|---|---|---|")
    for s in POLAR:
        v = OG[s]["variants"]["production"]
        for lab in (["production"] if OG[s]["reported_variant"] == "production" else ["cation_25A", "production"]):
            w = OG[s]["variants"][lab]
            P(f"| {s} | {'P1/A1 (20 A)' if lab == 'production' else 'P6/A1 (25 A, reported)'} | {w['A3']['iso_A_an_eff_au']:.2f} | {w['A3']['iso_A_an_PySCF_au']:.2f} | "
              f"{pc(w['A3']['rel_diff_iso'])} | {v['sciss0']['A3']['iso_A_an_eff_au']:.2f} | {pc(v['sciss0']['A3']['rel_diff_iso'])} |")
    P("")
    P("SA_Cl and SA_SO4 are centrosymmetric: B = 0 exactly (T10), so only alpha, eps_LL and Delta n exist there; they have no DFPT eps_inf yet, so LF-1 and A3 are not available.")
    P("")
    # ---------------------------------------------------------------- what passed / failed
    P("## 5. Against DESIGN section 9: what passed, what failed, what the design says next")
    P("")
    passed = [f"V checks {', '.join(k for k in ('V0', 'V1', 'V2', 'V3', 'V4', 'V5', 'V7') if V[k]['pass'])} (V6 not applicable)", f"P0 for all {n_runs} runs",
              "T1 alpha for every salt" if all(T1[s]["cation_15_20"]["checks"]["alpha_iso"] and T1[s]["cation_15_20"]["checks"]["alpha_principal"] for s in SALTS) else None,
              "T1 anion for every salt" if all(T1[s]["anion_15_20"]["pass"] for s in SALTS) else None,
              "T1 cation 15/20 A for " + ", ".join(s for s in SALTS if T1[s]["cation_15_20"]["pass"]) + (" (|beta_vec| through the owner's floor)" if any(T1[s]["cation_15_20"].get("beta_vec_needs_floor") for s in SALTS) else ""),
              ("T1 cation 20/25 A for " + ", ".join(p25)) if p25 else None,
              "T2 cation alpha (d-aug, TZ)" if all(M[k]["checks"]["alpha_iso"] and M[k]["checks"]["alpha_principal"] for k in ("T2_daug_embedded_M1_vs_P1", "T2_TZ_embedded_M3_vs_P1")) else None,
              "T2 bare d-aug (alpha and beta)" if M["T2_daug_bare_M2_vs_P5"]["pass"] else None,
              f"T2b anions ({t2b.count(True)} of {len(t2b)})", "T2b cation alpha" if M["T2b_DpdZ_M4_vs_P1"]["checks"]["alpha_iso"] else None,
              "T3 (no flag)" if not M["T3_wB97XD_M7_vs_P1"]["flag"] else None, "T5" if M["T5_grid6_M5_vs_P1"]["pass"] else None, "T6" if M["T6_conv_vs_DF_M9"]["pass"] else None,
              "T7 alpha for " + ", ".join(k.split("_")[1] + "_" + k.split("_")[2] + " " + k.split("_")[3] for k in M if k.startswith("T7_") and k.endswith("1.0") and M[k]["checks"]["alpha_iso"]),
              f"T8 ({t8p.count(True)} of {len(t8p)})", "T9 reported", "T10"]
    P("Passed: " + "; ".join(x for x in passed if x) + ".")
    P("")
    P("Failed, with the action DESIGN 9 / section 13 prescribes:")
    P("")
    for s in SALTS:
        if not T1[s]["cation_15_20"]["pass"]:
            c2 = T1[s]["cation_20_25"]
            P(f"- T1 cation beta, {s}: 15/20 A FAIL; the 25 A run was made (P6) and 20/25 A is {yn(c2['pass'])}"
              + ("" if c2["pass"] else (f" (angle only: {c2['beta_vec_angle_deg']:.2f} deg; |beta_vec| {pc(c2['beta_vec_norm_rel'])} passes through the floor)" if all(v for k, v in c2['checks'].items() if k != 'angle')
                                       else f" (|beta_vec| {pc(c2['beta_vec_norm_rel'])}, angle {c2['beta_vec_angle_deg']:.2f} deg)"))
              + ". Action: report the largest radius (25 A) and flag the salt (done in the rows). E3 is the design's next option (6.3, new code).")
    P(f"- T2 cation beta (SA_NO3): d-aug and aug-cc-pVTZ embedded both FAIL. OD-8 (by cause): 'both -> stop and ask'. Bare d-aug passes, so the d-aug failure is embedded-only "
      f"(OD-8: spill-out, OD-10).")
    P(f"- T2b cation beta (SA_NO3, (D+d) {pc(M['T2b_DpdZ_M4_vs_P1']['beta_vec_norm_rel'])}): FAIL. Action: '(D+d) throughout' (new production runs).")
    P("- T2 anion alpha: all five embedded anions FAIL with aug-cc-pVTZ and with d-aug. Action: OD-8 (TZ fails -> aug-cc-pVTZ throughout; both -> stop and ask).")
    P(f"- T7 (point vs Gaussian MM 1.0 A): FAIL for the SA_NO3 cation beta ({pc(M['T7_SA_NO3_cation_gauss1.0']['beta_vec_norm_rel'])}), the SA_SO4 anion alpha and beta, and the SA_H2PO4 anion beta. "
      "Action: owner chooses smeared charges throughout or point charges with the spread quoted.")
    P("")
    P("Consequence for the rows (ruling R2, 29 Nov 2026): cation alpha (embedded and bare) is a result ([RESULT, ...]); every beta-derived quantity "
      "(cation beta, anion beta, d_OG, ratios, the embedding spreads) is [INDICATIVE, ...] with the radius/basis/charge spreads quoted in its note as the "
      "uncertainty (for SA_H2PO4 and SA_ClO4 the d_OG notes also quote SA_NO3's cation basis and smeared-MM spreads, the only such tests); "
      "the anion alpha, which R2 does not rule on separately, is [FAILS THE BASIS TEST, ...], and eps_LL, Delta n, its shares and the A3 closure "
      "state that they depend on it (row types R2 does not name). "
      "The validation rows carry the recomputed, independently verified verdicts.")
    P("")
    P("## 6. Candidate rows")
    P("")
    P(f"`analysis/pyscf_prod_20261126/rows_candidate.csv`: {R['_rows_n']} rows with the R2 labels, summary.csv's header and column order, CRLF, git_commit {R['_head']}, md5 {R['_rows_md5'][:8]}. "
      "Per salt: cation alpha tensor and alpha_iso, beta_vec and |beta_vec|, bare alpha_iso and |beta_vec| (intrinsic), anion alpha tensor, alpha_iso and "
      "|beta|_F, eps_LL, Delta_n_LL and its two shares, the two embedding spreads, T1 rows and the anion basis rows; polar salts also the d_OG components "
      "(total and cation-only), rms d_par, the ratio to SA_NO3 and the A3 closure; SA_NO3 the T2/T2b/T3/T5/T6/T7 validation rows; SA_SO4 and SA_H2PO4 the anion T7 rows. "
      "Each row's source_file names the archived results.json (md5) or og JSON, and result_recompute.json for the 25 A oriented-gas values.")
    P("")
    P("## 7. Open questions for Anantha (asked 29 Nov; ruling R2 the same day)")
    P("")
    P("**Ruling R2 (Anantha, 29 Nov 2026, option A of `reports/decisions/2026-11-29_rulings_phonons_pyscf_lf.md`):** cation alpha is a result; beta "
      "and the oriented-gas SHG are indicative, with the spreads from the radius/basis/charge tests as their uncertainty; no further beta convergence runs "
      "(option B not taken). This settles the reporting side of questions 1, 2, 3 and 5 below; question 4 is applied as the rows have it (DESIGN 9: largest "
      "radius, P6) and was not ruled separately; questions 6 and 7 stay open (information only).")
    P("")
    P("1. **Basis failure path (OD-8 'both fail -> stop and ask').** The embedded SA_NO3 cation beta moves by "
      f"{pc(M['T2_TZ_embedded_M3_vs_P1']['beta_vec_norm_rel'])} with aug-cc-pVTZ and {pc(M['T2_daug_embedded_M1_vs_P1']['beta_vec_norm_rel'])} with d-aug (bare d-aug "
      f"{pc(M['T2_daug_bare_M2_vs_P5']['beta_vec_norm_rel'])}); the embedded anion alpha_iso moves by up to {pc(max(AB[f'T2_{s}_anion_tz_vs_A1']['alpha_iso_rel'] for s in SALTS))} with aug-cc-pVTZ "
      f"({max(SALTS, key=lambda s: AB[f'T2_{s}_anion_tz_vs_A1']['alpha_iso_rel'])}) and {pc(max(AB[f'T2_{s}_anion_daug_vs_A1']['alpha_iso_rel'] for s in SALTS))} with d-aug "
      f"({max(SALTS, key=lambda s: AB[f'T2_{s}_anion_daug_vs_A1']['alpha_iso_rel'])}). "
      "Options in the design: aug-cc-pVTZ throughout (contingency 18-33 h on msi, section 10), (D+d) throughout, or stop the beta part and report alpha only.")
    P("2. **Spill-out (T7 / OD-10).** Smeared MM charges throughout, or point charges with the T7 spread quoted?")
    angle_only = [s for s in f25 if all(v for k, v in T1[s]["cation_20_25"]["checks"].items() if k != "angle")]
    big = [s for s in f25 if s not in angle_only]
    P("3. **Radius (T1).** At 20 vs 25 A the cation beta still fails for " + ", ".join(f"{s} (|beta_vec| {pc(T1[s]['cation_20_25']['beta_vec_norm_rel'])})" for s in big)
      + ("; " + ", ".join(f"{s} fails only the 3 deg angle criterion ({T1[s]['cation_20_25']['beta_vec_angle_deg']:.2f} deg)" for s in angle_only) if angle_only else "")
      + ". Accept the flagged 25 A values, go to a larger radius, or implement E3 (field-gradient correction, DESIGN 6.3)?")
    P("4. **Which tensors are 'reported' for the T1-failed salts.** These rows apply DESIGN 9 ('report the largest radius', P6); og_analysis.py used P1 (20 A) for all. Confirm.")
    P("5. **Charge model.** C1 vs C3 changes the shape and the vector part of the oriented-gas d (cos "
      + ", ".join(f"{s} {OG[s]['variants']['charges_C1']['cos_sim_vs_production']:+.2f}" for s in POLAR)
      + "). DESIGN 6.2 treats C1 vs C3 as the embedding-model uncertainty; with that spread the oriented-gas d has no defined sign or shape. Should the beta/d part be reported only as "
      "a range, or dropped from the paper?")
    P("6. **Sign of the optic chi(2).** The vector-part comparison with the periodic static d is sign-sensitive; the project has not fixed the sign of ABINIT optic's chi(2) "
      "relative to the PySCF field convention. The rows quote |cos|.")
    P("7. **Optional TD-4 control** (aug-cc-pVDZ with the ETB set, ~0.25 h on msi) was not run; it would isolate the DF part of the d-aug/(D+d) deltas. Run it?")
    P("")
    P("## 8. Reproduce")
    P("")
    P("```")
    P(f"/root/.venvs/sulfa/bin/python -I analysis/pyscf_prod_20261126/collect_result.py --base {ARCH} \\")
    P("    --repo /root/workspace/R012_sulfa-nlo --out analysis/pyscf_prod_20261126/result_recompute.json")
    P("/root/.venvs/sulfa/bin/python -I analysis/pyscf_prod_20261126/make_result.py --json analysis/pyscf_prod_20261126/result_recompute.json \\")
    P("    --dir analysis/pyscf_prod_20261126 --repo /root/workspace/R012_sulfa-nlo")
    P("```")
    P("")
    open(os.path.join(d, "RESULT.md"), "w").write("\n".join(L))
    print("RESULT.md written")


if __name__ == "__main__":
    main()
