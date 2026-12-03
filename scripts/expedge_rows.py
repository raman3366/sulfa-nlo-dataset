#!/usr/bin/env python3
"""Append the KDP experimental-edge (D5) optic results to results/summary.csv, reading every number from the
analysis JSON (scripts/optic_analysis.py) and, for route R only, the ChiTotRe files (lowest omega = near-static limit).
SHG route (PLAN_2026-11-16_decisions.md §3) from the JSON's shg_normalisation (absent before 16 Nov 2026 = route R):
route R = ABINIT 10.0.3 resonant-only nlinopt, values as written; route (R+AR)/2 = ABINIT >= 10.4 nlinopt with the
anti-resonant terms: the near-static values then come from the JSON's chi2.static (after chi_scale 0.5), never from
the raw ChiTotRe files (which hold R + AR), and every quantity name gets the suffix _RAR2.
usage: python3 scripts/expedge_rows.py COMMIT [--dir DIR]   (DIR under results/stage3/<ID>/, default expedge)
       [--ids ID,ID] [--date DATE] [--machine TEXT] [--runs-on TEXT] [--powder-json J] [--out FILE]
The defaults give the 14 Nov KDP rows unchanged (ids KDP_a_Fdd2,KDP_c_midH; date 2026-11-14; source machine
"msi:/data/runs/expedge/<ID>"; runs on msi; rows appended to results/summary.csv). --machine is a text with {sid}.
Salt IDs (SA_*; added 20 Nov 2026 for SA_NO3 expedge_ar1083): max |d| rows (modulus of the complex d, calculation frame)
at 1064/1550 nm and the lowest omega instead of d36, Delta n at 1064/532 nm; k, ecut, nband_sum and frame from the JSON;
the notes compare with the production JSON of the same route (DIR with expedge -> production, optic_hse_analysis.json)
and give max|d| / d36 of the KDP expedge JSONs of the same route (results/stage3/KDP_{a_Fdd2,c_midH}/DIR); with
--powder-json (validation/optic1083/s18/san_powder_benchmark.py run on the salt and KDP_a_Fdd2 expedge JSONs of DIR)
one powder-ratio row.
KDP_b_ice (added 24 Nov 2026 for KDP_b expedge_ar1083, plan 2026-11-17 item 1.9 (d)): the KDP_a/c quantity names; nband_sum,
k, ecut, broadening and space group from the JSON (KDP_a/c keep their fixed text); point group 222 makes d14, d25 and d36
independent, so the notes give d14 and d25 separately; the calculation frame is the KDP tetragonal frame (R = 1, checked in
the JSON); the scissor file is DIR/scissor_expedge.json (no expedge/ fallback); the lowest-omega note compares with the
KDP_b production JSON and the KDP_c_midH expedge JSON of the same route and DIR. KDP_a/c and salt rows are unchanged."""
import csv, json, os, sys, glob
import importlib.util

# NaN gate (26 Nov 2026; Anantha, rule 3 of the 1e-10 Ha guard decision: every optic analysis checks for NaN/Inf and
# stops on it; validation/v4/SA_Cl/diag_sc1e-10/NAN_GATE.md): each ChiTotRe file read here (route R) goes through
# tools/optic_nan_check.py first; NaN/Inf/'*****' is a STOP naming the file. Rows are otherwise unchanged.
_GATE_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "tools", "optic_nan_check.py")
_GATE = None


def nan_gate(files):
    global _GATE
    if _GATE is None:
        if not os.path.isfile(_GATE_PATH):
            raise SystemExit(f"STOP: NaN gate {_GATE_PATH} not found (no optic file is read without it)")
        spec = importlib.util.spec_from_file_location("optic_nan_check", _GATE_PATH)
        _GATE = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(_GATE)
    try:
        _GATE.require_clean(files, what="expedge_rows")
    except _GATE.OpticNaNError as e:
        raise SystemExit(f"STOP: {e}")


COMMIT = sys.argv[1]
DIR = sys.argv[sys.argv.index("--dir") + 1] if "--dir" in sys.argv else "expedge"


def opt(name, default):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


DATE = opt("--date", "2026-11-14")
IDS = opt("--ids", "KDP_a_Fdd2,KDP_c_midH").split(",")
MACHINE = opt("--machine", "msi:/data/runs/expedge/{sid}")
RUNS_ON = opt("--runs-on", "msi")
OUT = opt("--out", "results/summary.csv")
PJ = opt("--powder-json", None)
AX = "xyz"


def lowest(sid, comp, a):
    """near-static Re chi(2) (pm/V) of component comp ('0001_0002_0003') and its energy (eV)"""
    sn = a.get("shg_normalisation") or {"route": "R", "chi_scale": 1.0}
    if sn["chi_scale"] != 1.0 or sn["route"] != "R":
        st = a["chi2"]["static"]
        i, j, k = (int(x) - 1 for x in comp.split("_"))
        name = AX[i] + AX[min(j, k)] + AX[max(j, k)]
        return st["E_eV"], st["chi_pm_V"][name][0]
    f = f"results/stage3/{sid}/{DIR}/optic_expedge_{comp}-ChiTotRe.out"
    nan_gate([f])
    for line in open(f):
        if line.strip() and not line.lstrip().startswith("#"):
            e, esu, si = map(float, line.split())
            return e, si  # fundamental energy (eV), Re chi(2) in pm/V
    raise SystemExit(f"no data in {f}")


def res(path):
    r = json.load(open(path))["results"]
    return r[0] if isinstance(r, list) else r


def route(r):
    return (r.get("shg_normalisation") or {"route": "R", "chi_scale": 1.0})["route"]


def salt_rows(sid, sc, a, code, T, src, tag):
    """max|d|, Delta n and (with --powder-json) the powder ratio of a salt, every number from the JSONs"""
    s, op, sy = a["system"], a["optic_parameters"], a["symmetry"]
    lot = (f"{code}; experimental-edge scissor {sc['scissor_Ha']} Ha ({sc['scissor_eV']} eV; optic gap at E_exp "
           f"{sc['E_exp_eV']} eV); nband_sum {op['nband_sum']} (nocc {s['nocc']}); k {'x'.join(map(str, s['k_optics']))}; "
           f"ecut {s['ecut_Ha']} Ha; broadening {op['broadening']} Ha; PBE+D3(BJ) fixed-cell geometry at the X-ray cell; "
           f"calculation frame x||a, y||b, z = x cross y ({sy['spacegroup']}, point group {sy['pointgroup']})")
    pdir = DIR.replace("expedge", "production")
    pf = f"results/stage3/{sid}/{pdir}/optic_hse_analysis.json"
    P = res(pf) if os.path.exists(pf) else None
    if P is not None and route(P) != route(a):
        P = None
    K = {}
    for m in ("KDP_a_Fdd2", "KDP_c_midH"):
        kf = f"results/stage3/{m}/{DIR}/optic_expedge_analysis.json"
        if os.path.exists(kf) and route(res(kf)) == route(a):
            K[m] = res(kf)
    out = []

    def comp(key, m, pm):
        prod = (f"production ({pf}, NC HSE scissor {P['optic_parameters']['scissor']} Ha) {pm:.4f} pm/V, expedge "
                f"{100 * (m / pm - 1):+.1f} %" if P is not None else f"no production JSON of this route in {pdir}")
        kdp = "; ".join(f"/ |d36|({k} expedge, E_exp per its scissor_expedge.json) "
                        f"{abs(block(K[k], key)['kdp']['d36_t'][0]):.4f} = {m / abs(block(K[k], key)['kdp']['d36_t'][0]):.3f}"
                        for k in K) or "no KDP expedge JSON of this route"
        return prod, kdp

    def block(r, key):
        return r["chi2"]["static"] if key == "static" else r["chi2"]["at"][key]

    for key, name in (("1064", "1064nm"), ("1550", "1550nm"), ("static", "lowest_omega")):
        b = block(a, key)
        m = b["max_abs_d_pm_V"]
        prod, kdp = comp(key, m, block(P, key)["max_abs_d_pm_V"] if P is not None else None)
        dl = ", ".join(f"{k} {v[0]:.4f}" for k, v in b["d_pm_V"].items() if abs(v[0]) > 0)
        at = f"at the lowest optic energy {b['E_eV']:.6f} eV (near-static); " if key == "static" else ""
        exp = (f"; E_exp source: {sc['E_exp_source']}"
               + (f" [source status: {sc['E_exp_source_status']}]" if sc.get("E_exp_source_status") else "")
               if key == "1064" else "")
        sy_b = b["symmetry"]
        forb = (f"forbidden components max {sy_b['forbidden_computed_max_rel']:.1e} of max|chi|"
                if set(sy_b["forbidden"]) & set(sy_b["computed"]) else
                f"forbidden components not computed (fixed to 0 by point group {sy['pointgroup']})")
        out.append([sid, f"max_abs_d_{name}_expedge{T}", f"{m:.4f}", "pm/V", lot, src, DATE, COMMIT,
                    f"{tag}; {at}max |d| component {b['max_abs_d_component']} (modulus of complex d); {prod}; ratio to "
                    f"KDP on the same expedge route max|d| {kdp}; Re d (pm/V, calculation frame): {dl}; {forb}{exp}"])
    for wl in ("1064", "532"):
        L = a["linear"]["at"][wl]
        n = L["n_principal"]
        prod = (f"production {P['linear']['at'][wl]['delta_n']:.5f} ({100 * (L['delta_n'] / P['linear']['at'][wl]['delta_n'] - 1):+.1f} %)"
                if P is not None else "no production JSON of this route")
        out.append([sid, f"Delta_n_{wl}nm_expedge{T}", f"{L['delta_n']:.5f}", "-", lot, src, DATE, COMMIT,
                    f"{tag}; principal n {n[0]:.5f} {n[1]:.5f} {n[2]:.5f} (IPA; no local fields; principal axes from the "
                    f"full eps incl. xz); {prod}"])
    if PJ:
        pj = json.load(open(PJ))
        want = (src.split(" ")[0], f"results/stage3/KDP_a_Fdd2/{DIR}/optic_expedge_analysis.json")
        if (pj["inputs"]["SA_NO3"]["json"], pj["inputs"]["KDP"]["json"]) != want:
            raise SystemExit(f"{PJ}: inputs {pj['inputs']['SA_NO3']['json']}, {pj['inputs']['KDP']['json']} are not {want}")
        pt = pj["points"]
        x = pt["1064"]
        out.append([sid, f"powder_SHG_x_KDP_1064nm_expedge{T}", f"{x['powder_ratio']:.2f}", "x KDP",
                    f"{sid} and KDP_a_Fdd2 on the same experimental-edge protocol ({code}): scissors "
                    f"{pj['inputs']['SA_NO3']['scissor_Ha']} / {pj['inputs']['KDP']['scissor_Ha']} Ha (optic gaps at the "
                    f"experimental edges); nband_sum {pj['inputs']['SA_NO3']['nband_sum']} / {pj['inputs']['KDP']['nband_sum']}; "
                    f"powder formula {pj['formula']}; rotation-invariant (each tensor in its own calculation frame)",
                    f"{PJ} (validation/optic1083/s18/san_powder_benchmark.py; inputs {want[0]} and {want[1]})", DATE, COMMIT,
                    f"EXPEDGE (D5), like-for-like: {sid} and KDP_a_Fdd2 each with the scissor to its own experimental edge "
                    f"(scissor_expedge.json); measured {pj['measured']['value']} x KDP ({pj['measured']['source']}); computed / measured = "
                    f"{x['ratio_to_measured']:.2f}: {'inside' if x['within_factor_2'] else 'OUTSIDE'} the window "
                    f"{pj['measured']['window'][0]}-{pj['measured']['window'][1]}; 1550 nm {pt['1550']['powder_ratio']:.3f}, "
                    f"lowest omega {pt['static']['powder_ratio']:.3f}; with Im d {x['powder_ratio_complex']:.3f}; <d_perp^2> "
                    f"ratio {x['powder_ratio_perp']:.3f}; <d_par^2> {sid} {x['SA_NO3']['d_par2']:.5f}, KDP_a "
                    f"{x['KDP_a']['d_par2']:.5f} (pm/V)^2; max|d| / d36(KDP_a) {x['max_abs_d_over_d36']:.3f}; IPA, no local fields"])
    return out


def kdpb_rows(sid, sc, a, code, T, src, tag):
    """KDP_b_ice: d36 at 1064/1550 nm and the lowest omega, Delta n at 1064/532 nm, every number from the JSONs"""
    s, op, sy = a["system"], a["optic_parameters"], a["symmetry"]
    for key in ("1064", "1550"):
        kb = a["chi2"]["at"][key]["kdp"]
        if kb["R"] != [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] or kb["R_matches_kdp_models_json"] is not True:
            raise SystemExit(f"{sid}: KDP frame rotation {kb['R']} is not the identity checked against kdp_models.json")
    lot = (f"{code}; experimental-edge scissor {sc['scissor_Ha']} Ha ({sc['scissor_eV']} eV; optic gap at "
           f"E_exp {sc['E_exp_eV']} eV); nband_sum {op['nband_sum']}; k {'x'.join(map(str, s['k_optics']))}; "
           f"ecut {s['ecut_Ha']:g} Ha; broadening {op['broadening']} Ha; PBE+D3(BJ) geometry; "
           f"KDP tetragonal frame = calculation frame ({sy['spacegroup']} ice-rule model)")
    k1064, k1550 = a["chi2"]["at"]["1064"]["kdp"], a["chi2"]["at"]["1550"]["kdp"]
    lin = a["linear"]["at"]
    ind = f"(point group {sy['pointgroup']}: independent)"
    choice = (f"; E_exp choice: {sc['phase']} (validation/kdpb_expedge_s5/README.md section 1: option A, the lead's "
              f"decision, recorded there and in PROGRESS.md; the source status below was written before it); "
              f"E_exp source: {sc['E_exp_source']}"
              + (f" [source status: {sc['E_exp_source_status']}]" if sc.get("E_exp_source_status") else ""))
    out = [[sid, f"d36_1064nm_expedge{T}", f"{k1064['d36_t'][0]:.4f}", "pm/V", lot, src, DATE, COMMIT,
            f"{tag}; |d36|/0.39 = {k1064['d36_over_0p39']:.3f}; d14 {k1064['d14_t'][0]:.4f}, d25 {k1064['d25_t'][0]:.4f} "
            f"pm/V {ind}{choice}"],
           [sid, f"d36_1550nm_expedge{T}", f"{k1550['d36_t'][0]:.4f}", "pm/V", lot, src, DATE, COMMIT,
            f"{tag}; d14 {k1550['d14_t'][0]:.4f}, d25 {k1550['d25_t'][0]:.4f} pm/V {ind}"]]
    for wl in ("1064", "532"):
        n = lin[wl]["n_principal"]
        out.append([sid, f"Delta_n_{wl}nm_expedge{T}", f"{lin[wl]['delta_n']:.5f}", "-", lot, src, DATE, COMMIT,
                    f"{tag}; principal n {n[0]:.5f} {n[1]:.5f} {n[2]:.5f} (IPA; no local fields)"])
    e, c123 = lowest(sid, "0001_0002_0003", a); _, c213 = lowest(sid, "0002_0001_0003", a)
    _, c312 = lowest(sid, "0003_0001_0002", a)
    d14, d25, d36 = c123 / 2, c213 / 2, c312 / 2
    kl = [x for x in a["chi2"].get("kleinman_lowest_omega", []) if x.get("voigt") == "d14/d25/d36"]
    klt = f"; Kleinman spread d14/d25/d36 {100 * kl[0]['spread']:.1f} %" if kl else ""

    def d3(r):
        return [r["chi2"]["at"]["1064"]["kdp"]["d36_t"][0], r["chi2"]["at"]["1550"]["kdp"]["d36_t"][0],
                r["chi2"]["static"]["kdp"]["d36_t"][0]]

    me = d3(a)
    pdir = DIR.replace("expedge", "production")
    pf = f"results/stage3/{sid}/{pdir}/optic_hse_analysis.json"
    P = res(pf) if os.path.exists(pf) else None
    if P is not None and route(P) == route(a):
        p = d3(P)
        prod = (f"production ({pf}, NC HSE scissor {P['optic_parameters']['scissor']} Ha) d36 at 1064 / 1550 nm / lowest "
                f"omega {p[0]:.4f} / {p[1]:.4f} / {p[2]:.4f} pm/V, expedge "
                f"{100 * (me[0] / p[0] - 1):+.1f} / {100 * (me[1] / p[1] - 1):+.1f} / {100 * (me[2] / p[2] - 1):+.1f} %")
    else:
        prod = f"no production JSON of this route in {pdir}"
    kf = f"results/stage3/KDP_c_midH/{DIR}/optic_expedge_analysis.json"
    ksf = f"results/stage3/KDP_c_midH/{DIR}/scissor_expedge.json"
    if not os.path.exists(ksf):
        ksf = "results/stage3/KDP_c_midH/expedge/scissor_expedge.json"
    if os.path.exists(kf) and route(res(kf)) == route(a):
        K, ksc = res(kf), json.load(open(ksf))
        c = d3(K)
        kdpc = (f"KDP_c_midH expedge on the same route ({kf}; E_exp {ksc['E_exp_eV']} eV, scissor "
                f"{K['optic_parameters']['scissor']} Ha, nband_sum {K['optic_parameters']['nband_sum']}, k "
                f"{'x'.join(map(str, K['system']['k_optics']))}) d36 {c[0]:.4f} / {c[1]:.4f} / {c[2]:.4f} pm/V, KDP_b / KDP_c "
                f"{me[0] / c[0]:.3f} / {me[1] / c[1]:.3f} / {me[2] / c[2]:.3f}")
    else:
        kdpc = "no KDP_c_midH expedge JSON of this route"
    out.append([sid, f"d36_lowest_omega_expedge{T}", f"{d36:.4f}", "pm/V", lot, src, DATE, COMMIT,
                f"{tag}; Re chi(2) at the lowest optic energy {e:.6f} eV (near-static); d14 {d14:.4f}, d25 {d25:.4f} pm/V "
                f"{ind}{klt}; {prod}; {kdpc}"])
    return out


rows = []
for sid in IDS:
    scf = f"results/stage3/{sid}/{DIR}/scissor_expedge.json"
    if not os.path.exists(scf):  # the KDP 10.8.3 reruns (expedge_ar1083) keep the expedge scissor (INPUTS_DIFF.txt)
        scf = f"results/stage3/{sid}/expedge/scissor_expedge.json"
    sc = json.load(open(scf))
    a = json.load(open(f"results/stage3/{sid}/{DIR}/optic_expedge_analysis.json"))["results"]
    a = a[0] if isinstance(a, list) else a
    if abs(a["optic_parameters"]["scissor"] - sc["scissor_Ha"]) > 5e-7:
        raise SystemExit(f"{sid}: optic scissor {a['optic_parameters']['scissor']} Ha differs from {scf} {sc['scissor_Ha']} Ha")
    sn = a.get("shg_normalisation") or {"route": "R", "chi_scale": 1.0}
    if sn["route"] not in ("R", "(R+AR)/2"):
        raise SystemExit(f"{sid}: SHG route {sn['route']!r} is not a production route")
    T = "_RAR2" if sn["route"] == "(R+AR)/2" else ""
    code = (f"ABINIT {sn.get('optic_version') or '>= 10.4'} optic, nlinopt with anti-resonant terms, chi(2) = (R+AR)/2"
            if T else "ABINIT 10.0.3 optic, resonant-only nlinopt (route R)")
    src = f"results/stage3/{sid}/{DIR}/optic_expedge_analysis.json ({MACHINE.format(sid=sid)})"
    tag = f"EXPEDGE (D5); runs from the archived production EVK/GSR files on {RUNS_ON}"
    if sid.startswith("SA_"):
        rows += salt_rows(sid, sc, a, code, T, src, tag)
        continue
    if sid == "KDP_b_ice":
        rows += kdpb_rows(sid, sc, a, code, T, src, tag)
        continue
    frame = "KDP tetragonal frame x||a y||b z||c" if sid == "KDP_c_midH" else \
        "KDP tetragonal frame = R (45 deg about c) x Fdd2 calculation frame"
    lot = (f"{code}; experimental-edge scissor {sc['scissor_Ha']} Ha ({sc['scissor_eV']} eV; optic gap at "
           f"E_exp {sc['E_exp_eV']} eV); nband_sum 440; k 6x6x6; ecut 42 Ha; broadening 0.002 Ha; PBE+D3(BJ) geometry; {frame}")
    k1064, k1550 = a["chi2"]["at"]["1064"]["kdp"], a["chi2"]["at"]["1550"]["kdp"]
    lin = a["linear"]["at"]
    rows.append([sid, f"d36_1064nm_expedge{T}", f"{k1064['d36_t'][0]:.4f}", "pm/V", lot, src, DATE, COMMIT,
                 f"{tag}; |d36|/0.39 = {k1064['d36_over_0p39']:.3f}; d14 = d25 = {k1064['d14_t'][0]:.4f} pm/V"])
    rows.append([sid, f"d36_1550nm_expedge{T}", f"{k1550['d36_t'][0]:.4f}", "pm/V", lot, src, DATE, COMMIT,
                 f"{tag}; d14 = d25 = {k1550['d14_t'][0]:.4f} pm/V"])
    for wl in ("1064", "532"):
        n = lin[wl]["n_principal"]
        rows.append([sid, f"Delta_n_{wl}nm_expedge{T}", f"{lin[wl]['delta_n']:.5f}", "-", lot, src, DATE, COMMIT,
                     f"{tag}; principal n {n[0]:.5f} {n[1]:.5f} {n[2]:.5f} (IPA; no local fields)"])
    # near-static limit (lowest omega of the optic grid), tetragonal-frame d36 and d14
    if sid == "KDP_c_midH":
        e, c123 = lowest(sid, "0001_0002_0003", a); _, c312 = lowest(sid, "0003_0001_0002", a)
        d14, d36 = c123 / 2, c312 / 2
        extra = (f"Jia et al. RSC Adv. 10, 26479 (2020) Table 2, P-KDP, ABINIT optic, scissor to 7.12 eV: d14 0.470, "
                 f"d36 0.486 pm/V (static limit per the secondary note) -> ours {100*(d14/0.470-1):+.1f} % / {100*(d36/0.486-1):+.1f} %")
    else:
        e, c113 = lowest(sid, "0001_0001_0003", a); _, c311 = lowest(sid, "0003_0001_0001", a)
        _, c223 = lowest(sid, "0002_0002_0003", a); _, c322 = lowest(sid, "0003_0002_0002", a)
        _, c333 = lowest(sid, "0003_0003_0003", a)
        d15, d31, d24, d32, d33 = c113 / 2, c311 / 2, c223 / 2, c322 / 2, c333 / 2
        d36, d14 = (d31 - d32) / 2, (d15 - d24) / 2
        extra = (f"calculation frame d15 {d15:.4f}, d31 {d31:.4f}, d24 {d24:.4f}, d32 {d32:.4f}, d33 {d33:.4f} pm/V; "
                 f"Jia 2020 Table 2 F-KDP (ABINIT optic, scissor to 8.0 eV): d15/d31 -0.375/-0.337, d24/d32 0.243/0.301, "
                 f"d33 -0.06 pm/V. With Jia's a and b interchanged relative to our cell (to be checked against Jia's cell "
                 f"setting) signs agree and ours differ from Jia's d15/d31/d24/d32 by {100*(d24/-0.375-1):+.1f}/{100*(d32/-0.337-1):+.1f}/"
                 f"{100*(d15/0.243-1):+.1f}/{100*(d31/0.301-1):+.1f} %; d33 {d33:.3f} vs -0.06")
    rows.append([sid, f"d36_lowest_omega_expedge{T}", f"{d36:.4f}", "pm/V", lot, src, DATE, COMMIT,
                 f"{tag}; Re chi(2) at the lowest optic energy {e:.6f} eV (near-static); d14 {d14:.4f} pm/V; {extra}"])

with open(OUT, "a", newline="") as f:
    csv.writer(f).writerows(rows)
for r in rows:
    print(r[0], r[1], r[2], r[3], "|", r[8][:200])
