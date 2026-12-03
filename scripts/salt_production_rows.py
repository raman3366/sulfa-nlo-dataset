#!/usr/bin/env python3
"""Append the stage-3 production optic results of one salt to results/summary.csv, reading every number from the
analysis JSONs (scripts/optic_analysis.py) in results/stage3/<ID>/<DIR>/ and the scissor from
results/stage2/<ID>/<SCISSOR_JSON>. SHG is also given as a ratio to KDP computed with the same protocol (optic_hse of
KDP_a_Fdd2 and KDP_c_midH in the same <DIR>: HSE scissor, nband_sum 11 x nocc, ecut 42 Ha, broadening 0.002 Ha; d36
in the KDP tetragonal frame).
One SHG route and one scissor protocol per row set (PLAN_2026-11-16_decisions.md §3), read from the JSONs'
shg_normalisation (absent in JSONs written before 16 Nov 2026 = route R):
  route R         ABINIT 10.0.3 optic, resonant-only nlinopt (do_antiresonant default): chi(2) as written; the
                  anti-resonant terms are missing (release note D.10), so finite-frequency d are too high by 2/f.
                  Default DIR production, SCISSOR_JSON scissor.json (US protocol); quantity names as before.
  route (R+AR)/2  ABINIT >= 10.4 (10.8.3) optic, nlinopt with the anti-resonant terms (do_antiresonant .FALSE.),
                  chi(2) = (R + AR)/2 (optic_analysis chi_scale 0.5). Default DIR production_ar1083, SCISSOR_JSON
                  scissor_nc.json (NC protocol); every quantity name gets the suffix _RAR2.
Stops when the salt or KDP JSONs mix routes, or when the optic scissor differs from SCISSOR_JSON.
usage: python3 scripts/salt_production_rows.py ID COMMIT DATE "MACHINE_PATH" "ARCHIVE_PATH" [--dir DIR]
       [--scissor-json NAME] """
import csv
import json
import re
import sys

args = sys.argv[1:]


def opt(name, default=None):
    if name in args:
        i = args.index(name)
        v = args[i + 1]
        del args[i:i + 2]
        return v
    return default


DIR, SCJ = opt("--dir"), opt("--scissor-json")
sid, COMMIT, DATE, MACHINE, ARCHIVE = args[0:5]
DIR = DIR or "production"
P = f"results/stage3/{sid}/{DIR}"


def res(path):
    a = json.load(open(path))["results"]
    return a[0] if isinstance(a, list) else a


A = {v: res(f"{P}/optic_{v}_analysis.json") for v in ("hse", "hse_minus300meV", "hse_plus300meV", "pbe")}
kdp = {m: res(f"results/stage3/{m}/{DIR}/optic_hse_analysis.json") for m in ("KDP_a_Fdd2", "KDP_c_midH")}


def shg_route(r):
    sn = r.get("shg_normalisation") or {"route": "R", "chi_scale": 1.0}
    return sn["route"], sn["chi_scale"], sn.get("optic_version")


routes = {k: shg_route(r) for k, r in list(A.items()) + list(kdp.items())}
if len({v[:2] for v in routes.values()}) != 1:
    sys.exit(f"salt_production_rows: STOP, SHG routes differ within the row set: {routes}")
ROUTE, CHI_SCALE, OPTIC_VERSION = routes["hse"]
if ROUTE not in ("R", "(R+AR)/2"):
    sys.exit(f"salt_production_rows: STOP, route {ROUTE!r} is not a production route")
RAR2 = ROUTE == "(R+AR)/2"
TAG = "_RAR2" if RAR2 else ""
SCJ = SCJ or ("scissor_nc.json" if RAR2 else "scissor.json")
sc = json.load(open(f"results/stage2/{sid}/{SCJ}"))
h = A["hse"]
if abs(h["optic_parameters"]["scissor"] - sc["scissor_Ha"]) > 5e-7:
    sys.exit(f"salt_production_rows: STOP, optic_hse scissor {h['optic_parameters']['scissor']} Ha differs from "
             f"results/stage2/{sid}/{SCJ} {sc['scissor_Ha']} Ha")
s = h["system"]
pg, sg = h["symmetry"]["pointgroup"], h["symmetry"]["spacegroup"]
ddk = re.findall(r"ddkfile_\d\s*=\s*'([^']+)'", open(f"{P}/optic_hse.in").read())
route = next(k for k in ("EVK", "1WF") if len(ddk) == 3 and all(k in f for f in ddk))
code = (f"ABINIT {OPTIC_VERSION or '>= 10.4'} optic, nlinopt with the anti-resonant terms (do_antiresonant .FALSE.), "
        f"chi(2) = (R+AR)/2 (route (R+AR)/2, chi_scale {CHI_SCALE})" if RAR2 else
        "ABINIT 10.0.3 optic, resonant-only nlinopt (route R: anti-resonant terms missing, finite-frequency d too high "
        "by 2/f)")
protocol = sc.get("protocol", "US (ultrasoft QE HSE gap, scissor.json)")
lot = (f"{code} (IPA, length gauge); scissor protocol {protocol}; HSE scissor {sc['scissor_Ha']} Ha ({sc['scissor_eV']} eV); nband_sum "
       f"{h['optic_parameters']['nband_sum']} (11 x nocc {s['nocc']}); k {'x'.join(map(str, s['k_optics']))}; ecut "
       f"{s['ecut_Ha']} Ha; broadening {h['optic_parameters']['broadening']} Ha; PBE+D3(BJ) vc-relaxed geometry; DDK from "
       f"the DFPT {route} files; calculation frame x||a, y||b, z = x cross y ({sg}, point group {pg})")
src = f"{P}/optic_hse_analysis.json ({MACHINE}; archive {ARCHIVE})"
fr = h["frame"]["conventional_lattice_A"]
rows = []


def d_list(at):
    d = at["d_pm_V"]
    return ", ".join(f"{k} {v[0]:.4f}" for k, v in d.items() if abs(v[0]) > 0)


for wl in ("1064", "1550"):
    at = {v: A[v]["chi2"]["at"][wl] for v in A}
    m = at["hse"]["max_abs_d_pm_V"]
    ratios = "; ".join(f"/ d36({k}) {kdp[k]['chi2']['at'][wl]['kdp']['d36_t'][0]:.4f} = "
                       f"{m / abs(kdp[k]['chi2']['at'][wl]['kdp']['d36_t'][0]):.3f}" for k in kdp)
    note = (f"PRODUCTION; max |d| component {at['hse']['max_abs_d_component']} (modulus of complex d); ratio to KDP "
            f"(same protocol) max|d| {ratios}; scissor -/+0.3 eV: {at['hse_minus300meV']['max_abs_d_pm_V']:.4f} "
            f"({at['hse_minus300meV']['max_abs_d_component']}) / {at['hse_plus300meV']['max_abs_d_pm_V']:.4f} "
            f"({at['hse_plus300meV']['max_abs_d_component']}); PBE no scissor {at['pbe']['max_abs_d_pm_V']:.4f} "
            f"({at['pbe']['max_abs_d_component']}); Re d (pm/V, calculation frame): {d_list(at['hse'])}; forbidden "
            f"components max {at['hse']['symmetry']['forbidden_computed_max_rel']:.1e} of max|chi|")
    rows.append([sid, f"max_abs_d_{wl}nm_production{TAG}", f"{m:.4f}", "pm/V", lot, src, DATE, COMMIT, note])

for wl in ("1064", "532"):
    L = {v: A[v]["linear"]["at"][wl] for v in A}
    n = L["hse"]["n_principal"]
    rows.append([sid, f"Delta_n_{wl}nm_production{TAG}", f"{L['hse']['delta_n']:.5f}", "-", lot, src, DATE, COMMIT,
                 f"PRODUCTION; principal n {n[0]:.5f} {n[1]:.5f} {n[2]:.5f} (IPA, no local fields; principal axes from the "
                 f"full eps incl. xz); scissor -/+0.3 eV: {L['hse_minus300meV']['delta_n']:.5f} / "
                 f"{L['hse_plus300meV']['delta_n']:.5f}; PBE no scissor {L['pbe']['delta_n']:.5f}"])

L0 = h["linear"]["at"]["lowest_omega"]
n0 = L0["n_principal"]
rows.append([sid, f"Delta_n_static_IPA_production{TAG}", f"{L0['delta_n']:.5f}", "-", lot, src, DATE, COMMIT,
             f"PRODUCTION; at the lowest optic energy {L0['E_eV']:.5f} eV; principal n {n0[0]:.5f} {n0[1]:.5f} {n0[2]:.5f}; "
             f"IPA eps_inf without local fields (the DFPT eps_inf with local fields is stage 5)"])

kl = [k for k in h["chi2"]["kleinman_lowest_omega"] if k["status"] == "ok"]
txt = "; ".join(f"{k['set']} ({k['voigt']}) Re chi {', '.join(f'{x:.4f}' for x in k['re_chi_pm_V'])} pm/V, spread "
                f"{100 * k['spread']:.1f} %" for k in kl)
worst = max(k["spread"] for k in kl)
kl_note = ("anti-resonant terms included (route (R+AR)/2); PLAN 6.3 as changed 16 Nov (§7.2 a): bands accepted on "
           "max|d|, the Kleinman spread is reported as an uncertainty" if RAR2 else
           "open point (ABINIT < 10.4 optic lacks the anti-resonant SHG terms, release note D.10; test D5)")
rows.append([sid, f"Kleinman_spread_lowest_omega_production{TAG}", f"{100 * worst:.1f}", "%", lot, src, DATE, COMMIT,
             f"PRODUCTION; largest spread of the Kleinman sets at the lowest optic energy "
             f"{h['chi2']['lowest_omega_eV']} eV: {txt}. PLAN 6.3 band criterion: Kleinman pairs within 5 % at omega -> 0 "
             f"(largest nband_sum): {'met' if worst < 0.05 else 'NOT met'}; {kl_note}"])

with open("results/summary.csv", "a", newline="") as f:
    csv.writer(f).writerows(rows)
for r in rows:
    print(r[0], r[1], r[2], r[3], "|", r[8][:260])
