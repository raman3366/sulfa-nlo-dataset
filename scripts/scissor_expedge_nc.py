#!/usr/bin/env python3
"""Experimental-edge optic scissor on the NC protocol (PLAN.md 6.4 item 3; RESTART D5; reports/PLAN_quality_novelty_2026-11-17.md
item 1.9 (a)), by the recipe of the KDP expedge runs (results/stage3/KDP_{a_Fdd2,c_midH}/expedge/scissor_expedge.json):

    scissor_expedge = scissor_HSE + (E_exp - E_g^HSE06 estimate)

where E_g^HSE06 estimate is the BAND-EDGE estimate, i.e. the gap at which the HSE scissor puts the optic band edges.
On the NC protocol (reports/PLAN_2026-11-16_decisions.md §1, "Reported HSE gap, today's band-edge recipe"):

    E_g^HSE06 estimate = E_g^US(band edges) + [E_g^ABINIT - E_g^QE-US](k_opt) + Delta_HSE^NC   (+ delta_NC, which is 0
                                                                                                 by the |d| < 0.0005 rule)
    scissor_HSE        = scissor_NC = Delta_HSE^NC + delta_NC

so scissor_expedge = E_exp - E_g^ABINIT(band edges), E_g^ABINIT(band edges) = E_g^US(band edges) - (QE-US - ABINIT)(k_opt).
That is protocol-independent (decisions §1: expedge "stays unchanged"); the script checks it against the US route of
the KDP files, scissor_US + (E_exp - (E_g^US(band edges) + Delta_HSE^US)), and stops if they differ by more than 1e-4 eV.
It is NOT the Gamma-point (or on-grid) gap of scissor_nc.json gap_hse_eV: for an indirect-gap salt (SA_NO3: band edges
3.6674 eV vs Gamma 3.7209 eV, US PBE) that would leave the optic band edge below E_exp.

Inputs: results/stage2/<ID>/scissor_nc.json (scissor_eV, delta_hse_eV, delta_nc_eV), results/stage2/<ID>/scissor.json
(US: qe_minus_abinit_eV on k_opt, delta_hse_eV, scissor_eV), results/stage2/<ID>/band_edges.json (union gap_eV).
Rounded as the KDP files: 4 decimals in eV, 7 in Ha.

    python3 scripts/scissor_expedge_nc.py ID --e-exp EV --source TEXT [--phase TEXT] [--status TEXT] --out FILE.json
"""
import argparse
import hashlib
import json
import os
import sys

HA_EV = 27.211386245988
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def load(rel):
    p = os.path.join(ROOT, rel)
    with open(p, "rb") as f:
        b = f.read()
    return json.loads(b), hashlib.md5(b).hexdigest()


ap = argparse.ArgumentParser()
ap.add_argument("system")
ap.add_argument("--e-exp", type=float, required=True, help="experimental edge in eV")
ap.add_argument("--source", required=True)
ap.add_argument("--status", default="")
ap.add_argument("--phase", default="")
ap.add_argument("--out", required=True)
a = ap.parse_args()
f_nc, f_us, f_be = (f"results/stage2/{a.system}/{n}" for n in ("scissor_nc.json", "scissor.json", "band_edges.json"))
nc, md5_nc = load(f_nc)
us, md5_us = load(f_us)
be, md5_be = load(f_be)

gap_be_us = be["union"]["gap_eV"]                       # QE US PBE band-edge gap (union of all k of stage 2)
off = us["qe_minus_abinit_eV"]                          # E_g^QE-US - E_g^ABINIT on k_opt (PLAN 6.3)
gap_be_abinit = round(gap_be_us - off, 4)               # ABINIT (psp8) band-edge gap estimate
d_nc = nc.get("delta_nc_eV", 0.0)
est = round(gap_be_us - off + nc["delta_hse_eV"] + d_nc, 4)   # where scissor_NC puts the optic band edges
reported = round(gap_be_us - off + nc["delta_hse_eV"], 4)    # decisions §1 reported NC HSE gap (no delta_NC term)
sc_ev = round(nc["scissor_eV"] + (a.e_exp - est), 4)
# checks: the closed form, and the US route of the KDP expedge files (protocol independence)
if abs(sc_ev - round(a.e_exp - gap_be_abinit, 4)) > 1.5e-4:
    sys.exit(f"scissor_expedge_nc: recipe {sc_ev} != E_exp - E_g^ABINIT(band edges) {a.e_exp - gap_be_abinit:.4f}")
us_est = round(gap_be_us + us["delta_hse_eV"], 4)
us_route = round(us["scissor_eV"] + (a.e_exp - us_est), 4)
if abs(us_route - sc_ev) > 1e-4:
    sys.exit(f"scissor_expedge_nc: NC route {sc_ev} eV != US route {us_route} eV (KDP-file recipe); check the inputs")
rec = {
    "system": a.system,
    "E_exp_eV": a.e_exp,
    "phase": a.phase,
    "E_exp_source": a.source,
    "E_exp_source_status": a.status,
    "plan": "PLAN.md 6.4 item 3 (scissor = experimental edge); restart plan D5; reports/PLAN_quality_novelty_2026-11-17.md item 1.9 (a)",
    "recipe": ("scissor_expedge = scissor_HSE + (E_exp - E_g^HSE06 estimate), as results/stage3/KDP_{a_Fdd2,c_midH}/expedge/"
               "scissor_expedge.json, with the BAND-EDGE estimate on the NC protocol (reports/PLAN_2026-11-16_decisions.md "
               "§1): E_g^HSE06 estimate = E_g^US(band edges) + [E_g^ABINIT - E_g^QE-US](k_opt) + Delta_HSE^NC (+ delta_NC), "
               "scissor_HSE = scissor_NC = Delta_HSE^NC + delta_NC; equivalently scissor_expedge = E_exp - E_g^ABINIT(band "
               "edges), so the optic band-edge gap lands at E_exp. Checked equal to the US route of the KDP files."),
    "protocol": nc.get("protocol", ""),
    "scissor_HSE_eV": nc["scissor_eV"],
    "scissor_HSE_Ha": nc["scissor_Ha"],
    "Delta_HSE_NC_eV": nc["delta_hse_eV"],
    "delta_NC_eV": d_nc,
    "E_g_US_band_edges_eV": gap_be_us,
    "band_edge_gap_kind": be["union"].get("kind", ""),
    "QE_US_minus_ABINIT_kopt_eV": off,
    "E_g_ABINIT_band_edges_eV": gap_be_abinit,
    "E_g_HSE06_estimate_eV": est,
    "E_g_HSE06_reported_decisions_s1_eV": reported,
    "scissor_eV": sc_ev,
    "scissor_Ha": round(sc_ev / HA_EV, 7),
    "Ha_eV": HA_EV,
    "check_US_route": {"scissor_US_eV": us["scissor_eV"], "E_g_HSE06_estimate_US_eV": us_est,
                       "scissor_expedge_US_route_eV": us_route,
                       "note": "scissor_US + (E_exp - (E_g^US(band edges) + Delta_HSE^US)), the KDP-file recipe; "
                               "E_g_HSE06_estimate_US = results/summary.csv E_gap_HSE06_estimate"},
    "not_used": {"scissor_nc_gap_hse_eV": nc.get("gap_hse_eV"),
                 "why": ("QE NC HSE gap on the HSE k-set of scissor_nc.json (Gamma-only for the salts), not the band-edge "
                         "gap; the first version of this script (17 Nov) used it by mistake")},
    "sources": {"scissor_HSE": f"{f_nc} (scissor_eV, scissor_Ha, delta_hse_eV, delta_nc_eV) md5 {md5_nc}",
                "QE_US_minus_ABINIT_and_US_route": f"{f_us} (qe_minus_abinit_eV, delta_hse_eV, scissor_eV) md5 {md5_us}",
                "E_g_US_band_edges": f"{f_be} (union.gap_eV) md5 {md5_be}"},
}
os.makedirs(os.path.dirname(os.path.join(ROOT, a.out)), exist_ok=True)
with open(os.path.join(ROOT, a.out), "w") as f:
    json.dump(rec, f, indent=1)
    f.write("\n")
print(json.dumps({k: rec[k] for k in ("system", "E_exp_eV", "E_g_ABINIT_band_edges_eV", "E_g_HSE06_estimate_eV",
                                      "scissor_HSE_eV", "scissor_eV", "scissor_Ha")}
                 | {"US_route_eV": us_route}))
