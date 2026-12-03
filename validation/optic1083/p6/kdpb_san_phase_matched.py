#!/usr/bin/env python3
"""Phase-matched (PM) powder SHG of SA_NO3 against KDP_b_ice at 1064 nm (INFORMATION ONLY; the plan criterion stays the
non-PM <d_par^2> ratio, PLAN 6.6, p6/kdpb_benchmarks.py).

validation/optic1083/s18/san_phase_matched.py and analysis/quality_2026-11-17/pm_tables.py accept only KDP_a_Fdd2 as
the KDP reference (name check in main() / hard-coded KDP_REFS). Their functions are general in eps and d, so this
wrapper imports them unchanged from san_phase_matched.py (crystal(), eps_matrix(), d_from_voigt(), load(),
selftest(), fib_integrals(), meridian(), summary(), ratio(); the same defaults: Fibonacci N 2,000,000, D vectors
N/4, meridian nphi 2880) and adds KDP_b_ice as computed (point group 222, Re eps(1064), Re eps(532) and the full d at
1064 nm of results/stage3/KDP_b_ice/production_ar1083/optic_hse{,_plus300meV,_minus300meV}_analysis.json, KDP
tetragonal frame = calculation frame). Regression first, as pm_tables.py: SA_NO3 and KDP_a_Fdd2 built the same way
must reproduce san_phase_matched.json (S_PM, J_I, J_II, max|d_eff| I/II) within 1e-9 (stop otherwise).

Ratios: SA_NO3 / KDP_b_ice like-for-like (both NC; both shifted by the same -/+0.3 eV) and SAMPLE-ONLY (SA_NO3 shifted,
KDP_b at NC); SA_NO3 / KDP_a_Fdd2 (= san_phase_matched.json) and KDP_b_ice / KDP_a_Fdd2 for context.

usage (msi py env; repo mirror root as cwd):
  python -I validation/optic1083/p6/kdpb_san_phase_matched.py --out-json validation/optic1083/p6/kdpb_san_phase_matched.json \
      --out-txt validation/optic1083/p6/kdpb_san_phase_matched.txt
"""
import argparse
import hashlib
import importlib.util
import json
import os
import platform
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
SPM_PATH = os.path.join(REPO, "validation", "optic1083", "s18", "san_phase_matched.py")
_spec = importlib.util.spec_from_file_location("san_phase_matched", SPM_PATH)
spm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(spm)

S3 = "results/stage3"
CRYSTALS = {  # name: (system, analysis JSON, frame)
    "SA_NO3": ("SA_NO3", f"{S3}/SA_NO3/production_ar1083/optic_hse_analysis.json",
               "calculation frame x || a, y || b, z = x cross y (Cc, point group m)"),
    "KDP_a_Fdd2": ("KDP_a_Fdd2", f"{S3}/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json",
                   "Fdd2 calculation frame x || a_o, y || b_o, z || c"),
}
for v in ("", "_plus300meV", "_minus300meV"):
    CRYSTALS[f"KDP_b_ice{v}"] = ("KDP_b_ice", f"{S3}/KDP_b_ice/production_ar1083/optic_hse{v}_analysis.json",
                                 "KDP tetragonal frame = calculation frame (P2_12_12_1 ice-rule model)")
    if v:
        CRYSTALS[f"SA_NO3{v}"] = ("SA_NO3", f"{S3}/SA_NO3/production_ar1083/optic_hse{v}_analysis.json",
                                  "calculation frame x || a, y || b, z = x cross y (Cc, point group m)")
PAIRS = [("SA_NO3", "KDP_b_ice", "like-for-like (both NC)"),
         ("SA_NO3_plus300meV", "KDP_b_ice_plus300meV", "like-for-like (both +0.3 eV)"),
         ("SA_NO3_minus300meV", "KDP_b_ice_minus300meV", "like-for-like (both -0.3 eV)"),
         ("SA_NO3_plus300meV", "KDP_b_ice", "SAMPLE-ONLY (SA_NO3 +0.3 eV, KDP_b at NC)"),
         ("SA_NO3_minus300meV", "KDP_b_ice", "SAMPLE-ONLY (SA_NO3 -0.3 eV, KDP_b at NC)"),
         ("SA_NO3", "KDP_a_Fdd2", "like-for-like (both NC); = san_phase_matched.json"),
         ("KDP_b_ice", "KDP_a_Fdd2", "context: the two ordered KDP models (both NC)")]


def md5(p):
    return hashlib.md5(open(os.path.join(REPO, p), "rb").read()).hexdigest()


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
        sys.exit("[kdpb_san_phase_matched] STOP: san_phase_matched self-test failed")
    crs, meta = {}, {}
    for name, (system, js, frame) in CRYSTALS.items():
        r = spm.load(os.path.join(REPO, js), system)
        Lr, d = r["linear"]["at"], r["chi2"]["at"]["1064"]["d_pm_V"]
        crs[name] = spm.crystal(name, spm.eps_matrix(Lr["1064"]["re_eps"]), spm.eps_matrix(Lr["532"]["re_eps"]),
                                spm.d_from_voigt({k: v[0] for k, v in d.items()}),
                                spm.d_from_voigt({k: v[1] for k, v in d.items()}), frame=frame,
                                note=f"as computed: scissor {r['optic_parameters']['scissor']} Ha, nband_sum "
                                     f"{r['optic_parameters']['nband_sum']}")
        meta[name] = dict(system=system, json=js, md5=md5(js), scissor_Ha=r["optic_parameters"]["scissor"],
                          nband_sum=r["optic_parameters"]["nband_sum"],
                          d_re_1064={k: v[0] for k, v in d.items() if v[0] != 0.0})
    res = {}
    for name, cr in crs.items():
        fib = spm.fib_integrals(cr, A.nfib, A.chunk, use_E=True)
        fibD = spm.fib_integrals(cr, A.nfib // 4, A.chunk, use_E=False)
        mer = spm.meridian(cr, nphi=A.nphi, use_E=True)
        res[name] = spm.summary(cr, fib, mer, fibD)
        print(f"{name}: done ({time.time() - t0:.0f} s)", flush=True)
    ref = json.load(open(os.path.join(REPO, "validation", "optic1083", "s18", "san_phase_matched.json")))
    reg = {}
    for name in ("SA_NO3", "KDP_a_Fdd2"):
        a, b = res[name], ref["crystals"][name]
        reg[name] = max([abs(a["S_PM"] / b["S_PM"] - 1)] + [abs(a[t]["J"] / b[t]["J"] - 1) for t in ("I", "II")] +
                        [abs(a[t]["max_abs_d"]["value"] / b[t]["max_abs_d"]["value"] - 1) for t in ("I", "II")])
    if max(reg.values()) > 1e-9:
        sys.exit(f"[kdpb_san_phase_matched] STOP: regression vs san_phase_matched.json failed: {reg}")
    ratios = {f"{a}/{b}": dict(basis=basis, **spm.ratio(res[a], res[b])) for a, b, basis in PAIRS}
    for k, r in ratios.items():
        if not k.startswith("SA_NO3"):      # KDP_b/KDP_a: the SAN measurement does not apply
            r["vs_measured"] = r["within_factor_2"] = None
    nonpm = None
    bj = os.path.join(HERE, "kdpb_benchmarks.json")
    if os.path.exists(bj):
        P = json.load(open(bj))["powder_ratio"]
        nonpm = {k: P[k]["points"]["1064"]["powder_ratio"] for k in
                 ("SA_NO3/KDP_b_ice", "SA_NO3_plus300meV/KDP_b_ice_plus300meV", "SA_NO3_minus300meV/KDP_b_ice_minus300meV",
                  "SA_NO3_plus300meV/KDP_b_ice", "SA_NO3_minus300meV/KDP_b_ice", "SA_NO3/KDP_a_Fdd2") if k in P}
    out = dict(script="validation/optic1083/p6/kdpb_san_phase_matched.py",
               status="information only; the acceptance criterion stays the non-PM <d_par^2> ratio (PLAN.md 6.6)",
               imported=dict(path=SPM_PATH[len(REPO) + 1:], md5=md5(SPM_PATH[len(REPO) + 1:])),
               formula=("S_PM = 3/8 J_I + 1/2 J_II (san_phase_matched.py, unchanged); ratio = S_PM(sample)/S_PM(KDP)"),
               inputs=meta, measured=spm.MEASURED,
               numerics=dict(nfib=A.nfib, nfib_D_vectors=A.nfib // 4, nphi=A.nphi, host=platform.node(),
                             python=sys.version.split()[0], numpy=np.__version__, runtime_s=round(time.time() - t0, 1)),
               selftest=st, regression_vs_san_phase_matched=dict(max_rel_dev=reg, limit=1e-9, ok=True),
               nonpm_ratio_1064=nonpm, crystals=res, ratios=ratios)
    json.dump(out, open(A.out_json, "w"), indent=1)
    L = ["SA_NO3 vs KDP_b_ice: phase-matched powder SHG at 1064 nm (INFORMATION ONLY; acceptance stays the non-PM "
         "<d_par^2> ratio, PLAN 6.6)",
         f"functions: {out['imported']['path']} (md5 {out['imported']['md5'][:8]}), unchanged; {out['formula']}",
         f"self-test: max dev {st['max_rel_dev']:.1e}: {'PASS' if st['ok'] else 'FAIL'}; regression vs san_phase_matched.json "
         f"(SA_NO3, KDP_a_Fdd2): max rel dev {max(reg.values()):.1e} (limit 1e-9): PASS",
         f"numerics: Fibonacci N {A.nfib}, meridian nphi {A.nphi}; host {platform.node()}; {out['numerics']['runtime_s']} s", ""]
    for name, r in res.items():
        m = meta[name]
        L.append(f"== {name}: {m['json']} (md5 {m['md5'][:8]}; scissor {m['scissor_Ha']} Ha, nband_sum {m['nband_sum']})")
        L.append(f"   frame: {r['frame']}; principal n 1064 {', '.join(f'{x:.5f}' for x in r['n_principal_1064'])}; "
                 f"532 {', '.join(f'{x:.5f}' for x in r['n_principal_532'])}; 2V_X {r['two_VX_deg_1064']:.1f} deg")
        for t in ("I", "II"):
            q = r[t]
            if not q["pm"] or not q["J"]:
                L.append(f"   type {t}: no phase matching")
                continue
            L.append(f"   type {t}: J {q['J']:.5e} (meridian {q['J_meridian']:.5e}); d_PM rms {q['d_PM_rms']:.4f} pm/V; "
                     f"max|d_eff| {q['max_abs_d']['value']:.4f} pm/V; acceptance {q['A']:.4f}")
        L.append(f"   S_PM {r['S_PM']:.5e}")
    L.append("")
    L.append("Ratios (PM, large-particle limit); measured SAN 2.5 x KDP (Chem. Sci. 2026 Fig. 5c):")
    for k, r in ratios.items():
        vm = (f"x{r['vs_measured']:.2f} of 2.5; within x/2: {'yes' if r['within_factor_2'] else 'NO'}"
              if r["vs_measured"] is not None else "SAN measurement not applicable")
        L.append(f"  {k} [{r['basis']}]: total {r['total']:.3f} ({vm}); type I {r['type_I']:.3f}; type II "
                 f"{r['type_II']:.3f}; meridian {r['total_meridian']:.3f}; with Im {r['total_with_Im']:.3f}")
    if nonpm:
        L.append("Context, non-PM <d_par^2> ratio at 1064 nm (kdpb_benchmarks.json): " +
                 "; ".join(f"{k} {v:.3f}" for k, v in nonpm.items()))
    open(A.out_txt, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
