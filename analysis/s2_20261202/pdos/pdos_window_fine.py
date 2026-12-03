#!/usr/bin/env python3
"""pdos_window_fine.py -- S2 track pdos, additions after VERIFY.md (2 Dec 2026). Post-processing only: the same
route-B integrals as pdos_fragments.py (its functions are imported from the file after an md5 check against
pdos_fragments.json), on the same archived projwfc.x pdos files. No DFT, no new projwfc run.

  1. Grid-step window sensitivity (VERIFY.md minor note 1): route-B fractions of every class (cation, anion and the
     sub-groups) for the VB-top and CB-bottom windows at W = 0.48, 0.50 and 0.52 eV, one 0.02 eV grid step either
     side of the primary W = 0.5 eV. Self-check: W = 0.2, 0.5 and 1.0 eV must reproduce pdos_fragments.json to 1e-12.
  2. KDP K orbitals (VERIFY.md minor note 2): the K share of each window split by the K pseudo-atomic orbital
     (pdos_atm '(K)_wfc#1..4'), with the orbital labels read from the PP_CHI blocks of the K UPF, whose md5 must
     equal the 'MD5 check sum' that pw.x printed for K in results/stage2/<ID>/scf.out.

Windows as in pdos_fragments.py: VB [VBM - W, E_mid], CB [E_mid, CBM + W]; VBM, CBM, E_mid = the values of
pdos_fragments.json (the DOS-set edges of band_edges.json). Fractions are of the projected DOS (sum of all ldos).

usage (piserver, in the mirror that pdos_fragments.py read):
  ~/.venvs/sulfa/bin/python -I pdos_window_fine.py --root MIRROR --main out/pdos_fragments.json \
      --upf K.pbe-spn-kjpaw_psl.1.0.0.UPF --out out/window_fine.json
"""
import argparse
import hashlib
import importlib.util
import json
import os
import platform
import re
import sys

import numpy as np

REL = "analysis/s2_20261202/pdos"
W_FINE = [0.48, 0.50, 0.52]
W_SELF = [0.2, 0.5, 1.0]
KDP = ["KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH"]
SELF_TOL = 1e-12


def md5b(b):
    return hashlib.md5(b).hexdigest()


def stop(msg):
    sys.exit(f"STOP: {msg}")


def load_pf(root, want_md5):
    p = os.path.join(root, REL, "pdos_fragments.py")
    if md5b(open(p, "rb").read()) != want_md5:
        stop("pdos_fragments.py md5 differs from the script_md5 recorded in pdos_fragments.json")
    spec = importlib.util.spec_from_file_location("pdos_fragments", p)
    pf = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pf)
    return pf


def upf_chi(b):
    out = []
    for m in re.finditer(r"<PP_CHI\.(\d+)\s([^>]*)>", b.decode()):
        at = dict(re.findall(r'(\w+)="([^"]*)"', m.group(2)))
        out.append({"index": int(at["index"]), "label": at["label"], "l": int(at["l"]),
                    "occupation": float(at["occupation"])})
    return out


def scf_md5_for(text, el):
    m = re.search(r"PseudoPot\. #\s*\d+ for " + el + r"\s+read from file:\s*\n\s*(\S+)\s*\n\s*MD5 check sum:\s*(\w+)",
                  text)
    if not m:
        stop(f"no pseudopotential block for {el}")
    return os.path.basename(m.group(1)), m.group(2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--main", required=True)
    ap.add_argument("--upf", required=True)
    ap.add_argument("--out", required=True)
    A = ap.parse_args()
    mb = open(A.main, "rb").read()
    M = json.loads(mb)
    pf = load_pf(A.root, M["script_md5"])
    ub = open(A.upf, "rb").read()
    chi = upf_chi(ub)
    res = {"script": f"{REL}/pdos_window_fine.py", "script_md5": md5b(open(os.path.abspath(__file__), "rb").read()),
           "main_json": f"{REL}/out/pdos_fragments.json", "main_json_md5": md5b(mb),
           "pdos_fragments_py_md5": M["script_md5"],
           "env": {"python": platform.python_version(), "numpy": np.__version__, "machine": platform.machine(),
                   "host": platform.node()},
           "windows_fine_eV": W_FINE, "self_check_windows_eV": W_SELF, "self_check_tol": SELF_TOL,
           "K_upf": {"file": os.path.basename(A.upf), "md5": md5b(ub), "pp_chi": chi}, "systems": {}}
    allpass = True
    for sid, r in M["systems"].items():
        src = pf.Src(A.root)
        ps = r["pdos_source"]
        if ps["kind"] == "tarball":
            mem = src.tar_members(ps["path"], ps["md5"])
        else:
            sums = dict(l.split("  ", 1)[::-1] for l in src.file(ps["md5sums"]).decode().splitlines())
            if md5b(open(os.path.join(A.root, ps["md5sums"]), "rb").read()) != ps["md5sums_md5"]:
                stop(f"{sid}: MD5SUMS md5")
            mem = {}
            for p, m5 in sums.items():
                if p.startswith(sid + "/"):
                    name = p.split("/", 1)[1]
                    if ".pdos." in name:
                        mem[name] = src.file(f"{ps['path']}/{name}", m5)
        for name, b in mem.items():
            if ".pdos." in name and md5b(b) != ps["members_md5"][name]:
                stop(f"{sid}: {name} md5 differs from pdos_fragments.json")
        fr = r["fragments"]
        ion, sub = fr["atom_ion_class"], fr["atom_subgroup"]
        nat = len(ion)
        salt = "ring_C6H4" in sub
        subs = ["ring_C6H4", "NH3", "SO2NH2", "anion"] if salt else ["K", "H2PO4"]
        cls = {"cation": [i for i in range(nat) if ion[i] == "cation"],
               "anion": [i for i in range(nat) if ion[i] == "anion"]}
        for s_ in subs:
            cls[s_] = [i for i in range(nat) if sub[i] == s_]
        # per-atom ldos sums in the order of pdos_fragments.py (sorted member names), plus per (K, wfc#) sums
        Egrid, per_atom, korb, worb = None, None, {}, {}
        for name in sorted(mem):
            m = pf.RX_ATM.search(name)
            if not m:
                continue
            a, el, wn, lch = int(m.group(1)), m.group(2), int(m.group(3)), m.group(4)
            arr = pf.parse_pdos(mem[name])
            if Egrid is None:
                Egrid = arr[:, 0].copy()
                per_atom = np.zeros((nat, len(Egrid)))
            if not np.array_equal(arr[:, 0], Egrid):
                stop(f"{sid}: {name} energy grid")
            per_atom[a - 1] += arr[:, 1]
            if el == "K":
                key = f"wfc{wn}"
                korb[key] = korb.get(key, np.zeros(len(Egrid))) + arr[:, 1]
                if worb.setdefault(key, lch) != lch:
                    stop(f"{sid}: K {key} l letter")
        curves = {c: per_atom[ix].sum(axis=0) for c, ix in cls.items()}
        VBM, CBM, Emid = r["edges"]["VBM_eV"], r["edges"]["CBM_eV"], r["edges"]["E_mid_eV"]
        if Emid != 0.5 * (VBM + CBM):
            stop(f"{sid}: E_mid")

        def window(W, side):
            lo, hi = (VBM - W, Emid) if side == "VB" else (Emid, CBM + W)
            I = {c: pf.integ(Egrid, y, lo, hi) for c, y in curves.items()}
            Itot = sum(I[s_] for s_ in subs)
            out = {"window_eV": [lo, hi], "fraction": {c: I[c] / Itot for c in curves}}
            if korb:
                out["K_orbital_fraction"] = {k: pf.integ(Egrid, y, lo, hi) / Itot for k, y in sorted(korb.items())}
            return out

        rec = {"fine": {}, "self_check": {}}
        for W in W_FINE:
            rec["fine"][f"{W:.2f}"] = {sd: window(W, sd) for sd in ("VB", "CB")}
        dmax = 0.0
        for W in W_SELF:
            for sd in ("VB", "CB"):
                ref = r["routeB"]["windows"][f"{W:.1f}"][sd]["fraction"]
                new = window(W, sd)["fraction"]
                if set(ref) != set(new):
                    stop(f"{sid}: class names")
                dmax = max(dmax, max(abs(new[c] - ref[c]) for c in ref))
        dfine = max(abs(rec["fine"]["0.50"][sd]["fraction"][c] - r["routeB"]["windows"]["0.5"][sd]["fraction"][c])
                    for sd in ("VB", "CB") for c in curves)
        rec["self_check"] = {"max_abs_diff_vs_pdos_fragments_json_W_0.2_0.5_1.0": dmax,
                             "max_abs_diff_fine_0.50_vs_json_0.5": dfine,
                             "PASS": dmax <= SELF_TOL and dfine <= SELF_TOL}
        if salt:
            sg = max(abs(sum(rec["fine"][w][sd]["fraction"][g] for g in ("ring_C6H4", "NH3", "SO2NH2")) -
                         rec["fine"][w][sd]["fraction"]["cation"]) for w in rec["fine"] for sd in ("VB", "CB"))
            rec["self_check"]["subgroups_sum_minus_cation_max"] = sg
            rec["self_check"]["PASS"] &= sg <= SELF_TOL
        if korb:
            # K orbitals: labels from the K UPF, which must be the file pw.x used (md5 printed in scf.out)
            scf_rel = f"results/stage2/{sid}/scf.out"
            sb = src.file(scf_rel, r["inputs_md5"][scf_rel])
            fn, m5 = scf_md5_for(sb.decode(), "K")
            if fn != os.path.basename(A.upf) or m5 != md5b(ub):
                stop(f"{sid}: K UPF {fn} {m5} is not {os.path.basename(A.upf)} {md5b(ub)}")
            lab = {f"wfc{c['index']}": c for c in chi}
            if sorted(korb) != sorted(lab) or any("spdf"[lab[k]["l"]] != worb[k] for k in korb):
                stop(f"{sid}: K pdos_atm wfc numbers / l do not match the UPF PP_CHI")
            rec["K_orbitals"] = {k: {"label": lab[k]["label"], "l": lab[k]["l"], "occupation": lab[k]["occupation"],
                                     "pdos_atm_l": worb[k]} for k in sorted(korb)}
            rec["K_scf_out_md5_check"] = {"scf_out": scf_rel, "pseudo_file": fn, "printed_md5": m5}
            ks = max(abs(sum(rec["fine"][w][sd]["K_orbital_fraction"].values()) -
                         rec["fine"][w][sd]["fraction"]["cation"]) for w in rec["fine"] for sd in ("VB", "CB"))
            rec["self_check"]["K_orbitals_sum_minus_cation_max"] = ks
            rec["self_check"]["PASS"] &= ks <= SELF_TOL
            rec["K_orbital_fraction_W_0.2_1.0"] = {f"{W:.1f}": {sd: window(W, sd)["K_orbital_fraction"]
                                                                for sd in ("VB", "CB")} for W in (0.2, 1.0)}
        rec["inputs_md5"] = dict(sorted(src.md5.items()))
        allpass &= rec["self_check"]["PASS"]
        res["systems"][sid] = rec
        f = {w: rec["fine"][w]["VB"]["fraction"]["anion"] for w in rec["fine"]}
        print(f"{sid}: VB anion W 0.48/0.50/0.52 = " + " / ".join(f"{100 * f[w]:.2f}" for w in sorted(f)) +
              f"; self-check {dmax:.1e} {rec['self_check']['PASS']}", flush=True)
    res["ALL_PASS"] = allpass
    with open(A.out, "w") as fh:
        json.dump(res, fh, indent=1)
        fh.write("\n")
    if not allpass:
        stop("self-check failed")


if __name__ == "__main__":
    main()
