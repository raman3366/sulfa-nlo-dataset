#!/usr/bin/env python3
"""Stage-5 DFPT eps_inf (local fields included) vs the IPA optic eps at the lowest optic frequency, same scissor.

Formalises the route of the SA_ClO4 / SA_H2PO4 stage-5 rows (summary.csv, 16-17 Nov 2026: ncdump -v emacro_cart of
the anaddb.nc, principal values of the symmetric tensor, Delta n = n_max - n_min, "local fields change Delta n by X %"
against the optic analysis JSON at its lowest frequency); numbers only, no new physics. The SA_ClO4 control case must
reproduce its committed rows (Delta n 0.14690 / 0.12807), else the script stops.

Inputs per case (config JSON, paths relative to --root):
  emacro      text file with the ncdump -v emacro_cart output, one '== <section>' header per anaddb.nc
              (made on msi with the ABINIT env's ncdump: anaddb 10.0.3 does not print eps_inf in its .abo)
  section     the section name in that file (sciss0, hse)
  ddb         the merged eps DDB (mrgddb output) of the same case: independent check of emacro_cart.
              eps_ij = delta_ij - (4 pi / Omega) d2cart_ij, d2cart = M d2red M^T, M = rprimd / (2 pi)
              (ABINIT cart39 for the electric-field perturbation ipert = natom + 2; rprimd columns = primitive
              vectors acell_i * rprim_i from the DDB header); must agree with emacro_cart to 1e-8, or to the
              case's ddb_check_tol (optional, with ddb_check_note; added 18 Nov for KDP_c_midH): anaddb
              symmetrizes the DDB before emacro_cart, so symmetry-forbidden SCF noise in the raw DDB elements
              (KDP_c, -42m on the body-centred cell: off-diagonals 3-4e-8) is absent from emacro_cart.
              The DDB title line carries 'dfpt_sciss <value> Ha', checked against expect_sciss_Ha.
  ipa         optic_analysis.py JSON (results[0].linear.at.lowest_omega: Re eps at 0.00816 eV, principal n,
              delta_n); its optic_parameters.scissor is checked against ipa_sciss_Ha.
  previous    (optional) an earlier emacro file + section of the same system and scissor, for a rerun comparison.
Each tensor is in the system's calculation frame (stated in the config, from systems/<ID>/system_info.json).
Static eps_inf only: no frequency dependence, so Delta n here is the static (omega -> 0) birefringence.

usage (msi py env, repo mirror as cwd):
  python -I scripts/dfpt_eps_lf.py --config CONFIG.json --root . [--only SYSTEM ...]
"""
import argparse
import hashlib
import json
import math
import os
import re
import sys

import numpy as np

FOUR_PI = 4.0 * math.pi
TWO_PI = 2.0 * math.pi


def stop(msg):
    sys.exit(f"STOP: {msg}")


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_emacro(path, section):
    txt = open(path).read()
    parts = re.split(r"^== (\S+)\s*$", txt, flags=re.M)
    sec = {parts[i]: parts[i + 1] for i in range(1, len(parts) - 1, 2)}
    if len(parts) == 1:  # older single-tensor files (e.g. emacro_cart_sciss0.txt): section '-' = whole file
        sec = {"-": txt}
    if section not in sec:
        stop(f"{path}: no section {section!r} (have {sorted(sec)})")
    m = re.search(r"emacro_cart\s*=\s*(.*?);", sec[section], flags=re.S)
    if not m:
        stop(f"{path} [{section}]: no emacro_cart data")
    vals = [float(v) for v in m.group(1).replace("\n", " ").split(",") if v.strip()]
    if len(vals) != 9:
        stop(f"{path} [{section}]: {len(vals)} values, expected 9")
    return np.array(vals).reshape(3, 3)


def ffloat(s):
    return float(s.replace("D", "E").replace("d", "e"))


def read_ddb_eps(path):
    lines = open(path).read().splitlines()
    title = next((l.strip() for l in lines[:8] if "dfpt_sciss" in l), "")
    msc = re.search(r"dfpt_sciss\s+([0-9.Ee+-]+)\s*Ha", title)
    natom = acell = None
    rprim = []
    for i, l in enumerate(lines):
        t = l.split()
        if not t:
            continue
        if t[0] == "natom" and natom is None:
            natom = int(t[1])
        elif t[0] == "acell" and acell is None:
            acell = [ffloat(x) for x in t[1:4]]
        elif t[0] == "rprim" and not rprim:
            vals = [ffloat(x) for x in t[1:]]
            j = i + 1
            while len(vals) < 9:
                vals += [ffloat(x) for x in lines[j].split()]
                j += 1
            rprim = vals[:9]
        if l.strip().startswith("2nd derivatives"):
            start = i
            break
    else:
        stop(f"{path}: no '2nd derivatives' block")
    ie = natom + 2
    d2 = np.full((3, 3), np.nan)
    for l in lines[start + 2:]:
        t = l.split()
        if len(t) != 6:
            break
        i1, p1, i2, p2 = (int(x) for x in t[:4])
        if p1 == ie and p2 == ie:
            d2[i1 - 1, i2 - 1] = ffloat(t[4])
    if np.isnan(d2).any():
        stop(f"{path}: E-E block incomplete")
    vecs = np.array(rprim).reshape(3, 3) * np.array(acell)[:, None]  # rows = primitive vectors (bohr)
    omega = abs(np.linalg.det(vecs))
    M = vecs.T / TWO_PI  # rprimd(idir, ii) / 2 pi
    d2cart = M @ d2 @ M.T
    eps = np.eye(3) - FOUR_PI / omega * d2cart
    return dict(eps=eps, title=title, sciss=float(msc.group(1)) if msc else None, natom=natom, omega_bohr3=omega)


def principal(eps):
    w, v = np.linalg.eigh(0.5 * (eps + eps.T))
    o = np.argsort(w)
    w, v = w[o], v[:, o]
    n = np.sqrt(w)
    ax = []
    for k in range(3):
        e = v[:, k] * (1 if v[np.argmax(abs(v[:, k])), k] > 0 else -1)
        ax.append([float(x) for x in e])
    # monoclinic b-unique: the principal axis along y and the in-plane angle of the others from +x toward +z
    yk = int(np.argmax(abs(v[1, :])))
    xz = []
    for k in range(3):
        if k == yk:
            continue
        a = math.degrees(math.atan2(v[2, k], v[0, k]))
        a = (a + 90.0) % 180.0 - 90.0
        xz.append(round(a, 3))
    return dict(eps=[float(x) for x in w], n=[float(x) for x in n], delta_n=float(n[-1] - n[0]),
                axes_columns=ax, y_principal_index=yk, y_axis_alignment=float(abs(v[1, yk])),
                xz_angles_from_x_deg=xz)


def tens(e):
    return {"xx": e[0, 0], "yy": e[1, 1], "zz": e[2, 2], "yz": e[1, 2], "xz": e[0, 2], "xy": e[0, 1]}


def case_result(root, c):
    p = lambda k: os.path.join(root, c[k])
    em = read_emacro(p("emacro"), c["section"])
    asym = float(np.max(abs(em - em.T)))
    dd = read_ddb_eps(p("ddb"))
    ddiff = float(np.max(abs(dd["eps"] - em)))
    tol = float(c.get("ddb_check_tol", 1e-8))
    if ddiff > tol:
        stop(f"{c['ddb']}: eps from the DDB differs from emacro_cart by {ddiff:.2e} (tolerance {tol:g})")
    if dd["sciss"] is None or abs(dd["sciss"] - c["expect_sciss_Ha"]) > 5e-8:
        stop(f"{c['ddb']}: DDB title scissor {dd['sciss']} != expected {c['expect_sciss_Ha']}")
    pr = principal(em)
    J = json.load(open(p("ipa")))["results"][0]
    op = J["optic_parameters"]
    if abs(float(op["scissor"]) - c["ipa_sciss_Ha"]) > 5e-8:
        stop(f"{c['ipa']}: scissor {op['scissor']} != {c['ipa_sciss_Ha']}")
    L = J["linear"]["at"]["lowest_omega"]
    ie = np.array([[L["re_eps"]["xx"], L["re_eps"]["xy"], L["re_eps"]["xz"]],
                   [L["re_eps"]["xy"], L["re_eps"]["yy"], L["re_eps"]["yz"]],
                   [L["re_eps"]["xz"], L["re_eps"]["yz"], L["re_eps"]["zz"]]])
    ip = principal(ie)
    if abs(ip["delta_n"] - L["delta_n"]) > 1e-9:
        stop(f"{c['ipa']}: recomputed IPA Delta n {ip['delta_n']} != JSON {L['delta_n']}")
    pct = lambda a, b: 100.0 * (a - b) / b
    out = dict(
        case=c["case"], scissor_Ha=c["expect_sciss_Ha"], scissor_note=c.get("scissor_note", ""),
        dfpt=dict(eps_cart=tens(em), eps_matrix=em.tolist(), asymmetry_max=asym, principal=pr,
                  emacro_file=c["emacro"], emacro_md5=md5(p("emacro")), section=c["section"],
                  anaddb_nc=c.get("anaddb_nc"), anaddb_nc_md5=md5(p("anaddb_nc")) if c.get("anaddb_nc") else None,
                  ddb=c["ddb"], ddb_md5=md5(p("ddb")), ddb_title=dd["title"], ddb_check_max_abs_diff=ddiff,
                  omega_bohr3=dd["omega_bohr3"], natom=dd["natom"], source=c.get("source", "")),
        ipa=dict(json=c["ipa"], json_md5=md5(p("ipa")), E_eV=L["E_eV"], scissor_Ha=float(op["scissor"]),
                 nband_sum=op["nband_sum"], do_antiresonant=op.get("do_antiresonant"), eps_cart=tens(ie),
                 principal=ip, label=c.get("ipa_label", "")),
        lf_change_pct=dict(
            delta_n=pct(pr["delta_n"], ip["delta_n"]),
            principal_eps=[pct(a, b) for a, b in zip(pr["eps"], ip["eps"])],
            principal_n=[pct(a, b) for a, b in zip(pr["n"], ip["n"])],
            mean_eps=pct(np.trace(em) / 3.0, np.trace(ie) / 3.0),
            eps_minus_1_mean=pct(np.trace(em) / 3.0 - 1.0, np.trace(ie) / 3.0 - 1.0),
            diag_eps={k: pct(em[i, i], ie[i, i]) for i, k in enumerate(("xx", "yy", "zz"))}),
    )
    if "ddb_check_tol" in c:
        out["dfpt"].update(ddb_check_tol=tol, ddb_check_note=c.get("ddb_check_note", ""),
                           ddb_check_diag_max_abs_diff=float(np.max(abs(np.diag(dd["eps"]) - np.diag(em)))))
    if c.get("previous"):
        pe = read_emacro(os.path.join(root, c["previous"]["emacro"]), c["previous"]["section"])
        pp = principal(pe)
        out["previous"] = dict(c["previous"], eps_cart=tens(pe), principal=pp,
                               max_abs_diff_eps=float(np.max(abs(em - pe))),
                               delta_n_change_pct=pct(pr["delta_n"], pp["delta_n"]))
    if c.get("control_delta_n") is not None and abs(round(pr["delta_n"], 5) - c["control_delta_n"]) > 1e-9:
        stop(f"control {c['case']}: Delta n {pr['delta_n']:.5f} does not reproduce {c['control_delta_n']}")
    return out


def fmt(v, n=5):
    return " ".join(f"{x:.{n}f}" for x in v)


def text(sysname, S, res):
    o = [f"== {sysname}: DFPT eps_inf with local fields (static) vs IPA optic at its lowest frequency, same scissor",
         f"Frame: {S['frame']}", f"DFPT: {S['dfpt_settings']}", ""]
    for r in res:
        d, i, lf = r["dfpt"], r["ipa"], r["lf_change_pct"]
        e = d["eps_cart"]
        o.append(f"-- {r['case']}: dfpt_sciss {r['scissor_Ha']:.7f} Ha {r['scissor_note']}")
        o.append(f"   DFPT eps_inf (calc frame): xx {e['xx']:.5f} yy {e['yy']:.5f} zz {e['zz']:.5f} xz {e['xz']:.5f} "
                 f"xy {e['xy']:.1e} yz {e['yz']:.1e} (asym {d['asymmetry_max']:.1e}; DDB check {d['ddb_check_max_abs_diff']:.1e})")
        o.append(f"   DFPT principal eps {fmt(d['principal']['eps'])}; n {fmt(d['principal']['n'])}; "
                 f"Delta n {d['principal']['delta_n']:.5f}; xz-plane axes at {d['principal']['xz_angles_from_x_deg']} deg "
                 f"from x (y principal |e_y| {d['principal']['y_axis_alignment']:.6f})")
        ie = i["eps_cart"]
        o.append(f"   IPA ({i['label']}; scissor {i['scissor_Ha']} Ha, nband_sum {i['nband_sum']}, E {i['E_eV']:.5f} eV): "
                 f"xx {ie['xx']:.5f} yy {ie['yy']:.5f} zz {ie['zz']:.5f} xz {ie['xz']:.5f}")
        o.append(f"   IPA principal eps {fmt(i['principal']['eps'])}; n {fmt(i['principal']['n'])}; "
                 f"Delta n {i['principal']['delta_n']:.5f}; xz-plane axes at {i['principal']['xz_angles_from_x_deg']} deg")
        o.append(f"   local fields: Delta n {lf['delta_n']:+.1f} %; principal eps {', '.join(f'{x:+.2f}' for x in lf['principal_eps'])} %; "
                 f"principal n {', '.join(f'{x:+.2f}' for x in lf['principal_n'])} %; mean eps {lf['mean_eps']:+.2f} % "
                 f"(eps-1 {lf['eps_minus_1_mean']:+.2f} %)")
        if "previous" in r:
            p = r["previous"]
            o.append(f"   vs previous ({p['label']}): max |d eps| {p['max_abs_diff_eps']:.2e}; Delta n {p['principal']['delta_n']:.5f} "
                     f"-> {d['principal']['delta_n']:.5f} ({p['delta_n_change_pct']:+.2f} %)")
        o.append("")
    return "\n".join(o)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--root", default=".")
    ap.add_argument("--only", nargs="*", default=None)
    A = ap.parse_args()
    cfg = json.load(open(A.config))
    for sysname, S in cfg["systems"].items():
        if A.only and sysname not in A.only:
            continue
        res = [case_result(A.root, c) for c in S["cases"]]
        doc = dict(system=sysname, frame=S["frame"], dfpt_settings=S["dfpt_settings"], note=cfg.get("note", ""),
                   script="scripts/dfpt_eps_lf.py", config=A.config, cases=res)
        with open(os.path.join(A.root, S["out"] + ".json"), "w") as f:
            json.dump(doc, f, indent=1)
        t = text(sysname, S, res)
        with open(os.path.join(A.root, S["out"] + ".txt"), "w") as f:
            f.write(t + "\n")
        print(t)


if __name__ == "__main__":
    main()
