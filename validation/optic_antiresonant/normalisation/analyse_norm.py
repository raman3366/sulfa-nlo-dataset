#!/usr/bin/env python3
"""Optic normalisation test (D5): static d14 of AlP from nonlinear DFPT (abinit + anaddb) vs ABINIT optic.

usage: python3 analyse_norm.py RUNROOT LABEL[=DFPTLABEL] [...]
  (RUNROOT holds LABEL/{dfpt,ddb,optic_LABEL_{T,F}_nbM}/; LABEL=DFPTLABEL takes the DFPT reference of another run
   with the same mesh and settings, e.g. k6b=k6)
Prints one block per k-mesh and writes norm_summary.json next to this script.

Conventions (all quoted in RESULT.md):
- DFPT: abinit DS7 (full DFPT, usepead 0) and DS8 (PEAD) print d_ijk (pm/V) in Cartesian coordinates
  (m_nonlinear.F90); anaddb nlflag 3 prints the Voigt matrix d_iJ (pm/V), d14 = row 1, column 4
  (m_ddb.F90 dtchi: dvoigt(i,J) = (d_ijk + d_ikj)/2, J=4 -> (j,k)=(2,3)).
- optic: column 3 of ROOT_0001_0002_0003-ChiTotRe.out (nlinopt) / -ChiSHGTotRe.out (nonlinopt) is
  Re chi(2)_xyz(-2w;w,w) in pm/V (header '*10^-12 m/V SI units'); first row is hbar*w = domega (iw = 2).
  d14 = chi_xyz / 2. 'w->0' = linear extrapolation of the first two rows to w = 0.
- linear: optic linopt Re eps_xx at the first row vs DFPT eps_inf (DS4 'Dielectric tensor').
"""
import json
import re
import sys
from pathlib import Path


def rows(path):
    out = []
    for line in open(path):
        s = line.split()
        if not s or line.lstrip().startswith("#"):
            continue
        try:
            out.append([float(x) for x in s])
        except ValueError:
            continue
    return out


def dfpt_d123(abo):
    """d_123 (pm/V) from each 'Non-linear optical susceptibility tensor d (pm/V)' block, in file order."""
    txt = Path(abo).read_text().splitlines()
    vals = []
    for i, line in enumerate(txt):
        if "Non-linear optical susceptibility tensor d (pm/V)" in line:
            for l2 in txt[i + 1:i + 40]:
                s = l2.split()
                if len(s) == 4 and s[:3] == ["1", "2", "3"]:
                    vals.append(float(s[3]))
                    break
    return vals


def dfpt_eps(abo):
    txt = Path(abo).read_text().splitlines()
    for i, line in enumerate(txt):
        if "Dielectric tensor, in cartesian coordinates" in line:
            for l2 in txt[i + 1:i + 12]:
                s = l2.split()
                if len(s) >= 5 and s[:4] == ["1", "4", "1", "4"]:
                    return float(s[4])
    return None


def anaddb_d14(abo):
    txt = Path(abo).read_text().splitlines()
    for i, line in enumerate(txt):
        if "Non-linear optical coefficients d (pm/V)" in line:
            return float(txt[i + 1].split()[3])
    return None


def optic_chi(path):
    r = rows(path)
    (e1, _, c1), (e2, _, c2) = r[0][:3], r[1][:3]
    c0 = c1 - e1 * (c2 - c1) / (e2 - e1)
    return dict(E1_eV=e1, chi_first=c1, chi_w0=c0)


def optic_eps(path):
    """Re eps at the first row of the 'Re(eps(w))' block of -linopt.out."""
    lines = open(path).read().splitlines()
    for i, line in enumerate(lines):
        if "Re(eps(w))" in line:
            s = lines[i + 1].split()
            return float(s[0]), float(s[1])
    return None


def main():
    root = Path(sys.argv[1])
    res = {}
    for spec in sys.argv[2:]:
        lab, _, dlab = spec.partition("=")
        dlab = dlab or lab
        kd, dd = root / lab, root / dlab
        r = {"dfpt_from": dlab}
        d = dfpt_d123(dd / "dfpt" / f"dfpt_{dlab}.abo")
        r["dfpt_full_d123"], r["dfpt_pead_d123"] = d[0], d[1]
        r["eps_inf_dfpt"] = dfpt_eps(dd / "dfpt" / f"dfpt_{dlab}.abo")
        for tag in ("full", "pead"):
            p = dd / "ddb" / f"anaddb_{dlab}_{tag}.abo"
            r[f"anaddb_{tag}_d14"] = anaddb_d14(p) if p.exists() else None
        r["optic"] = {}
        for od in sorted(kd.glob(f"optic_{lab}_[TF]_nb*")):
            name = od.name
            nb = int(name.split("_nb")[1])
            o = r["optic"].setdefault(nb, {})
            try:
                if "_T_" in name:
                    o["nlinopt_R"] = optic_chi(od / f"{name}_0001_0002_0003-ChiTotRe.out")
                    o["nonlin2_R"] = optic_chi(od / f"{name}_0001_0002_0003-ChiSHGTotRe.out")
                    o["eps_linopt"] = optic_eps(od / f"{name}_0001_0001-linopt.out")
                else:
                    o["nonlin2_RAR"] = optic_chi(od / f"{name}_0001_0002_0003-ChiSHGTotRe.out")
            except FileNotFoundError as e:
                print("  (missing", e.filename, ")")
        res[lab] = r
        dref = r["dfpt_full_d123"]
        print(f"=== AlP {lab} (DFPT from {dlab})")
        print(f"  DFPT full d_123 = {r['dfpt_full_d123']:.6f} pm/V (anaddb d14 {r['anaddb_full_d14']}),"
              f" PEAD {r['dfpt_pead_d123']:.6f} (anaddb {r['anaddb_pead_d14']}); eps_inf(DFPT) = {r['eps_inf_dfpt']}")
        for nb in sorted(r["optic"]):
            o = r["optic"][nb]
            line = f"  nband_sum {nb:3d}:"
            for key in ("nlinopt_R", "nonlin2_R", "nonlin2_RAR"):
                if key in o:
                    c = o[key]
                    line += (f"  {key} d14 = {c['chi_first'] / 2:.4f} (w->0 {c['chi_w0'] / 2:.4f},"
                             f" /DFPT {c['chi_w0'] / 2 / dref:.4f})")
            if o.get("eps_linopt"):
                line += f"  eps_xx(optic, {o['eps_linopt'][0]:.4f} eV) = {o['eps_linopt'][1]:.5f}"
            print(line)
    out = Path(__file__).resolve().parent / "norm_summary.json"
    json.dump(res, open(out, "w"), indent=1)
    print("wrote", out)
    # markdown table (d14 in pm/V; optic values extrapolated to w = 0)
    md = ["| run | ecut (Ha) | k-mesh (x4 shifts) | nband_sum | DFPT d14 full (PEAD) | optic R d14 (nlinopt) |"
          " optic R+AR d14 (nonlin2 .FALSE.) | R / DFPT | (R+AR) / DFPT | (R+AR)/R | eps_xx IPA / eps_inf DFPT |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    for lab, r in res.items():
        ecut = "30" if lab.startswith("e30") else "2.8"
        km = "".join(ch for ch in lab.split("k")[-1] if ch.isdigit())
        dref = r["dfpt_full_d123"]
        for nb in sorted(r["optic"]):
            o = r["optic"][nb]
            if "nlinopt_R" not in o:
                continue
            R = o["nlinopt_R"]["chi_w0"] / 2
            RA = o["nonlin2_RAR"]["chi_w0"] / 2 if "nonlin2_RAR" in o else None
            eps = o["eps_linopt"][1] / r["eps_inf_dfpt"] if o.get("eps_linopt") else None
            md.append(f"| {lab} | {ecut} | {km}x{km}x{km} | {nb} | {dref:.4f} ({r['dfpt_pead_d123']:.4f}) | {R:.4f} | "
                      + (f"{RA:.4f}" if RA else "-") + f" | {R / dref:.3f} | "
                      + (f"{RA / dref:.3f} | {RA / R:.4f}" if RA else "- | -") + " | "
                      + (f"{eps:.3f}" if eps else "-") + " |")
    tab = "\n".join(md)
    print(tab)
    (Path(__file__).resolve().parent / "norm_table.md").write_text(tab + "\n")


if __name__ == "__main__":
    main()
