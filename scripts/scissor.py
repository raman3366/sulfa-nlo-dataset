#!/usr/bin/env python3
"""Optic / DFPT scissor of one system from its own outputs (system_info.json qe.hse.gap_recipe, PLAN.md 6.3).

    python3 scripts/scissor.py ID --qe-scf scf.out --qe-hse hse_gap.out --qe-kopt nscf_kopt.out --abinit-eig nscf_ibzo_EIG \
        [--json out.json]

  Delta_HSE      = [e_c - e_v]^HSE - [e_c - e_v]^PBE on the same k (hse_gap.out vs scf.out; for a Gamma-only HSE run, the
                   PBE gap is the one printed by the HSE run itself before its EXX loop: pass the same file twice and
                   --pbe-from-hse)
  ABINIT vs QE   = E_g^QE(k_opt) - E_g^ABINIT(k_opt): QE nscf_kopt.out and the ABINIT NSCF eigenvalues on the same
                   k_opt grid; PLAN 6.3 asks for <= 0.03-0.05 eV
  scissor        = Delta_HSE + (E_g^QE - E_g^ABINIT), in eV and Ha (optic 'scissor', ABINIT 'dfpt_sciss')
Gaps here are the extrema over the k-points of each file (on-grid gaps); the scissor is a difference of on-grid gaps on
identical grids, so the grid choice cancels to first order.

NC mode (reports/PLAN_2026-11-16_decisions.md §1, D1 option b; writes results/stage2/<ID>/scissor_nc.json, the US
scissor.json stays as it is):

    python3 scripts/scissor.py ID --nc --qe-hse-nc hse_nc_e90.out --delta-abinit ABINIT_EIG_OR_GSR_DUMP \
        [--delta-qe pbe_nc.out] [--delta-kset gamma|sub2] [--json results/stage2/ID/scissor_nc.json]

  Delta_HSE^NC   = E_g(HSE06) - E_g(PBE), both from the one QE NC run (PseudoDojo NC-SR UPF, the optics' psp8 set):
                   PBE = its first 'highest occupied, lowest unoccupied' line (the SCF before the EXX loop)
  delta_NC       = E_g(PBE, QE NC) - E_g(PBE, ABINIT psp8), band-edge gap over the same k-points: Gamma
                   (--delta-kset gamma; Gamma-only density on both sides) or the k-points whose reduced
                   coordinates are multiples of 1/2 (--delta-kset sub2: the stars of the 2x2x2 sub-grid that a
                   4x4x4 QE grid and a 6x6x6 ABINIT grid share; each code lists its own IBZ representatives).
                   QE eigenvalues from the first SCF of --delta-qe (default --qe-hse-nc), ABINIT eigenvalues
                   from an _EIG text file (1e-5 Ha) or an 'ncdump -v eigenvalues' dump of the GSR (full precision)
  rule           = |delta_NC| < 0.0005 eV counts as 0, otherwise it is used as measured, rounded to 1e-4 eV
  scissor_NC     = Delta_HSE^NC + delta_NC (after the rule), in eV and Ha
"""
import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

HA_EV = 27.211386245988          # CODATA 2018
NC_RULE_EV = 0.0005              # PLAN 2026-11-16 §1: |delta_NC| below this counts as 0
D03_EV = 0.3                     # the +-0.3 eV scissor variants (optic_hse_{plus,minus}300meV)


def qe_homo_lumo(path, first=False):
    """(HOMO, LUMO) in eV from 'highest occupied, lowest unoccupied level (ev)' (last occurrence, or first)."""
    m = re.findall(r"highest occupied, lowest unoccupied level \(ev\):\s+([-\d.]+)\s+([-\d.]+)",
                   Path(path).read_text(errors="replace"))
    if not m:
        sys.exit(f"{path}: no 'highest occupied, lowest unoccupied level' line")
    h, l = m[0] if first else m[-1]
    return float(h), float(l)


def abinit_homo_lumo(path, nocc):
    """(HOMO, LUMO) in eV from an ABINIT _EIG text file (Ha), bands 1-based: HOMO = band nocc."""
    txt = Path(path).read_text(errors="replace")
    blocks = re.split(r"\n\s*kpt#\s*\d+,", txt)[1:]
    if not blocks:
        sys.exit(f"{path}: no 'kpt#' blocks")
    homo, lumo = -1e9, 1e9
    for b in blocks:
        head, _, rest = b.partition("\n")
        nb = int(re.search(r"nband=\s*(\d+)", head).group(1))
        vals = [float(x) for x in re.findall(r"[-+]?\d+\.\d+(?:[EeDd][-+]?\d+)?", rest.replace("D", "E"))][:nb]
        if len(vals) < nocc + 1:
            sys.exit(f"{path}: a k-point has {len(vals)} eigenvalues, need {nocc + 1}")
        homo, lumo = max(homo, vals[nocc - 1]), min(lumo, vals[nocc])
    return homo * HA_EV, lumo * HA_EV, len(blocks)


def md5(path):
    return hashlib.md5(Path(path).read_bytes()).hexdigest()


def qe_nelec(path):
    m = re.search(r"number of electrons\s*=\s*([\d.]+)", Path(path).read_text(errors="replace"))
    if not m:
        sys.exit(f"{path}: no 'number of electrons' line")
    return float(m.group(1))


def qe_first_scf_bands(path):
    """[(k_reduced or None, [eV ...])] of the first 'End of self-consistent calculation' block of a pw.x output.
    Reduced coordinates come from the 'cryst. coord.' k list (verbosity high); a one-k Gamma run needs none."""
    txt = Path(path).read_text(errors="replace")
    nk = int(re.search(r"number of k points=\s*(\d+)", txt).group(1))
    kred = None
    m = re.search(r"\n\s*cryst\. coord\.\s*\n((?:\s*k\(\s*\d+\) = \([^)]*\), wk =.*\n){%d})" % nk, txt)
    if m:
        kred = [[float(x) for x in re.search(r"= \(([^)]*)\)", ln).group(1).split()] for ln in
                m.group(1).strip().splitlines()]
    i = txt.find("End of self-consistent calculation")
    if i < 0:
        sys.exit(f"{path}: no 'End of self-consistent calculation'")
    blocks = re.split(r"\n\s*k =[-\d. ]+\(\s*\d+ PWs\)\s+bands \(ev\):\s*\n", txt[i:])[1:nk + 1]
    if len(blocks) != nk:
        sys.exit(f"{path}: {len(blocks)} band blocks after the first SCF, expected {nk}")
    out = []
    for j, b in enumerate(blocks):
        b = re.split(r"occupation numbers|highest occupied|the Fermi energy|\n\s*\n\s*\n", b)[0]
        ev = [float(x) for x in re.findall(r"-?\d+\.\d+", b)]
        if kred is None and nk != 1:
            sys.exit(f"{path}: {nk} k-points but no 'cryst. coord.' list (verbosity high needed)")
        out.append((kred[j] if kred else [0.0, 0.0, 0.0], ev))
    return out


def abinit_bands(path):
    """[(k_reduced, [Ha ...])] from an ABINIT _EIG text file or an ncdump dump of a GSR (eigenvalues and, for
    several k-points, reduced_coordinates_of_kpoints)."""
    txt = Path(path).read_text(errors="replace")
    num = r"[-+]?\d+\.\d+(?:[EeDd][-+]?\d+)?|[-+]?\d+(?:[Ee][-+]?\d+)?"
    if re.search(r"^\s*eigenvalues =", txt, re.M):
        ev = [float(x) for x in re.findall(num, re.search(r"eigenvalues =([^;]*);", txt).group(1))]
        m = re.search(r"reduced_coordinates_of_kpoints =([^;]*);", txt)
        kc = [float(x) for x in re.findall(num, m.group(1))] if m else [0.0, 0.0, 0.0]
        nk = len(kc) // 3
        if nk < 1 or len(ev) % nk:
            sys.exit(f"{path}: {len(ev)} eigenvalues do not split into {nk} k-points (nsppol 1 assumed)")
        nb = len(ev) // nk
        return [(kc[3 * j:3 * j + 3], ev[j * nb:(j + 1) * nb]) for j in range(nk)]
    out = []
    for b in re.split(r"\n\s*kpt#\s*\d+,", txt)[1:]:
        head, _, rest = b.partition("\n")
        nb = int(re.search(r"nband=\s*(\d+)", head).group(1))
        k = [float(x) for x in re.search(r"kpt=\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)", head).groups()]
        out.append((k, [float(x) for x in re.findall(num, rest.replace("D", "E"))][:nb]))
    if not out:
        sys.exit(f"{path}: neither 'eigenvalues =' (GSR dump) nor 'kpt#' blocks (_EIG)")
    return out


def in_kset(k, kset):
    """gamma: k = 0 (mod 1); sub2: every reduced coordinate a multiple of 1/2 (the 2x2x2 sub-grid)."""
    n = 1 if kset == "gamma" else 2
    return all(abs(x * n - round(x * n)) < 1e-3 for x in k)


def edge_gap(bands, nocc, to_ev, kset, path):
    sel = [(k, e) for k, e in bands if in_kset(k, kset)]
    if not sel:
        sys.exit(f"{path}: no k-point in the set '{kset}'")
    for k, e in sel:
        if len(e) < nocc + 1:
            sys.exit(f"{path}: k {k} has {len(e)} bands, need {nocc + 1}")
    homo = max(e[nocc - 1] * to_ev for _, e in sel)
    lumo = min(e[nocc] * to_ev for _, e in sel)
    direct = sorted(round((e[nocc] - e[nocc - 1]) * to_ev, 6) for _, e in sel)
    return homo, lumo, [k for k, _ in sel], direct


def main_nc(argv):
    ap = argparse.ArgumentParser(description="NC scissor (PLAN 2026-11-16 §1)")
    ap.add_argument("system")
    ap.add_argument("--nc", action="store_true", required=True)
    ap.add_argument("--qe-hse-nc", required=True, help="QE NC HSE06 output; PBE = its first gap line")
    ap.add_argument("--delta-qe", help="QE NC PBE output for delta_NC (default: --qe-hse-nc, its first SCF)")
    ap.add_argument("--delta-abinit", required=True, help="ABINIT psp8 eigenvalues: _EIG text or GSR ncdump text")
    ap.add_argument("--delta-kset", choices=["gamma", "sub2"], default="gamma")
    ap.add_argument("--us-scissor", default=None, help="the US scissor.json, for the comparison fields "
                                                       "(default results/stage2/ID/scissor.json)")
    ap.add_argument("--system-info", default=None)
    ap.add_argument("--note", default="")
    ap.add_argument("--json")
    a = ap.parse_args(argv)
    info = json.loads(Path(a.system_info or f"systems/{a.system}/system_info.json").read_text())
    nocc = info["electrons"]["abinit"]["nocc"]
    dq = a.delta_qe or a.qe_hse_nc
    for f in {a.qe_hse_nc, dq}:
        ne = qe_nelec(f)
        if abs(ne - 2 * nocc) > 1e-6:
            sys.exit(f"{f}: {ne} electrons, but ABINIT (psp8) nocc is {nocc}: not the same valence")
    if "JOB DONE" not in Path(a.qe_hse_nc).read_text(errors="replace"):
        sys.exit(f"{a.qe_hse_nc}: no 'JOB DONE' (run not finished)")
    h_hse, l_hse = qe_homo_lumo(a.qe_hse_nc)
    h_pbe, l_pbe = qe_homo_lumo(a.qe_hse_nc, first=True)
    g_hse, g_pbe = l_hse - h_hse, l_pbe - h_pbe
    d_hse = g_hse - g_pbe
    hq, lq, kq, dirq = edge_gap(qe_first_scf_bands(dq), nocc, 1.0, a.delta_kset, dq)
    ha, la, ka, dira = edge_gap(abinit_bands(a.delta_abinit), nocc, HA_EV, a.delta_kset, a.delta_abinit)
    if len(kq) != len(ka):
        sys.exit(f"k-set '{a.delta_kset}': {len(kq)} QE k-points vs {len(ka)} ABINIT k-points (not the same stars?)")
    g_q, g_a = lq - hq, la - ha
    delta_raw = g_q - g_a
    delta = 0.0 if abs(delta_raw) < NC_RULE_EV else round(delta_raw, 4)
    sc = d_hse + delta
    sc_ha = round(sc / HA_EV, 7)
    out = dict(system=a.system, protocol="NC (reports/PLAN_2026-11-16_decisions.md §1, D1 option b)", nocc=nocc,
               gap_pbe_eV=round(g_pbe, 4), gap_hse_eV=round(g_hse, 4), delta_hse_eV=round(d_hse, 4),
               gap_qe_kopt_eV=round(g_q, 4), gap_abinit_kopt_eV=round(g_a, 6), abinit_kpoints=len(ka),
               qe_minus_abinit_eV=round(delta_raw, 6),
               plan_6_3_check=("pass (<= 0.05 eV)" if abs(delta_raw) <= 0.05 else "FAIL (> 0.05 eV)"),
               delta_nc_kset=dict(kset=a.delta_kset, qe_k_reduced=kq, abinit_k_reduced=ka,
                                  qe_direct_gaps_eV=dirq, abinit_direct_gaps_eV=dira,
                                  definition="band-edge gap over the k-set (max HOMO, min LUMO), each code's own "
                                             "IBZ representatives"),
               delta_nc_raw_eV=round(delta_raw, 6),
               delta_nc_rule=f"|delta_NC| < {NC_RULE_EV} eV counts as 0; otherwise used as measured, rounded to "
                             "1e-4 eV (QE prints eigenvalues to 1e-4 eV; 0.0005 eV moves d by <= 0.02 %)",
               delta_nc_eV=delta,
               scissor_eV=round(sc, 4), scissor_Ha=sc_ha,
               scissor_plus300meV_Ha=round((sc + D03_EV) / HA_EV, 7),
               scissor_minus300meV_Ha=round((sc - D03_EV) / HA_EV, 7),
               formula="scissor_NC = Delta_HSE^NC + delta_NC; Delta_HSE^NC = E_g(HSE06) - E_g(PBE) of one QE NC "
                       "run (PBE = its first SCF); delta_NC = E_g(PBE, QE NC) - E_g(PBE, ABINIT psp8) on the k-set",
               sources=dict(qe_hse_nc=a.qe_hse_nc, qe_hse_nc_md5=md5(a.qe_hse_nc), pbe_from_hse=True,
                            delta_qe=dq, delta_qe_md5=md5(dq), delta_abinit=a.delta_abinit,
                            delta_abinit_md5=md5(a.delta_abinit)))
    us = Path(a.us_scissor or f"results/stage2/{a.system}/scissor.json")
    if us.exists():
        u = json.loads(us.read_text())
        out["us_comparison"] = dict(file=str(us), us_scissor_eV=u["scissor_eV"], us_scissor_Ha=u["scissor_Ha"],
                                    us_delta_hse_eV=u["delta_hse_eV"], us_qe_minus_abinit_eV=u["qe_minus_abinit_eV"],
                                    nc_minus_us_scissor_eV=round(sc - u["scissor_eV"], 4),
                                    nc_minus_us_delta_hse_eV=round(d_hse - u["delta_hse_eV"], 4))
    if a.note:
        out["note"] = a.note
    print(json.dumps(out, indent=1))
    if a.json:
        Path(a.json).write_text(json.dumps(out, indent=1))


def main():
    if "--nc" in sys.argv[1:]:
        return main_nc(sys.argv[1:])
    ap = argparse.ArgumentParser()
    ap.add_argument("system")
    ap.add_argument("--qe-scf", required=True)
    ap.add_argument("--qe-hse", required=True)
    ap.add_argument("--pbe-from-hse", action="store_true", help="PBE gap = the first gap line of the HSE output")
    ap.add_argument("--qe-kopt", required=True)
    ap.add_argument("--abinit-eig", required=True)
    ap.add_argument("--system-info", default=None)
    ap.add_argument("--json")
    a = ap.parse_args()
    info = json.loads(Path(a.system_info or f"systems/{a.system}/system_info.json").read_text())
    el = info["electrons"]
    if el["qe"]["nocc"] != el["abinit"]["nocc"]:
        sys.exit(f"QE and ABINIT occupied-band counts differ: {el['qe']['nocc']} vs {el['abinit']['nocc']}")
    nocc = el["abinit"]["nocc"]
    h_hse, l_hse = qe_homo_lumo(a.qe_hse)
    h_pbe, l_pbe = qe_homo_lumo(a.qe_hse, first=True) if a.pbe_from_hse else qe_homo_lumo(a.qe_scf)
    d_hse = (l_hse - h_hse) - (l_pbe - h_pbe)
    h_qk, l_qk = qe_homo_lumo(a.qe_kopt)
    h_ab, l_ab, nk = abinit_homo_lumo(a.abinit_eig, nocc)
    g_qk, g_ab = l_qk - h_qk, l_ab - h_ab
    sc = d_hse + (g_qk - g_ab)
    out = dict(system=a.system, nocc=nocc,
               gap_pbe_eV=round(l_pbe - h_pbe, 4), gap_hse_eV=round(l_hse - h_hse, 4), delta_hse_eV=round(d_hse, 4),
               gap_qe_kopt_eV=round(g_qk, 4), gap_abinit_kopt_eV=round(g_ab, 4), abinit_kpoints=nk,
               qe_minus_abinit_eV=round(g_qk - g_ab, 4),
               plan_6_3_check=("pass (<= 0.05 eV)" if abs(g_qk - g_ab) <= 0.05 else "FAIL (> 0.05 eV)"),
               scissor_eV=round(sc, 4), scissor_Ha=round(sc / HA_EV, 7),
               sources=dict(qe_scf=a.qe_scf, qe_hse=a.qe_hse, pbe_from_hse=a.pbe_from_hse, qe_kopt=a.qe_kopt,
                            abinit_eig=a.abinit_eig))
    print(json.dumps(out, indent=1))
    if a.json:
        Path(a.json).write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
