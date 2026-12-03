#!/usr/bin/env python3
"""check_lf_rows.py -- independent check of analysis/s2_20261202/lf/candidate_rows.csv (S2 lf track, 2 Dec 2026).

Pure Python (no numpy, no code shared with make_lf_rows.py): its own parsers for the emacro_cart text, the optic
analysis JSONs, the QE ph.x outputs (or the printed rows kept in out/qe_ph_eps.json), the stage-2 JSONs; analytic
eigenvalues of the symmetrised 3x3 tensors (trigonometric method). For every candidate row it recomputes the value from
the files and compares the printed string. It also checks the CSV format (header = summary.csv line 1, CRLF, date,
PENDING_COMMIT or a hash), that every (system, quantity) is new and unique, that every 'path (md5 xxxxxxxx' cited in a
source_file matches the file where it exists here, that the generator md5 cited in the notes is the generator's, and
that no text says 'vc-relax'.

usage: python3 -B check_lf_rows.py [--qe-root DIR]
  --qe-root  folder holding the QE ph.x outputs at their archive-relative paths (the archive on the Pi, or the staged
             copy on piserver); without it the printed rows of out/qe_ph_eps.json are re-parsed
"""
import argparse
import csv
import hashlib
import io
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
REL = "analysis/s2_20261202/lf"
ARCH = "/root/sulfa-nlo-archive"
SUMMARY_MD5_624 = "dd238c49e0b1cae8fec84ceb8dc2ffe8"

fails = []
nok = 0


def ok(cond, msg):
    global nok
    if cond:
        nok += 1
    else:
        fails.append(msg)


def rp(rel):
    return os.path.join(REPO, rel)


def md5f(path):
    with open(path, "rb") as f:
        return hashlib.md5(f.read()).hexdigest()


def eig3(A):
    """eigenvalues (ascending) of the symmetric part of a 3x3 matrix, trigonometric method"""
    S = [[0.5 * (A[i][j] + A[j][i]) for j in range(3)] for i in range(3)]
    p1 = S[0][1] ** 2 + S[0][2] ** 2 + S[1][2] ** 2
    if p1 == 0.0:
        return sorted(S[i][i] for i in range(3))
    q = (S[0][0] + S[1][1] + S[2][2]) / 3.0
    p2 = sum((S[i][i] - q) ** 2 for i in range(3)) + 2.0 * p1
    p = math.sqrt(p2 / 6.0)
    B = [[(S[i][j] - (q if i == j else 0.0)) / p for j in range(3)] for i in range(3)]
    det = (B[0][0] * (B[1][1] * B[2][2] - B[1][2] * B[2][1]) - B[0][1] * (B[1][0] * B[2][2] - B[1][2] * B[2][0])
           + B[0][2] * (B[1][0] * B[2][1] - B[1][1] * B[2][0]))
    r = max(-1.0, min(1.0, det / 2.0))
    phi = math.acos(r) / 3.0
    e1 = q + 2.0 * p * math.cos(phi)
    e3 = q + 2.0 * p * math.cos(phi + 2.0 * math.pi / 3.0)
    return sorted([e1, 3.0 * q - e1 - e3, e3])


def dn(w):
    return math.sqrt(w[2]) - math.sqrt(w[0])


def pc(a, b):
    return 100.0 * (a - b) / b


def sgn(x, d):
    s = f"{x:+.{d}f}"
    return "+0." + "0" * d if float(s) == 0 else s


def emacro(rel, sec):
    blocks = {}
    cur = None
    for ln in open(rp(rel)):
        m = re.match(r"== (\S+)", ln)
        if m:
            cur = m.group(1)
            blocks[cur] = ""
        elif cur:
            blocks[cur] += ln
    body = blocks[sec].split("=", 1)[1].split(";")[0]
    v = [float(x) for x in body.replace("\n", " ").split(",")]
    return [v[0:3], v[3:6], v[6:9]]


def ipa(rel):
    e = json.load(open(rp(rel)))["results"][0]["linear"]["at"]["lowest_omega"]["re_eps"]
    return [[e["xx"], e["xy"], e["xz"]], [e["xy"], e["yy"], e["yz"]], [e["xz"], e["yz"], e["zz"]]]


QE_HEAD = {"full": "Dielectric constant in cartesian axis", "lrpa": "RPA dielectric constant in cartesian axis (DV_xc=0)",
           "lnoloc": "Dielectric constant in cartesian axis (DV_Hxc=0)"}


def qe_parse(path, var):
    lines = open(path).read().splitlines()
    for i, ln in enumerate(lines):
        if ln.strip() == QE_HEAD[var]:
            out = []
            for l2 in lines[i + 1:i + 6]:
                if l2.strip().startswith("("):
                    out.append([float(x) for x in l2.strip().strip("()").split()])
            if len(out) == 3:
                return out
    raise SystemExit(f"no {var} block in {path}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--qe-root", default=None)
    A = ap.parse_args()
    raw = open(os.path.join(HERE, "candidate_rows.csv"), "rb").read()
    text = raw.decode()
    rows = list(csv.reader(io.StringIO(text, newline="")))
    with open(rp("results/summary.csv"), "rb") as f:
        sl = f.read().splitlines(keepends=True)[:624]
    ok(hashlib.md5(b"".join(sl)).hexdigest() == SUMMARY_MD5_624, "summary.csv first 624 lines md5")
    srows = list(csv.reader(io.StringIO(b"".join(sl).decode(), newline="")))
    ok(rows[0] == srows[0], "header differs from summary.csv line 1")
    ok(text.count("\r\n") == len(rows) and "\n" not in text.replace("\r\n", ""), "line endings not CRLF")
    keys = [(r[0], r[1]) for r in rows[1:]]
    ok(len(set(keys)) == len(keys), "duplicate keys")
    old = {(r[0], r[1]) for r in srows[1:]}
    ok(not (set(keys) & old), f"keys already in summary.csv: {set(keys) & old}")
    gmd5 = md5f(os.path.join(HERE, "make_lf_rows.py"))[:8]
    absent = set()
    for r in rows[1:]:
        ok(len(r) == 9 and r[6] == "2026-12-02" and (r[7] == "PENDING_COMMIT" or re.fullmatch(r"[0-9a-f]{7,40}", r[7])),
           f"{r[:2]}: format")
        ok(all("vc-relax" not in t and "vc_relax" not in t for t in r), f"{r[:2]}: vc-relax")
        ok(f"make_lf_rows.py (md5 {gmd5})" in r[8], f"{r[:2]}: generator md5")
        for path, m in re.findall(r"((?:results|analysis|systems|scripts|validation)/[^\s;()]+) \(md5 ([0-9a-f]{8})", r[5]):
            if os.path.exists(rp(path)):
                ok(md5f(rp(path))[:8] == m, f"{r[:2]}: cited md5 of {path}")
            else:
                absent.add(path)
        for path, m in re.findall(r"(/root/sulfa-nlo-archive/[^\s;(){}]+) \(md5 ([0-9a-f]{8})", r[5]):
            if os.path.exists(path):
                ok(md5f(path)[:8] == m, f"{r[:2]}: cited md5 of {path}")
            else:
                absent.add(path)
    by = {(r[0], r[1]): r for r in rows[1:]}
    S = ["KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH", "SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4"]
    S5 = {"KDP_a_Fdd2": "results/stage5/KDP_a_Fdd2/s5_nc", "KDP_b_ice": "results/stage5/KDP_b_ice/s5_nc",
          "KDP_c_midH": "results/stage5/KDP_c_midH/s5_nc", "SA_H2PO4": "results/stage5/SA_H2PO4/hse_nc"}
    # local-field rows: emacro file and IPA JSON are read from the row's own source_file
    lf_sc0 = {}
    for s in S:
        for tag in ("hse", "sciss0"):
            q = "hse_nc" if (s == "SA_H2PO4" and tag == "hse") else tag
            for kind in ("Delta_n_static", "eps_inf_mean", "eps_inf_principal"):
                key = (s, f"{kind}_DFPT_{q}_LF_change")
                r = by.get(key)
                ok(r is not None, f"missing row {key}")
                if r is None:
                    continue
                m = re.match(r"(\S+) \[section (\w+)\] .* vs (\S+) \(md5", r[5])
                em, sec, ip = m.group(1), m.group(2), m.group(3)
                exp_em = (S5.get(s, f"results/stage5/{s}") if not (s == "SA_H2PO4" and tag == "sciss0")
                          else "results/stage5/SA_H2PO4") + "/emacro_cart.txt"
                ok(em == exp_em and sec == tag, f"{key}: emacro {em} [{sec}]")
                D, I = emacro(em, sec), ipa(ip)
                wD, wI = eig3(D), eig3(I)
                if kind == "Delta_n_static":
                    v = pc(dn(wD), dn(wI))
                    ok(r[2] == sgn(v, 2), f"{key}: {r[2]} vs {sgn(v, 2)}")
                    if tag == "sciss0":
                        lf_sc0[s] = v
                elif kind == "eps_inf_mean":
                    v = pc(sum(wD), sum(wI))
                    ok(r[2] == sgn(v, 2), f"{key}: {r[2]} vs {sgn(v, 2)}")
                else:
                    v = "/".join(sgn(pc(wD[k], wI[k]), 2) for k in range(3))
                    ok(r[2] == v and r[3] == "%/%/%", f"{key}: {r[2]} vs {v}")
    # the IPA references the task fixes
    exp_ipa = {("SA_ClO4", "hse"): "results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json (md5 ae795c50",
               ("SA_ClO4", "sciss0"): "results/stage3/SA_ClO4/a8_ar1083/optic_pbe_nbs2024_analysis.json (md5 7509fcbb",
               ("SA_H2PO4", "sciss0"): "results/stage3/SA_H2PO4/production_ar1083/optic_pbe_analysis.json (md5 43bb8e41",
               ("KDP_a_Fdd2", "sciss0"): f"{REL}/out/KDP_a_Fdd2_optic_pbe_analysis.json (md5",
               ("KDP_c_midH", "sciss0"): f"{REL}/out/KDP_c_midH_optic_pbe_analysis.json (md5"}
    for (s, tag), t in exp_ipa.items():
        ok(t in by[(s, f"Delta_n_static_DFPT_{tag}_LF_change")][5], f"{s} {tag}: IPA reference")
    ok(json.load(open(rp("results/stage3/SA_H2PO4/production_ar1083/optic_pbe_analysis.json")))["results"][0]
       ["linear"]["at"]["lowest_omega"]["delta_n"] == 0.16338234790047457, "SA_H2PO4 L146 reference 0.163382")
    # QE ph.x
    qj = json.load(open(rp(f"{REL}/out/qe_ph_eps.json")))
    QE = {}
    for f in qj["files"]:
        if A.qe_root:
            p = os.path.join(A.qe_root, os.path.relpath(f["archive_path"], ARCH))
            ok(md5f(p) == f["md5"], f"QE md5 {p}")
            var = "full" if f["variant"].startswith("full") else f["variant"]
            QE[(f["system"], f["variant"])] = qe_parse(p, var)
        else:
            QE[(f["system"], f["variant"])] = [[float(x) for x in ln.strip("()").split()] for ln in f["printed_rows"]]
    ok(QE[("KDP_a_Fdd2", "full")] == QE[("KDP_a_Fdd2", "full_L228_source")], "QE KDP_a a1 vs ph_gamma.out")
    for s in ["KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH", "SA_H2PO4", "SA_ClO4", "SA_NO3"]:
        d = {v: dn(eig3(QE[(s, v)])) for v in ("full", "lrpa", "lnoloc")}
        v = sgn(pc(d["full"], d["lnoloc"]), 2)
        if s in ("SA_ClO4", "SA_NO3"):
            L = {"SA_ClO4": 305, "SA_NO3": 311}[s]
            ok(srows[L - 1][1] == "Delta_n_static_QE_ph_LF_change" and srows[L - 1][2] == v, f"QE control {s} L{L}")
        else:
            r = by[(s, "Delta_n_static_QE_ph_LF_change")]
            ok(r[2] == v, f"QE {s}: {r[2]} vs {v}")
            ok(f"QE - ABINIT {pc(d['full'], d['lnoloc']) - lf_sc0[s]:+.2f} percentage points" in r[8], f"QE {s} pp")
    # NC - US, scissor_NC, gaps
    for s in ["KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH", "SA_NO3", "SA_H2PO4", "SA_ClO4"]:
        n = json.load(open(rp(f"results/stage2/{s}/scissor_nc.json")))
        u = json.load(open(rp(f"results/stage2/{s}/scissor.json")))
        ok(by[(s, "scissor_NC_minus_US_error_budget")][2] == sgn(n["scissor_eV"] - u["scissor_eV"], 4), f"{s} NC-US")
        ok(by[(s, "scissor_NC")][2] == f"{n['scissor_eV']:.4f}", f"{s} scissor_NC")
        ok(float(by[(s, "scissor_NC_Ha")][2]) == n["scissor_Ha"], f"{s} scissor_NC_Ha")
    for s in ("SA_Cl", "SA_SO4"):
        ok((s, "scissor_NC_minus_US_error_budget") not in by and not os.path.exists(rp(f"results/stage2/{s}/scissor.json")),
           f"{s}: NC-US row without a US scissor")
    for s in S:
        u = json.load(open(rp(f"results/stage2/{s}/band_edges.json")))["union"]
        kind = "direct" if u["VBM_k_cryst"] == u["CBM_k_cryst"] else "indirect"
        ok(by[(s, "E_gap_PBE_band_edges_type")][2] == kind, f"{s} gap type")
        ok(by[(s, "E_gap_PBE_direct_band_edges")][2] == f"{u['direct_gap_eV']:.4f}", f"{s} direct gap")
        ok(by[(s, "E_gap_PBE_direct_minus_fundamental_band_edges")][2] ==
           f"{u['direct_gap_eV'] - u['gap_eV']:.4f}".replace("-0.0000", "0.0000"), f"{s} direct - fundamental")
    ok(len(rows) - 1 == 94, f"row count {len(rows) - 1}")
    print(f"check_lf_rows: {nok} checks passed, {len(fails)} failed; {len(rows) - 1} rows"
          + (f"; QE raw outputs re-parsed from {A.qe_root}" if A.qe_root else "; QE printed rows from out/qe_ph_eps.json")
          + f"; {len(absent)} cited files not present here (md5 not checked on this machine)")
    for f in fails:
        print("FAIL:", f)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
