#!/usr/bin/env python3
"""check_linear_rows.py -- independent second-path check of candidate_rows.csv (S2 linear track, 2 Dec 2026).

Pure Python (csv, json, math, hashlib; no numpy, nothing imported from scripts/optic_analysis.py or from the generator):
  A. format and keys as tools/append_rows.py would see them (header = summary.csv line 1, 9 fields, CRLF, non-empty
     value / source / git_commit, no '[PENDING', no 'vc-relaxed', (system, quantity) unique and absent from
     summary.csv), date and PENDING_COMMIT;
  B. every n_principal / Delta_n (546, 1550, static, KDP_c 1064 / 532) / eps_inf_IPA row recomputed from the archived
     linopt files themselves: own parser (the 'Re(eps(w))' block, component from the file name), own linear
     interpolation at E = 1239.84198 eV nm / lambda (static: the first grid point), point-group averaging written out
     per system (orthorhombic: off-diagonals 0; -42m: xx = yy = their mean; m / 2 with b unique: xy = yz = 0), closed-form
     eigenvalues (diagonal, or yy plus the 2x2 x-z block); the value string must match and the full precision agree to
     1e-9; the monoclinic n1 / n3 axis vectors and the orthorhombic axis names in the notes are checked as well;
  C. Delta n + lattice rows: second-path eps_el + eps_ion read from the phonon JSONs, closed-form eigenvalues;
  D. scissor and band rows: arithmetic redone from the analysis JSONs (closed-form Delta n from re_eps);
  E. every 'path md5' pair in the notes and every 'path (md5 xxxxxxxx' in the source fields is checked against the
     file in the repo (mirror); every 'row L<n> <value>' / 'L<n> (Delta n <value>)' quoted in a note is checked against
     summary.csv.
usage: python3 -B check_linear_rows.py --repo REPO --linopt LINOPT_DIR --out REPORT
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

HC = 1239.84198
FILES = {   # system -> (linopt sub-dir, {(i, j): file})
    "KDP_a_Fdd2": {(0, 0): "optic_hse_0001_0001", (0, 1): "optic_hse_0001_0002", (0, 2): "optic_hse_0001_0003",
                   (1, 1): "optic_hse_0002_0002", (1, 2): "optic_hse_0002_0003", (2, 2): "optic_hse_0003_0003"},
    "KDP_b_ice": {(0, 0): "optic_hse_lin11_0001_0001", (0, 1): "optic_hse_lin12_0001_0002",
                  (0, 2): "optic_hse_lin13_0001_0003", (1, 1): "optic_hse_lin22_0002_0002",
                  (1, 2): "optic_hse_lin23_0002_0003", (2, 2): "optic_hse_lin33_0003_0003"},
    "SA_ClO4": {(0, 0): "optic_hse_nbs2024_shg123_lin11_0001_0001", (0, 1): "optic_hse_nbs2024_shg213_lin12_0001_0002",
                (0, 2): "optic_hse_nbs2024_shg233_lin13_0001_0003", (1, 1): "optic_hse_nbs2024_shg112_lin22_0002_0002",
                (1, 2): "optic_hse_nbs2024_shg222_lin23_0002_0003", (2, 2): "optic_hse_nbs2024_shg211_lin33_0003_0003"},
}
for _s in ("KDP_c_midH", "SA_NO3", "SA_H2PO4", "SA_Cl", "SA_SO4"):
    FILES[_s] = FILES["KDP_a_Fdd2"]
KIND = {"KDP_a_Fdd2": "ortho", "KDP_b_ice": "ortho", "KDP_c_midH": "uni", "SA_NO3": "mono", "SA_H2PO4": "mono",
        "SA_ClO4": "mono", "SA_Cl": "ortho", "SA_SO4": "ortho"}
AXNAME = {"KDP_a_Fdd2": ("x (a_o)", "y (b_o)", "z (c)"), "KDP_b_ice": ("x (a)", "y (b)", "z (c)"),
          "SA_Cl": ("a (x)", "b (y)", "c (z)"), "SA_SO4": ("a (x)", "b (y)", "c (z)")}
TAGPT = {"1064nm": 1064.0, "532nm": 532.0, "546nm": 546.0, "1550nm": 1550.0, "static_IPA": None}
JSON_OF = {"KDP_a_Fdd2": "results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json",
           "KDP_b_ice": "results/stage3/KDP_b_ice/production_ar1083/optic_hse_analysis.json",
           "SA_NO3": "results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json",
           "SA_H2PO4": "results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json",
           "SA_ClO4": "results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json",
           "SA_Cl": "results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_analysis.json",
           "SA_SO4": "results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_analysis.json"}
PH = {"KDP_a_Fdd2": "validation/ph_rescue_20261119/results/KDP_a_Fdd2/KDP_a_Fdd2_ph_gamma_analysis.json",
      "KDP_b_ice": "validation/ph_rescue_20261119/results/KDP_b_ice/KDP_b_ice_ph_gamma_analysis.json",
      "SA_NO3": "results/stage4/SA_NO3/b5_gamma/SA_NO3_ph_gamma_analysis.json",
      "SA_H2PO4": "results/stage4/SA_H2PO4/b5_gamma/SA_H2PO4_ph_gamma_analysis.json",
      "SA_ClO4": "results/stage4/SA_ClO4/b5_gamma/SA_ClO4_ph_gamma_analysis.json"}

FAIL, LOG = [], []


def fail(msg):
    FAIL.append(msg)
    LOG.append("FAIL " + msg)


def ok(msg):
    LOG.append("ok   " + msg)


def md5file(p):
    with open(p, "rb") as f:
        return hashlib.md5(f.read()).hexdigest()


def read_re_eps(path):
    """(E list, Re eps list) of the 'Re(eps(w))' block"""
    E, V, on = [], [], False
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s.startswith("#"):
                on = "Energy(eV)" in s and "Re(eps(w))" in s
                continue
            if on and s:
                a, b = s.split()[:2]
                E.append(float(a))
                V.append(float(b))
    if not E or any(not math.isfinite(x) for x in V):
        raise SystemExit(f"{path}: no finite Re(eps) block")
    return E, V


def interp(E, V, e):
    if e <= E[0]:
        if e < E[0] - 1e-12:
            raise SystemExit("below grid")
        return V[0]
    lo, hi = 0, len(E) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if E[mid] <= e:
            lo = mid
        else:
            hi = mid
    t = (e - E[lo]) / (E[lo + 1] - E[lo])
    return V[lo] + t * (V[lo + 1] - V[lo])


def tensor_at(curves, sysname, lam):
    if lam is None:
        e = min(c[0][0] for c in curves.values())
    else:
        e = HC / lam
    T = {c: interp(E, V, e) for c, (E, V) in curves.items()}
    k = KIND[sysname]
    raw_off = {c: T[c] for c in ((0, 1), (0, 2), (1, 2))}
    if k == "ortho":
        for c in raw_off:
            T[c] = 0.0
    elif k == "uni":
        m = 0.5 * (T[(0, 0)] + T[(1, 1)])
        T[(0, 0)] = T[(1, 1)] = m
        for c in raw_off:
            T[c] = 0.0
    else:
        T[(0, 1)] = T[(1, 2)] = 0.0
    return T, raw_off


def eig(T, sysname):
    """eigenvalues ascending + axes (list of 3-vectors, same order)"""
    if KIND[sysname] != "mono":
        d = [(T[(i, i)], i) for i in range(3)]
        d.sort()
        return [x for x, _ in d], [[1.0 if j == i else 0.0 for j in range(3)] for _, i in d]
    xx, zz, xz, yy = T[(0, 0)], T[(2, 2)], T[(0, 2)], T[(1, 1)]
    h = math.sqrt(((xx - zz) / 2) ** 2 + xz ** 2)
    lo, hi = (xx + zz) / 2 - h, (xx + zz) / 2 + h
    vals = []
    for lmb in (lo, hi):
        vx, vz = (xz, lmb - xx) if abs(xz) > 0 else ((1.0, 0.0) if abs(lmb - xx) < abs(lmb - zz) else (0.0, 1.0))
        nrm = math.hypot(vx, vz)
        vals.append((lmb, [vx / nrm, 0.0, vz / nrm]))
    vals.append((yy, [0.0, 1.0, 0.0]))
    vals.sort(key=lambda t: t[0])
    return [v for v, _ in vals], [a for _, a in vals]


def norm_sign(v):
    x, z = v[0], v[2]
    s = 1.0 if (z > 0 if abs(z) >= abs(x) else x > 0) else -1.0
    return [s * x + 0.0, 0.0, s * z + 0.0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True)
    ap.add_argument("--linopt", required=True)
    ap.add_argument("--out", required=True)
    A = ap.parse_args()
    R = A.repo
    here = os.path.join(R, "analysis/s2_20261202/linear")
    cand_p = os.path.join(here, "candidate_rows.csv")
    raw = open(cand_p, "rb").read()
    text = raw.decode()
    # ---- A. format and keys
    lines = raw.split(b"\r\n")
    if lines[-1] != b"" or any(b"\n" in ln for ln in lines[:-1]):
        fail("candidate_rows.csv: not CRLF throughout (or embedded newline)")
    else:
        ok(f"candidate_rows.csv: {len(lines) - 1} CRLF records")
    sraw = open(os.path.join(R, "results/summary.csv"), "rb").read()
    hdr = next(csv.reader(io.StringIO(sraw.decode().splitlines()[0])))
    have = {(r[0], r[1]) for r in csv.reader(io.StringIO(sraw.decode(), newline="")) if len(r) >= 2}
    pre = list(csv.reader(io.StringIO(b"".join(sraw.splitlines(keepends=True)[:624]).decode(), newline="")))
    rows = list(csv.reader(io.StringIO(text, newline="")))
    if rows[0] != hdr:
        fail("header differs from summary.csv line 1")
    body = rows[1:]
    keys = set()
    for r in body:
        k = (r[0], r[1]) if len(r) > 1 else None
        if len(r) != len(hdr) or not r[2] or not r[5] or not r[7]:
            fail(f"incomplete row {r[:3]}")
        if "[PENDING" in r[-1] or any("vc-relaxed" in x for x in r):
            fail(f"pending marker / vc-relaxed in {k}")
        if k in have:
            fail(f"{k} already in summary.csv")
        if k in keys:
            fail(f"{k} twice")
        keys.add(k)
        if r[6] != "2026-12-02" or r[7] != "PENDING_COMMIT":
            fail(f"{k}: date {r[6]} / git_commit {r[7]}")
    ok(f"{len(body)} rows: header, field count, non-empty fields, date, PENDING_COMMIT, no pending marker, no "
       f"'vc-relaxed', keys unique and absent from summary.csv ({len(have)} keys there)")
    # ---- B. second path from the linopt files
    curves = {}
    for s, comp in FILES.items():
        curves[s] = {c: read_re_eps(os.path.join(A.linopt, s, f + "-linopt.out")) for c, f in comp.items()}
    worst, worst_map, nchk = 0.0, 0.0, 0
    sec = {}
    mp = {(m["system"], m["quantity"]): m for m in json.load(open(os.path.join(here, "candidate_rows_map.json")))["rows"]}
    for r in body:
        s, q = r[0], r[1]
        m = re.match(r"(n_principal|Delta_n|eps_inf_IPA_principal)_(1064nm|532nm|546nm|1550nm|static_IPA)?_?"
                     r"(production_ar1083|a8_ar1083|v4_ar1083)$", q)
        if q.startswith("eps_inf_IPA_principal_"):
            tag = "static_IPA"
        elif m and m.group(2):
            tag = m.group(2)
        else:
            continue
        T, off = tensor_at(curves[s], s, TAGPT[tag])
        w, ax = eig(T, s)
        n = [math.sqrt(x) for x in w]
        sec[(s, tag)] = (T, w, n, ax)
        if q.startswith("n_principal"):
            full, got = n, r[2]
        elif q.startswith("eps_inf"):
            full, got = w, r[2]
        else:
            full, got = [n[2] - n[0]], r[2]
        want = "/".join(f"{x:.5f}" for x in full)
        nt = re.search(r"[=:] ([0-9.]+) / ([0-9.]+) / ([0-9.]+) \(rounded once", r[8]) or \
            re.search(r": ([0-9.]+) \(rounded once", r[8])
        if want != got:
            fail(f"{s} {q}: value {got}, second path {want}")
        if nt:
            fulls = [float(x) for x in nt.groups()]
            d = max(abs(a - b) for a, b in zip(fulls, full))
            worst = max(worst, d)
            if d > 1e-6:
                fail(f"{s} {q}: note full precision {fulls} vs second path {full}")
        mf = mp[(s, q)]["full"]
        mf = mf if isinstance(mf, list) else [mf]
        worst_map = max(worst_map, max(abs(a - b) for a, b in zip(mf, full)))
        nchk += 1
        if q.startswith("n_principal"):
            if KIND[s] == "mono":
                for k in (0, 2):
                    v = norm_sign(ax[k])
                    t = f"n{k + 1} along ({v[0]:+.4f}, +0.0000, {v[2]:+.4f})"
                    if t not in r[8]:
                        fail(f"{s} {q}: axis text '{t}' not in the note")
                if "n2 along +-b (y)" not in r[8]:
                    fail(f"{s} {q}: n2 not along b in the note")
            elif KIND[s] == "ortho":
                for k in range(3):
                    i = ax[k].index(1.0)
                    t = f"n{k + 1} along {AXNAME[s][i]}"
                    if t not in r[8]:
                        fail(f"{s} {q}: '{t}' not in the note")
            else:
                if "n1 = n_e along z (c); n2 = n3 = n_o" not in r[8] or not (T[(2, 2)] < T[(0, 0)]):
                    fail(f"{s} {q}: uniaxial axis text")
    ok(f"B: {nchk} n / Delta n / eps_inf rows recomputed from the archived linopt files (pure Python): values equal; "
       f"full-precision values of candidate_rows_map.json vs second path max |diff| {worst_map:.1e} (limit 1e-9); "
       f"7-decimal note values vs second path max |diff| {worst:.1e}; axes in the notes checked")
    if worst_map > 1e-9:
        fail(f"B: map full precision differs from the second path by {worst_map}")
    # ---- C. lattice rows
    for r in body:
        m = re.match(r"Delta_n_(1064|532)nm_with_lattice_term_", r[1])
        if not m:
            continue
        s, lam = r[0], m.group(1)
        T, w, n, ax = sec.get((s, lam + "nm")) or (None,) * 4
        if T is None:
            fail(f"{s} {r[1]}: no second-path tensor")
            continue
        ph = json.load(open(os.path.join(R, PH[s])))
        if s in ("KDP_a_Fdd2", "KDP_b_ice"):
            ion = ph["lattice_term"][lam]["eps_ion_diag"]
            nl = [math.sqrt(T[(i, i)] + ion[i]) for i in range(3)]
            dn = max(nl) - min(nl)
        else:
            I = ph["lattice_term_full"][f"eps_ion_{lam}"]["tensor"]
            T2 = {c: T[c] + I[c[0]][c[1]] for c in T}
            w2, _ = eig(T2, s)
            dn = math.sqrt(w2[2]) - math.sqrt(w2[0])
        if f"{dn:.5f}" != r[2]:
            fail(f"{s} {r[1]}: value {r[2]}, second path {dn:.7f}")
        else:
            ok(f"C: {s} {r[1]} = {r[2]} (second path {dn:.7f})")
    # ---- D. scissor and band rows
    def dn_json(b):
        e = b["re_eps"]
        T = {(0, 0): e["xx"], (1, 1): e["yy"], (2, 2): e["zz"], (0, 1): e["xy"], (0, 2): e["xz"], (1, 2): e["yz"]}
        return T

    def dn_of(b, s):
        w, _ = eig(dn_json(b), s)
        return math.sqrt(w[2]) - math.sqrt(w[0])

    for r in body:
        s, q = r[0], r[1]
        if "scissor_sensitivity" in q:
            src = re.findall(r"(results/stage3/\S+_analysis\.json) \(md5", r[5])
            dm, d0, dp = [dn_of(json.load(open(os.path.join(R, p)))["results"][0]["linear"]["at"]["1064"], s) for p in src]
            want = f"{100 * (dm - d0) / d0:+.1f}/{100 * (dp - d0) / d0:+.1f}"
            (ok if want == r[2] else fail)(f"D: {s} {q} = {r[2]} (second path {want})")
        elif q.startswith("nband_sum_scan"):
            src = re.findall(r"(results/stage3/\S+_analysis\.json) \(md5", r[5])
            A_, B_ = [json.load(open(os.path.join(R, p)))["results"][0]["linear"]["at"] for p in src]
            if "max_rel_change_Re_eps_ii" in q:
                vals = []
                for k in ("1064", "532"):
                    vals.append(max(abs(B_[k]["re_eps"][c] - A_[k]["re_eps"][c]) / A_[k]["re_eps"][c]
                                    for c in ("xx", "yy", "zz")))
                want = f"{100 * vals[0]:.3f}/{100 * vals[1]:.3f}"
            elif "abs_change" in q:
                want = f"{dn_of(B_['1064'], s) - dn_of(A_['1064'], s):.5f}"
            else:
                b_, a_ = dn_of(B_["1064"], s), dn_of(A_["1064"], s)
                want = f"{100 * (b_ - a_) / b_:.2f}"
            (ok if want == r[2] else fail)(f"D: {s} {q} = {r[2]} (second path {want})")
    # ---- E. md5 prefixes and quoted rows
    nmd5 = nrow = 0
    for r in body:
        for p, m8 in re.findall(r"([A-Za-z0-9_./-]+\.(?:json|py|csv|md)) ([0-9a-f]{8})\b", r[8]) + \
                re.findall(r"([A-Za-z0-9_./-]+\.(?:json|py|csv|md)) \(md5 ([0-9a-f]{8})", r[5] + " " + r[8]):
            fp = os.path.join(R, p)
            if os.path.isfile(fp):
                nmd5 += 1
                if md5file(fp)[:8] != m8:
                    fail(f"{r[0]} {r[1]}: {p} md5 {md5file(fp)[:8]} != cited {m8}")
            elif not p.startswith("/"):
                fail(f"{r[0]} {r[1]}: cited file {p} not in the repo mirror")
        for L, v in re.findall(r"\brow L(\d+) ([-+0-9.][-+0-9./]*[0-9])", r[8]) + \
                re.findall(r"\bL(\d+) \((?:Delta n|lattice term) ([-+0-9.]+)\)", r[8]):
            nrow += 1
            if pre[int(L) - 1][2] != v:
                fail(f"{r[0]} {r[1]}: L{L} quoted as {v}, summary.csv has {pre[int(L) - 1][2]}")
    ok(f"E: {nmd5} cited md5 prefixes and {nrow} quoted row values checked")
    out = [f"check_linear_rows.py (md5 {md5file(os.path.abspath(__file__))}) on {cand_p} (md5 {md5file(cand_p)})",
           f"RESULT: {'PASS' if not FAIL else 'FAIL (' + str(len(FAIL)) + ')'}"] + LOG
    os.makedirs(os.path.dirname(os.path.abspath(A.out)), exist_ok=True)
    with open(A.out, "w") as f:
        f.write("\n".join(out) + "\n")
    print("\n".join(out[:2] + [x for x in LOG if x.startswith("FAIL")][:30]))
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
