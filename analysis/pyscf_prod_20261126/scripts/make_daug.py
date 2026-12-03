#!/usr/bin/env python3
"""d-aug-cc-pVDZ for H, C, N, O, P, S, Cl by even-tempered extension of PySCF 2.14.0's aug-cc-pvdz.dat
(DESIGN.md section 5, OD-9 / TD-3 'build + cross-check'; check V5). Pure Python (no numpy, no PySCF).

Rule (Woon & Dunning, J. Chem. Phys. 100, 2975 (1994); verify before citing): for every angular momentum l present
for an element, add one primitive with alpha_new = alpha_min^2 / alpha_next, where alpha_min < alpha_next are the two
smallest distinct exponents of that l anywhere in the element's aug-cc-pVDZ block (as verify_etb_naux.py daug()).
The element blocks of aug-cc-pvdz.dat are copied verbatim; the new shells are appended (exponent printed %.10E).

V5 (check): every original shell unchanged; exactly one new primitive per l, = alpha_min^2/alpha_next to 1e-9
relative, more diffuse than alpha_min; md5 recorded; cross-check against Basis Set Exchange files if given (BSE holds
d-aug-cc-pVDZ only for H, He, B-Ne; none for P, S, Cl: those cannot be cross-checked). Also compares PySCF's
aug-cc-pvdpdz.dat with the BSE aug-cc-pV(D+d)Z (P, S, Cl) and checks that for H, C, N, O aug-cc-pvdpdz.dat has the
same exponents per l as aug-cc-pvdz.dat (same primitive set; the AO span equality is tested with PySCF separately).

usage:
  make_daug.py build --src <pyscf>/gto/basis/aug-cc-pvdz.dat --out basis/d-aug-cc-pvdz.nw
  make_daug.py check --src .../aug-cc-pvdz.dat --basis basis/d-aug-cc-pvdz.nw [--dpdz .../aug-cc-pvdpdz.dat]
                     [--bse-dir basis/bse_ref] --json V5.json
"""
import argparse, hashlib, json, os, re, sys

ELEMENTS = ["H", "C", "N", "O", "P", "S", "Cl"]
LMAP = {"S": 0, "P": 1, "D": 2, "F": 3, "G": 4}
LNAME = "SPDFG"
SRC_MD5 = "f71ea5310cd1fb49342ec715ba1f8db8"        # PySCF 2.14.0 aug-cc-pvdz.dat (msi = rit-hpc = Pi copies)
DPDZ_MD5 = "fb1deff5ec10177e202a652bd04a3900"       # PySCF 2.14.0 aug-cc-pvdpdz.dat
Z = {"H": 1, "C": 6, "N": 7, "O": 8, "P": 15, "S": 16, "Cl": 17}


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def fnum(x):
    return float(x.replace("D", "E").replace("d", "e"))


def blocks(path):
    """{element: (raw lines (shell headers + numeric rows), [(l, [[exp, c1, ...], ...]), ...])} from an NWChem-format
    basis file. A header 'El  L' opens a shell; numeric rows extend it; any other line closes it."""
    out = {}
    hdr = re.compile(r"^([A-Z][a-z]?)\s+([SPDFG])\s*$")
    num = re.compile(r"^[-+]?[0-9.]")
    cur = None
    for line in open(path):
        s = line.strip()
        m = hdr.match(s)
        if m:
            sh = (LMAP[m.group(2)], [])
            out.setdefault(m.group(1), ([], []))
            out[m.group(1)][0].append(line)
            out[m.group(1)][1].append(sh)
            cur = (m.group(1), sh)
            continue
        if cur is not None and s and num.match(s):
            cur[1][1].append([fnum(x) for x in s.split()])
            out[cur[0]][0].append(line)
            continue
        cur = None
    return out


def exps_by_l(shells):
    d = {}
    for l, rows in shells:
        for r in rows:
            d.setdefault(l, set()).add(r[0])
    return {l: sorted(v) for l, v in d.items()}


def new_exponents(shells):
    return {l: e[0] ** 2 / e[1] for l, e in exps_by_l(shells).items()}


def build(src, out):
    if md5(src) != SRC_MD5:
        sys.exit(f"{src} md5 is not {SRC_MD5} (PySCF 2.14.0 aug-cc-pvdz.dat)")
    b = blocks(src)
    lines = ["BASIS \"ao basis\" PRINT\n",
             f"#d-aug-cc-pVDZ built by make_daug.py from PySCF 2.14.0 aug-cc-pvdz.dat (md5 {SRC_MD5}):\n",
             "#every element block verbatim + one primitive per l with alpha = alpha_min^2/alpha_next (even-tempered)\n"]
    rec = {}
    for el in ELEMENTS:
        raw, shells = b[el]
        lines.append(f"#BASIS SET: {el} aug-cc-pVDZ + even-tempered diffuse s/p" + ("/d" if 2 in exps_by_l(shells)
                                                                                 else "") + "\n")
        lines.extend(raw)
        ne = new_exponents(shells)
        rec[el] = {}
        for l in sorted(ne):
            lines.append(f"{el}    {LNAME[l]}\n")
            lines.append(f"     {ne[l]:.10E}    1.0000000\n")
            e = exps_by_l(shells)[l]
            rec[el][LNAME[l]] = {"alpha_min": e[0], "alpha_next": e[1], "alpha_new": ne[l]}
    lines.append("END\n")
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    open(out, "w").write("".join(lines))
    meta = {"file": out, "md5": md5(out), "source": {"path": src, "md5": SRC_MD5}, "elements": rec,
            "rule": "alpha_new = alpha_min^2/alpha_next per l (Woon-Dunning even-tempered extension)"}
    json.dump(meta, open(out + ".json", "w"), indent=1)
    print(json.dumps({"out": out, "md5": meta["md5"]}))
    return meta


def same_shell_sets(sa, sb, tol=1e-9):
    def canon(shells):
        out = []
        for l, rows in shells:
            ncol = len(rows[0]) - 1
            for c in range(1, ncol + 1):
                prim = tuple(sorted((r[0], r[c]) for r in rows if abs(r[c]) > 0))
                out.append((l, prim))
        return sorted(out)
    A, B = canon(sa), canon(sb)
    if len(A) != len(B):
        return False, f"{len(A)} vs {len(B)} contracted functions"
    for x, y in zip(A, B):
        if x[0] != y[0] or len(x[1]) != len(y[1]):
            return False, f"shell {x} vs {y}"
        for (e1, c1), (e2, c2) in zip(x[1], y[1]):
            if abs(e1 - e2) > tol * max(1, abs(e1)) or abs(c1 - c2) > 1e-6:
                return False, f"primitive {e1},{c1} vs {e2},{c2}"
    return True, "identical"


def check(a):
    res = {"basis_file": a.basis, "basis_md5": md5(a.basis), "src": a.src, "src_md5": md5(a.src), "elements": {},
           "pass": True}
    if res["src_md5"] != SRC_MD5:
        res["pass"] = False
        res["error"] = "src md5"
    src, built = blocks(a.src), blocks(a.basis)
    for el in ELEMENTS:
        s_sh, b_sh = src[el][1], built[el][1]
        e_src = exps_by_l(s_sh)
        ne = new_exponents(s_sh)
        orig_ok = b_sh[:len(s_sh)] == s_sh
        extra = b_sh[len(s_sh):]
        per_l = {}
        ok = orig_ok and len(extra) == len(ne)
        for l, rows in extra:
            want = ne.get(l)
            got = rows[0][0] if len(rows) == 1 and len(rows[0]) == 2 and rows[0][1] == 1.0 else None
            rel = None if (got is None or want is None) else abs(got - want) / want
            good = rel is not None and rel <= 1e-9 and got < e_src[l][0]
            ok = ok and good
            per_l[LNAME[l]] = {"alpha_new": got, "expected": want, "rel_diff": rel, "ok": good,
                               "ratio_alpha_min_over_new": None if got is None else e_src[l][0] / got,
                               "ratio_alpha_next_over_min": e_src[l][1] / e_src[l][0]}
        res["elements"][el] = {"original_shells_unchanged": orig_ok, "n_new_shells": len(extra), "per_l": per_l,
                               "ok": ok}
        res["pass"] = res["pass"] and ok
    # BSE cross-check
    if a.bse_dir:
        bse = {}
        for el in ELEMENTS:
            f = os.path.join(a.bse_dir, f"bse_d-aug-cc-pvdz_v0_{el}.nw")
            if not os.path.exists(f):
                bse[el] = {"available": False}
                continue
            bb = blocks(f)[el][1]
            eb = exps_by_l(bb)
            ours = exps_by_l(built[el][1])
            per = {}
            for l in sorted(eb):
                per[LNAME[l]] = {"bse_extra": eb[l][0], "ours_extra": ours[l][0],
                                 "rel_diff": abs(eb[l][0] - ours[l][0]) / eb[l][0],
                                 "ours_rounded_3sf_equals_bse": float(f"{ours[l][0]:.2e}") == eb[l][0],
                                 "rest_identical": eb[l][1:] == ours[l][1:]}
            bse[el] = {"available": True, "file_md5": md5(f), "per_l": per,
                       "max_rel_diff_extra": max(p["rel_diff"] for p in per.values()),
                       "all_extra_equal_ours_rounded_3sf": all(p["ours_rounded_3sf_equals_bse"] for p in per.values()),
                       "all_other_exponents_identical": all(p["rest_identical"] for p in per.values())}
        res["bse_d_aug_cross_check"] = bse
    if a.dpdz:
        dp = {"file": a.dpdz, "md5": md5(a.dpdz), "md5_expected": DPDZ_MD5, "elements": {}}
        dpb = blocks(a.dpdz)
        for el in ELEMENTS:
            if el in ("H", "C", "N", "O"):
                same = exps_by_l(dpb[el][1]) == exps_by_l(src[el][1])
                dp["elements"][el] = {"same_exponents_per_l_as_aug_cc_pvdz": same}
            else:
                rec = {"n_contracted_dz": sum(len(r[0]) - 1 for _, r in src[el][1]),
                       "n_contracted_dpdz": sum(len(r[0]) - 1 for _, r in dpb[el][1]),
                       "d_exponents_dz": exps_by_l(src[el][1]).get(2), "d_exponents_dpdz": exps_by_l(dpb[el][1]).get(2),
                       "sp_exponents_same_as_dz": all(exps_by_l(dpb[el][1])[l] == exps_by_l(src[el][1])[l]
                                                      for l in (0, 1))}
                if a.bse_dir:
                    f = os.path.join(a.bse_dir, f"bse_aug-cc-pvdpdz_v0_{el}.nw")
                    if os.path.exists(f):
                        ok, why = same_shell_sets(blocks(f)[el][1], dpb[el][1])
                        rec["bse_v0_identical"] = ok
                        rec["bse_v0_detail"] = why
                        rec["bse_v0_md5"] = md5(f)
                dp["elements"][el] = rec
        res["dpdz"] = dp
    if a.bse_dir:
        rec = {}
        for el in ELEMENTS:
            f = os.path.join(a.bse_dir, f"bse_aug-cc-pvdz_v0_{el}.nw")
            if os.path.exists(f):
                bb = blocks(f)[el][1]
                nf = lambda sh: {l: sum(len(r[0]) - 1 for ll, r in sh if ll == l) for l in {ll for ll, _ in sh}}
                rec[el] = {"same_exponents_per_l": exps_by_l(bb) == exps_by_l(src[el][1]),
                           "same_function_count_per_l": nf(bb) == nf(src[el][1]),
                           "note": "PySCF stores the segmented form (contraction without the free outer primitive); "
                                   "BSE the general form: same span, checked with PySCF overlaps (rit-hpc test)"}
        res["aug_cc_pvdz_vs_bse"] = rec
    os.makedirs(os.path.dirname(os.path.abspath(a.json)), exist_ok=True)
    json.dump(res, open(a.json, "w"), indent=1)
    print(json.dumps({"V5": "PASS" if res["pass"] else "FAIL", "basis_md5": res["basis_md5"]}))
    return res


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    b = sp.add_parser("build")
    b.add_argument("--src", required=True)
    b.add_argument("--out", required=True)
    c = sp.add_parser("check")
    c.add_argument("--src", required=True)
    c.add_argument("--basis", required=True)
    c.add_argument("--dpdz", default=None)
    c.add_argument("--bse-dir", default=None)
    c.add_argument("--json", required=True)
    a = ap.parse_args()
    if a.cmd == "build":
        build(a.src, a.out)
    else:
        r = check(a)
        sys.exit(0 if r["pass"] else 1)


if __name__ == "__main__":
    main()
