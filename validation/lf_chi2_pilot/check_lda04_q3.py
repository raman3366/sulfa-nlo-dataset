#!/usr/bin/env python3
"""PLAN.md 6.5 LF chi(2) pilot, Q3 salt part (SA_NO3; DESIGN_Q3_SA_NO3.md section 2.2): checks A-D of the PseudoDojo
NC-SR LDA v0.4 standard files H, C, N, O, S at commit ed48f671d7866d3dddaf8ed1893e1b6c36dee54c. Same procedure and the
same fatal rule as check_lda04.py (step 1, KDP_a), with SA_NO3's elements. The files are untrusted data: this script
only reads bytes and text (no import from, no execution of, anything in DIR). Keep it outside DIR; run with python3 -I.

usage: python3 -I check_lda04_q3.py DIR BLOBS_FILE TREE_JSON STEP1_DIR GS_ABI
  DIR         the new folder holding H.psp8 C.psp8 N.psp8 O.psp8 S.psp8 standard.djson
  BLOBS_FILE  "<git blob sha1> <bytes> <basename>" per line (from the pinned tree listing)
  TREE_JSON   api.github.com git/trees/<sha>?recursive=1 listing (md5 9465ac62); BLOBS_FILE must equal it
  STEP1_DIR   psp/ONCVPSP-LDA-PDv0.4_ed48f67 (step 1; its MD5SUMS.txt lists H, O, standard.djson)
  GS_ABI      systems/SA_NO3/03_abinit_optics/gs.abi (md5 99af1775; znucl/typat give the electron count)
Checks (all must pass; exit 1 on any FAIL):
  A  size and git blob SHA-1 (sha1(b"blob <n>\\0" + bytes)) of every file = the pinned tree
  B  md5 of every psp8 = its entry in standard.djson (pseudos_metadata[<el>]["md5"]); basename = the entry's basename
  C  cross-source: H.psp8, O.psp8 and standard.djson md5 = the step-1 folder's MD5SUMS.txt (fetched and checked A-D on
     20 Nov 2026). C, N and S have no second copy on the Pi (no ABINIT test copy), so A + B are their checks.
  D  psp8 header: zatom 1/6/7/8/16, zion 1/4/5/6/6, pspcod 8, pspxc -1012; nelec of the 48-atom SA_NO3 calculation
     cell (C12 H18 N6 O10 S2 by gs.abi znucl/typat) = 168, so nband = nocc = 84
Prints one JSON object and "CHECK_LDA04_Q3 PASS" or "CHECK_LDA04_Q3 FAIL".
"""
import hashlib
import json
import os
import re
import sys

FILES = {"H": "H.psp8", "C": "C.psp8", "N": "N.psp8", "O": "O.psp8", "S": "S.psp8"}
ZATOM = {"H": 1, "C": 6, "N": 7, "O": 8, "S": 16}
ZION = {"H": 1, "C": 4, "N": 5, "O": 6, "S": 6}
Z2EL = {v: k for k, v in ZATOM.items()}
PATHS_AT_COMMIT = {"H.psp8": "H/H.psp8", "C.psp8": "C/C.psp8", "N.psp8": "N/N.psp8", "O.psp8": "O/O.psp8",
                   "S.psp8": "S/S.psp8", "standard.djson": "standard.djson"}
GS_MD5 = "99af1775167546bbe72a35507aedbc78"
TREE_MD5 = "9465ac623ab2d107320f71115df6cc3b"


def blob_sha1(data):
    return hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()


def header(path):
    """psp8 lines 2-4: 'zatom zion pspd', 'pspcod pspxc lmax lloc mmax r2well', 'rchrg fchrg qchrg'."""
    with open(path, "r", encoding="ascii", errors="strict") as f:
        lines = [f.readline() for _ in range(4)]
    a, b, c = lines[1].split(), lines[2].split(), lines[3].split()
    return {"title": lines[0].strip()[:80], "zatom": float(a[0]), "zion": float(a[1]), "pspd": a[2],
            "pspcod": int(b[0]), "pspxc": int(b[1]), "lmax": int(b[2]), "lloc": int(b[3]), "mmax": int(b[4]),
            "fchrg": float(c[1])}


def counts_from_gs(gs):
    data = open(gs, "rb").read()
    if hashlib.md5(data).hexdigest() != GS_MD5:
        raise SystemExit(f"{gs}: md5 is not {GS_MD5}")
    t = data.decode()
    znucl = [int(x) for x in re.search(r"^znucl (.+)$", t, re.M).group(1).split()]
    nat = int(re.search(r"^natom (\d+)$", t, re.M).group(1))
    L = t.splitlines()
    i = L.index("typat") + 1
    typ = []
    while len(typ) < nat:
        typ += [int(x) for x in L[i].split()]
        i += 1
    cnt = {}
    for ty in typ:
        el = Z2EL[znucl[ty - 1]]
        cnt[el] = cnt.get(el, 0) + 1
    return znucl, nat, cnt


def main(d, blobs_file, tree_json, step1_dir, gs):
    rep = {"dir": os.path.abspath(d), "files": {}, "checks": {}}
    ok = True
    pinned = {}
    for line in open(blobs_file):
        if line.strip() and not line.startswith("#"):
            s, n, f = line.split()
            pinned[f] = (s, int(n))
    if set(pinned) != set(PATHS_AT_COMMIT):
        print(json.dumps({"error": f"BLOBS_FILE lists {sorted(pinned)}"}))
        print("CHECK_LDA04_Q3 FAIL")
        sys.exit(1)
    traw = open(tree_json, "rb").read()
    t = json.loads(traw)
    ent = {e["path"]: (e["sha"], int(e["size"])) for e in t["tree"] if e["type"] == "blob"}
    same = all(ent.get(PATHS_AT_COMMIT[f]) == pinned[f] for f in pinned)
    rep["checks"]["BLOBS_FILE_equals_tree_listing"] = {
        "tree_md5": hashlib.md5(traw).hexdigest(), "tree_sha": t.get("sha"), "truncated": t.get("truncated"),
        "pass": bool(same and t.get("truncated") is False and hashlib.md5(traw).hexdigest() == TREE_MD5)}
    ok &= rep["checks"]["BLOBS_FILE_equals_tree_listing"]["pass"]

    a_ok = True
    for f, (sha, n) in sorted(pinned.items()):
        data = open(os.path.join(d, f), "rb").read()
        r = {"bytes": len(data), "blob_sha1": blob_sha1(data), "md5": hashlib.md5(data).hexdigest(),
             "path_at_commit": PATHS_AT_COMMIT[f]}
        r["A_pass"] = (r["bytes"] == n and r["blob_sha1"] == sha)
        a_ok &= r["A_pass"]
        rep["files"][f] = r
    rep["checks"]["A_size_and_blob_vs_pinned_tree"] = a_ok
    ok &= a_ok

    dj = json.load(open(os.path.join(d, "standard.djson"), encoding="utf-8"))
    meta = dj.get("pseudos_metadata", {})
    b_ok = True
    for el, f in FILES.items():
        m = meta.get(el, {})
        r = rep["files"][f]
        r["djson_entry"] = {"basename": m.get("basename"), "md5": m.get("md5"), "Z_val": m.get("Z_val"),
                            "hints": m.get("hints")}
        r["B_pass"] = (m.get("basename") == f and m.get("md5") == r["md5"])
        b_ok &= r["B_pass"]
    rep["checks"]["B_md5_vs_standard_djson"] = b_ok
    ok &= b_ok

    s1 = dict(l.split()[::-1] for l in open(os.path.join(step1_dir, "MD5SUMS.txt")) if l.strip())
    c = {f: (rep["files"][f]["md5"] == s1.get(f)) for f in ("H.psp8", "O.psp8", "standard.djson")}
    rep["checks"]["C_H_O_djson_md5_eq_step1_folder"] = {"per_file": c, "pass": all(c.values()),
                                                        "C_N_S": "no second copy on the Pi; A + B only"}
    ok &= all(c.values())

    d_ok = True
    for el, f in FILES.items():
        h = header(os.path.join(d, f))
        rep["files"][f]["header"] = h
        r = (abs(h["zatom"] - ZATOM[el]) < 1e-9 and abs(h["zion"] - ZION[el]) < 1e-9 and h["pspcod"] == 8
             and h["pspxc"] == -1012)
        rep["files"][f]["D_pass"] = r
        d_ok &= r
    znucl, nat, cnt = counts_from_gs(gs)
    nelec = sum(cnt[el] * rep["files"][FILES[el]]["header"]["zion"] for el in cnt)
    rep["SA_NO3_cell"] = {"gs_abi_md5": GS_MD5, "znucl": znucl, "natom": nat, "counts": cnt, "nelec": nelec,
                          "nocc": nelec / 2}
    d_ok &= (nat == 48 and cnt == {"C": 12, "H": 18, "N": 6, "O": 10, "S": 2} and abs(nelec - 168) < 1e-9)
    rep["checks"]["D_headers_and_nelec168"] = d_ok
    ok &= d_ok

    rep["verdict"] = "PASS" if ok else "FAIL"
    print(json.dumps(rep, indent=1))
    print("CHECK_LDA04_Q3 " + rep["verdict"])
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    main(*sys.argv[1:])
