#!/usr/bin/env python3
"""PLAN.md 6.5 LF chi(2) pilot, step 1 (DESIGN_step1.md section 2.2): checks A-D of the PseudoDojo NC-SR LDA v0.4
standard files at commit ed48f671d7866d3dddaf8ed1893e1b6c36dee54c. The files are untrusted data: this script only
reads bytes and text (no import from, no execution of, anything in DIR). Keep it outside DIR; run it with python3 -I.

usage: python3 -I check_lda04.py DIR BLOBS_FILE [TREE_JSON]
  DIR         the new folder holding H.psp8 O.psp8 P.psp8 K-sp.psp8 standard.djson
  BLOBS_FILE  "<git blob sha1> <bytes> <basename>" per line (BLOBS_ed48f67.txt, from the pinned tree listing)
  TREE_JSON   optional: api.github.com git/trees/<sha>?recursive=1 listing; when given, BLOBS_FILE must equal it
Checks (all must pass; exit 1 on the first report with any FAIL, nothing else is written):
  A  size and git blob SHA-1 (sha1(b"blob <n>\\0" + bytes)) of every file = the pinned tree
  B  md5 of every psp8 = its entry in standard.djson (pseudos_metadata[<el>]["md5"]), basename = the entry's basename
  C  P.psp8 md5 = 2a0308b6be4894e5247c756ed155c369 (ABINIT test copy Pseudodojo_nc_sr_04_pw_standard_psp8, AlP)
  D  psp8 header: zatom 1/8/15/19, zion 1/6/5/9, pspcod 8, pspxc -1012; nelec of the 16-atom KDP_a cell
     (H4 O8 P2 K2) = 80, so nband = nocc = 40
Prints one JSON object (per-file size, blob, md5, header, djson hints) and "CHECK_LDA04 PASS" or "CHECK_LDA04 FAIL".
"""
import hashlib
import json
import os
import sys

FILES = {"H": "H.psp8", "O": "O.psp8", "P": "P.psp8", "K": "K-sp.psp8"}
ZATOM = {"H": 1, "O": 8, "P": 15, "K": 19}
ZION = {"H": 1, "O": 6, "P": 5, "K": 9}
COUNT_KDPA = {"H": 4, "O": 8, "P": 2, "K": 2}          # KDP_a_Fdd2 calculation cell (16 atoms; gs.abi typat)
P_MD5_TESTCOPY = "2a0308b6be4894e5247c756ed155c369"
PATHS_AT_COMMIT = {"H.psp8": "H/H.psp8", "O.psp8": "O/O.psp8", "P.psp8": "P/P.psp8", "K-sp.psp8": "K/K-sp.psp8",
                   "standard.djson": "standard.djson"}


def blob_sha1(data):
    return hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()


def header(path):
    """psp8 lines 2-3: 'zatom zion pspd' and 'pspcod pspxc lmax lloc mmax r2well'; line 4: rchrg fchrg qchrg."""
    with open(path, "r", encoding="ascii", errors="strict") as f:
        lines = [f.readline() for _ in range(4)]
    a, b, c = lines[1].split(), lines[2].split(), lines[3].split()
    return {"title": lines[0].strip()[:80], "zatom": float(a[0]), "zion": float(a[1]), "pspd": a[2],
            "pspcod": int(b[0]), "pspxc": int(b[1]), "lmax": int(b[2]), "lloc": int(b[3]), "mmax": int(b[4]),
            "fchrg": float(c[1])}


def main(d, blobs_file, tree_json=None):
    rep = {"dir": os.path.abspath(d), "files": {}, "checks": {}}
    ok = True

    pinned = {}
    for line in open(blobs_file):
        if line.strip() and not line.startswith("#"):
            s, n, f = line.split()
            pinned[f] = (s, int(n))
    if set(pinned) != set(PATHS_AT_COMMIT):
        print(json.dumps({"error": f"BLOBS_FILE lists {sorted(pinned)}"}))
        print("CHECK_LDA04 FAIL")
        sys.exit(1)
    if tree_json:
        t = json.load(open(tree_json))
        ent = {e["path"]: (e["sha"], int(e["size"])) for e in t["tree"] if e["type"] == "blob"}
        same = all(ent.get(PATHS_AT_COMMIT[f]) == pinned[f] for f in pinned)
        rep["checks"]["BLOBS_FILE_equals_tree_listing"] = {"tree_sha": t.get("sha"), "truncated": t.get("truncated"),
                                                           "pass": bool(same and t.get("truncated") is False)}
        ok &= rep["checks"]["BLOBS_FILE_equals_tree_listing"]["pass"]

    # A: size + blob
    a_ok = True
    for f, (sha, n) in sorted(pinned.items()):
        p = os.path.join(d, f)
        data = open(p, "rb").read()
        r = {"bytes": len(data), "blob_sha1": blob_sha1(data), "md5": hashlib.md5(data).hexdigest(),
             "path_at_commit": PATHS_AT_COMMIT[f]}
        r["A_pass"] = (r["bytes"] == n and r["blob_sha1"] == sha)
        a_ok &= r["A_pass"]
        rep["files"][f] = r
    rep["checks"]["A_size_and_blob_vs_pinned_tree"] = a_ok
    ok &= a_ok

    # B: md5 vs standard.djson (parsed as JSON data only)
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

    # C: P.psp8 = the ABINIT test copy used for AlP
    c_ok = rep["files"]["P.psp8"]["md5"] == P_MD5_TESTCOPY
    rep["checks"]["C_P_md5_eq_abinit_test_copy"] = c_ok
    ok &= c_ok

    # D: headers
    d_ok = True
    for el, f in FILES.items():
        h = header(os.path.join(d, f))
        rep["files"][f]["header"] = h
        r = (round(h["zatom"]) == ZATOM[el] and abs(h["zatom"] - ZATOM[el]) < 1e-9 and abs(h["zion"] - ZION[el]) < 1e-9
             and h["pspcod"] == 8 and h["pspxc"] == -1012)
        rep["files"][f]["D_pass"] = r
        d_ok &= r
    nelec = sum(COUNT_KDPA[el] * rep["files"][f]["header"]["zion"] for el, f in FILES.items())
    rep["nelec_KDP_a"] = nelec
    d_ok &= abs(nelec - 80) < 1e-9
    rep["checks"]["D_headers_and_nelec80"] = d_ok
    ok &= d_ok

    rep["verdict"] = "PASS" if ok else "FAIL"
    print(json.dumps(rep, indent=1))
    print("CHECK_LDA04 " + rep["verdict"])
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    main(*sys.argv[1:])
