#!/usr/bin/env python3
"""Independent verifier of the S2 track 'inputs' (analysis/s2_20261203/inputs/candidate_rows.csv).

Written from scratch by the verifier (no code shared with make_input_rows.py or check_input_rows.py).
Starts from the candidate CSV and the primary files: every value is re-read from the input file of record (or the
output where the row says the value is printed there) with this script's own parsers; every md5 prefix in source_file
is recomputed; every "= archived run input" copy is compared; every L-reference is resolved in summary.csv; the run of
record is re-identified from independent evidence (repo result outputs = archived run outputs; optic wfkfile = chain
NSCF GSR whose md5 is in the staging record; scissor_nc.json cites the HSE output md5).

Usage: python3 -I verify_inputs.py --root R --archive A [--out results.json]
R = repo root (or a staged copy), A = archive root (or a staged copy). Read-only apart from --out.
"""
import argparse
import csv
import hashlib
import io
import json
import os
import re
import sys

SYS = ["KDP_a_Fdd2", "KDP_b_ice", "SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4", "KDP_c_midH"]
SALTS = ["SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4"]
PHON = ["KDP_a_Fdd2", "KDP_b_ice", "SA_NO3", "SA_H2PO4", "SA_ClO4", "KDP_c_midH"]
AR = "/root/sulfa-nlo-archive/"
HA_EV = 27.211386
CAND = "analysis/s2_20261203/inputs/candidate_rows.csv"
TABLE = "paper/tables/TableS2_settings.md"


class Ctx:
    def __init__(self, root, arch):
        self.root, self.arch = root, arch
        self.cache = {}
        self.res = []          # (id, ok, detail)
        self.missing = set()

    def p(self, path):
        if path.startswith(AR):
            return os.path.join(self.arch, path[len(AR):])
        if path.startswith("A:"):
            return os.path.join(self.arch, path[2:])
        return os.path.join(self.root, path)

    def exists(self, path):
        return os.path.exists(self.p(path))

    def raw(self, path):
        if path not in self.cache:
            fp = self.p(path)
            if not os.path.exists(fp):
                self.missing.add(path)
                return b""
            self.cache[path] = open(fp, "rb").read()
        return self.cache[path]

    def text(self, path):
        return self.raw(path).decode("utf-8", "replace")

    def md5(self, path):
        return hashlib.md5(self.raw(path)).hexdigest()

    def ok(self, cid, cond, detail=""):
        self.res.append((cid, bool(cond), detail))
        return bool(cond)


# ------------------------------------------------------------------ parsers (own implementations)
def strip_f90_comments(t):
    return "\n".join(l.split("!")[0] for l in t.splitlines())


def nml(t, key):
    """QE/optic Fortran namelist scalar (first occurrence), as written (quotes removed)."""
    t = strip_f90_comments(t)
    m = re.search(r"(?im)^[ \t]*" + re.escape(key) + r"[ \t]*=[ \t]*([^,\n]+)", t)
    if not m:
        return None
    return m.group(1).strip().strip("'\"")


def qe_kpts(t):
    lines = t.splitlines()
    for i, l in enumerate(lines):
        m = re.match(r"\s*K_POINTS\s*[({]?\s*(\w+)", l, re.I)
        if m:
            kind = m.group(1).lower()
            if kind == "gamma":
                return "gamma", None
            rest = [x for x in lines[i + 1:] if x.strip()]
            return kind, rest
    return None, None


def qe_out_all(t, pat):
    return re.findall(pat, t)


def abi_tokens(t):
    out = []
    for l in t.splitlines():
        l = l.split("#")[0].split("!")[0]
        out.append(l)
    return "\n".join(out)


def abi(t, key, n=1):
    """ABINIT input variable at line start; return the first n whitespace tokens."""
    tt = abi_tokens(t)
    m = re.search(r"(?m)^[ \t]*" + re.escape(key) + r"[ \t]+([^\n]+)", tt)
    if not m:
        return None
    toks = m.group(1).split()
    return toks[:n] if n > 1 else toks[0]


def abo_pre(t):
    """the 'echo values of preprocessed input variables' block of an abo file."""
    i = t.find("-outvars: echo values of preprocessed input variables")
    j = t.find("-outvars: echo values of variables after computation")
    return t[i:j] if i >= 0 else ""


def abo(t, key, n=1):
    blk = abo_pre(t)
    m = re.search(r"(?m)^\s+" + re.escape(key) + r"\s+([^\n]+)", blk)
    if not m:
        return None
    toks = m.group(1).split()
    return toks[:n] if n > 1 else toks[0]


def abo_version(t):
    m = re.search(r"\.Version (\S+) of ABINIT", t)
    return m.group(1) if m else None


def split_src(s):
    """split source_file at '; ' outside parentheses -> [(path, md5prefix, archived_path_or_None, rawentry)]"""
    parts, depth, cur = [], 0, ""
    i = 0
    while i < len(s):
        c = s[i]
        if c == "(":
            depth += 1
        elif c == ")":
            depth -= 1
        if depth == 0 and s.startswith("; ", i):
            parts.append(cur)
            cur = ""
            i += 2
            continue
        cur += c
        i += 1
    if cur:
        parts.append(cur)
    out = []
    for e in parts:
        m = re.match(r"(\S+) \(md5 ([0-9a-f]{8})(?:; (.*))?\)$", e.strip())
        if not m:
            out.append((None, None, None, e))
            continue
        ann = m.group(3) or ""
        arc = ann[len("= archived run input "):].strip() if ann.startswith("= archived run input ") else None
        out.append((m.group(1), m.group(2), arc, e))
    return out


def mesh3(toks):
    return "x".join(str(int(x)) for x in toks[:3])


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--archive", required=True)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    C = Ctx(a.root, a.archive)

    # ---------------- format
    rawc = C.raw(CAND)
    C.ok("fmt.ascii", all(b < 128 for b in rawc))
    ncr, nlf = rawc.count(b"\r\n"), rawc.count(b"\n")
    C.ok("fmt.crlf", ncr == nlf and rawc.endswith(b"\r\n"), "%d CRLF / %d LF" % (ncr, nlf))
    rows = list(csv.reader(io.StringIO(rawc.decode("ascii"), newline="")))
    sraw = C.raw("results/summary.csv")
    slines = sraw.split(b"\n")
    if slines and slines[-1] == b"":
        slines = slines[:-1]
    C.ok("summary.lines", len(slines) == 1099, str(len(slines)))
    first = b"\n".join(slines[:1099]) + b"\n"
    C.ok("summary.md5_1099", hashlib.md5(first).hexdigest() == "e9da6ff2addd8b5ff142fc9621ddac94",
         hashlib.md5(first).hexdigest())
    S = []          # S[n] = record of physical line n (1-based)
    S.append(None)
    for bl in slines:
        S.append(next(csv.reader([bl.decode("utf-8").rstrip("\r")])))
    C.ok("fmt.header", rows[0] == S[1], str(rows[0]))
    body = rows[1:]
    C.ok("fmt.nrows", len(body) == 157, str(len(body)))
    C.ok("fmt.nfields", all(len(r) == 9 for r in body))
    C.ok("fmt.date", all(r[6] == "2026-12-03" for r in body))
    C.ok("fmt.commit", all(r[7] == "PENDING_COMMIT" for r in body))
    C.ok("fmt.no_newline_in_fields", all("\n" not in f and "\r" not in f for r in body for f in r))
    keys = [(r[0], r[1]) for r in body]
    C.ok("fmt.unique", len(set(keys)) == len(keys))
    skeys = {(S[n][0], S[n][1]) for n in range(2, len(S))}
    clash = [k for k in keys if k in skeys]
    C.ok("fmt.not_in_summary", not clash, str(clash))
    C.ok("fmt.no_vcrelax", not any("vc-relax" in f.lower() or "vc_relax" in f.lower() for r in body for f in r))
    C.ok("fmt.systems", all(r[0] in SYS + ["all"] for r in body))
    C.ok("fmt.prefix", all(r[1].startswith("input_") for r in body))
    R = {(r[0], r[1]): r for r in body}

    # ---------------- source_file md5 and archived-copy equality (every entry of every row)
    nsrc = 0
    for r in body:
        for path, m8, arc, e in split_src(r[5]):
            cid = f"src[{r[0]}|{r[1]}] {path}"
            if path is None:
                C.ok(cid, False, "unparsed entry: " + e[:120])
                continue
            try:
                h = C.md5(path)
            except FileNotFoundError:
                C.ok(cid, False, "missing")
                continue
            nsrc += 1
            C.ok(cid + " md5", h.startswith(m8), f"{h[:8]} vs {m8}")
            if arc:
                try:
                    C.ok(cid + " = archive copy", C.md5(arc) == h, arc)
                except FileNotFoundError:
                    C.ok(cid + " = archive copy", False, "missing " + arc)

    def val(sysid, q):
        return R[(sysid, q)][2]

    def src_paths(sysid, q):
        return [x[0] for x in split_src(R[(sysid, q)][5])]

    def arc_of(sysid, q, repo_path):
        for pth, _, arc, _ in split_src(R[(sysid, q)][5]):
            if pth == repo_path:
                return arc
        return None

    # ---------------- run-of-record identification for the QE stages: archived run folder whose output equals the
    # repo results output that the band-edge / geometry rows cite
    relax_dir, elec_dir, bands_dir = {}, {}, {}
    cands = ["r1_final/runs", "v1_final/runs", "v1_runs", "r3_final/runs"]
    for s in SYS:
        ro = C.md5(f"results/stage1/{s}/relax_fixedcell.out")
        for c in cands:
            ap_ = f"{AR}{c}/{s}/01_qe_relax/relax_fixedcell.out"
            if C.exists(ap_) and C.md5(ap_) == ro:
                relax_dir[s] = f"{AR}{c}/{s}/01_qe_relax"
                break
        C.ok(f"rec.relax[{s}]", s in relax_dir, relax_dir.get(s, "no archived relax output equals the repo copy"))
        for stg, dct in (("scf", elec_dir), ("bands", bands_dir)):
            ro = C.md5(f"results/stage2/{s}/{stg}.out")
            for c in cands:
                ap_ = f"{AR}{c}/{s}/02_qe_electronic/{stg}.out"
                if C.exists(ap_) and C.md5(ap_) == ro:
                    dct[s] = f"{AR}{c}/{s}/02_qe_electronic"
                    break
            C.ok(f"rec.{stg}[{s}]", s in dct, dct.get(s, "none"))
        for stg in ("nscf_dos", "nscf_kopt"):
            if s in elec_dir:
                ap_ = f"{elec_dir[s]}/{stg}.out"
                C.ok(f"rec.{stg}[{s}]", C.exists(ap_) and C.md5(ap_) == C.md5(f"results/stage2/{s}/{stg}.out"), ap_)

    def qe_inputs(s):
        L = [(f"systems/{s}/01_qe_relax/relax_fixedcell.in", relax_dir.get(s, "?") + "/relax_fixedcell.in")]
        for stg in ("scf", "nscf_dos", "nscf_kopt"):
            L.append((f"systems/{s}/02_qe_electronic/{stg}.in", elec_dir.get(s, "?") + f"/{stg}.in"))
        L.append((f"systems/{s}/02_qe_electronic/bands.in", bands_dir.get(s, "?") + "/bands.in"))
        if s in PHON:
            L.append((f"systems/{s}/04_phonons/scf_ph.in", None))
        return L

    # repo input = archived input of the run of record
    for s in SYS:
        for rp, apth in qe_inputs(s):
            if apth:
                try:
                    C.ok(f"rec.copy {rp}", C.md5(rp) == C.md5(apth), apth)
                except FileNotFoundError as ex:
                    C.ok(f"rec.copy {rp}", False, "missing " + str(ex))

    # ---------------- (a)/(b) QE PBE
    for q, key, echo in (("input_qe_pbe_ecutwfc", "ecutwfc", r"kinetic-energy cutoff\s*=\s*([\d.]+)\s*Ry"),
                         ("input_qe_pbe_ecutrho", "ecutrho", r"charge density cutoff\s*=\s*([\d.]+)\s*Ry")):
        v = val("all", q)
        n = 0
        for s in SYS:
            for rp, _ in qe_inputs(s):
                n += 1
                C.ok(f"val[all|{q}] {rp}", nml(C.text(rp), key) == v, str(nml(C.text(rp), key)))
            outs = [f"results/stage1/{s}/relax_fixedcell.out"] + [f"results/stage2/{s}/{x}.out" for x in
                                                                    ("scf", "nscf_dos", "nscf_kopt", "bands")]
            for o in outs:
                e = set(qe_out_all(C.text(o), echo))
                C.ok(f"echo[all|{q}] {o}", e and all(float(x) == float(v) for x in e), str(e))
        C.ok(f"count[all|{q}]", n == 46, str(n))
    v = val("all", "input_qe_relax_forc_conv_thr")
    for s in SYS:
        t = C.text(f"systems/{s}/01_qe_relax/relax_fixedcell.in")
        C.ok(f"val[all|forc] {s}", nml(t, "forc_conv_thr") == v, str(nml(t, "forc_conv_thr")))
        C.ok(f"meth[relax fixed cell] {s}", nml(t, "calculation") == "relax" and "CELL_DYNAMICS" not in t.upper()
             and "&CELL" not in t.upper(), nml(t, "calculation"))
        C.ok(f"meth[D3BJ] {s}", nml(t, "vdw_corr") == "dft-d3" and nml(t, "dftd3_version") == "4"
             and nml(t, "dftd3_threebody") == ".false.", "")
        C.ok(f"meth[occupations fixed] {s}", nml(t, "occupations") == "fixed", str(nml(t, "occupations")))
        C.ok(f"meth[QE 7.5] {s}", "Program PWSCF v.7.5" in C.text(f"results/stage1/{s}/relax_fixedcell.out"))

    nk_out = lambda o: set(int(x) for x in qe_out_all(C.text(o), r"number of k points=\s*(\d+)"))
    for s in SYS:
        # scf mesh
        q = "input_qe_scf_kmesh"
        v = val(s, q)
        fl = [f"systems/{s}/01_qe_relax/relax_fixedcell.in", f"systems/{s}/02_qe_electronic/scf.in"]
        if s in PHON:
            fl.append(f"systems/{s}/04_phonons/scf_ph.in")
        for f in fl:
            kind, rest = qe_kpts(C.text(f))
            toks = rest[0].split()
            C.ok(f"val[{s}|{q}] {f}", kind == "automatic" and mesh3(toks) == v and toks[3:6] == ["0", "0", "0"],
                 f"{kind} {toks}")
        n1, n2 = nk_out(f"results/stage1/{s}/relax_fixedcell.out"), nk_out(f"results/stage2/{s}/scf.out")
        note = R[(s, q)][8]
        C.ok(f"note[{s}|{q}] irreducible k", len(n1) == 1 and n1 == n2 and f"{list(n1)[0]} irreducible k" in note,
             f"relax {n1} scf {n2}")
        C.ok(f"note[{s}|{q}] scf_ph listed iff phonons", ("scf_ph.in" in R[(s, q)][5]) == (s in PHON))
        # dos mesh
        q = "input_qe_nscf_dos_kmesh"
        t = C.text(f"systems/{s}/02_qe_electronic/nscf_dos.in")
        kind, rest = qe_kpts(t)
        C.ok(f"val[{s}|{q}]", kind == "automatic" and mesh3(rest[0].split()) == val(s, q)
             and rest[0].split()[3:6] == ["0", "0", "0"], rest[0])
        C.ok(f"meth[{s}] dos tetrahedra", nml(t, "occupations") == "tetrahedra", str(nml(t, "occupations")))
        nd = nk_out(f"results/stage2/{s}/nscf_dos.out")
        C.ok(f"note[{s}|{q}] k count", len(nd) == 1 and f"{list(nd)[0]} irreducible k" in R[(s, q)][8], str(nd))
        # kopt mesh
        q = "input_qe_nscf_kopt_kmesh"
        kind, rest = qe_kpts(C.text(f"systems/{s}/02_qe_electronic/nscf_kopt.in"))
        C.ok(f"val[{s}|{q}]", kind == "automatic" and mesh3(rest[0].split()) == val(s, q), rest[0])
        nko = nk_out(f"results/stage2/{s}/nscf_kopt.out")
        C.ok(f"note[{s}|{q}] k count", len(nko) == 1 and f"{list(nko)[0]} irreducible k" in R[(s, q)][8], str(nko))
        # bands path
        q = "input_qe_bands_nkpt"
        kind, rest = qe_kpts(C.text(f"systems/{s}/02_qe_electronic/bands.in"))
        nv = int(rest[0].split()[0])
        w = [int(float(rest[1 + i].split()[3])) for i in range(nv)]
        npath = sum(w[:-1]) + 1
        nb = nk_out(f"results/stage2/{s}/bands.out")
        C.ok(f"val[{s}|{q}]", kind == "crystal_b" and str(npath) == val(s, q) and nb == {npath},
             f"path {npath} out {nb} row {val(s, q)}")
        C.ok(f"note[{s}|{q}] vertices", f"{nv} vertices" in R[(s, q)][8], str(nv))
    for q, key in (("input_qe_projwfc_degauss", "degauss"), ("input_qe_projwfc_DeltaE", "DeltaE")):
        for s in SYS:
            rp = f"systems/{s}/02_qe_electronic/projwfc.in"
            C.ok(f"val[all|{q}] {s}", nml(C.text(rp), key) == val("all", q), str(nml(C.text(rp), key)))
            if s in elec_dir:
                ap_ = f"{elec_dir[s]}/projwfc.in"
                if C.exists(ap_):
                    C.ok(f"rec.copy {rp}", C.md5(ap_) == C.md5(rp), ap_)
                else:
                    C.ok(f"rec.copy {rp}", False, "no archived projwfc.in in " + elec_dir[s])

    # ---------------- (b) HSE06 NC
    for s in SYS:
        sj = json.loads(C.text(f"results/stage2/{s}/scissor_nc.json"))
        src = sj.get("sources", {})
        o = src.get("qe_hse_nc")
        C.ok(f"rec.hse[{s}] output cited by scissor_nc.json", o is not None and C.md5(o) == src.get("qe_hse_nc_md5"),
             str(o))
        t = C.text(o)
        reads = re.findall(r"Reading input from\s+(\S+)", t)
        ins = sorted(set(os.path.basename(x) for x in reads))
        C.ok(f"rec.hse[{s}] inputs read", ins and all(i.startswith("hse_nc_e90") for i in ins), str(ins))
        rowins = [p for p in src_paths(s, "input_qe_hse_nc_kmesh")]
        C.ok(f"rec.hse[{s}] row lists the inputs read", sorted(os.path.basename(p) for p in rowins) == ins,
             f"{rowins} vs {ins}")
        kinds = set()
        for ip in rowins:
            ti = C.text(ip)
            C.ok(f"val[all|hse ecutwfc] {ip}", nml(ti, "ecutwfc") == val("all", "input_qe_hse_nc_ecutwfc"))
            C.ok(f"val[all|hse ecutrho] {ip}", nml(ti, "ecutrho") == val("all", "input_qe_hse_nc_ecutrho"))
            C.ok(f"val[all|hse nqx] {ip}", "x".join(nml(ti, f"nqx{i}") for i in (1, 2, 3)) ==
                 val("all", "input_qe_hse_nc_nqx"))
            C.ok(f"meth[hse] {ip}", nml(ti, "input_dft") == "hse" and nml(ti, "exxdiv_treatment") ==
                 "gygi-baldereschi" and nml(ti, "ecutfock") is None)
            kind, rest = qe_kpts(ti)
            kinds.add("gamma" if kind == "gamma" else mesh3(rest[0].split()))
            if s == "KDP_a_Fdd2":
                C.ok(f"note[{s}] HSE nosym", nml(ti, "nosym") == ".true.", "nosym in input: " + str(nml(ti, "nosym")))
            else:
                C.ok(f"meth[{s}] HSE symmetry on", nml(ti, "nosym") in (None, ".false."), str(nml(ti, "nosym")))
        C.ok(f"val[{s}|input_qe_hse_nc_kmesh]", kinds == {val(s, "input_qe_hse_nc_kmesh")}, str(kinds))
        nk = set(qe_out_all(t, r"number of k points=\s*(\d+)"))
        C.ok(f"val[{s}|input_qe_hse_nc_nkpt]", nk == {val(s, "input_qe_hse_nc_nkpt")}, str(nk))
        C.ok(f"echo[{s}] hse cutoffs", set(qe_out_all(t, r"kinetic-energy cutoff\s*=\s*([\d.]+)")) == {"90.0000"} and
             set(qe_out_all(t, r"charge density cutoff\s*=\s*([\d.]+)")) == {"360.0000"})
        C.ok(f"val[all|ecutfock] {s}", set(qe_out_all(t, r"cutoff for Fock operator\s*=\s*([\d.]+)")) ==
             {"360.0000"} and float(val("all", "input_qe_hse_nc_ecutfock")) == 360.0)
        C.ok(f"val[all|exx_fraction] {s}", set(qe_out_all(t, r"EXX-fraction\s*=\s*([\d.]+)")) == {"0.25"})
        qm = set(re.findall(r"EXX: q-point mesh:\s+(\d+)\s+(\d+)\s+(\d+)", t))
        C.ok(f"echo[{s}] EXX q-point mesh 1 1 1", qm == {("1", "1", "1")}, str(qm))
        C.ok(f"meth[{s}] PWSCF v.7.5", "Program PWSCF v.7.5" in t)
        # scissor: optic Ha x 27.211386 vs Delta_HSE_NC row
        dn = [n for n in range(2, len(S)) if S[n][0] == s and S[n][1] == "Delta_HSE_NC"]
        C.ok(f"ref[{s}] one Delta_HSE_NC row", len(dn) == 1, str(dn))
        sc = float(val(s, "input_optic_scissor"))
        C.ok(f"x[{s}] scissor Ha = scissor_nc.json", abs(sc - sj["scissor_Ha"]) < 1e-12, f"{sc} {sj['scissor_Ha']}")
        C.ok(f"x[{s}] scissor eV vs Delta_HSE_NC row", abs(sc * HA_EV - float(S[dn[0]][2])) < 6e-5,
             f"{sc * HA_EV:.6f} vs {S[dn[0]][2]} (L{dn[0]})")
        C.ok(f"note[{s}] scissor row cites its Delta_HSE_NC line", f"L{dn[0]}" in R[(s, "input_optic_scissor")][8])

    # ---------------- (c) ABINIT optics chain; chain of record from the optic wfkfile + staging record
    ev = {"KDP_a_Fdd2": "piserver/ar1083/ref/KDP_a_Fdd2/MD5SUMS.archive",
          "KDP_b_ice": "piserver/ar1083/ref/KDP_b_ice/MD5SUMS.archive",
          "KDP_c_midH": "piserver/ar1083/ref/KDP_c_midH/MD5SUMS.archive",
          "SA_NO3": "skdt/s1/predelete_20261124/runs/ar1083/evk/SA_NO3/MD5SUMS.archive",
          "SA_H2PO4": "msi/ar1083/SA_H2PO4/production_ar1083/.archive_evk_md5",
          "SA_Cl": "msi/v4_reruns/SA_Cl/MANIFEST.md5", "SA_SO4": "msi/v4_reruns/SA_SO4/MANIFEST.md5"}
    optic_in = {}
    for s in SYS:
        optic_in[s] = src_paths(s, "input_optic_nband_sum")
    for s in SYS:
        # chain folder = folder of the NSCF output cited by the nscf_nkpt row
        nabo = src_paths(s, "input_abinit_nscf_nkpt")[0]
        cdir = os.path.dirname(nabo)
        nabi_repo = [p for p in src_paths(s, "input_abinit_nscf_nband") if p.endswith(".abi")][0]
        base = os.path.basename(nabi_repo)[:-4]
        wfk = nml(C.text(optic_in[s][0]), "wfkfile")
        prefix = abi(C.text(nabi_repo), "outdata_prefix").strip('"')
        C.ok(f"rec.chain[{s}] optic wfkfile = NSCF GSR name", wfk == prefix + "_GSR.nc", f"{wfk} vs {prefix}")
        gsr = f"{cdir}/{prefix}_GSR.nc"
        try:
            gm = C.md5(gsr)
        except FileNotFoundError:
            gm = None
        if s in ev:
            rec = C.text("A:" + ev[s])
            hit = [l for l in rec.splitlines() if l.split() and l.split()[0] == gm and l.split()[-1].endswith(wfk)]
            C.ok(f"rec.chain[{s}] GSR md5 in staging record", bool(hit), f"{gm} {ev[s]}")
            # (EVK md5s against the record: checked separately with md5sum on the Pi, files up to 6.7 GB)
        else:   # SA_ClO4: the D2-A2 run log records the WFK it read; GSR = A4 NSCF GSR
            meta = C.text("A:skdt/s4/runs/conv/nb22/SA_ClO4/03_abinit_optics_D2/03_abinit_optics/run_meta_a2.txt")
            C.ok(f"rec.chain[{s}] D2-A2 version 10.8.3 (run_meta_a2.txt)", "version 10.8.3" in meta)
            a2 = C.text("A:skdt/s4/runs/conv/nb22/SA_ClO4/03_abinit_optics_D2/03_abinit_optics/a2.abi")
            C.ok(f"rec.chain[{s}] a2.abi nband/ngkpt/ecut", abi(a2, "nband") == val(s, "input_abinit_nscf_nband") and
                 mesh3(abi(a2, "ngkpt", 3)) == val(s, "input_abinit_ngkpt") and abi(a2, "ecut") == "42",
                 f"{abi(a2, 'nband')} {abi(a2, 'ngkpt', 3)} {abi(a2, 'ecut')}")
            C.ok(f"rec.chain[{s}] a2 reads nscf_fullbzo_WFK", abi(a2, "getwfk_filepath").strip('"') == "nscf_fullbzo_WFK")
            C.ok(f"rec.chain[{s}] A4 GSR md5 = 'GSR' recorded in run_meta_a2.txt", gm is not None and
                 ("GSR " + gm) in meta, "GSR " + str(gm))
        # values
        nabo_t = C.text(nabo)
        nabi_t = C.text(nabi_repo)
        C.ok(f"meth[{s}] NSCF ABINIT 10.0.3", abo_version(nabo_t) == "10.0.3", abo_version(nabo_t))
        gs_repo = [p for p in src_paths(s, "input_abinit_ngkpt") if p.endswith("gs.abi")][0]
        gs_t = C.text(gs_repo)
        for f, t in ((gs_repo, gs_t), (nabi_repo, nabi_t)):
            C.ok(f"val[all|abinit ecut] {f}", abi(t, "ecut") == val("all", "input_abinit_optics_ecut"), abi(t, "ecut"))
            C.ok(f"val[{s}|ngkpt] {f}", mesh3(abi(t, "ngkpt", 3)) == val(s, "input_abinit_ngkpt") and
                 abi(t, "shiftk", 3) == ["0", "0", "0"] and abi(t, "nshiftk") == "1", str(abi(t, "ngkpt", 3)))
            C.ok(f"meth[{s}] ixc 11 {f}", abi(t, "ixc") == "11")
        C.ok(f"val[all|gs tolvrs] {s}", abi(gs_t, "tolvrs") == val("all", "input_abinit_gs_tolvrs"), abi(gs_t, "tolvrs"))
        C.ok(f"echo[{s}] nscf ecut", abo(nabo_t, "ecut") == "4.20000000E+01")
        kr = abo(nabo_t, "kptrlatt", 9)
        mk = [int(x) for x in val(s, "input_abinit_ngkpt").split("x")]
        C.ok(f"echo[{s}] kptrlatt = diag(ngkpt)", kr == [str(mk[0]), "0", "0", "0", str(mk[1]), "0", "0", "0",
                                                         str(mk[2])], str(kr))
        nk = abo(nabo_t, "nkpt")
        kopt = abi(nabi_t, "kptopt") or "1"
        C.ok(f"val[{s}|nscf_nkpt]", nk == val(s, "input_abinit_nscf_nkpt"), f"{nk} kptopt {kopt}")
        if kopt == "3":
            C.ok(f"x[{s}] full BZ count", int(nk) == mk[0] * mk[1] * mk[2])
            C.ok(f"note[{s}] says full BZ", "full BZ (kptopt 3)" in R[(s, "input_abinit_nscf_nkpt")][8])
        else:
            C.ok(f"note[{s}] says IBZ kptopt 1", "IBZ (kptopt 1)" in R[(s, "input_abinit_nscf_nkpt")][8], kopt)
        C.ok(f"val[{s}|nscf_nband]", abi(nabi_t, "nband") == val(s, "input_abinit_nscf_nband") and
             abo(nabo_t, "nband") == val(s, "input_abinit_nscf_nband"), abi(nabi_t, "nband"))
        nbdbuf = abi(nabi_t, "nbdbuf")
        C.ok(f"note[{s}|nscf_nband] nbdbuf", f"nbdbuf {nbdbuf}" in R[(s, "input_abinit_nscf_nband")][8] and
             f"= {int(val(s, 'input_abinit_nscf_nband')) - int(nbdbuf)} converged" in R[(s, "input_abinit_nscf_nband")][8])
        C.ok(f"x[{s}] nband_sum <= nband - nbdbuf", int(val(s, "input_optic_nband_sum")) <=
             int(val(s, "input_abinit_nscf_nband")) - int(nbdbuf))
        C.ok(f"x[{s}] kopt mesh = ngkpt", val(s, "input_qe_nscf_kopt_kmesh") == val(s, "input_abinit_ngkpt"))
        # archived copies of the chain inputs
        for rp, nmx in ((nabi_repo, base + ".abi"),):
            C.ok(f"rec.copy {rp}", C.md5(rp) == C.md5(f"{cdir}/{nmx}"), f"{cdir}/{nmx}")

    # ---------------- (d) optic
    nopt = 0
    for s in SYS:
        for f in optic_in[s]:
            pass
        allin = []
        for q in ("input_optic_broadening",):
            pass
    allopt = []
    for s in SYS:
        # all roots of the system: from the 'all' row's README? -> rebuild from the run folder lists
        allopt.append(optic_in[s][0])
    # the KDP_b and SA_ClO4 split roots
    kb = ["lin11", "lin12", "lin13", "lin22", "lin23", "lin33", "shg123", "shg213", "shg312"]
    ca = ["shg112_lin22", "shg123_lin11", "shg211_lin33", "shg213_lin12", "shg222_lin23", "shg233_lin13", "shg312",
          "shg323"]
    roots = {s: [optic_in[s][0]] for s in SYS}
    roots["KDP_b_ice"] = [f"results/stage3/KDP_b_ice/production_ar1083/optic_hse_{x}.in" for x in kb]
    roots["SA_ClO4"] = [f"results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_{x}.in" for x in ca]
    arch_opt = {"KDP_a_Fdd2": "piserver/ar1083/KDP_a_Fdd2/production_ar1083",
                "KDP_b_ice": "piserver/ar1083/KDP_b_ice/production_ar1083",
                "KDP_c_midH": "piserver/ar1083/KDP_c_midH/production_ar1083",
                "SA_NO3": "skdt/s1/ar1083/SA_NO3/production_ar1083",
                "SA_H2PO4": "msi/ar1083/SA_H2PO4/production_ar1083",
                "SA_ClO4": "skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024",
                "SA_Cl": "msi/v4_reruns/SA_Cl/run/optic_hse", "SA_SO4": "msi/v4_reruns/SA_SO4/run/optic_hse"}
    for s in SYS:
        for f in roots[s]:
            nopt += 1
            t = C.text(f)
            for q, key in (("input_optic_broadening", "broadening"), ("input_optic_domega", "domega"),
                           ("input_optic_maxomega", "maxomega")):
                C.ok(f"val[all|{q}] {f}", nml(t, key) == val("all", q), str(nml(t, key)))
            C.ok(f"val[{s}|nband_sum] {f}", nml(t, "nband_sum") == val(s, "input_optic_nband_sum"), nml(t, "nband_sum"))
            C.ok(f"val[{s}|scissor] {f}", nml(t, "scissor") == val(s, "input_optic_scissor"), nml(t, "scissor"))
            nnl = int(nml(t, "num_nonlin_comp") or 0)
            if nnl:
                C.ok(f"meth[{s}] do_antiresonant F {f}", (nml(t, "do_antiresonant") or "").upper() == ".FALSE."
                     and s not in ("SA_Cl", "SA_SO4"))
            elif s not in ("SA_Cl", "SA_SO4"):
                C.ok(f"meth[{s}] linear-only root of a split SHG run {f}", s == "KDP_b_ice" and "_lin" in f)
            ac = f"{AR}{arch_opt[s]}/{os.path.basename(f)}"
            C.ok(f"rec.copy {f}", C.exists(ac) and C.md5(ac) == C.md5(f), ac)
    C.ok("count[optic inputs]", nopt == 23, str(nopt))
    # frequency grid
    linopt = [p for p in src_paths("all", "input_optic_frequency_points")]
    C.ok("count[linopt files]", len(linopt) == 8, str(len(linopt)))
    dom = float(val("all", "input_optic_domega"))
    for f in linopt:
        t = C.text(f)
        # first data block: numeric lines after the first header until a blank/comment line
        data, started = [], False
        for l in t.splitlines():
            ls = l.strip()
            if re.match(r"^[-+]?\d", ls):
                data.append(float(ls.split()[0]))
                started = True
            elif started:
                break
        n = len(data)
        C.ok(f"val[all|frequency_points] {f}", str(n) == val("all", "input_optic_frequency_points") and
             abs(data[0] - dom * HA_EV) < 2e-5 * HA_EV and abs(data[-1] - n * dom * HA_EV) < 1e-4 and
             n * dom < float(val("all", "input_optic_maxomega")),
             f"n {n} first {data[0]:.6f} last {data[-1]:.6f} eV (domega {dom * HA_EV:.6f} eV)")

    # ---------------- (e) DFPT eps_inf
    for s in SYS:
        xabo = src_paths(s, "input_abinit_dfpt_eps_nkpt")[0]
        ddir = os.path.dirname(xabo)
        mk = val(s, "input_abinit_ngkpt")
        for leg in ("x", "y", "z"):
            rp = f"systems/{s}/05_abinit_dfpt_eps/efield_{leg}_hse.abi"
            t = C.text(rp)
            C.ok(f"val[all|dfpt ecut] {rp}", abi(t, "ecut") == val("all", "input_abinit_dfpt_eps_ecut"))
            C.ok(f"val[all|dfpt tolvrs] {rp}", abi(t, "tolvrs") == val("all", "input_abinit_dfpt_eps_tolvrs"),
                 abi(t, "tolvrs"))
            C.ok(f"val[{s}|dfpt nband] {rp}", abi(t, "nband") == val(s, "input_abinit_dfpt_eps_nband") and
                 abi(t, "nbdbuf") == "0")
            C.ok(f"val[{s}|dfpt_sciss] {rp}", abi(t, "dfpt_sciss") == val(s, "input_abinit_dfpt_eps_dfpt_sciss"),
                 abi(t, "dfpt_sciss"))
            C.ok(f"meth[{s}] kptopt 2 rfelfd 3 ngkpt {rp}", abi(t, "kptopt") == "2" and abi(t, "rfelfd") == "3" and
                 mesh3(abi(t, "ngkpt", 3)) == mk)
            ldir = ddir.replace("/lanes/dfpt_efield_x_hse/", f"/lanes/dfpt_efield_{leg}_hse/")
            ac = f"{ldir}/efield_{leg}_hse.abi"
            C.ok(f"rec.copy {rp}", C.exists(ac) and C.md5(ac) == C.md5(rp), ac)
            lo = C.text(f"{ldir}/efield_{leg}_hse.abo")
            C.ok(f"echo[{s}] leg {leg} nkpt/dfpt_sciss/version", abo(lo, "nkpt") == val(s, "input_abinit_dfpt_eps_nkpt")
                 and abs(float(abo(lo, "dfpt_sciss") or "nan") - float(val(s, "input_abinit_dfpt_eps_dfpt_sciss"))) < 1e-12
                 and abo_version(lo) == "10.0.3", f"{abo(lo, 'nkpt')} {abo(lo, 'dfpt_sciss')} {abo_version(lo)}")
        th = C.text(f"systems/{s}/05_abinit_dfpt_eps/nscf_half.abi")
        C.ok(f"val[{s}|dfpt nband] nscf_half", abi(th, "nband") == val(s, "input_abinit_dfpt_eps_nband"))
        xt = C.text(xabo)
        C.ok(f"val[{s}|dfpt nkpt]", abo(xt, "nkpt") == val(s, "input_abinit_dfpt_eps_nkpt"), abo(xt, "nkpt"))
        m1, m2, m3 = [int(x) for x in mk.split("x")]
        nfull = m1 * m2 * m3
        selfinv = (1 if m1 % 2 else 2) * (1 if m2 % 2 else 2) * (1 if m3 % 2 else 2)
        C.ok(f"x[{s}] dfpt nkpt = time-reversal half of the mesh", int(abo(xt, "nkpt")) == (nfull - selfinv) // 2 +
             selfinv)
        C.ok(f"echo[{s}] dfpt_sciss", abs(float(abo(xt, "dfpt_sciss")) - float(val(s, "input_abinit_dfpt_eps_dfpt_sciss")))
             < 1e-12)
        C.ok(f"x[{s}] dfpt_sciss = optic scissor", val(s, "input_abinit_dfpt_eps_dfpt_sciss") ==
             val(s, "input_optic_scissor"))
        C.ok(f"meth[{s}] dfpt 10.0.3", abo_version(xt) == "10.0.3", abo_version(xt))

    # ph.x
    for s in PHON:
        t = C.text(f"systems/{s}/04_phonons/ph_gamma.in")
        C.ok(f"val[all|tr2_ph] {s}", nml(t, "tr2_ph") == val("all", "input_qe_ph_tr2_ph") and nml(t, "epsil") == ".true.")
    for m in re.finditer(r"(/root/sulfa-nlo-archive/\S+/ph_collect\.in) \(md5 ([0-9a-f]{8})\)", R[("all", "input_qe_ph_tr2_ph")][8]):
        t = C.text(m.group(1))
        C.ok(f"val[all|tr2_ph] {m.group(1)}", C.md5(m.group(1)).startswith(m.group(2)) and
             nml(t, "tr2_ph") == val("all", "input_qe_ph_tr2_ph"), nml(t, "tr2_ph"))

    # ---------------- (f) Q3
    q3 = {"KDP_a_Fdd2": dict(dabi="validation/lf_chi2_pilot/inputs_step1/step1_k6.abi",
                             dabo=AR + "lf_step1_KDPa_20261124/runs/main/dfpt/step1_k6.abo",
                             nscf="validation/lf_chi2_pilot/inputs_step1/ipa_nscf_ibz.abi",
                             opt="validation/lf_chi2_pilot/inputs_step1/optic_ipa_nbs440.in"),
          "SA_NO3": dict(dabi="validation/lf_chi2_pilot/inputs_q3_SA_NO3/q3_k554.abi",
                         dabo=AR + "skdt3/s6/q3_SA_NO3/runs/dfpt/main/dfpt/q3_k554.abo",
                         nscf="validation/lf_chi2_pilot/inputs_q3_SA_NO3/ipa/SA_NO3/03_abinit_optics/nscf_ibz.abi",
                         opt="validation/lf_chi2_pilot/inputs_q3_SA_NO3/ipa/SA_NO3/03_abinit_optics/optic_ipa_nbs924_g1e-10.in")}
    for s, d in q3.items():
        ti, to = C.text(d["dabi"]), C.text(d["dabo"])
        C.ok(f"val[{s}|q3 ngkpt]", mesh3(abi(ti, "ngkpt", 3)) == val(s, "input_abinit_q3_ngkpt") and
             mesh3(abi(C.text(d["nscf"]), "ngkpt", 3)) == val(s, "input_abinit_q3_ngkpt"))
        nks = set(re.findall(r"(?m)^\s+nkpt([2-8])\s+(\d+)", abo_pre(to)))
        C.ok(f"val[{s}|q3 nkpt_halfbz]", {x[1] for x in nks} == {val(s, "input_abinit_q3_nkpt_halfbz")} and
             len(nks) == 7, str(sorted(nks)))
        nb_in = abi(ti, "nband")
        nbs = set(re.findall(r"(?m)^\s+nband(\d*)\s+(\d+)", abo_pre(to)))
        C.ok(f"val[{s}|q3 nband]", nb_in == val(s, "input_abinit_q3_nband") and {x[1] for x in nbs} ==
             {val(s, "input_abinit_q3_nband")}, f"{nb_in} {nbs}")
        C.ok(f"val[{s}|q3 ngfft]", "x".join(abi(ti, "ngfft", 3)) == val(s, "input_abinit_q3_ngfft") and
             abo(to, "ngfft", 3) == val(s, "input_abinit_q3_ngfft").split("x"), str(abo(to, "ngfft", 3)))
        C.ok(f"val[{s}|q3 ecut]", abi(ti, "ecut") == val(s, "input_abinit_q3_ecut"))
        C.ok(f"val[{s}|q3 ixc]", abi(ti, "ixc") == val(s, "input_abinit_q3_ixc") and abo(to, "ixc") ==
             val(s, "input_abinit_q3_ixc") and abi(C.text(d["nscf"]), "ixc") == val(s, "input_abinit_q3_ixc"))
        C.ok(f"val[{s}|q3 ipa nband]", abi(C.text(d["nscf"]), "nband") == val(s, "input_abinit_q3_ipa_nscf_nband"))
        to_ = C.text(d["opt"])
        C.ok(f"val[{s}|q3 ipa nband_sum]", nml(to_, "nband_sum") == val(s, "input_optic_q3_ipa_nband_sum"))
        C.ok(f"val[{s}|q3 ipa scissor]", nml(to_, "scissor") == val(s, "input_optic_q3_ipa_scissor"), nml(to_, "scissor"))
        C.ok(f"meth[{s}] q3 abinit 10.0.3", abo_version(to) == "10.0.3", abo_version(to))
        C.ok(f"meth[{s}] q3 no dfpt_sciss", abi(ti, "dfpt_sciss") is None)

    # ---------------- (g) PySCF
    pys = {"SA_NO3": "P1", "SA_H2PO4": "P6", "SA_ClO4": "P6", "SA_Cl": "P6", "SA_SO4": "P6"}
    for s, pp in pys.items():
        rj = json.loads(C.text(f"{AR}msi/runs/pyscf_prod_20261126/runs/{s}/{pp}/results.json"))
        ar_ = rj["meta"]["args"]
        C.ok(f"val[all|grid] {s}", str(ar_["grid_level"]) == val("all", "input_pyscf_alpha_grid_level"))
        C.ok(f"val[all|conv_tol] {s}", repr(ar_["conv_tol"]) == val("all", "input_pyscf_alpha_conv_tol"),
             repr(ar_["conv_tol"]))
        C.ok(f"val[all|cphf_tol] {s}", repr(ar_["cphf_tol"]) == val("all", "input_pyscf_alpha_cphf_tol"))
        C.ok(f"meth[{s}] camb3lyp/aug-cc-pvdz/pc/no pcm", ar_["xc"] == "camb3lyp" and ar_["basis"] == "aug-cc-pvdz"
             and ar_["embed"] == "pc" and float(ar_["pcm_eps"]) == 0.0 and rj["scf0"].get("auxbasis") ==
             "aug-cc-pvdz-jkfit" and rj["meta"]["versions"]["pyscf"] == "2.14.0")
        cl = [p for p in src_paths(s, "input_pyscf_alpha_embedding_radius") if "clusters" in p][0]
        cj = json.loads(C.text(cl))
        C.ok(f"val[{s}|rc]", repr(float(cj["mm"]["rc_A"])) == val(s, "input_pyscf_alpha_embedding_radius") and
             C.md5(cl) == rj["meta"]["cluster"]["md5"], f"{cj['mm']['rc_A']}")
        C.ok(f"meth[{s}] uniform field set", "uniform_field" in ar_, str(ar_.get("uniform_field"))[:60])
        # cited result rows are these runs
        for n in range(2, len(S)):
            if S[n][0] == s and S[n][1] in ("alpha_iso_cation_PySCF", "alpha_cation_PySCF_xx_yy_zz_xy_xz_yz"):
                C.ok(f"ref[{s}] L{n} cites {pp}", f"/runs/{s}/{pp}/results.json" in S[n][5] and
                     f"L{n}" in R[(s, "input_pyscf_alpha_embedding_radius")][8], S[n][5][:90])

    # ---------------- L-references: exist, right system, not superseded
    for r in body:
        refs = re.findall(r"(?:(\b[A-Za-z0-9_]+) )?\bL(\d{1,4})\b", r[8])
        for sysn, n in refs:
            n = int(n)
            ok = 2 <= n < len(S)
            if ok:
                exp = r[0] if r[0] != "all" else (sysn if sysn in SYS else None)
                if exp is not None:
                    ok = S[n][0] == exp
                txt = (S[n][1] + " " + S[n][8]).upper()
                ok = ok and "SUPERSEDED" not in S[n][8].upper()[:40] and not S[n][8].upper().startswith("INTERIM")
            C.ok(f"ref[{r[0]}|{r[1]}] L{n}", ok, f"{S[n][0]} {S[n][1]}" if 2 <= n < len(S) else "no such line")

    # ---------------- Table S2: every cell = the row value; every row in the table
    tb = C.text(TABLE)
    cells = 0
    seen = set()
    hdr = None
    for l in tb.splitlines():
        if l.startswith("| quantity |"):
            hdr = [x.strip() for x in l.strip("|").split("|")]
            continue
        m = re.match(r"\| `(input_\w+)` \|", l)
        if m and hdr:
            f = [x.strip() for x in l.strip().strip("|").split("|")]
            q = m.group(1)
            for col, cell in zip(hdr[2:], f[2:]):
                if cell in ("", "-"):
                    C.ok(f"table empty {col}|{q}", (col, q) not in R, cell)
                    continue
                cells += 1
                seen.add((col, q))
                C.ok(f"table {col}|{q}", (col, q) in R and cell == f"`{R[(col, q)][2]}`", cell)
            C.ok(f"table unit {q}", any(f[1] == R[k][3] for k in R if k[1] == q), f[1])
    C.ok("table covers all rows", seen == set(R), str(set(R) - seen))

    nfail = sum(1 for x in C.res if not x[1])
    print(f"checks {len(C.res)}, failed {nfail}, source entries {nsrc}, missing files {len(C.missing)}")
    for cid, ok, d in C.res:
        if not ok:
            print("FAIL", cid, "|", d)
    for m in sorted(C.missing):
        print("MISSING", m)
    if a.out:
        json.dump({"checks": len(C.res), "failed": nfail, "missing": sorted(C.missing),
                   "results": [{"id": c, "ok": o, "detail": d} for c, o, d in C.res]}, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
