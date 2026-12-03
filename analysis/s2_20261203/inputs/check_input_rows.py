#!/usr/bin/env python3
"""Independent check of analysis/s2_20261203/inputs/candidate_rows.csv (S2 track 'inputs').

Written separately from make_input_rows.py and shares no code with it. It starts from the CSV alone:
  1. format: header = results/summary.csv line 1, CRLF records, ASCII, date 2026-12-03, one git_commit value
     (PENDING_COMMIT or a hash), (system, quantity) unique and absent from the first 1099 lines of summary.csv
     (whose md5 is pinned), quantity starts 'input_';
  2. provenance: every 'path (md5 xxxxxxxx; ...)' entry of source_file is opened (archive paths mapped to --archive),
     its md5 must start with the printed 8 characters; an entry '= archived run input P' must have the same md5 as P;
  3. value: re-read from the cited files with this script's own tokenizers (Fortran namelists, ABINIT free format,
     QE/ABINIT output echoes, optic namelists, JSON) and compared as strings; an 'all' row must hold in every cited file;
  4. references: every 'L<n>' in the note exists in summary.csv and, for a per-system row, belongs to that system;
  5. cross-checks against the level_of_theory text of the result rows written weeks earlier (k mesh, nband_sum,
     nband, nkpt, dfpt_sciss, Q3 and PySCF settings), and scissor (Ha) x 27.211386 = Delta_HSE_NC row (eV) to 6e-5 eV;
  6. the fixes after VERIFY.md: etot_conv_thr = 1e-6 Ry x nat and its BFGS criteria echo; the EXX q mesh (q = 0
     only, (k+q) count = k count) and the nosym wording against the HSE inputs/outputs; route names and the NSCF-IBZ
     step; the SA_ClO4 D2-A2 version (10.8.3); the PySCF Ewald field; one pseudopotential wording;
  7. paper/tables/TableS2_settings.md: every cell = the row value, every row shown.
Writes check_result.json in this folder (every check with PASS/FAIL); exit 1 on any FAIL.

Usage: python3 -I check_input_rows.py [--root R] [--archive A]
"""
import argparse
import csv
import hashlib
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SUMMARY_LINES, SUMMARY_MD5 = 1099, "e9da6ff2addd8b5ff142fc9621ddac94"
ARCH = "/root/sulfa-nlo-archive/"
HA_EV = 27.211386


class Checker:
    def __init__(self):
        self.items, self.nfail = [], 0

    def ok(self, cond, what):
        self.items.append({"check": what, "result": "PASS" if cond else "FAIL"})
        if not cond:
            self.nfail += 1
            print("FAIL:", what)
        return cond


def md5(path):
    with open(path, "rb") as f:
        return hashlib.md5(f.read()).hexdigest()


def resolve(p, root, archive):
    if p.startswith(ARCH):
        return os.path.join(archive, p[len(ARCH):])
    return os.path.join(root, p)


def split_sources(field):
    """'a (md5 x; o); b (md5 y)' -> [(path, md5_8, origin)] with parentheses balanced."""
    out, depth, cur = [], 0, ""
    for ch in field:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if ch == ";" and depth == 0:
            out.append(cur.strip())
            cur = ""
        else:
            cur += ch
    if cur.strip():
        out.append(cur.strip())
    res = []
    for e in out:
        i = e.index(" (")
        path, inner = e[:i], e[i + 2:-1]
        parts = [x.strip() for x in inner.split(";", 1)]
        m = parts[0]
        if not m.startswith("md5 "):
            raise ValueError(e)
        res.append((path, m[4:], parts[1] if len(parts) > 1 else ""))
    return res


# ---- own tokenizers ----
def namelist_value(text, name):
    """Fortran namelist (QE, optic): split statements on commas/newlines, take name = value."""
    found = []
    for line in text.splitlines():
        line = line.split("!")[0]
        for stmt in line.split(","):
            if "=" in stmt:
                k, v = stmt.split("=", 1)
                if k.strip().lower() == name.lower():
                    found.append(v.strip().strip("'").strip('"'))
    return found


def qe_kblock(text):
    lines = [ln.strip() for ln in text.splitlines()]
    for i, ln in enumerate(lines):
        if ln.upper().startswith("K_POINTS"):
            opt = ln[8:].strip().strip("{}()").strip().lower()
            if opt == "gamma":
                return opt, []
            return opt, lines[i + 1].split()
    return None, None


def abinit_tokens(text, name):
    """ABINIT free format: strip comments, then look for the token 'name' followed by its values on that line."""
    hits = []
    for line in text.splitlines():
        line = line.split("#")[0].split("!")[0]
        toks = line.split()
        if toks and toks[0] == name:
            hits.append(toks[1:])
    return hits


def out_echo(text, name):
    """QE/ABINIT output: tokens after 'name' on the first line whose first token is name."""
    for line in text.splitlines():
        toks = line.split()
        if toks and toks[0] == name:
            return toks[1:]
    return None


def qe_printed(text, label):
    """'label = value unit' lines of a QE output (all occurrences)."""
    vals = []
    for line in text.splitlines():
        if label in line and "=" in line:
            vals.append(line.split("=", 1)[1].split()[0])
    return vals


def linopt_count(text):
    blocks, cur = [], []
    for line in text.splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            if cur:
                blocks.append(cur)
                cur = []
            continue
        cur.append(s)
    if cur:
        blocks.append(cur)
    return len(blocks[0])


def num_equal(a, b):
    try:
        return abs(float(a.replace("d", "e").replace("D", "e")) - float(b.replace("d", "e").replace("D", "e"))) <= \
            1e-12 * max(1.0, abs(float(b.replace("d", "e").replace("D", "e"))))
    except ValueError:
        return a == b


def extract(q, path, text):
    """Value of setting q in file path, as a string (independent re-implementation)."""
    base = os.path.basename(path)
    if q in ("input_qe_pbe_ecutwfc", "input_qe_hse_nc_ecutwfc"):
        return namelist_value(text, "ecutwfc")[0]
    if q in ("input_qe_pbe_ecutrho", "input_qe_hse_nc_ecutrho"):
        return namelist_value(text, "ecutrho")[0]
    if q == "input_qe_relax_forc_conv_thr":
        return namelist_value(text, "forc_conv_thr")[0]
    if q == "input_qe_relax_etot_conv_thr":
        if base.endswith(".out"):
            return None      # the output's criteria echo is checked separately
        return namelist_value(text, "etot_conv_thr")[0]
    if q == "input_qe_relax_etot_conv_thr_per_atom":
        if base == "make_inputs.py":
            m = re.search(r"\betot\s*=\s*([0-9.eE+-]+)\s*\*\s*nat\s*/\s*([0-9.]+)", text)
            return "%.1e" % (float(m.group(1)) / float(m.group(2))) if m else "no formula"
        e = float(namelist_value(text, "etot_conv_thr")[0].replace("d", "e").replace("D", "e"))
        return "%.1e" % (e / int(namelist_value(text, "nat")[0]))
    if q in ("input_qe_scf_kmesh", "input_qe_nscf_dos_kmesh", "input_qe_nscf_kopt_kmesh", "input_qe_hse_nc_kmesh"):
        opt, toks = qe_kblock(text)
        return "gamma" if opt == "gamma" else "x".join(toks[:3])
    if q in ("input_qe_bands_nkpt", "input_qe_hse_nc_nkpt"):
        if base.endswith(".in"):
            return None
        vals = [ln.split("=")[1].strip() for ln in text.splitlines() if "number of k points=" in ln]
        return vals[0] if len(set(vals)) == 1 else "inconsistent"
    if q == "input_qe_projwfc_degauss":
        return namelist_value(text, "degauss")[0]
    if q == "input_qe_projwfc_DeltaE":
        return namelist_value(text, "DeltaE")[0]
    if q == "input_qe_hse_nc_ecutfock":
        v = sorted(set(qe_printed(text, "cutoff for Fock operator")))
        return "%g" % float(v[0]) if len(v) == 1 else "inconsistent"
    if q == "input_qe_hse_nc_exx_fraction":
        v = sorted(set(qe_printed(text, "EXX-fraction")))
        return v[0] if len(v) == 1 else "inconsistent"
    if q == "input_qe_hse_nc_nqx":
        return "x".join(namelist_value(text, f"nqx{i}")[0] for i in (1, 2, 3))
    if q in ("input_abinit_optics_ecut", "input_abinit_dfpt_eps_ecut", "input_abinit_q3_ecut"):
        return abinit_tokens(text, "ecut")[0][0]
    if q == "input_abinit_gs_tolvrs":
        return abinit_tokens(text, "tolvrs")[0][0]
    if q == "input_abinit_dfpt_eps_tolvrs":
        return abinit_tokens(text, "tolvrs")[0][0]
    if q in ("input_abinit_ngkpt", "input_abinit_q3_ngkpt"):
        return "x".join(abinit_tokens(text, "ngkpt")[0])
    if q in ("input_abinit_nscf_nkpt", "input_abinit_dfpt_eps_nkpt"):
        if not base.endswith(".abo"):
            return None
        return out_echo(text, "nkpt")[0]
    if q == "input_abinit_q3_nkpt_halfbz":
        return out_echo(text, "nkpt2")[0]
    if q in ("input_abinit_nscf_nband", "input_abinit_dfpt_eps_nband", "input_abinit_q3_nband",
             "input_abinit_q3_ipa_nscf_nband"):
        if base.endswith(".abo"):
            e = out_echo(text, "nband") or out_echo(text, "nband1")
            return e[0]
        return abinit_tokens(text, "nband")[0][0]
    if q == "input_abinit_dfpt_eps_dfpt_sciss":
        if base.endswith(".abo"):
            return None
        return abinit_tokens(text, "dfpt_sciss")[0][0]
    if q == "input_abinit_q3_ngfft":
        if base.endswith(".abo"):
            return "x".join(out_echo(text, "ngfft"))
        return "x".join(abinit_tokens(text, "ngfft")[0])
    if q == "input_abinit_q3_ixc":
        if base.endswith(".abo"):
            return out_echo(text, "ixc")[0]
        return abinit_tokens(text, "ixc")[0][0]
    if q in ("input_optic_broadening", "input_optic_domega", "input_optic_maxomega", "input_optic_nband_sum",
             "input_optic_scissor", "input_optic_q3_ipa_nband_sum", "input_optic_q3_ipa_scissor"):
        key = {"input_optic_q3_ipa_nband_sum": "nband_sum", "input_optic_q3_ipa_scissor": "scissor"}.get(
            q, q.replace("input_optic_", ""))
        return namelist_value(text, key)[0]
    if q == "input_optic_frequency_points":
        return str(linopt_count(text))
    if q == "input_qe_ph_tr2_ph":
        return namelist_value(text, "tr2_ph")[0]
    if q.startswith("input_pyscf_alpha_"):
        d = json.loads(text)
        if q == "input_pyscf_alpha_embedding_radius":
            if "mm" not in d:
                return None
            return repr(d["mm"]["rc_A"])
        key = {"input_pyscf_alpha_grid_level": "grid_level", "input_pyscf_alpha_conv_tol": "conv_tol",
               "input_pyscf_alpha_cphf_tol": "cphf_tol"}[q]
        return repr(d["meta"]["args"][key])
    raise KeyError(q)


# result-row level_of_theory texts that state a setting: (quantity, regex with {v}) -> checked on the cited L rows
LOT_PATTERNS = {
    "input_abinit_ngkpt": [r"k {v}\b"],
    "input_optic_nband_sum": [r"nband_sum {v}\b"],
    "input_abinit_dfpt_eps_nband": [r"nband nocc \({v}\)"],
    "input_abinit_q3_ngkpt": [r"k {v} Gamma"],
    "input_abinit_q3_nkpt_halfbz": [r"\({v} half-BZ"],
    "input_optic_q3_ipa_nband_sum": [r"nband_sum {v}\b"],
    "input_qe_nscf_dos_kmesh": [r"k {v} Gamma-centred"],
    "input_qe_projwfc_degauss": [r"degauss {v} Ry"],
    "input_qe_projwfc_DeltaE": [r"DeltaE {v} eV"],
    "input_pyscf_alpha_grid_level": [r"grid level {v}\b"],
    "input_pyscf_alpha_conv_tol": [r"conv_tol {v}\b"],
    "input_pyscf_alpha_cphf_tol": [r"cphf_tol {v}\b"],
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=os.path.normpath(os.path.join(HERE, "..", "..", "..")))
    ap.add_argument("--archive", default=ARCH.rstrip("/"))
    a = ap.parse_args()
    C = Checker()
    raw = open(os.path.join(HERE, "candidate_rows.csv"), "rb").read()
    C.ok(raw.isascii(), "candidate_rows.csv is ASCII")
    phys = raw.split(b"\r\n")
    C.ok(phys[-1] == b"" and all(b"\n" not in p and b"\r" not in p for p in phys[:-1]),
         "every record ends in CRLF, no bare CR/LF inside")
    rows = list(csv.reader(raw.decode("ascii").splitlines()))
    sraw = open(os.path.join(a.root, "results", "summary.csv"), "rb").read()
    slines = sraw.splitlines(keepends=True)
    C.ok(hashlib.md5(b"".join(slines[:SUMMARY_LINES])).hexdigest() == SUMMARY_MD5,
         f"summary.csv first {SUMMARY_LINES} lines md5 {SUMMARY_MD5}")
    srecs = {i + 1: next(csv.reader([ln.decode("utf-8")])) for i, ln in enumerate(slines)}
    C.ok(rows[0] == srecs[1], "header = summary.csv line 1")
    body = rows[1:]
    keys = [(r[0], r[1]) for r in body]
    C.ok(len(keys) == len(set(keys)), f"{len(keys)} (system, quantity) keys unique")
    base = {(srecs[i][0], srecs[i][1]) for i in range(2, SUMMARY_LINES + 1) if len(srecs[i]) > 1}
    C.ok(not (set(keys) & base), "no key already in the first 1099 summary.csv lines")
    C.ok(all(len(r) == 9 for r in body), "9 fields per row")
    C.ok({r[6] for r in body} == {"2026-12-03"}, "date 2026-12-03")
    gc = {r[7] for r in body}
    C.ok(len(gc) == 1 and (gc == {"PENDING_COMMIT"} or re.fullmatch(r"[0-9a-f]{7,40}", next(iter(gc))) is not None),
         f"git_commit one value {sorted(gc)}")
    C.ok(all(r[1].startswith("input_") for r in body), "quantity names start with input_")
    C.ok(all("vc-relax" not in (r[4] + r[8]).lower() for r in body), "no 'vc-relaxed' wording")
    C.ok(all(r[2] and r[3] and r[4] and r[5] and r[8] for r in body), "no empty field")
    by = {(r[0], r[1]): r for r in body}
    md5cache = {}

    def fmd5(p):
        if p not in md5cache:
            md5cache[p] = md5(resolve(p, a.root, a.archive))
        return md5cache[p]

    nvalues = 0
    for r in body:
        sysid, q, val = r[0], r[1], r[2]
        tag = f"{sysid}/{q}"
        try:
            srcs = split_sources(r[5])
        except Exception as e:
            C.ok(False, f"{tag}: source_file not parseable ({e})")
            continue
        got = []
        for path, m8, origin in srcs:
            full = resolve(path, a.root, a.archive)
            if not C.ok(os.path.exists(full), f"{tag}: {path} exists"):
                continue
            C.ok(fmd5(path).startswith(m8), f"{tag}: md5 of {path} starts {m8}")
            mm = re.match(r"= archived run input (\S+)", origin)
            if mm:
                C.ok(fmd5(mm.group(1)) == fmd5(path), f"{tag}: {path} = {mm.group(1)} (md5)")
            text = open(full, encoding="utf-8", errors="replace").read()
            v = extract(q, path, text)
            if v is not None:
                got.append((path, v))
        C.ok(bool(got), f"{tag}: at least one cited file carries the value")
        for path, v in got:
            nvalues += 1
            C.ok(v == val or (q.endswith("_dfpt_sciss") and num_equal(v, val)), f"{tag}: {path} gives {v!r} = {val!r}")
        # references
        refs = [int(x) for x in re.findall(r"\bL(\d+)\b", r[8])]
        C.ok(bool(refs), f"{tag}: note cites result rows")
        for ln in refs:
            rec = srecs.get(ln)
            okr = rec is not None and len(rec) > 1 and (sysid == "all" or rec[0] == sysid)
            C.ok(okr, f"{tag}: L{ln} exists" + ("" if sysid == "all" else f" and is a {sysid} row"))
        # cross-checks against earlier level_of_theory texts
        if q in LOT_PATTERNS and sysid != "all":
            for pat in LOT_PATTERNS[q]:
                rx = re.compile(pat.format(v=re.escape(val)))
                hit = [ln for ln in refs if rx.search(srecs[ln][4])]
                C.ok(bool(hit), f"{tag}: value stated in the level_of_theory of a cited row ({pat.format(v=val)})")
        if q in LOT_PATTERNS and sysid == "all":
            for pat in LOT_PATTERNS[q]:
                rx = re.compile(pat.format(v=re.escape(val)))
                hit = [ln for ln in refs if rx.search(srecs[ln][4])]
                C.ok(len(hit) >= 1, f"{tag}: value stated in the level_of_theory of >= 1 cited row ({pat.format(v=val)})")
    # chain identification: the NSCF GSR named in the nscf_nband note has its md5 in the record the note names
    for (s, q), r in by.items():
        if q != "input_abinit_nscf_nband":
            continue
        m = re.search(r"GSR \((\S+), md5 ([0-9a-f]{8})\).*?recorded in (\S+) \(md5 ([0-9a-f]{8})\)", r[8])
        if not C.ok(m is not None, f"{s}: nscf_nband note names the GSR and its record"):
            continue
        g = fmd5(m.group(1))
        C.ok(g.startswith(m.group(2)) and fmd5(m.group(3)).startswith(m.group(4)),
             f"{s}: GSR and record md5 as printed")
        rec_text = open(resolve(m.group(3), a.root, a.archive), encoding="utf-8", errors="replace").read()
        C.ok(g in rec_text.split() or ("GSR " + g) in rec_text, f"{s}: GSR md5 {g} is listed in {m.group(3)}")
    # scissor in Ha vs the Delta_HSE_NC rows in eV, and dfpt_sciss = optic scissor
    dh = {srecs[i][0]: srecs[i] for i in range(2, SUMMARY_LINES + 1)
          if len(srecs[i]) > 2 and srecs[i][1] == "Delta_HSE_NC"}
    for (s, q), r in by.items():
        if q == "input_optic_scissor":
            ev = float(dh[s][2])
            C.ok(abs(float(r[2]) * HA_EV - ev) <= 6e-5, f"{s}: scissor {r[2]} Ha x {HA_EV} = {float(r[2]) * HA_EV:.5f} "
                                                       f"eV vs Delta_HSE_NC {ev}")
            d = by.get((s, "input_abinit_dfpt_eps_dfpt_sciss"))
            C.ok(d is not None and float(d[2]) == float(r[2]), f"{s}: dfpt_sciss = optic scissor")
        if q == "input_qe_nscf_kopt_kmesh":
            C.ok(r[2] == by[(s, "input_abinit_ngkpt")][2], f"{s}: k_opt mesh = ABINIT ngkpt")
        if q == "input_optic_nband_sum":
            C.ok(int(r[2]) <= int(by[(s, "input_abinit_nscf_nband")][2]), f"{s}: nband_sum <= NSCF nband")
    # specific earlier statements: HSE k counts (L525 '36 k', L150 '13 k'), DFPT k counts (L223 '63 k', L552 '11 k',
    # L623 '20 k')
    for s, ln, q, pat in (("KDP_a_Fdd2", 525, "input_qe_hse_nc_nkpt", r"\b{v} k \(4x4x4"),
                          ("KDP_c_midH", 150, "input_qe_hse_nc_nkpt", r"\b{v} k\b"),
                          ("KDP_b_ice", 223, "input_abinit_dfpt_eps_nkpt", r"\b{v} k\)"),
                          ("SA_Cl", 552, "input_abinit_dfpt_eps_nkpt", r"\b{v} k\)"),
                          ("SA_SO4", 623, "input_abinit_dfpt_eps_nkpt", r"\b{v} k\)"),
                          ("SA_NO3", 618, "input_abinit_q3_ngfft", r"ngfft 96\b"),
                          ("KDP_a_Fdd2", 520, "input_abinit_q3_ngfft", r"ngfft 96\b"),
                          ("SA_NO3", 391, "input_pyscf_alpha_embedding_radius", r"R_c 20 A"),
                          ("SA_H2PO4", 414, "input_pyscf_alpha_embedding_radius", r"R_c 25 A")):
        v = by[(s, q)][2]
        C.ok(re.search(pat.format(v=re.escape(v)), srecs[ln][4]) is not None,
             f"{s}/{q} = {v} agrees with the L{ln} level_of_theory ({pat})")
    # ---- checks added with the fixes after VERIFY.md (3 Dec 2026) ----
    def cited(r_, pattern):
        return [p for p, _m, _o in split_sources(r_[5]) if re.search(pattern, p)]

    def text_of(p):
        return open(resolve(p, a.root, a.archive), encoding="utf-8", errors="replace").read()

    def fl(x):
        return float(x.replace("d", "e").replace("D", "e"))
    # F5: etot_conv_thr = 1e-6 Ry x nat, echoed in the BFGS criteria line; the per-atom row
    pa = by.get(("all", "input_qe_relax_etot_conv_thr_per_atom"))
    C.ok(pa is not None, "per-atom etot_conv_thr row exists")
    nsys_e = 0
    for (s, q), r in by.items():
        if q != "input_qe_relax_etot_conv_thr":
            continue
        nsys_e += 1
        tin = text_of(cited(r, r"relax_fixedcell\.in$")[0])
        tout = text_of(cited(r, r"relax_fixedcell\.out$")[0])
        nat = int(namelist_value(tin, "nat")[0])
        C.ok(abs(fl(r[2]) / nat - 1e-6) < 1e-15, f"{s}: etot_conv_thr {r[2]} / nat {nat} = 1e-6 Ry")
        C.ok(f"nat {nat}" in r[8], f"{s}: etot note states nat {nat}")
        crit = re.findall(r"criteria: energy <\s+(\S+) Ry", tout)
        C.ok(crit == ["%.1E" % fl(r[2])], f"{s}: relax output criteria energy {crit} = {r[2]}")
        atoms = re.findall(r"number of atoms/cell\s+=\s+(\d+)", tout)
        C.ok(bool(atoms) and int(atoms[0]) == nat, f"{s}: relax output number of atoms/cell = nat")
        if pa is not None:
            C.ok("%.1e" % (fl(r[2]) / nat) == pa[2], f"{s}: etot / nat = per-atom row {pa[2]}")
    C.ok(nsys_e == 8, f"8 etot_conv_thr rows ({nsys_e})")
    # F1/F2: nqx = q = 0 only; nosym wording follows the HSE inputs; old wording gone
    nq = by[("all", "input_qe_hse_nc_nqx")]
    C.ok("q = 0 only" in nq[8] and "k' - k" not in nq[8], "nqx note: q = 0 only, no k' - k wording")
    for (s, q), r in by.items():
        if q not in ("input_qe_hse_nc_kmesh", "input_qe_hse_nc_nkpt"):
            continue
        C.ok("irreducible k points of the NC HSE06 run" not in r[8] and "= EXX q points" not in r[8],
             f"{s}/{q}: old k-count wording absent")
        km = by[(s, "input_qe_hse_nc_kmesh")]
        ins = [text_of(p) for p in cited(km, r"hse_nc_e90[^/]*\.in$")]
        nos = any(any(v.lower() == ".true." for v in namelist_value(t, "nosym")) for t in ins)
        C.ok(("nosym .true." in r[8]) == nos, f"{s}/{q}: nosym stated iff set in the HSE input ({nos})")
        if q == "input_qe_hse_nc_nkpt":
            tout = text_of(cited(r, r"hse_nc_e90[^/]*\.out$")[0])
            C.ok(("No symmetry found" in tout) == nos, f"{s}: output 'No symmetry found' iff nosym")
            C.ok(nos == ("time reversal only" in r[8]), f"{s}: time-reversal wording iff nosym")
            qm = re.findall(r"EXX: q-point mesh:\s+(\d+)\s+(\d+)\s+(\d+)", tout)
            C.ok(bool(qm) and set(qm) == {("1", "1", "1")}, f"{s}: output EXX q-point mesh 1 1 1")
            lines = tout.splitlines()
            nkq = None
            for i, ln in enumerate(lines):
                if ln.strip() == "(k+q)-points:":
                    nkq = 0
                    for nxt in lines[i + 1:]:
                        if len(nxt.split()) != 5:
                            break
                        nkq += 1
                    break
            C.ok((nkq is None and r[2] == "1") or nkq == int(r[2]), f"{s}: (k+q) points {nkq} = k count {r[2]}")
    # F2 (same issue in the PBE SCF mesh rows): nosym stated iff the cited scf_ph.in sets it; none elsewhere
    for (s, q), r in by.items():
        if q != "input_qe_scf_kmesh":
            continue
        nos = {}
        for p_ in cited(r, r"\.in$"):
            nos[os.path.basename(p_)] = any(v.lower() == ".true." for v in namelist_value(text_of(p_), "nosym"))
        C.ok(not nos.get("relax_fixedcell.in") and not nos.get("scf.in"), f"{s}: relax/scf inputs without nosym")
        C.ok(nos.get("scf_ph.in", False) == ("scf_ph.in sets nosym .true." in r[8]),
             f"{s}: scf_kmesh note states the scf_ph.in nosym iff set ({nos.get('scf_ph.in')})")
    # F3: route names; the full-BZ NSCF starts from the IBZ NSCF
    for (s, q), r in by.items():
        if not q.startswith("input_abinit_") or q.startswith("input_abinit_q3"):
            continue
        C.ok("route A1" not in r[4] + r[8] and "A1:" not in r[4] + r[8], f"{s}/{q}: no 'A1' label for the chain")
        if q != "input_abinit_ngkpt":
            continue
        rn = [x for x in ("DFPT route:", "D2-A2 route:", "A3 route:") if x in r[4]]
        C.ok(len(rn) == 1, f"{s}: ngkpt level_of_theory names one route {rn}")
        fb = cited(r, r"nscf_fullbz\.abi$")
        ib = cited(r, r"nscf_ibz\.abi$")
        if fb:
            tf, ti = text_of(fb[0]), text_of(ib[0]) if ib else ""
            C.ok(abinit_tokens(tf, "getwfk_filepath")[0][0].strip('"') == "nscf_ibzo_WFK" and
                 abinit_tokens(tf, "kptopt")[0][0] == "3", f"{s}: full-BZ NSCF (kptopt 3) starts from nscf_ibzo_WFK")
            C.ok(bool(ib) and abinit_tokens(ti, "kptopt")[0][0] == "1" and
                 abinit_tokens(ti, "getwfk_filepath")[0][0].strip('"') == "gso_WFK", f"{s}: IBZ NSCF cited, kptopt 1")
            C.ok("NSCF IBZ (kptopt 1) -> NSCF full BZ (kptopt 3, started from nscf_ibzo_WFK" in r[4],
                 f"{s}: route text shows the NSCF-IBZ step")
        else:
            C.ok(bool(ib) and abinit_tokens(text_of(ib[0]), "kptopt")[0][0] == "1", f"{s}: IBZ NSCF of the A3 route")
    # F4: SA_ClO4 D2-A2 wfk_ddk ran 10.8.3 (run_meta_a2.txt named in the SA_ClO4 nscf_nband note, and a2.abo)
    nb = by[("SA_ClO4", "input_abinit_nscf_nband")]
    mm = re.search(r"recorded in (\S+run_meta_a2\.txt)", nb[8])
    if C.ok(mm is not None, "SA_ClO4 nscf_nband note names run_meta_a2.txt"):
        meta = text_of(mm.group(1))
        a2o = text_of(os.path.join(os.path.dirname(mm.group(1)), "a2.abo"))
        v_meta = re.findall(r"\bversion (\d+\.\d+\.\d+)", meta)
        v_abo = re.findall(r"\.Version (\S+) of ABINIT", a2o)[:1]
        C.ok(v_meta == ["10.8.3"] and v_abo == ["10.8.3"], f"SA_ClO4 D2-A2 version {v_meta} / a2.abo {v_abo}")
        C.ok("ABINIT 10.8.3" in by[("SA_ClO4", "input_abinit_ngkpt")][4], "SA_ClO4 ngkpt LOT states ABINIT 10.8.3")
        C.ok("D2-A2 wfk_ddk step ran ABINIT 10.8.3" in by[("all", "input_abinit_optics_ecut")][4],
             "optics_ecut LOT states the SA_ClO4 D2-A2 exception")
    # minor note 3: PySCF Ewald uniform field = cluster ewald_correction_field_au
    for (s, q), r in by.items():
        if not q.startswith("input_pyscf_"):
            continue
        C.ok("uniform field" in r[4] and "E2" in r[4], f"{s}/{q}: LOT names the Ewald uniform-field correction")
        if q != "input_pyscf_alpha_embedding_radius":
            continue
        rj = json.loads(text_of(cited(r, r"results\.json$")[0]))
        cj = json.loads(text_of([p_ for p_ in cited(r, r"\.json$") if not p_.endswith("results.json")][0]))
        uf = [float(x) for x in rj["meta"]["args"]["uniform_field"].split(",")]
        C.ok(uf == [float(x) for x in cj["ewald_correction_field_au"]], f"{s}: uniform_field = cluster Ewald field")
    # minor note 4: one pseudopotential wording
    for (s, q), r in by.items():
        if q.startswith(("input_abinit_", "input_qe_hse_")) and not q.startswith("input_abinit_q3"):
            C.ok("NC-SR v0.4 PBE standard" in r[4] and "NC-SR 0.4.1" not in r[4], f"{s}/{q}: pseudopotential wording")
    # Table S2: every cell = the row value; every row appears
    tpath = os.path.join(a.root, "paper", "tables", "TableS2_settings.md")
    seen = set()
    cols = None
    for ln in open(tpath, encoding="utf-8").read().splitlines():
        if ln.startswith("| quantity |"):
            cols = [c.strip() for c in ln.strip("|").split("|")][2:]
            continue
        if cols and ln.startswith("| `input_"):
            cells = [c.strip() for c in ln.strip("|").split("|")]
            qn = cells[0].strip("`")
            for sy, cell in zip(cols, cells[2:]):
                key = (sy, qn)
                if key in by:
                    seen.add(key)
                    C.ok(cell == f"`{by[key][2]}`", f"Table S2 {key} = row value")
                else:
                    C.ok(cell in ("", "-"), f"Table S2 {key} empty (no row)")
    C.ok(seen == set(by), f"Table S2 shows all {len(by)} rows ({len(seen)})")
    res = {"candidate_rows_md5": hashlib.md5(raw).hexdigest(), "rows": len(body), "values_reread": nvalues,
           "checks": len(C.items), "fail": C.nfail, "items": C.items}
    with open(os.path.join(HERE, "check_result.json"), "w") as f:
        json.dump(res, f, indent=1)
        f.write("\n")
    print(f"{'PASS' if not C.nfail else 'FAIL'}: {len(C.items)} checks, {C.nfail} failed; {len(body)} rows; "
          f"{nvalues} values re-read from the cited files; candidate_rows.csv md5 {res['candidate_rows_md5']}")
    sys.exit(1 if C.nfail else 0)


if __name__ == "__main__":
    main()
