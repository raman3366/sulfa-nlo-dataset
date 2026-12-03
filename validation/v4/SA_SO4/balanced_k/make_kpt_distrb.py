#!/usr/bin/env python3
"""Balanced k layout (ABINIT kpt_distrb file) for an IBZ NSCF: SA_SO4@nb6-ab_nscf_ibz (V4, 19 Nov 2026).
Standard library only. Reads the NSCF input and ABINIT's own dry-run output; writes the map and a table.

  python3 make_kpt_distrb.py map NSCF_ABI DRYRUN_DIR OUTDIR [--ranks-min 9] [--ranks-max 16] [--ranks R]
          [--npw-evidence FILE] [--rss-evidence FILE] [--default-nscf-h 130,189,275] [--mem-gib 126] [--swap-gib 64]
  python3 make_kpt_distrb.py check-npw ABI ABO LOG [LOG ...]

map: DRYRUN_DIR holds ABINIT 10.0.3 dry runs of the same input, one subdirectory per rank count (nscf_ibz_np<N>/ with
  nscf_ibz.abo and dry.log; msi 18 Nov, archive /root/sulfa-nlo-archive/msi/v4_dryrun/s6_dryrun_SA_SO4_20261118).
  1. k list, istwfk, wtk, mpw and nkpt come from the dry-run .abo echo (preprocessed input variables), the lattice and
     ecut from NSCF_ABI (cross-checked against the echo). npw per k is counted here with ABINIT's own sphere test
     (52_fft_mpi_noabirule/m_fftcore.F90 kpgsph: (k+G).gmet.(k+G) <= ecut/(2 pi^2)); a k with istwfk > 1 stores
     (N+1)/2 (istwfk 2) or N/2 plane waves. Checks: max stored npw = the dry run's mpw; --npw-evidence (ABINIT log lines
     "wfconv:/initwf: ... npw= X ... k" and "_setup2: Arith. and geom. avg. npw (full set)") must match exactly.
  2. Cost model: NSCF work of a k ~ its stored npw (nband fixed), so a k with istwfk > 1 costs ~1/2 of a complex k.
     Unit = the largest stored npw (= mpw). The wall of one NSCF iteration ~ the slowest rank's sum of units.
  3. For every rank count R in [ranks-min, ranks-max] the exact min-max partition of the k units over R ranks (depth-
     first branch and bound; proved optimal unless the line says otherwise) and the default distrb2 layout
     (paralbd 0, no file: contiguous blocks of ceil(nkpt/R) k; 51_manage_mpi/m_mpinfo.F90). The chosen R (or --ranks)
     is the smallest R whose optimum is within 0.5 % of the best over the range (fewer ranks: less memory and free cores).
     Rank 0 (ABINIT's master: output and WFK writing) gets a one-k bin.
  4. Memory per rank: ABINIT's estimate is linear in mkmem (k per rank): E(m) = F + m W, fitted to the dry runs' "P This
     job should need less than" lines (all points must lie on the line within 0.01 MiB). E counts mpw for every k (an
     upper bound for k with istwfk > 1). --rss-evidence (the SA_Cl NSCF on s3, one k per rank) gives measured/estimate
     factors: steady RSS of complex-k ranks, steady RSS of istwfk > 1 ranks, and VmHWM of the master and of the other
     ranks. Reported: ABINIT x1.0 and x1.35 (RUNBOOK factor), steady (npw-weighted E x the measured complex factor) and
     peak (VmHWM factors on E(mkmem): the master's own factor for rank 0).
  OUTDIR/kpt_distrb (one line, nkpt integers, 0-based rank per k), OUTDIR/kpt_map_<stem>.md (tables) and
  OUTDIR/kpt_map_<stem>.json (every number, input md5s).
check-npw: the npw counter against ABINIT's npw lines of any run (e.g. T1 KDP_a on msi), exit 1 on any mismatch.
"""
import argparse
import glob
import hashlib
import json
import math
import os
import re
import statistics
import sys

BOHR_ANG = 0.52917720859            # ABINIT's Bohr_Ang (m_constants)
NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][-+]?\d+)?"
TIE = 0.005                         # relative tolerance for "as good as the best R"


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def fnum(s):
    return float(s.replace("d", "e").replace("D", "e"))


# ----------------------------------------------------------------------------- parsing
def parse_abi(path):
    """lattice rows (bohr) and ecut (Ha) of an ABINIT input: acell [n*]x [unit], rprim (9 numbers), ecut"""
    toks = []
    for line in open(path):
        toks += line.split("#")[0].split()
    def after(key, n):
        i = toks.index(key)
        return toks[i + 1:i + 1 + n]
    acell, i = [], toks.index("acell") + 1
    while len(acell) < 3:
        t = toks[i]
        if "*" in t:
            n, v = t.split("*")
            acell += [fnum(v)] * int(n)
        else:
            acell.append(fnum(t))
        i += 1
    unit = toks[i].lower() if i < len(toks) else ""
    scale = 1.0 / BOHR_ANG if unit.startswith("ang") else 1.0
    rp = [fnum(x) for x in after("rprim", 9)]
    rows = [[acell[r] * scale * rp[3 * r + c] for c in range(3)] for r in range(3)]
    ecut_t = after("ecut", 2)
    if len(ecut_t) > 1 and ecut_t[1].lower() in ("ev", "ry", "rydberg", "mev"):
        sys.exit(f"{path}: ecut unit {ecut_t[1]!r} not handled (Hartree only)")
    return rows, fnum(ecut_t[0])


def parse_abo(path):
    """header numbers and the first echo block of preprocessed input variables of an .abo"""
    text = open(path, errors="replace").read()
    out = {}
    for key in ("mpw", "nkpt", "mkmem", "mband"):
        m = re.search(rf"\b{key} =\s*(\d+)", text)
        out[key] = int(m.group(1)) if m else None
    m = re.search(r"should need less than\s+(" + NUM + r")\s+Mbytes", text)
    out["mem_MiB"] = fnum(m.group(1)) if m else None
    i = text.find("-outvars: echo values of preprocessed input variables")
    if i < 0:
        sys.exit(f"{path}: no echo of preprocessed input variables")
    block = text[i:].split("\n")[1:]
    var, vals = None, {}
    for line in block:
        if line.startswith("=") or line.startswith("---") or not line.strip():
            if vals:
                break
            continue
        m = re.match(r"^[ \-P]\s*([A-Za-z_][A-Za-z0-9_]*)\s+(.*)$", line)
        if m and not re.fullmatch(NUM, m.group(1)):
            var = m.group(1)
            vals[var] = []
            rest = m.group(2)
        else:
            rest = line
        if var:
            vals[var] += [fnum(t) for t in rest.split() if re.fullmatch(NUM, t)]
    nk = int(vals["nkpt"][0])
    out["kpt"] = [vals["kpt"][3 * j:3 * j + 3] for j in range(nk)]
    out["istwfk"] = [int(x) for x in vals.get("istwfk", [1] * nk)]
    out["wtk"] = vals.get("wtk")
    out["ecut"] = vals["ecut"][0]
    out["acell"] = vals["acell"]
    out["rprim"] = vals["rprim"]
    if len(out["kpt"][-1]) != 3 or len(out["istwfk"]) != nk or (out["wtk"] and len(out["wtk"]) != nk):
        sys.exit(f"{path}: kpt/istwfk/wtk echo does not have nkpt = {nk} entries")
    return out


# ----------------------------------------------------------------------------- plane waves
def inv3(a):
    d = (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
         + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))
    c = [[a[1][1] * a[2][2] - a[1][2] * a[2][1], a[0][2] * a[2][1] - a[0][1] * a[2][2], a[0][1] * a[1][2] - a[0][2] * a[1][1]],
         [a[1][2] * a[2][0] - a[1][0] * a[2][2], a[0][0] * a[2][2] - a[0][2] * a[2][0], a[0][2] * a[1][0] - a[0][0] * a[1][2]],
         [a[1][0] * a[2][1] - a[1][1] * a[2][0], a[0][1] * a[2][0] - a[0][0] * a[2][1], a[0][0] * a[1][1] - a[0][1] * a[1][0]]]
    return [[c[i][j] / d for j in range(3)] for i in range(3)]


def metrics(rows):
    """gmet (bohr^-2, no 2 pi) and rmet (bohr^2) of lattice rows a_i: b_i . a_j = delta_ij"""
    ainv = inv3(rows)                                       # columns of ainv are the b_i
    b = [[ainv[r][i] for r in range(3)] for i in range(3)]
    gmet = [[sum(b[i][x] * b[j][x] for x in range(3)) for j in range(3)] for i in range(3)]
    rmet = [[sum(rows[i][x] * rows[j][x] for x in range(3)) for j in range(3)] for i in range(3)]
    return gmet, rmet


def npw_full(rows, k, ecut):
    """number of G with (k+G).gmet.(k+G) <= ecut/(2 pi^2): the full sphere (istwfk 1), ABINIT kpgsph's test"""
    g, rmet = metrics(rows)
    gscut = 0.5 * ecut / math.pi ** 2
    k1, k2, k3 = k

    def ok(x1, x2, x3):                                     # kpgsph: gmin = gs_part + v1*(gs_fact + v1*gmet11)
        gs_part = g[1][1] * x2 * x2 + g[2][2] * x3 * x3 + 2.0 * g[1][2] * x2 * x3
        gs_fact = 2.0 * (g[0][1] * x2 + g[2][0] * x3)
        return gs_part + x1 * (gs_fact + x1 * g[0][0]) <= gscut
    m1, m2 = math.sqrt(gscut * rmet[0][0]), math.sqrt(gscut * rmet[1][1])
    n = 0
    for i1 in range(math.floor(-m1 - k1) - 1, math.ceil(m1 - k1) + 2):
        x1 = k1 + i1
        for i2 in range(math.floor(-m2 - k2) - 1, math.ceil(m2 - k2) + 2):
            x2 = k2 + i2
            a = g[2][2]
            bq = 2.0 * (g[0][2] * x1 + g[1][2] * x2)
            c = g[0][0] * x1 * x1 + 2.0 * g[0][1] * x1 * x2 + g[1][1] * x2 * x2 - gscut
            disc = bq * bq - 4.0 * a * c
            centre = -bq / (2.0 * a)
            r = math.sqrt(disc) / (2.0 * a) if disc > 0 else 0.0
            lo, hi = math.ceil(centre - r - k3), math.floor(centre + r - k3)
            if lo > hi:                                      # empty or a tangent column: test the nearest integer
                j = round(centre - k3)
                n += 1 if ok(x1, x2, k3 + j) else 0
                continue
            while ok(x1, x2, k3 + lo - 1):
                lo -= 1
            while lo <= hi and not ok(x1, x2, k3 + lo):
                lo += 1
            while ok(x1, x2, k3 + hi + 1):
                hi += 1
            while hi >= lo and not ok(x1, x2, k3 + hi):
                hi -= 1
            n += max(0, hi - lo + 1)
    return n


def stored(n_full, istwfk):
    if istwfk in (0, 1):                                     # the echo prints 0 where ABINIT keeps the complex storage
        return n_full
    if istwfk == 2:
        return (n_full + 1) // 2
    if n_full % 2:
        sys.exit(f"istwfk {istwfk} with an odd full count {n_full}: pairing assumption broken")
    return n_full // 2


def npw_table(rows, ecut, kpts, istw):
    full = [npw_full(rows, k, ecut) for k in kpts]
    return full, [stored(n, s) for n, s in zip(full, istw)]


def check_lines(paths, full, sto, wtk):
    """compare with ABINIT's own log lines; returns (n_checked, mismatches)"""
    n, bad = 0, []
    for p in paths:
        for line in open(p, errors="replace"):
            m = (re.search(r"initwf: disk file gives npw=\s*(\d+).*kpt number=\s*(\d+)", line)
                 or re.search(r"wfconv:.*npw=\s*(\d+), for ikpt=\s*(\d+)", line))
            if m:
                v, k = int(m.group(1)), int(m.group(2))
                n += 1
                if sto[k - 1] != v:
                    bad.append(f"{os.path.basename(p)}: k {k} ABINIT npw {v}, counted {sto[k - 1]}")
            m = re.search(r"Arith\. and geom\. avg\. npw \(full set\) are\s+(" + NUM + r")\s+(" + NUM + ")", line)
            if m and wtk:
                ar = sum(w * x for w, x in zip(wtk, full)) / sum(wtk)
                ge = math.exp(sum(w * math.log(x) for w, x in zip(wtk, full)) / sum(wtk))
                n += 1
                if abs(ar - fnum(m.group(1))) > 0.0015 or abs(ge - fnum(m.group(2))) > 0.0015:
                    bad.append(f"{os.path.basename(p)}: avg npw ABINIT {m.group(1)} {m.group(2)}, counted {ar:.3f} {ge:.3f}")
    return n, bad


# ----------------------------------------------------------------------------- layouts
def default_layout(nk, R):
    nb = -(-nk // R)                                         # distrb2, paralbd 0, no file: ind = (ik-1)/nb_per_proc
    return [(k // nb) for k in range(nk)]


def loads(units, rank_of, R):
    ld = [0.0] * R
    for k, r in enumerate(rank_of):
        ld[r] += units[k]
    return ld


def best_partition(units, R, node_limit=2_000_000):
    """exact min-max partition of units over R bins; returns (makespan, bins, proved)"""
    order = sorted(range(len(units)), key=lambda k: -units[k])
    w = [units[k] for k in order]
    lb = max(w[0], sum(w) / R, (w[R - 1] + w[R]) if len(w) > R else 0.0)
    bins = [[] for _ in range(R)]                           # LPT start
    ld = [0.0] * R
    for k in order:
        b = min(range(R), key=lambda i: (ld[i], i))
        bins[b].append(k)
        ld[b] += units[k]
    best = [max(ld), [list(b) for b in bins]]
    cur, curb = [0.0] * R, [[] for _ in range(R)]
    nodes = [0]

    def dfs(i, mx):
        if best[0] <= lb * (1 + 1e-12) or nodes[0] > node_limit:
            return
        nodes[0] += 1
        if i == len(w):
            if mx < best[0]:
                best[0], best[1] = mx, [list(b) for b in curb]
            return
        seen = set()
        for b in range(R):
            key = round(cur[b], 9)
            if key in seen:                                   # equal loads: equivalent branches
                continue
            seen.add(key)
            nl = cur[b] + w[i]
            if max(mx, nl) >= best[0] * (1 - 1e-12):
                continue
            cur[b] = nl
            curb[b].append(order[i])
            dfs(i + 1, max(mx, nl))
            curb[b].pop()
            cur[b] -= w[i]
    dfs(0, 0.0)
    proved = best[0] <= lb * (1 + 1e-12) or nodes[0] <= node_limit
    return best[0], best[1], proved, lb


def ranks_from_bins(bins, units):
    """rank 0 = a one-k bin (the lightest; ABINIT's master writes the output), then one-k bins, then the others,
    each group ordered by its smallest k index"""
    bins = [sorted(b) for b in bins if b]
    singles = sorted([b for b in bins if len(b) == 1], key=lambda b: (units[b[0]], b[0]))
    rest = sorted([b for b in bins if len(b) != 1], key=lambda b: b[0])
    ordered = ([singles[0]] + sorted(singles[1:], key=lambda b: b[0]) + rest) if singles else rest
    rank_of = [None] * sum(len(b) for b in bins)
    for r, b in enumerate(ordered):
        for k in b:
            rank_of[k] = r
    return rank_of


# ----------------------------------------------------------------------------- memory
def fit_memory(dry, stem):
    pts = []
    for d in sorted(glob.glob(os.path.join(dry, stem + "_np*"))):
        abo = glob.glob(os.path.join(d, stem + ".abo"))
        if not abo:
            continue
        a = parse_abo(abo[0])
        if a["mkmem"] and a["mem_MiB"]:
            pts.append((int(re.search(r"_np(\d+)$", d).group(1)), a["mkmem"], a["mem_MiB"], os.path.relpath(abo[0], dry)))
    ms = sorted({(m, e) for _, m, e, _ in pts})
    if len({m for m, _ in ms}) < 2:
        sys.exit(f"{dry}: need dry runs with two different mkmem")
    (m1, e1), (m2, e2) = ms[0], ms[-1]
    W = (e2 - e1) / (m2 - m1)
    F = e1 - m1 * W
    for _, m, e, p in pts:
        if abs(F + m * W - e) > 0.01:
            sys.exit(f"memory estimate of {p} ({e} MiB, mkmem {m}) is not on the line F + m W")
    return F, W, pts


def rss_factors(path):
    """measured/estimate factors from the s3 SA_Cl evidence file (one k per rank: rank r holds k r+1)"""
    text = open(path).read()
    est = fnum(re.search(r"should need less than\s+(" + NUM + ")", text).group(1))
    istw = [int(x) for x in re.search(r"istwfk\s+([\d ]+)", text).group(1).split()]
    rows = [(int(r), int(a) / 1024.0, int(b) / 1024.0) for r, a, b in
            re.findall(r"PMI_RANK=(\d+) rss_kB=(\d+) hwm_kB=(\d+)", text)]
    if sorted(r for r, _, _ in rows) != list(range(len(istw))):
        sys.exit(f"{path}: ranks do not match the {len(istw)} k of the istwfk line")
    cplx = [a / est for r, a, _ in rows if istw[r] in (0, 1)]
    half = [a / est for r, a, _ in rows if istw[r] > 1]
    return {"estimate_MiB": est, "steady_complex": statistics.median(cplx), "steady_half": statistics.median(half),
            "hwm_master": [b for r, _, b in rows if r == 0][0] / est,
            "hwm_other_max": max(b for r, _, b in rows if r != 0) / est,
            "n_complex": len(cplx), "n_half": len(half)}


# ----------------------------------------------------------------------------- main
def cmd_map(A):
    rows, ecut = parse_abi(A.nscf_abi)
    istem = os.path.splitext(os.path.basename(A.nscf_abi))[0]
    ref_dirs = sorted(glob.glob(os.path.join(A.dryrun_dir, istem + "_np*")))
    abo_p = None
    for d in ref_dirs:
        cand = glob.glob(os.path.join(d, istem + ".abo"))
        if cand:
            abo_p = cand[0]
            inp = os.path.join(d, os.path.basename(A.nscf_abi))
            if os.path.exists(inp) and md5(inp) != md5(A.nscf_abi):
                sys.exit(f"{inp} differs from {A.nscf_abi}: the dry run is not of this input")
    if abo_p is None:
        sys.exit(f"{A.dryrun_dir}: no dry-run .abo of {os.path.basename(A.nscf_abi)}")
    a = parse_abo(abo_p)
    nk = a["nkpt"]
    log_p = os.path.join(os.path.dirname(abo_p), "dry.log")
    log = open(log_p, errors="replace").read() if os.path.exists(log_p) else ""
    m = re.search(r"getmpw: optimal value of mpw=\s*(\d+)", log)
    if m and int(m.group(1)) != a["mpw"]:
        sys.exit(f"{log_p}: mpw {m.group(1)} != .abo mpw {a['mpw']}")
    # the echo's lattice and ecut = the input's
    lat_echo = [[a["acell"][r] * a["rprim"][3 * r + c] for c in range(3)] for r in range(3)]
    if max(abs(lat_echo[r][c] - rows[r][c]) for r in range(3) for c in range(3)) > 1e-8 or abs(a["ecut"] - ecut) > 1e-9:
        sys.exit("lattice or ecut of the .abo echo differ from the input")
    full, sto = npw_table(rows, ecut, a["kpt"], a["istwfk"])
    if max(sto) != a["mpw"]:
        sys.exit(f"counted max npw {max(sto)} != dry-run mpw {a['mpw']}")
    checked, bad = (0, [])
    if A.npw_evidence:
        checked, bad = check_lines([A.npw_evidence], full, sto, a["wtk"])
        if bad or not checked:
            sys.exit("npw evidence mismatch: " + "; ".join(bad or ["no npw line found"]))
    unit = float(a["mpw"])
    units = [s / unit for s in sto]
    F, W, pts = fit_memory(A.dryrun_dir, istem)
    fac = rss_factors(A.rss_evidence) if A.rss_evidence else None

    def E(m):
        return F + m * W

    d9 = default_layout(nk, 9)
    d9max = max(loads(units, d9, 9))
    scan = []
    for R in range(A.ranks_min, A.ranks_max + 1):
        mk, bins, proved, lb = best_partition(units, R)
        dl = default_layout(nk, R)
        scan.append({"ranks": R, "opt_max_units": mk, "lower_bound": lb, "proved_optimal": proved,
                     "busy_ranks": sum(1 for b in bins if b), "bins": bins,
                     "default_max_units": max(loads(units, dl, R)), "default_busy_ranks": len(set(dl)),
                     "abinit_total_MiB": sum(E(len(b)) for b in bins if b)})
    best = min(s["opt_max_units"] for s in scan)
    chosen = (next(s for s in scan if s["ranks"] == A.ranks) if A.ranks
              else next(s for s in scan if s["opt_max_units"] <= best * (1 + TIE)))
    R = chosen["ranks"]
    rank_of = ranks_from_bins(chosen["bins"], units)
    if max(rank_of) != R - 1 or min(rank_of) != 0 or len(set(rank_of)) != R:
        sys.exit(f"map uses ranks {sorted(set(rank_of))}, not 0..{R - 1}: ABINIT would stop (distrb2 proc_max check)")
    per = []
    for r in range(R):
        ks = [k for k in range(nk) if rank_of[k] == r]
        m = len(ks)
        e_npw = F + W * sum(sto[k] / unit for k in ks)
        row = {"rank": r, "k": [k + 1 for k in ks], "istwfk": [a["istwfk"][k] for k in ks], "mkmem": m,
               "units": sum(units[k] for k in ks), "abinit_MiB": E(m), "abinit_x1.35_MiB": 1.35 * E(m),
               "npw_weighted_MiB": e_npw}
        if fac:
            row["steady_MiB"] = fac["steady_complex"] * e_npw
            row["peak_MiB"] = (fac["hwm_master"] if r == 0 else fac["hwm_other_max"]) * E(m)
        per.append(row)
    tot = {key: sum(p[key] for p in per) for key in per[0] if key.endswith("MiB")}
    d9_tot_abinit = sum(E(sum(1 for x in d9 if x == r)) for r in range(9))
    hours = [float(x) for x in A.default_nscf_h.split(",")] if A.default_nscf_h else []
    rec = {
        "inputs": {"nscf_abi": A.nscf_abi, "nscf_abi_md5": md5(A.nscf_abi), "dryrun_abo": abo_p,
                   "dryrun_abo_md5": md5(abo_p), "dryrun_log": log_p if log else None,
                   "dryrun_log_md5": md5(log_p) if log else None,
                   "memory_points": [{"np": n, "mkmem": mm, "MiB": e, "abo": p} for n, mm, e, p in pts],
                   "npw_evidence": A.npw_evidence, "npw_evidence_md5": md5(A.npw_evidence) if A.npw_evidence else None,
                   "rss_evidence": A.rss_evidence, "rss_evidence_md5": md5(A.rss_evidence) if A.rss_evidence else None,
                   "script_md5": md5(os.path.abspath(__file__))},
        "nkpt": nk, "mpw": a["mpw"], "ecut_Ha": ecut, "npw_lines_checked": checked,
        "k": [{"k": k + 1, "kpt": a["kpt"][k], "istwfk": a["istwfk"][k], "wtk": a["wtk"][k] if a["wtk"] else None,
               "npw_full": full[k], "npw_stored": sto[k], "units": units[k], "rank": rank_of[k],
               "default9_rank": d9[k]} for k in range(nk)],
        "total_units": sum(units),
        "memory_fit_MiB": {"F": F, "W_per_k": W},
        "rss_factors_SA_Cl_s3": fac,
        "scan": [{k: v for k, v in s.items() if k != "bins"} for s in scan],
        "chosen_ranks": R, "map": rank_of, "per_rank": per, "totals_MiB": tot,
        "default9": {"max_units": d9max, "abinit_total_MiB": d9_tot_abinit,
                     "per_rank_units": loads(units, d9, 9)},
        "wall_ratio_vs_default9": chosen["opt_max_units"] / d9max,
        "default_nscf_h": hours,
        "balanced_nscf_h": [h * chosen["opt_max_units"] / d9max for h in hours],
        "machine": {"mem_GiB": A.mem_gib, "swap_GiB": A.swap_gib},
    }
    os.makedirs(A.outdir, exist_ok=True)
    stem = os.path.basename(os.path.dirname(os.path.dirname(os.path.abspath(A.nscf_abi))))
    with open(os.path.join(A.outdir, "kpt_distrb"), "w") as f:
        f.write(" ".join(str(r) for r in rank_of) + "\n")
    with open(os.path.join(A.outdir, f"kpt_map_{stem}.json"), "w") as f:
        json.dump(rec, f, indent=1)
        f.write("\n")
    md = table_md(rec, stem)
    with open(os.path.join(A.outdir, f"kpt_map_{stem}.md"), "w") as f:
        f.write(md)
    print(md)


def gib(mib):
    return mib / 1024.0


def table_md(r, stem):
    L = [f"# k map for {stem} IBZ NSCF ({r['nkpt']} k, mpw {r['mpw']}, ecut {r['ecut_Ha']:g} Ha)", "",
         "Generated by make_kpt_distrb.py (do not edit; numbers and md5s in the .json beside it). Units: stored npw / mpw.",
         "", "## Per k", "", "| k | kpt (reduced) | istwfk | wtk | npw full | npw stored | units | rank (map) | rank (default, 9) |",
         "|---|---|---|---|---|---|---|---|---|"]
    for k in r["k"]:
        L.append(f"| {k['k']} | {' '.join(f'{x:g}' for x in k['kpt'])} | {k['istwfk']} | {k['wtk']} | {k['npw_full']} | "
                 f"{k['npw_stored']} | {k['units']:.4f} | {k['rank']} | {k['default9_rank']} |")
    L += ["", f"Total {r['total_units']:.4f} units; npw lines checked against ABINIT's log: {r['npw_lines_checked']}.", "",
          "## Rank count scan (exact min-max partition vs the default distrb2 blocks)", "",
          "| ranks | best map: slowest rank, units | busy | proved | default layout: slowest, units | busy | ABINIT total, GiB (map) |",
          "|---|---|---|---|---|---|---|"]
    for s in r["scan"]:
        L.append(f"| {s['ranks']} | {s['opt_max_units']:.4f} | {s['busy_ranks']} | {'yes' if s['proved_optimal'] else 'no'} | "
                 f"{s['default_max_units']:.4f} | {s['default_busy_ranks']} | {gib(s['abinit_total_MiB']):.1f} |")
    d = r["default9"]
    L += ["", f"## Chosen: {r['chosen_ranks']} ranks; kpt_distrb = `{' '.join(map(str, r['map']))}`", "",
          f"Slowest rank {max(p['units'] for p in r['per_rank']):.4f} units vs {d['max_units']:.4f} for the default "
          f"9-rank layout: NSCF wall ratio {r['wall_ratio_vs_default9']:.4f}."]
    if r["default_nscf_h"]:
        L.append("Default-layout NSCF hours (low/central/high, RUNBOOK §4 item 2) " +
                 " / ".join(f"{h:g}" for h in r["default_nscf_h"]) + " -> balanced " +
                 " / ".join(f"{h:.0f}" for h in r["balanced_nscf_h"]) + " h (k load only; contention of 14+ busy cores not modelled).")
    f = r["rss_factors_SA_Cl_s3"]
    L += ["", "| rank | k | istwfk | mkmem | units | ABINIT MiB | x1.35 MiB | npw-weighted MiB" +
          (" | steady MiB | peak MiB |" if f else " |"), "|---|---|---|---|---|---|---|---|" + ("---|---|" if f else "")]
    for p in r["per_rank"]:
        L.append(f"| {p['rank']} | {','.join(map(str, p['k']))} | {','.join(map(str, p['istwfk']))} | {p['mkmem']} | "
                 f"{p['units']:.4f} | {p['abinit_MiB']:.0f} | {p['abinit_x1.35_MiB']:.0f} | {p['npw_weighted_MiB']:.0f}" +
                 (f" | {p['steady_MiB']:.0f} | {p['peak_MiB']:.0f} |" if f else " |"))
    t = r["totals_MiB"]
    L += ["", f"Totals (GiB): ABINIT {gib(t['abinit_MiB']):.1f}, x1.35 {gib(t['abinit_x1.35_MiB']):.1f}, npw-weighted "
          f"{gib(t['npw_weighted_MiB']):.1f}" + (f", steady {gib(t['steady_MiB']):.1f}, peak {gib(t['peak_MiB']):.1f}" if f else "")
          + f"; default 9-rank layout ABINIT {gib(d['abinit_total_MiB']):.1f}. Machine {r['machine']['mem_GiB']:g} GiB "
          f"+ {r['machine']['swap_GiB']:g} GiB swapfile.",
          f"Memory line (dry runs): E(mkmem) = {r['memory_fit_MiB']['F']:.3f} + mkmem x {r['memory_fit_MiB']['W_per_k']:.3f} MiB."]
    if f:
        L.append(f"Measured/estimate (SA_Cl NSCF, s3, one k per rank, estimate {f['estimate_MiB']} MiB): steady complex "
                 f"{f['steady_complex']:.4f}, steady istwfk>1 {f['steady_half']:.4f}, VmHWM master {f['hwm_master']:.4f}, "
                 f"VmHWM other ranks max {f['hwm_other_max']:.4f}. Steady = npw-weighted x steady complex; peak = E(mkmem) "
                 "x VmHWM factor (master's for rank 0); the WFK write at a chunk end is not in these factors yet.")
    return "\n".join(L) + "\n"


def cmd_check(A):
    rows, ecut = parse_abi(A.abi)
    a = parse_abo(A.abo)
    full, sto = npw_table(rows, ecut, a["kpt"], a["istwfk"])
    n, bad = check_lines(A.logs, full, sto, a["wtk"])
    print(json.dumps({"npw_full": full, "npw_stored": sto, "mpw_abo": a["mpw"], "max_stored": max(sto),
                      "lines_checked": n, "mismatches": bad}, indent=1))
    sys.exit(0 if (n and not bad and max(sto) == a["mpw"]) else 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("map")
    m.add_argument("nscf_abi")
    m.add_argument("dryrun_dir")
    m.add_argument("outdir")
    m.add_argument("--ranks-min", type=int, default=9)
    m.add_argument("--ranks-max", type=int, default=16)
    m.add_argument("--ranks", type=int)
    m.add_argument("--npw-evidence")
    m.add_argument("--rss-evidence")
    m.add_argument("--default-nscf-h", default="")
    m.add_argument("--mem-gib", type=float, default=126.0)
    m.add_argument("--swap-gib", type=float, default=64.0)
    c = sub.add_parser("check-npw")
    c.add_argument("abi")
    c.add_argument("abo")
    c.add_argument("logs", nargs="+")
    A = ap.parse_args()
    cmd_map(A) if A.cmd == "map" else cmd_check(A)


if __name__ == "__main__":
    main()
