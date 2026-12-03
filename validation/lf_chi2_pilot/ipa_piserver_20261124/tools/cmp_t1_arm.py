#!/usr/bin/env python3
"""ARM check of the A1 route (wfk_optics_fullbz) on piserver, for the LF chi(2) pilot step-1 IPA chain (verifier item
M5, 24 Nov 2026): the D2 test case T1 (reduced KDP_a; validation/optic_wfk_route/RESULT.md section T1) rerun on
piserver's aarch64 ABINIT 10.0.3 and compared with msi's x86 reference outputs of 15 Nov to print precision, plus one
LDA ground state that exercises libxc (aarch64 build: libxc 6.2.2; x86: 4.3.4; envs/locks/linux-aarch64/README.md).
The pass rule (README.md section 1.3 of validation/lf_chi2_pilot/ipa_piserver_20261124) is fixed before the run.

Runs on piserver in the runner's env 'abinit' (ncdump of that env reads the netCDF-4 files; no h5py needed) with
~/.venvs/sulfa/bin/python (numpy). Layout (ARMCHK = /data/runs/validation/lf_chi2_pilot/ipa_piserver/armchk):
  ARMCHK/runL   lda_k3_ds1.abo         LDA (ixc -1012) SCF = DS1 of inputs_step1/step1_k3.abi, 4 ranks
  ARMCHK/runF   gs, nscf_ibz (4 ranks), a1 (1 rank), optic_A1 (3 ranks): the whole T1 A1 chain on ARM
  ARMCHK/runI   a1 (1 rank) on msi's x86 nscf_ibzo_WFK (symlink), optic_A1 (3 ranks): A1 + optic isolated
  ARMCHK/refs/msi/run     msi x86 outputs (T1, 2 ranks)   ARMCHK/refs/s2_dry/step1_k3.abo   s2 x86 LDA run (4 ranks)

usage (python -I):
  cmp_t1_arm.py lda --abo ARM.abo --ref S2.abo [--json OUT]        leg L only (exit 0 pass, 3 fail)
  cmp_t1_arm.py full --armchk DIR --json OUT                        every check -> verdict JSON (exit 0 PASS, 3 FAIL)
  cmp_t1_arm.py selftest --armchk DIR                               the comparators on the references themselves
        (identity must pass) and on in-memory perturbations (each must fail); exit 0 if the tool behaves
  cmp_t1_arm.py placement --json VERDICT --set GO|HOLD --reason TEXT  the lead's placement decision (dated record)
The verdict (correctness) and the placement (speed: GO if the IPA chain is projected to take <= 48 h on piserver)
are separate keys of the verdict JSON; every LFC2-KDPa1-ipa_* job requires verdict PASS and placement GO.
Environment: NCDUMP (default 'ncdump').
"""
import argparse
import glob
import hashlib
import json
import os
import re
import subprocess
import sys

import numpy as np

NCDUMP = os.environ.get("NCDUMP", "ncdump")
NBS = 96            # nband_sum of optic_A1.in (T1); bands compared in eigenvalues and matrix elements
LIM = {"etot_Ha": 1e-8, "eig_Ha": 1e-10, "h1_rel": 1e-6, "blocknorm_rel": 1e-6, "text_rel": 1e-6, "nc_rel": 1e-6,
       "kpt_abs": 1e-12, "echo_rel": 1e-9, "wmesh_rel": 1e-12, "symzero_frac": 1e-6, "degen_Ha": 1e-5}
TYPES = ("linopt", "ChiTotRe", "ChiTotIm", "ChiRe", "ChiIm", "ChiReDec", "ChiImDec", "ChiAbs")
NC_ARRAYS = ("linopt_epsilon", "shg_inter2w", "shg_inter1w", "shg_intra2w", "shg_intra1w", "shg_intra1wS",
             "shg_chi2tot")
# memory projection of the IPA ipa_a1 at 1 rank (information only). Sources: T2 A1 on s3, 6 ranks:
# /root/sulfa-nlo-archive/skdt2/s3/validation/optic_wfk_route/T2_KDP_a_g96/run/a1.abi.time (Maximum resident set
# size 14206912 kB) and a1.abi.log l.924 ("Memory allocated for Fourier components u(G): 2216.7 [Mb]", rank 0).
T2_A1 = {"peak_kB": 14206912, "ranks": 6, "wfd_rank_MiB": 2216.7}
# echoed variables that must be present in both runs and equal (gate); every other variable that the ARM run echoes is
# compared too and reported (echo_other_mismatch, information): the etotal check is the physics gate
REQUIRED_ECHO = ("acell", "ecut", "ixc", "kpt", "natom", "nband", "ngfft", "nkpt", "nsym", "rprim", "tolvrs", "typat",
                 "xred", "znucl")


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def isnum(t):
    try:
        float(t)
        return True
    except ValueError:
        return False


# ----------------------------------------------------------------------------------------------- netCDF via ncdump
def ncvars(path, names):
    """{name: ndarray} for the numeric variables `names` of a netCDF file, read with `ncdump -p 9,17 -v`.
    Doubles are printed with 17 significant digits, which round-trips IEEE doubles exactly."""
    out = subprocess.run([NCDUMP, "-p", "9,17", "-v", ",".join(names), path], capture_output=True, text=True)
    if out.returncode != 0:
        raise RuntimeError(f"ncdump {path}: {out.stderr.strip()[:300]}")
    txt = out.stdout
    head, data = txt.split("\ndata:\n", 1)
    dims = {m.group(1): int(m.group(2)) for m in re.finditer(r"^\s*(\w+) = (\d+) ;", head.split("variables:")[0], re.M)}
    for m in re.finditer(r"^\s*(\w+) = UNLIMITED ; // \((\d+) currently\)", head, re.M):
        dims[m.group(1)] = int(m.group(2))
    res = {}
    for n in names:
        m = re.search(r"^\s*(?:double|float|int|short|int64)\s+" + re.escape(n) + r"(?:\(([^)]*)\))?\s*;", head, re.M)
        if not m:
            raise KeyError(f"{path}: no numeric variable {n}")
        shape = tuple(dims[d.strip()] for d in m.group(1).split(",")) if m.group(1) else ()
        v = re.search(r"^\s*" + re.escape(n) + r" =\s*(.*?)\s*;\s*$", data, re.M | re.S)
        if not v:
            raise KeyError(f"{path}: no data for {n}")
        tok = [t.strip() for t in v.group(1).replace("\n", " ").split(",") if t.strip()]
        arr = np.array([np.nan if t == "_" else float(t) for t in tok], dtype=float)
        if arr.size != int(np.prod(shape)):
            raise ValueError(f"{path}: {n} has {arr.size} values for shape {shape}")
        res[n] = arr.reshape(shape)
    return res


# ----------------------------------------------------------------------------------------------------------- abo
def read(p):
    with open(p, errors="replace") as f:
        return f.read()


def last_etot(section):                 # = analyse_step1.last_etot
    e = re.findall(r"^ ETOT\s+\d+\s+(-?\d+\.\d+)", section, flags=re.M)
    return float(e[-1]) if e else None


def ds1_section(txt):
    """multi-dataset .abo: the text of dataset 1 (up to '== DATASET  2'); single dataset: the whole run part"""
    if "== DATASET  1 " in txt:
        s = txt.split("== DATASET  1 ", 1)[1]
        return s.split("== DATASET  2 ", 1)[0]
    return txt


def converged(section):
    m = re.findall(r"At SCF step\s+\d+\s+vres2\s+=\s+([0-9.E+-]+) < tolvrs=\s*([0-9.E+-]+) =>converged", section)
    return [(float(a), float(b)) for a, b in m]


def dims_line(section):
    m = re.search(r"mpw =\s+(\d+)\s+nfft =\s+(\d+)\s+nkpt =\s+(\d+)", section)
    return [int(x) for x in m.groups()] if m else None


def echo_vars(txt):
    """the '-outvars: echo values of preprocessed input variables' block as {name: [tokens]}"""
    key = "-outvars: echo values of preprocessed input variables"
    if key not in txt:
        return None
    blk = txt.split(key, 1)[1].split("\n", 1)[1].split("\n=====", 1)[0]
    res, cur = {}, None
    for line in blk.splitlines():
        if not line.strip():
            continue
        s = line[1:] if line[:1] in "-+P" else line
        t = s.split()
        if re.match(r"^[A-Za-z_][A-Za-z0-9_]*$", t[0]):
            cur = t[0]
            res[cur] = t[1:]
        elif cur:
            res[cur] += t
    return res


def ds1_resolved(ev):
    """multi-dataset echo -> the values that apply to dataset 1 (suffix 1, else the unsuffixed global value)"""
    res, glob_ = {}, {}
    for n, v in ev.items():
        m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*?[A-Za-z_])(\d+)$", n)
        if m:
            if int(m.group(2)) == 1:
                res[m.group(1)] = v
        else:
            glob_[n] = v
    for n, v in glob_.items():
        res.setdefault(n, v)
    return res


def tok_equal(a, b):
    if len(a) != len(b):
        return False
    for x, y in zip(a, b):
        if isnum(x) and isnum(y):
            fx, fy = float(x), float(y)
            if abs(fx - fy) > LIM["echo_rel"] * max(1.0, abs(fy)):
                return False
        elif x.lower() != y.lower():
            return False
    return True


def check_lda(arm_abo, ref_abo):
    """leg L: the LDA (libxc) SCF on ARM against DS1 of the s2 x86 dry run (same input, see make_ipa_piserver.py)"""
    a, r = read(arm_abo), read(ref_abo)
    sa, sr = ds1_section(a), ds1_section(r)
    ea, er = last_etot(sa), last_etot(sr)
    ca, cr = converged(sa), converged(sr)
    va, vr = echo_vars(a), echo_vars(r)
    res = {"arm_abo": arm_abo, "arm_md5": md5(arm_abo), "ref_abo": ref_abo, "ref_md5": md5(ref_abo),
           "completed": "Calculation completed." in a, "version_10_0_3": ".Version 10.0.3 of ABINIT" in a,
           "E_arm_Ha": ea, "E_ref_Ha": er, "dE_Ha": (ea - er) if ea is not None and er is not None else None,
           "converged_arm": ca, "converged_ref": cr, "mpw_nfft_nkpt": [dims_line(a), dims_line(r)],
           "libxc_lines_arm_log": None}
    log = os.path.join(os.path.dirname(arm_abo), os.path.basename(arm_abo)[:-4] + ".abi.log")
    if os.path.isfile(log):
        res["libxc_lines_arm_log"] = sorted({l.strip() for l in read(log).splitlines() if "libxc" in l.lower()})[:10]
    mism, other, missing_ref, req = [], [], [], list(REQUIRED_ECHO)
    if va is None or vr is None:
        mism.append("echo block missing")
    else:
        rr, va = ds1_resolved(vr), ds1_resolved(va)       # the ARM run is single-dataset: unchanged by this
        for n, v in va.items():
            if n not in rr:
                missing_ref.append(n)
            elif not tok_equal(v, rr[n]):
                (mism if n in REQUIRED_ECHO else other).append(
                    {"var": n, "arm": " ".join(v)[:120], "ref_DS1": " ".join(rr[n])[:120]})
        req = [n for n in REQUIRED_ECHO if n not in va or n not in rr]
        res["echo_ref_DS1_only"] = sorted(set(rr) - set(va))
    res.update(echo_mismatch=mism, echo_other_mismatch=other, echo_arm_vars_not_in_ref=missing_ref,
               echo_required_missing=req)
    ok = (res["completed"] and res["version_10_0_3"] and res["dE_Ha"] is not None
          and abs(res["dE_Ha"]) <= LIM["etot_Ha"] and bool(ca) and ca[-1][0] < ca[-1][1] and bool(cr)
          and res["mpw_nfft_nkpt"][0] == res["mpw_nfft_nkpt"][1] and res["mpw_nfft_nkpt"][0] is not None
          and not mism and not req)
    res["limit_Ha"] = LIM["etot_Ha"]
    res["pass"] = bool(ok)
    return res


def check_gs(arm_abo, ref_abo):
    a, r = read(arm_abo), read(ref_abo)
    ea, er = last_etot(a), last_etot(r)
    ca = converged(a)
    res = {"arm_abo": arm_abo, "E_arm_Ha": ea, "E_ref_Ha": er,
           "dE_Ha": (ea - er) if ea is not None and er is not None else None, "converged_arm": ca,
           "completed": "Calculation completed." in a, "mpw_nfft_nkpt": [dims_line(a), dims_line(r)]}
    res["pass"] = bool(res["completed"] and res["dE_Ha"] is not None and abs(res["dE_Ha"]) <= LIM["etot_Ha"] and ca
                       and ca[-1][0] < ca[-1][1] and res["mpw_nfft_nkpt"][0] == res["mpw_nfft_nkpt"][1])
    return res


def residm(txt):
    return [float(x) for x in re.findall(r"residm:\s*([0-9.E+-]+)", txt)]


def check_nscf(arm_dir, ref_dir, eig=None):
    a = read(os.path.join(arm_dir, "nscf_ibz.abo"))
    ra = residm(a)
    if eig is None:
        A = ncvars(os.path.join(arm_dir, "nscf_ibzo_EIG.nc"), ["Eigenvalues", "Kptns"])
        R = ncvars(os.path.join(ref_dir, "nscf_ibzo_EIG.nc"), ["Eigenvalues", "Kptns"])
    else:
        A, R = eig
    de = float(np.abs(A["Eigenvalues"][..., :NBS] - R["Eigenvalues"][..., :NBS]).max())
    dk = float(np.abs(A["Kptns"] - R["Kptns"]).max())
    res = {"completed": "Calculation completed." in a, "residm_arm": ra, "eig_max_abs_diff_Ha_bands_le_96": de,
           "eig_max_abs_diff_Ha_all_bands": float(np.abs(A["Eigenvalues"] - R["Eigenvalues"]).max()),
           "kpt_max_abs_diff": dk}
    res["pass"] = bool(res["completed"] and ra and max(ra) <= 1e-20 and de <= LIM["eig_Ha"] and dk <= LIM["kpt_abs"])
    return res


# ----------------------------------------------------------------------------------------------------------- EVK
def read_evk(d, i):
    v = ncvars(os.path.join(d, f"a1o_{i}_EVK.nc"), ["h1_matrix_elements", "eigenvalues",
                                                     "reduced_coordinates_of_kpoints"])
    h = v["h1_matrix_elements"]
    return {"h1": h[..., 0] + 1j * h[..., 1], "eig": v["eigenvalues"], "kpt": v["reduced_coordinates_of_kpoints"]}


def groups(e, tol):
    g, cur = [], [0]
    for b in range(1, len(e)):
        if abs(e[b] - e[cur[-1]]) < tol:
            cur.append(b)
        else:
            g.append(cur)
            cur = [b]
    g.append(cur)
    return g


def blocknorms(h, e, nbs):
    """per k: ||h[I,J]||_F over the degenerate groups I, J of e (groups wholly within bands < nbs)"""
    out = []
    for k in range(h.shape[0]):
        gs = [g for g in groups(e[k], LIM["degen_Ha"]) if g[-1] < nbs]
        G = np.zeros((len(gs), h.shape[-1]))
        for a, g in enumerate(gs):
            G[a, g] = 1.0
        out.append(np.sqrt(G @ (np.abs(h[k]) ** 2) @ G.T))
    return out


def cmp_evk(T, R, elementwise):
    """T, R: read_evk dicts of one direction (nsppol 1)"""
    res = {"kpt_max_abs_diff": float(np.abs(T["kpt"] - R["kpt"]).max()), "nk": int(R["kpt"].shape[0]),
           "eig_max_abs_diff_Ha_bands_le_96": float(np.abs(T["eig"][..., :NBS] - R["eig"][..., :NBS]).max())}
    ht, hr = T["h1"][0], R["h1"][0]
    hmax = float(np.abs(hr[:, :NBS, :NBS]).max())
    res["h1_elementwise_rel_bands_le_96"] = float(np.abs(ht[:, :NBS, :NBS] - hr[:, :NBS, :NBS]).max() / hmax)
    bt, br = blocknorms(ht, R["eig"][0], NBS), blocknorms(hr, R["eig"][0], NBS)
    num = max(float(np.abs(x - y).max()) for x, y in zip(bt, br))
    den = max(float(y.max()) for y in br)
    res["blocknorm_rel_bands_le_96"] = num / den
    ok = (res["kpt_max_abs_diff"] <= LIM["kpt_abs"] and res["eig_max_abs_diff_Ha_bands_le_96"] <= LIM["eig_Ha"]
          and res["blocknorm_rel_bands_le_96"] <= LIM["blocknorm_rel"])
    if elementwise:
        ok = ok and res["h1_elementwise_rel_bands_le_96"] <= LIM["h1_rel"]
    res["gate"] = "elementwise + blocknorm" if elementwise else "blocknorm (gauge-invariant; states recomputed on ARM)"
    res["pass"] = bool(ok)
    return res


# ----------------------------------------------------------------------------------------------- optic text files
def optic_files(d, stem):
    out = {}
    for p in glob.glob(os.path.join(d, stem + "_*.out")):
        m = re.match(re.escape(stem) + r"_(\d{4}_\d{4}(?:_\d{4})?)-(\w+)\.out$", os.path.basename(p))
        if m and m.group(2) in TYPES:
            out[(m.group(2), m.group(1))] = p
    return out


def rows(path):
    """numeric rows as token lists, each prefixed by its block index (a block ends at a non-numeric line)"""
    out, blk, prev = [], 0, False
    for line in open(path):
        s = line.split()
        if s and not s[0].startswith("#") and all(isnum(t) for t in s):
            out.append([blk] + s)
            prev = True
        elif prev:
            blk += 1
            prev = False
    return out


def parse_optic(files):
    P = {}
    for key, p in files.items():
        r = rows(p)
        P[key] = {"rows": r, "blk": np.array([x[0] for x in r]),
                  "E": [x[1] for x in r], "V": np.array([[float(t) for t in x[2:]] for x in r])}
    return P


def cmp_optic_text(T, R):
    """T, R: parse_optic of test and reference. Per file type, block and value column: tol = 1e-6 x max|ref| of the
    component; for components zero by symmetry (max|ref| < 1e-6 x the largest component of that type, block and
    column) tol = 1e-6 x that largest value. Energy column identical as printed."""
    res = {"files_ref": len(R), "files_test": len(T), "missing": sorted("_".join(k) for k in set(R) - set(T)),
           "extra": sorted("_".join(k) for k in set(T) - set(R)), "structure_errors": [], "energy_column_diffs": 0,
           "worst_ratio": 0.0, "worst": None, "files_identical_as_printed": 0, "per_type": {}}
    for typ in TYPES:
        keys = sorted(k for k in R if k[0] == typ)
        if not keys:
            continue
        nb = int(R[keys[0]]["blk"].max()) + 1
        nc = R[keys[0]]["V"].shape[1]
        tmax = np.zeros((nb, nc))
        for k in keys:
            for b in range(nb):
                sel = R[k]["blk"] == b
                tmax[b] = np.maximum(tmax[b], np.abs(R[k]["V"][sel]).max(axis=0))
        worst_t = 0.0
        for k in keys:
            if k not in T:
                continue
            a, r = T[k], R[k]
            if a["V"].shape != r["V"].shape or not np.array_equal(a["blk"], r["blk"]):
                res["structure_errors"].append("_".join(k))
                continue
            if not (np.isfinite(a["V"]).all() and np.isfinite(r["V"]).all()):   # NaN/Inf: max() would hide them
                res["structure_errors"].append("_".join(k) + " (non-finite value)")
                continue
            res["energy_column_diffs"] += sum(x != y for x, y in zip(a["E"], r["E"]))
            if all(x[1:] == y[1:] for x, y in zip(a["rows"], r["rows"])):
                res["files_identical_as_printed"] += 1
            for b in range(nb):
                sel = r["blk"] == b
                d = np.abs(a["V"][sel] - r["V"][sel]).max(axis=0)
                cm = np.abs(r["V"][sel]).max(axis=0)
                tol = np.where(cm >= LIM["symzero_frac"] * tmax[b], LIM["text_rel"] * cm, LIM["text_rel"] * tmax[b])
                for c in range(nc):
                    q = 0.0 if d[c] == 0 else (float(d[c] / tol[c]) if tol[c] > 0 else float("inf"))
                    worst_t = max(worst_t, q)
                    if q > res["worst_ratio"]:
                        res["worst_ratio"] = q
                        res["worst"] = {"file": "_".join(k), "block": b, "value_column": c + 1,
                                        "max_abs_diff": float(d[c]), "tol": float(tol[c]),
                                        "symmetry_zero": bool(cm[c] < LIM["symzero_frac"] * tmax[b][c])}
        res["per_type"][typ] = worst_t
    res["pass"] = bool(not res["missing"] and not res["structure_errors"] and res["energy_column_diffs"] == 0
                       and res["files_test"] == res["files_ref"] and res["worst_ratio"] <= 1.0)
    return res


def read_optic_nc(path):
    return ncvars(path, ["wmesh", "linopt_components", "shg_components"] + list(NC_ARRAYS))


def cmp_optic_nc(T, R):
    res = {"arrays": {}}
    ok = bool(np.array_equal(T["linopt_components"], R["linopt_components"])
              and np.array_equal(T["shg_components"], R["shg_components"]))
    res["components_equal"] = ok
    w = float(np.abs(T["wmesh"] - R["wmesh"]).max() / np.abs(R["wmesh"]).max())
    res["wmesh_rel"] = w
    ok = ok and w <= LIM["wmesh_rel"]
    for n in NC_ARRAYS:
        m = float(np.abs(R[n]).max())
        d = float(np.abs(T[n] - R[n]).max())
        q = d / m if m > 0 else (0.0 if d == 0 else float("inf"))
        res["arrays"][n] = q
        ok = ok and q <= LIM["nc_rel"]
    res["worst_rel"] = max(res["arrays"].values())
    res["pass"] = bool(ok)
    return res


# ----------------------------------------------------------------------------------------------------- run facts
def time_facts(p):
    if not os.path.isfile(p):
        return None
    t = read(p)
    g = lambda rx: (re.search(rx, t).group(1) if re.search(rx, t) else None)  # noqa: E731
    return {"wall": g(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)"),
            "maxrss_kB": int(g(r"Maximum resident set size \(kbytes\): (\d+)") or 0),
            "summed_rss_peak_kB": int(g(r"summed_rss_peak_kB=(\d+)") or 0),
            "summed_swap_peak_kB": int(g(r"summed_swap_peak_kB=(\d+)") or 0),
            "summed_rss_swap_peak_kB": int(g(r"summed_rss_swap_peak_kB=(\d+)") or 0)}


def wfd_MiB(log):
    if not os.path.isfile(log):
        return None
    m = re.findall(r"Memory allocated for Fourier components u\(G\):\s+([0-9.]+) \[Mb\]", read(log))
    return float(m[0]) if m else None


def a1_memory(arm, ref):
    """information: A1 peak memory at 1 rank (ARM, T1) vs 2 ranks (msi, T1), and the projection for the IPA A1 at
    1 rank: peak_1 = T2 peak (6 ranks) + (1 - 1/6) x f x W_T2, f = measured fraction of the wavefunction store W that
    one rank holds beyond its 1/P share (f = 1 if each rank holds exactly its k share)"""
    tr = time_facts(os.path.join(ref, "a1.abi.time"))
    ta = time_facts(os.path.join(arm, "a1.abi.time"))
    w_ref = wfd_MiB(os.path.join(ref, "a1.abi.log"))
    w_arm = wfd_MiB(os.path.join(arm, "a1.abi.log"))
    out = {"msi_2rank_maxrss_kB": tr and tr["maxrss_kB"], "msi_wfd_rank_MiB": w_ref,
           "arm_1rank_maxrss_kB": ta and ta["maxrss_kB"], "arm_1rank_rss_swap_peak_kB": ta and ta["summed_rss_swap_peak_kB"],
           "arm_wfd_MiB": w_arm}
    if tr and ta and w_ref:
        W1 = 2 * w_ref * 1024.0                                  # kB, whole T1 store (2 ranks x share)
        pred1 = tr["maxrss_kB"] - w_ref * 1024.0 + W1           # 1-rank T1 peak if the store moves onto one rank
        f = (ta["maxrss_kB"] - tr["maxrss_kB"]) / (W1 / 2.0)
        W2 = T2_A1["ranks"] * T2_A1["wfd_rank_MiB"] * 1024.0
        out.update(T1_1rank_predicted_kB=round(pred1), T1_1rank_measured_over_predicted=ta["maxrss_kB"] / pred1,
                   f_measured=f, T2_A1_6rank_peak_kB=T2_A1["peak_kB"], T2_store_kB=round(W2),
                   IPA_A1_1rank_projected_kB_f1=round(T2_A1["peak_kB"] + (1 - 1 / T2_A1["ranks"]) * W2),
                   IPA_A1_1rank_projected_kB_fmeasured=round(T2_A1["peak_kB"] + (1 - 1 / T2_A1["ranks"]) * f * W2),
                   note="cross-machine (ARM 1 rank vs x86 2 ranks); the 28,000,000 kB guard of ipa_a1 is the stop")
    return out


def wall_s(t):
    """GNU time 'h:mm:ss' or 'm:ss(.ss)' -> seconds"""
    if not t:
        return None
    p = [float(x) for x in t.split(":")]
    return p[0] * 3600 + p[1] * 60 + p[2] if len(p) == 3 else p[0] * 60 + p[1]


# IPA chain on piserver: projected wall from the measured ARM/msi core-time ratios of the same T1 step types and T2's
# walls on n2 (s3, 6 ranks; validation/optic_wfk_route/RESULT.md T2 table, run/*.time): gs 852 s, nscf_ibz 14,370 s,
# A1 1,238 s (unfold 231 s on the master alone, the A4 step-1 time, + compute_ddk on 6 ranks), optic A1 2,572 s.
# C_MSI_N2 = msi core time / n2 core time for the same work (est. 0.6-0.8: no common job; msi ~ a t2d core per
# b5_own_hw README section 2, t2d faster than n2); the placement rule uses the upper end (slower msi = longer ARM).
# OPTIC_SET = (nbs440 18 SHG + nbs330 + nbs220 with 5 SHG each) / one 18-component run, est. 1.45 (EVK read ~11 % of
# T2's optic, R_lin 289 of 2,697 s; SHG work x 5/18 x (nbs/440)^2).
T2_WALL = {"gs": 852.0, "nscf": 14370.0, "a1_unfold": 231.0, "a1": 1238.0, "optic": 2572.0}
C_MSI_N2 = (0.6, 0.7, 0.8)
OPTIC_SET = 1.45
IPA_RANKS = {"gs": 4, "nscf": 4, "a1": 1, "optic": 3}
PLACEMENT_LIMIT_H = 48.0


def speed_projection(base):
    ref = os.path.join(base, "refs", "msi", "run")
    F, I = os.path.join(base, "runF"), os.path.join(base, "runI")
    pairs = {"gs": (os.path.join(F, "gs.abi.time"), os.path.join(ref, "gs.abi.time"), 4),
             "nscf": (os.path.join(F, "nscf_ibz.abi.time"), os.path.join(ref, "nscf_ibz.abi.time"), 4),
             "a1": (os.path.join(I, "a1.abi.time"), os.path.join(ref, "a1.abi.time"), 1),
             "optic": (os.path.join(I, "optic_A1.in.time"), os.path.join(ref, "optic_A1.in.time"), 3)}
    r, walls = {}, {}
    for k, (pa, pr, na) in pairs.items():
        ta, tr = wall_s((time_facts(pa) or {}).get("wall")), wall_s((time_facts(pr) or {}).get("wall"))
        walls[k] = {"arm_s": ta, "arm_ranks": na, "msi_s": tr, "msi_ranks": 2}
        r[k] = (ta * na) / (tr * 2) if ta and tr else None
    out = {"core_time_ratio_arm_over_msi": r, "T1_walls": walls, "T2_walls_n2_6ranks_s": T2_WALL,
           "C_msi_over_n2": C_MSI_N2, "optic_set_factor": OPTIC_SET, "limit_h": PLACEMENT_LIMIT_H}
    if any(v is None for v in r.values()):
        out["projected_h"] = None
        return out
    proj = {}
    for c in C_MSI_N2:
        a1cs = T2_WALL["a1_unfold"] + (T2_WALL["a1"] - T2_WALL["a1_unfold"]) * 6
        p = {"gs": T2_WALL["gs"] * 6 * c * r["gs"] / IPA_RANKS["gs"],
             "nscf_ibz": T2_WALL["nscf"] * 6 * c * r["nscf"] / IPA_RANKS["nscf"],
             "a1 (no swap overhead)": a1cs * c * r["a1"] / IPA_RANKS["a1"],
             "optic x3": T2_WALL["optic"] * 6 * c * r["optic"] / IPA_RANKS["optic"] * OPTIC_SET}
        proj[f"c={c}"] = {k: round(v / 3600, 2) for k, v in p.items()}
        proj[f"c={c}"]["total"] = round(sum(p.values()) / 3600, 2)
    out["projected_h"] = proj
    return out


def throttled():
    try:
        return subprocess.run(["vcgencmd", "get_throttled"], capture_output=True, text=True, timeout=20).stdout.strip()
    except Exception as e:  # noqa: BLE001
        return f"n/a ({e.__class__.__name__})"


# ------------------------------------------------------------------------------------------------------------ full
def full(base):
    ref = os.path.join(base, "refs", "msi", "run")
    s2 = os.path.join(base, "refs", "s2_dry", "step1_k3.abo")
    L, F, I = (os.path.join(base, x) for x in ("runL", "runF", "runI"))
    C, fails = {}, []

    def put(name, fn):
        try:
            C[name] = fn()
        except Exception as e:  # noqa: BLE001
            C[name] = {"pass": False, "error": f"{e.__class__.__name__}: {e}"}
        if not C[name].get("pass"):
            fails.append(name)

    # A. completion
    def completion():
        abos = [os.path.join(L, "lda_k3_ds1.abo")] + [os.path.join(F, f) for f in ("gs.abo", "nscf_ibz.abo", "a1.abo")] \
            + [os.path.join(I, "a1.abo")]
        done = {p: os.path.isfile(p) and "Calculation completed." in read(p) for p in abos}
        olog = {d: os.path.isfile(os.path.join(d, "optic_A1.in.log")) and
                "overall_wall_time" in read(os.path.join(d, "optic_A1.in.log")) for d in (F, I)}
        memk = sorted(glob.glob(os.path.join(base, "run*", "*.memkill")))
        nref = len(glob.glob(os.path.join(ref, "optic_A1_*")))
        nout = {d: len(glob.glob(os.path.join(d, "optic_A1_*"))) for d in (F, I)}
        return {"abo_completed": done, "optic_log_completed": olog, "memkill_files": memk, "optic_files_ref": nref,
                "optic_files": nout, "pass": all(done.values()) and all(olog.values()) and not memk
                and all(n == nref == 133 for n in nout.values())}
    put("A_completion", completion)
    # B. LDA / libxc
    put("B_lda_libxc", lambda: check_lda(os.path.join(L, "lda_k3_ds1.abo"), s2))
    # C. ARM ground state and NSCF (leg F)
    put("C1_gs_F", lambda: check_gs(os.path.join(F, "gs.abo"), os.path.join(ref, "gs.abo")))
    put("C2_nscf_F", lambda: check_nscf(F, ref))
    # D. A1 EVK
    R = {i: read_evk(ref, i) for i in (1, 2, 3)}
    for leg, d, elem in (("I", I, True), ("F", F, False)):
        for i in (1, 2, 3):
            put(f"D_evk_{leg}_dir{i}", lambda d=d, i=i, elem=elem: cmp_evk(read_evk(d, i), R[i], elem))
    # E, F. optic outputs
    OR = parse_optic(optic_files(ref, "optic_A1"))
    NR = read_optic_nc(os.path.join(ref, "optic_A1_OPTIC.nc"))
    for leg, d in (("I", I), ("F", F)):
        put(f"E_optic_text_{leg}", lambda d=d: cmp_optic_text(parse_optic(optic_files(d, "optic_A1")), OR))
        put(f"F_optic_nc_{leg}", lambda d=d: cmp_optic_nc(read_optic_nc(os.path.join(d, "optic_A1_OPTIC.nc")), NR))
    # H. the ncdump port of starspread.py (used by ipa_check.py for G6) reproduces starspread.py on msi's T1 reference
    def starspread_port():
        tool = os.path.join(os.path.dirname(os.path.abspath(__file__)), "starspread_nc.py")
        run = lambda p: subprocess.run([sys.executable, "-I", tool, p, str(NBS)], capture_output=True,  # noqa: E731
                                       text=True, check=True).stdout.strip()
        got = run(os.path.join(ref, "ddk_xo_EVK.nc"))
        want = read(os.path.join(base, "refs", "msi", "starspread_R.txt.msi")).strip()
        a1 = {leg: run(os.path.join(d, "a1o_1_EVK.nc")) for leg, d in (("I", I), ("F", F))}
        return {"got": got, "want_starspread_py": want, "a1_legs": a1,
                "pass": got.split(": ", 1)[1] == want.split(": ", 1)[1]}
    put("H_starspread_port", starspread_port)
    # G. information (not gates)
    info = {"a1o_WFK_md5": {}, "times": {}, "a1_memory": None, "vcgencmd_get_throttled": throttled()}
    rec = [l.split() for l in read(os.path.join(base, "refs", "msi", "outputs.md5.msi")).splitlines() if l.strip()]
    info["a1o_WFK_md5"]["msi_record"] = dict((p, m) for m, p in rec).get("./run/a1o_WFK")
    for leg, d in (("I", I), ("F", F)):
        p = os.path.join(d, "a1o_WFK")
        info["a1o_WFK_md5"][leg] = md5(p) if os.path.isfile(p) else None
    for d, names in ((L, ["lda_k3_ds1.abi"]), (F, ["gs.abi", "nscf_ibz.abi", "a1.abi", "optic_A1.in"]),
                     (I, ["a1.abi", "optic_A1.in"]), (ref, ["gs.abi", "nscf_ibz.abi", "a1.abi", "optic_A1.in"])):
        for n in names:
            info["times"][os.path.relpath(os.path.join(d, n), base)] = time_facts(os.path.join(d, n + ".time"))
    try:
        info["a1_memory"] = {"I": a1_memory(I, ref), "F": a1_memory(F, ref)}
    except Exception as e:  # noqa: BLE001
        info["a1_memory"] = {"error": str(e)}
    tool = os.path.abspath(__file__)
    verdict = "PASS" if not fails else "FAIL"
    # placement (separate from the verdict): the IPA chain starts on piserver only if its projected wall at the slow
    # end of C_MSI_N2 is <= PLACEMENT_LIMIT_H (README 3.2); otherwise HOLD and the lead decides (RUN.md step 6)
    try:
        sp = speed_projection(base)
    except Exception as e:  # noqa: BLE001
        sp = {"projected_h": None, "error": str(e)}
    info["ipa_speed_projection"] = sp
    tot = sp["projected_h"][f"c={C_MSI_N2[-1]}"]["total"] if sp.get("projected_h") else None
    placement = "GO" if verdict == "PASS" and tot is not None and tot <= PLACEMENT_LIMIT_H else "HOLD"
    return {"verdict": verdict, "placement": placement, "placement_basis_h": tot, "failed_checks": fails,
            "limits": LIM, "nband_compared": NBS, "checks": C, "info": info, "tool": tool, "tool_md5": md5(tool),
            "base": base}


def set_placement(path, value, reason):
    """the lead's decision after a HOLD (or to stop a GO): rewrites 'placement' with a dated record"""
    r = json.load(open(path))
    if value == "GO" and r.get("verdict") != "PASS":
        sys.exit("refused: the ARM check verdict is not PASS")
    import datetime
    r.setdefault("placement_history", []).append({"from": r.get("placement"), "to": value, "reason": reason,
                                                  "utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")})
    r["placement"] = value
    with open(path + ".tmp", "w") as f:
        json.dump(r, f, indent=1, default=str)
    os.replace(path + ".tmp", path)
    print(f"placement -> {value} ({reason})")


# -------------------------------------------------------------------------------------------------------- selftest
def selftest(base):
    """identity on the references must pass; each perturbation must fail"""
    ref = os.path.join(base, "refs", "msi", "run")
    s2 = os.path.join(base, "refs", "s2_dry", "step1_k3.abo")
    res = {}
    lda = check_lda(s2, s2)
    res["lda_identity_pass"] = lda["pass"]                    # the s2 multi-dataset run against itself
    import tempfile
    t = read(s2)
    sec = ds1_section(t)
    e = re.findall(r"^ ETOT\s+\d+\s+(-?\d+\.\d+)", sec, flags=re.M)[-1]
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "lda_k3_ds1.abo")
        i = t.index("== DATASET  1 ") + t[t.index("== DATASET  1 "):].rindex(" ETOT", 0, len(sec))
        j = t.index(e, i)
        open(p, "w").write(t[:j] + f"{float(e) + 2e-8:.11f}" + t[j + len(e):])
        res["lda_etot_perturbation_fails"] = not check_lda(p, s2)["pass"]
    R = {i: read_evk(ref, i) for i in (1, 2, 3)}
    res["evk_identity_pass"] = all(cmp_evk(R[i], R[i], True)["pass"] for i in (1, 2, 3))
    P = dict(R[1])
    P["h1"] = R[1]["h1"].copy()
    P["h1"][0, 3, 10, 20] += 3e-6 * np.abs(R[1]["h1"][0, :, :NBS, :NBS]).max()
    res["evk_elementwise_perturbation_fails"] = not cmp_evk(P, R[1], True)["pass"]
    P2 = dict(R[1])
    P2["eig"] = R[1]["eig"].copy()
    P2["eig"][0, 5, 30] += 5e-10
    res["evk_eigenvalue_perturbation_fails"] = not cmp_evk(P2, R[1], False)["pass"]
    P3 = dict(R[1])
    P3["h1"] = R[1]["h1"].copy()
    P3["h1"][0, 7, :NBS, 40] *= 1.0 + 1e-5                    # changes a block norm by 1e-5 relative
    res["evk_blocknorm_perturbation_fails"] = not cmp_evk(P3, R[1], False)["pass"]
    O = parse_optic(optic_files(ref, "optic_A1"))
    res["optic_text_files"] = len(O)
    res["optic_text_identity_pass"] = cmp_optic_text(O, O)["pass"] and len(O) == 132
    k = ("ChiTotRe", "0003_0001_0001")
    Q = {kk: dict(vv) for kk, vv in O.items()}
    Q[k]["V"] = O[k]["V"].copy()
    i = int(np.abs(O[k]["V"][:, 1]).argmax())
    Q[k]["V"][i, 1] += 2.5e-6 * abs(O[k]["V"][i, 1])
    res["optic_text_perturbation_fails"] = not cmp_optic_text(Q, O)["pass"]
    Qn = {kk: dict(vv) for kk, vv in O.items()}
    Qn[k]["V"] = O[k]["V"].copy()
    Qn[k]["V"][i, 1] = np.nan                                  # a NaN printed by the ARM run must fail
    res["optic_text_nonfinite_fails"] = not cmp_optic_text(Qn, O)["pass"]
    kz = ("ChiTotRe", "0001_0001_0001")                       # 111: zero by mm2 symmetry
    Z = {kk: dict(vv) for kk, vv in O.items()}
    Z[kz]["V"] = O[kz]["V"].copy()
    big = max(np.abs(O[kk]["V"][:, 1]).max() for kk in O if kk[0] == "ChiTotRe")
    Z[kz]["V"][100, 1] += 2e-6 * big
    res["optic_text_symzero_perturbation_fails"] = not cmp_optic_text(Z, O)["pass"]
    res["optic_symzero_ref_max_abs"] = float(np.abs(O[kz]["V"]).max())
    N = read_optic_nc(os.path.join(ref, "optic_A1_OPTIC.nc"))
    res["optic_nc_identity_pass"] = cmp_optic_nc(N, N)["pass"]
    M = dict(N)
    M["shg_chi2tot"] = N["shg_chi2tot"].copy()
    M["shg_chi2tot"].flat[int(np.abs(N["shg_chi2tot"]).argmax())] *= 1 + 2e-6
    res["optic_nc_perturbation_fails"] = not cmp_optic_nc(M, N)["pass"]
    E = ncvars(os.path.join(ref, "nscf_ibzo_EIG.nc"), ["Eigenvalues", "Kptns"])
    res["nscf_eig_identity_maxdiff"] = float(np.abs(E["Eigenvalues"] - E["Eigenvalues"]).max())
    g = check_gs(os.path.join(ref, "gs.abo"), os.path.join(ref, "gs.abo"))
    res["gs_identity_pass"] = g["pass"]
    res["pass"] = all(v for kk, v in res.items() if kk.endswith(("_pass", "_fails"))) and \
        res["nscf_eig_identity_maxdiff"] == 0.0
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("lda")
    p.add_argument("--abo", required=True)
    p.add_argument("--ref", required=True)
    p.add_argument("--json")
    p = sub.add_parser("full")
    p.add_argument("--armchk", required=True)
    p.add_argument("--json", required=True)
    p = sub.add_parser("selftest")
    p.add_argument("--armchk", required=True)
    p = sub.add_parser("placement")
    p.add_argument("--json", required=True)
    p.add_argument("--set", required=True, choices=["GO", "HOLD"])
    p.add_argument("--reason", required=True)
    a = ap.parse_args()
    if a.cmd == "placement":
        set_placement(a.json, a.set, a.reason)
        return
    if a.cmd == "lda":
        r = check_lda(a.abo, a.ref)
        if a.json:
            json.dump(r, open(a.json, "w"), indent=1)
        print(json.dumps({k: r[k] for k in ("E_arm_Ha", "E_ref_Ha", "dE_Ha", "limit_Ha", "echo_mismatch",
                                            "echo_required_missing", "echo_other_mismatch", "echo_arm_vars_not_in_ref",
                                            "pass")}))
        print("LDA_CHECK " + ("PASS" if r["pass"] else "FAIL"))
        sys.exit(0 if r["pass"] else 3)
    if a.cmd == "selftest":
        r = selftest(os.path.abspath(a.armchk))
        print(json.dumps(r))
        print("CMP_SELFTEST " + ("PASS" if r["pass"] else "FAIL"))
        sys.exit(0 if r["pass"] else 3)
    r = full(os.path.abspath(a.armchk))
    with open(a.json + ".tmp", "w") as f:
        json.dump(r, f, indent=1, default=str)
    os.replace(a.json + ".tmp", a.json)
    for k, v in r["checks"].items():
        print(f"{k}: {'PASS' if v.get('pass') else 'FAIL'}" + (f" ({v['error']})" if "error" in v else ""))
    sp = r["info"].get("ipa_speed_projection", {})
    print(f"IPA chain projected on piserver (h): {json.dumps(sp.get('projected_h'))}")
    print(f"ARMCHK_VERDICT {r['verdict']}" + (f" failed: {r['failed_checks']}" if r["failed_checks"] else ""))
    print(f"ARMCHK_PLACEMENT {r['placement']} (projected {r['placement_basis_h']} h at c={C_MSI_N2[-1]}, limit "
          f"{PLACEMENT_LIMIT_H} h)")
    sys.exit(0 if r["verdict"] == "PASS" else 3)


if __name__ == "__main__":
    main()
