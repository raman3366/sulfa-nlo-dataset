#!/usr/bin/env python3
"""V4-0a-R verdict (24 Nov 2026): does a RESTART of a kpt_distrb-mapped ABINIT 10.0.3 IBZ NSCF chunk reproduce the
unmapped result?  Reads only.  Standard library; h5py + numpy (msi `py` env) for the EIG.nc checks.

usage (msi, py env; the V4_0aR-cmp job runs exactly this):
  python3 -I compare_restart.py --base /data/runs/validation/v4_0a_restart_20261124 \
      --t1 /data/runs/validation/optic_wfk_route/T1_KDP_a/run --queue /data/queue --out RESULT_V4_0aR.json
  --mock: the Pi mock test (no h5py; EIG.nc checks skipped, WFK eigenvalues only)

Chains (each = one sulfa-queue job running the production command text; see RUN.md):
  U3 / M3    unmapped / mapped, nscf_ibz.abi nstep 3, nscf_ibz_restart.abi nstep 3       -> pair "nstep3" (the GATE)
  U31 / M31  unmapped / mapped, nscf_ibz.abi nstep 3, nscf_ibz_restart.abi nstep 1       -> pair "nstep1" (Spot lever)
Checks (all fixed before the run, RUN.md section 4):
  C  chain, every segment s: s=0 reads gso_WFK (48 bands from disk, the other 60 random), input nscf_ibz.abi,
     "Max number of non-self-consistent loops" = its nstep; s>=1 reads nscf_ibz_prev_WFK with all 108 bands from disk, no
     random bands, input nscf_ibz_restart.abi, loops = its nstep; rank 0's k from the initwf lines = 2,5,8 (mapped) or
     1,2,3,4 (unmapped) and the .abo mkmem = their number; "Calculation completed."; no ERROR/BUG line; residm never
     rises more than x10 from one segment to the next (a restart that lost the saved state jumps back to ~1e-1..1);
     last residm <= tolwfr 1e-20; >= 2 restart segments; queue state done; no kpt_distrb file left; the helper logged
     every RESTART rename (nscf_ibzo_WFK -> nscf_ibz_prev_WFK).
  I  pair identity (mapped vs unmapped, same chunking): same number of segments; per segment the .abo residm string, the
     log's residual block for all 8 k x 108 bands, the log's eigenvalue table for all 8 k (print precision) and the .abo
     k1 block are identical; the final eigenvalues are bit-identical (WFK eigenvalue records byte for byte, and
     nscf_ibzo_EIG.nc Eigenvalues max |diff| = 0.0 with identical Kptns).
  T  each chain against T1's straight one-shot run (nstep 200, 15 Nov, = V4-0a's mapped straight run, EIG.nc md5
     929acb94): max |diff| over bands 1..nband-nbdbuf (= 96) <= 1e-12 Ha (EIG.nc and WFK records); k list identical;
     the last segment's log eigenvalue table for bands 1..96 of all 8 k (5 decimals) = T1's log table.
     The nbdbuf buffer bands 97-108 are NOT part of T (verifier fix, 24 Nov): they are not converged by design, and a
     chunked run stops them at other points than a one-shot run. Real ABINIT 10.0.3 data (1 Nov nscfstep3 KDP_a chain
     seg5.log vs the one-shot ab_nscf_ibz.seg0.log, archive v1_final): 0 of 20,240 printed converged-band values differ,
     but 102 printed buffer-band values differ (max 6.9e-4 Ha), so a full-table rule would FAIL every chain.
  Pair verdict PASS = C for both chains, I, and T for both chains.  Informational: WFK bytes, the buffer bands 97-108
  against T1 (WFK, EIG.nc and the printed table), per-segment walls, T1's WFK vs EIG.nc eigenvalues.
Exit 0 when a verdict was written (PASS or FAIL; the last stdout line is "VERDICT nstep3 <P|F> nstep1 <P|F>");
exit 2 when it could not run.
"""
import argparse
import glob
import json
import os
import re
import struct
import sys

CHAINS = {"U3": (False, 3, 3), "M3": (True, 3, 3), "U31": (False, 3, 1), "M31": (True, 3, 1)}
PAIRS = [("nstep3", "U3", "M3"), ("nstep1", "U31", "M31")]
MAP = [1, 0, 1, 1, 0, 1, 1, 0]
NKPT, NP = 8, 2
RANK0_MAPPED = [k + 1 for k, r in enumerate(MAP) if r == 0]                      # [2, 5, 8]
RANK0_DEFAULT = [k + 1 for k in range(NKPT) if k // -(-NKPT // NP) == 0]        # [1, 2, 3, 4]
TOLWFR = 1e-20
TOL_T1 = 1e-12
JOB = "V4_0aR-{}"


# ------------------------------------------------------------------ files
def fortran_records(path):
    """[(payload offset, length)] of a Fortran sequential file (little-endian 4-byte markers), or None if broken"""
    out, size, pos = [], os.path.getsize(path), 0
    with open(path, "rb") as f:
        while pos < size:
            h = f.read(4)
            if len(h) < 4:
                return None
            n = abs(struct.unpack("<i", h)[0])
            if pos + 8 + n > size:
                return None
            f.seek(n, 1)
            t = f.read(4)
            if len(t) < 4 or abs(struct.unpack("<i", t)[0]) != n:
                return None
            out.append((pos + 4, n))
            pos += 8 + n
    return out


def wfk_eigs(path):
    """per k: (npw, nband, raw eigenvalue bytes, [eigenvalues]) from a formeig-0 WFK (the k-block layout that
    abinit_restart.py checks: (npw, nspinor, nband), kg(3,npw), eig+occ(2*nband), nband x cg(npw*nspinor))"""
    recs = fortran_records(path)
    if recs is None:
        raise ValueError(f"{path}: Fortran record markers broken")
    with open(path, "rb") as f:
        def payload(i):
            off, n = recs[i]
            f.seek(off)
            return f.read(n)
        for start in range(len(recs)):
            i, blocks = start, []
            while i < len(recs):
                if recs[i][1] != 12:
                    break
                npw, nspinor, nband = struct.unpack("<3i", payload(i))
                if npw <= 0 or nband <= 0 or nspinor not in (1, 2):
                    break
                end = i + 3 + nband
                if end > len(recs) or recs[i + 1][1] != 12 * npw or recs[i + 2][1] != 16 * nband:
                    break
                if any(recs[j][1] != 16 * npw * nspinor for j in range(i + 3, end)):
                    break
                raw = payload(i + 2)[:8 * nband]
                blocks.append((npw, nband, raw, list(struct.unpack(f"<{nband}d", raw))))
                i = end
            if blocks and i == len(recs):
                return blocks
    raise ValueError(f"{path}: WFK k-block structure not recognised")


def nc_eigs(path):
    import h5py
    import numpy as np
    with h5py.File(path, "r") as d:
        return np.array(d["Eigenvalues"][()]), np.array(d["Kptns"][()])


def read(p):
    return open(p, errors="replace").read()


def block(text, start_re, stop):
    """lines from the first match of start_re up to (not including) the first line for which stop(line) is true"""
    lines = text.splitlines()
    for i, ln in enumerate(lines):
        if re.search(start_re, ln):
            out = [ln]
            for l2 in lines[i + 1:]:
                if stop(l2):
                    break
                out.append(l2)
            return "\n".join(out)
    return None


def parse_log(text):
    r = {"input": (re.findall(r"^- input  file    -> (\S+)", text, re.M) or [None])[-1],
         "wfk_read": (re.findall(r"^-inwffil : will read wavefunctions from disk file (\S+)", text, re.M) or [None])[-1],
         "initwf": [(int(a), int(b), int(c)) for a, b, c in
                    re.findall(r"initwf: disk file gives npw=\s*(\d+) nband=\s*(\d+) for kpt number=\s*(\d+)", text)],
         "wfconv_k": [int(k) for k in re.findall(r"wfconv:\s+\d+ bands initialized randomly with npw=\s*\d+, for ikpt=\s*(\d+)", text)],
         "loops": [int(x) for x in re.findall(r"Max number of non-self-consistent loops:\s*(\d+)", text)],
         "max_resid": re.findall(r"^\s*Max resid =\s*([0-9.Ee+-]+)", text, re.M),
         "n_error": len(re.findall(r"\bERROR\b|\bBUG\b", text))}
    r["resid_block"] = block(text, r"Mean square residual over all n,k,spin", lambda l: not l.strip())
    r["eig_block"] = block(text, r"Eigenvalues \(hartree\) for nkpt=", lambda l: not re.match(r"^\s*(kpt#|-?\d)", l))
    return r


def eig_table(b):
    """{k: [printed eigenvalue strings]} from a log eigenvalue table (the block() text), or None"""
    if not b:
        return None
    out, k = {}, None
    for ln in b.splitlines()[1:]:
        m = re.match(r"\s*kpt#\s*(\d+),", ln)
        if m:
            k = int(m.group(1))
            out[k] = []
        elif k is not None:
            out[k] += ln.split()
    return out or None


def parse_abo(text):
    m = re.search(r"\bmkmem =\s*(\d+)", text)
    res = re.findall(r"^convergence: \{[^}]*residm:\s*([-+0-9.Ee]+)", text, re.M)
    w = re.findall(r"- Proc\.\s+0 individual time \(sec\): cpu=\s*([0-9.]+)\s+wall=\s*([0-9.]+)", text)
    return {"mkmem": int(m.group(1)) if m else None, "residm": res[-1] if res else None,
            "completed": "Calculation completed." in text, "n_error": len(re.findall(r"\bERROR\b|\bBUG\b", text)),
            "k1_block": block(text, r"Non-SCF case, kpt\s+1 ", lambda l: not l.strip()),
            "wall_s": float(w[-1][1]) if w else None}


# ------------------------------------------------------------------ one chain
def chain(base, name, queue):
    mapped, ns0, ns1 = CHAINS[name]
    d = os.path.join(base, name, "03_abinit_optics")
    want_k = RANK0_MAPPED if mapped else RANK0_DEFAULT
    res = {"chain": name, "mapped": mapped, "nstep_start": ns0, "nstep_restart": ns1, "dir": d,
           "rank0_k_expected": want_k, "checks": {}, "segments": []}
    ck = res["checks"]
    logs = sorted(glob.glob(os.path.join(d, "ab_nscf_ibz.seg*.log")),
                  key=lambda p: int(re.search(r"seg(\d+)\.log$", p).group(1)))
    abos = sorted(glob.glob(os.path.join(d, "nscf_ibz.abo*")) + glob.glob(os.path.join(d, "nscf_ibz_restart.abo*")),
                  key=os.path.getmtime)
    ck["segments_found"] = bool(logs) and len(logs) == len(abos)
    res["n_logs"], res["n_abos"] = len(logs), len(abos)
    for s, (lp, ap) in enumerate(zip(logs, abos)):
        lg, ab = parse_log(read(lp)), parse_abo(read(ap))
        first = s == 0
        seg = {"s": s, "log": os.path.basename(lp), "abo": os.path.basename(ap), "input": lg["input"],
               "wfk_read": lg["wfk_read"], "rank0_k": sorted({k for _, _, k in lg["initwf"]}),
               "nband_from_disk": sorted({b for _, b, _ in lg["initwf"]}), "wfconv_k": lg["wfconv_k"],
               "loops": lg["loops"], "mkmem": ab["mkmem"], "residm": ab["residm"], "completed": ab["completed"],
               "n_error": lg["n_error"] + ab["n_error"], "rank0_max_resid": lg["max_resid"], "wall_s": ab["wall_s"],
               "_resid_block": lg["resid_block"], "_eig_block": lg["eig_block"], "_k1_block": ab["k1_block"]}
        bad = []
        if seg["input"] != ("nscf_ibz.abi" if first else "nscf_ibz_restart.abi"):
            bad.append("input")
        if seg["wfk_read"] != ("gso_WFK" if first else "nscf_ibz_prev_WFK"):
            bad.append("wfk_read")
        if seg["rank0_k"] != want_k or ab["mkmem"] != len(want_k):
            bad.append("rank0_k/mkmem")
        if seg["nband_from_disk"] != ([48] if first else [108]):
            bad.append("nband_from_disk")
        if sorted(seg["wfconv_k"]) != (want_k if first else []):
            bad.append("wfconv")
        if seg["loops"] != [ns0 if first else ns1]:
            bad.append("loops")
        if not ab["completed"] or seg["n_error"] or ab["residm"] is None:
            bad.append("completed/error/residm")
        if seg["_resid_block"] is None or seg["_eig_block"] is None or seg["_k1_block"] is None:
            bad.append("blocks missing")
        seg["bad"] = bad
        res["segments"].append(seg)
    segs = res["segments"]
    ck["every_segment_ok"] = bool(segs) and all(not s["bad"] for s in segs)
    r = [float(s["residm"]) for s in segs if s["residm"] is not None]
    res["residm"] = [s["residm"] for s in segs]
    # a restart that lost the saved state starts again near residm ~1e-1..1 (seg 0: 2e+00 -> 4e-03, 1 Nov nscf_chunk);
    # x10 allows harmless one-iteration fluctuations of the max residual
    ck["residm_no_jump_up_x10"] = len(r) == len(segs) and all(b <= 10 * a for a, b in zip(r, r[1:]))
    res["residm_strictly_falling (info)"] = len(r) == len(segs) and all(b < a for a, b in zip(r, r[1:]))
    ck["converged"] = bool(r) and r[-1] <= TOLWFR * (1 + 1e-9)
    ck["restart_segments_ge_2"] = sum(1 for s in segs if s["s"] >= 1) >= 2
    ck["no_kpt_distrb_left"] = not os.path.lexists(os.path.join(d, "kpt_distrb")) and \
        not os.path.lexists(os.path.join(d, "kpt_distrb.tmp"))
    ck["prev_wfk_present"] = os.path.isfile(os.path.join(d, "nscf_ibz_prev_WFK"))
    st_p = os.path.join(queue, JOB.format(name), "status.json")
    st = json.load(open(st_p)) if os.path.exists(st_p) else {}
    res["queue"] = {k: st.get(k) for k in ("state", "attempts", "restarts", "elapsed_s", "last_rc", "message")}
    ck["queue_done"] = st.get("state") == "done"
    seg_no = lambda p: int(re.search(r"seg(\d+)\.log$", p).group(1))
    first = min((seg_no(p) for p in logs), default=0)          # after a re-staged retry: only this folder's segments
    qlogs = sorted((p for p in glob.glob(os.path.join(queue, JOB.format(name), "logs", "step0.seg*.log"))
                    if seg_no(p) >= first), key=seg_no)
    qtext = "\n".join(read(p) for p in qlogs)
    renames = re.findall(r"\[abinit_restart\] ab_nscf_ibz: RESTART nscf_ibz_restart\.abi \(clean stop before convergence"
                         r"[^)]*nscf_ibzo_WFK -> nscf_ibz_prev_WFK\)", qtext)
    res["helper_restart_renames"] = len(renames)
    ck["helper_renamed_each_restart"] = len(renames) == sum(1 for s in segs if s["s"] >= 1) and bool(renames)
    if mapped:     # the error lines as printed (the wrapper also echoes the command text, which contains the messages)
        seen = re.findall(r"^ab_nscf_ibz: (the kpt_distrb map is for \d+ ranks, NP=\d*|cannot write kpt_distrb)", qtext, re.M)
        ck["no_map_write_errors"] = not seen
    else:
        ck["no_map_in_command"] = "kpt_distrb" not in qtext
    try:
        res["_wfk"] = wfk_eigs(os.path.join(d, "nscf_ibzo_WFK"))
        ck["wfk_8_k_108_bands"] = len(res["_wfk"]) == NKPT and all(b == 108 for _, b, _, _ in res["_wfk"])
    except (OSError, ValueError) as e:
        res["_wfk"] = None
        res["wfk_error"] = str(e)
        ck["wfk_8_k_108_bands"] = False
    return res


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--base", required=True)
    ap.add_argument("--t1", required=True)
    ap.add_argument("--queue", default="/data/queue")
    ap.add_argument("--out")
    ap.add_argument("--mock", action="store_true")
    A = ap.parse_args()
    try:
        import h5py  # noqa: F401
        import numpy as np
        have_nc = True
    except ImportError:
        have_nc = False
    if not have_nc and not A.mock:
        print("CANNOT RUN: h5py/numpy missing (run in msi's py env)", file=sys.stderr)
        sys.exit(2)
    nbuf = re.search(r"^nbdbuf\s+(\d+)", read(os.path.join(A.base, "U3", "03_abinit_optics", "nscf_ibz.abi")), re.M)
    nband = re.search(r"^nband\s+(\d+)", read(os.path.join(A.base, "U3", "03_abinit_optics", "nscf_ibz.abi")), re.M)
    nconv = int(nband.group(1)) - int(nbuf.group(1))                                  # 108 - 12 = 96
    out = {"test": "V4-0a-R restart under kpt_distrb (validation/v4/V4_0a_kpt_distrb/restart_20261124)",
           "base": A.base, "t1": A.t1, "mock": A.mock, "eig_nc_checked": have_nc, "nband_converged": nconv,
           "map": MAP, "chains": {}, "pairs": {}, "t1_info": {}}
    # the WFK eigenvalue reader is trusted only if it reproduces T1's EIG.nc (msi); otherwise the WFK checks are
    # skipped (noted) and the EIG.nc checks decide: a reader assumption must never turn into a false FAIL or PASS
    try:
        t1w = wfk_eigs(os.path.join(A.t1, "nscf_ibzo_WFK"))
    except (OSError, ValueError) as e:
        t1w = None
        out["t1_info"]["t1_wfk_error"] = str(e)
    if have_nc:
        t1e, t1k = nc_eigs(os.path.join(A.t1, "nscf_ibzo_EIG.nc"))
        if t1w:
            out["t1_info"]["t1_wfk_vs_eignc_max_abs_Ha"] = max(
                abs(t1w[k][3][b] - float(t1e[0, k, b])) for k in range(NKPT) for b in range(108))
    wfk_ok = bool(t1w) and (not have_nc or out["t1_info"].get("t1_wfk_vs_eignc_max_abs_Ha", 1.0) <= 1e-12)
    if not wfk_ok and not have_nc:
        print("CANNOT RUN: neither EIG.nc (h5py) nor the WFK eigenvalue records are usable", file=sys.stderr)
        sys.exit(2)
    out["wfk_eig_checked"] = wfk_ok
    t1log = parse_log(read(os.path.join(A.t1, "nscf_ibz.abi.log")))
    out["t1_info"]["t1_log_has_eig_table"] = t1log["eig_block"] is not None
    ch = {n: chain(A.base, n, A.queue) for n in CHAINS}
    for n, c in ch.items():
        tc = {}
        if wfk_ok and c["_wfk"] and len(c["_wfk"]) == NKPT:
            tc["wfk_max_abs_vs_t1_bands_conv_Ha"] = max(abs(c["_wfk"][k][3][b] - t1w[k][3][b])
                                                       for k in range(NKPT) for b in range(nconv))
            tc["wfk_max_abs_vs_t1_buffer_Ha (info)"] = max(abs(c["_wfk"][k][3][b] - t1w[k][3][b])
                                                          for k in range(NKPT) for b in range(nconv, 108))
        if have_nc:
            try:
                e, kk = nc_eigs(os.path.join(c["dir"], "nscf_ibzo_EIG.nc"))
                tc["eignc_max_abs_vs_t1_bands_conv_Ha"] = float(np.max(np.abs(e[..., :nconv] - t1e[..., :nconv])))
                tc["eignc_max_abs_vs_t1_buffer_Ha (info)"] = float(np.max(np.abs(e[..., nconv:] - t1e[..., nconv:])))
                tc["kpts_equal_t1"] = bool(e.shape == t1e.shape and np.array_equal(kk, t1k))
                c["_nc"] = (e, kk)
            except (OSError, KeyError) as err:
                tc["eignc_error"] = str(err)
                c["_nc"] = None
        last = c["segments"][-1] if c["segments"] else {}
        # print-precision rule over the converged bands 1..nconv only; the buffer bands are information (docstring T)
        lt, tt = eig_table(last.get("_eig_block")), eig_table(t1log["eig_block"])
        shape_ok = bool(lt and tt) and sorted(lt) == sorted(tt) == list(range(1, NKPT + 1)) and \
            all(len(lt[k]) == len(tt[k]) == 108 for k in tt)
        tc["final_log_eig_table_bands_conv_equals_t1_print_precision"] = shape_ok and \
            all(lt[k][:nconv] == tt[k][:nconv] for k in tt)
        tc["final_log_eig_table_buffer_values_differing_from_t1 (info)"] = \
            sum(x != y for k in tt for x, y in zip(lt[k][nconv:], tt[k][nconv:])) if shape_ok else None
        tc["final_log_eig_table_all_108_bands_equal_t1 (info)"] = bool(t1log["eig_block"]) and \
            last.get("_eig_block") == t1log["eig_block"]
        ok_t = (tc["final_log_eig_table_bands_conv_equals_t1_print_precision"]
                and (not wfk_ok or tc.get("wfk_max_abs_vs_t1_bands_conv_Ha", 1.0) <= TOL_T1)
                and (not have_nc or (tc.get("eignc_max_abs_vs_t1_bands_conv_Ha", 1.0) <= TOL_T1
                                     and bool(tc.get("kpts_equal_t1")))))
        c["checks"]["T_vs_t1_straight_le_1e-12"] = ok_t
        c["t1_compare"] = tc
    for pname, u, m in PAIRS:
        U, M = ch[u], ch[m]
        p = {"unmapped": u, "mapped": m, "checks": {}, "per_segment_mismatch": []}
        pc = p["checks"]
        pc["same_segment_count"] = len(U["segments"]) == len(M["segments"]) and bool(U["segments"])
        for su, sm in zip(U["segments"], M["segments"]):
            diff = [f for f in ("residm", "_resid_block", "_eig_block", "_k1_block") if su[f] != sm[f]]
            if diff:
                p["per_segment_mismatch"].append({"s": su["s"], "fields": [f.lstrip("_") for f in diff]})
        pc["per_segment_identical_print_precision"] = pc["same_segment_count"] and not p["per_segment_mismatch"]
        if wfk_ok:
            if U["_wfk"] and M["_wfk"]:
                pc["final_wfk_eigenvalues_bit_identical"] = len(U["_wfk"]) == len(M["_wfk"]) and \
                    all(a[2] == b[2] for a, b in zip(U["_wfk"], M["_wfk"]))
                p["final_wfk_max_abs_diff_Ha"] = max(abs(x - y) for a, b in zip(U["_wfk"], M["_wfk"])
                                                     for x, y in zip(a[3], b[3]))
            else:
                pc["final_wfk_eigenvalues_bit_identical"] = False
        if have_nc:
            nu, nm = U.get("_nc"), M.get("_nc")
            pc["final_eignc_identical"] = bool(nu and nm and nu[0].shape == nm[0].shape and
                                              float(np.max(np.abs(nu[0] - nm[0]))) == 0.0 and np.array_equal(nu[1], nm[1]))
            if nu and nm and nu[0].shape == nm[0].shape:
                p["final_eignc_max_abs_diff_Ha"] = float(np.max(np.abs(nu[0] - nm[0])))
        # informational: whole WFK bytes
        fu, fm = os.path.join(U["dir"], "nscf_ibzo_WFK"), os.path.join(M["dir"], "nscf_ibzo_WFK")
        if os.path.isfile(fu) and os.path.isfile(fm):
            nchunks, first = 0, []           # 1-MiB chunks that differ; byte offsets of the first 8 differing bytes
            with open(fu, "rb") as a, open(fm, "rb") as b:
                off = 0
                while True:
                    x, y = a.read(1 << 20), b.read(1 << 20)
                    if not x and not y:
                        break
                    if x != y:
                        nchunks += 1
                        if len(first) < 8:
                            first += [off + i for i, (cx, cy) in enumerate(zip(x, y)) if cx != cy][:8 - len(first)]
                    off += max(len(x), len(y))
            p["wfk_sizes (info)"] = [os.path.getsize(fu), os.path.getsize(fm)]
            p["wfk_differing_1MiB_chunks (info)"] = nchunks
            p["wfk_first_differing_offsets (info)"] = first
        p["chain_checks_pass"] = {n: all(ch[n]["checks"].values()) for n in (u, m)}
        p["verdict"] = "PASS" if (all(pc.values()) and all(p["chain_checks_pass"].values())) else "FAIL"
        out["pairs"][pname] = p
    for n, c in ch.items():
        c.pop("_wfk", None)
        c.pop("_nc", None)
        for s in c["segments"]:
            for f in [k for k in s if k.startswith("_")]:
                s.pop(f)
        out["chains"][n] = c
    text = json.dumps(out, indent=1, default=str)
    if A.out:
        with open(A.out + ".tmp", "w") as f:
            f.write(text + "\n")
        os.replace(A.out + ".tmp", A.out)
    for n, c in out["chains"].items():
        failed = [k for k, v in c["checks"].items() if not v]
        print(f"chain {n:4s} segments {len(c['segments']):2d} residm {c['residm'][0] if c['residm'] else '-'} -> "
              f"{c['residm'][-1] if c['residm'] else '-'}  vs T1 {c['t1_compare'].get('wfk_max_abs_vs_t1_bands_conv_Ha')}"
              f"  buffer-band printed values != T1 (info) "
              f"{c['t1_compare'].get('final_log_eig_table_buffer_values_differing_from_t1 (info)')}"
              f"  queue {c['queue'].get('state')}  " + ("checks ok" if not failed else f"FAILED {failed}"))
        for s in c["segments"]:
            if s["bad"]:
                print(f"   segment {s['s']}: {s['bad']}")
    for pname, p in out["pairs"].items():
        failed = [k for k, v in p["checks"].items() if not v] + [f"chain {k}" for k, v in p["chain_checks_pass"].items() if not v]
        print(f"pair {pname}: {p['unmapped']} vs {p['mapped']}: {p['verdict']}" + (f" {failed}" if failed else "")
              + (f" mismatches {p['per_segment_mismatch'][:3]}" if p["per_segment_mismatch"] else ""))
    print(f"VERDICT nstep3 {out['pairs']['nstep3']['verdict']} nstep1 {out['pairs']['nstep1']['verdict']}"
          + (" (MOCK)" if A.mock else ""))


if __name__ == "__main__":
    try:
        main()
    except SystemExit:
        raise
    except Exception as e:                                    # could not run: never a silent PASS
        print(f"CANNOT RUN: {e.__class__.__name__}: {e}", file=sys.stderr)
        sys.exit(2)
