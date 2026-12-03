#!/usr/bin/env python3
"""SA_SO4 V4, rerun check (i): the msi ABINIT 10.8.3 optic rerun of A3_prod against the guarded VM leg (10.0.3, s6).
Copy of validation/v4/SA_Cl/msi_reruns_20261126/cmp_a3prod_1083.py (c23d3541); only this docstring and the label
string changed (SCRIPT_DIFFS_vs_SA_Cl.txt).

Plan: validation/v4/SA_SO4/RUNBOOK.md §5 item 6 and reports/V4_PLAN_DRAFT_2026-11-17.md §3 item 4 / §5: "one optic 10.8.3
rerun of A3_prod (must equal the VM run within 1.3e-7)". The VM A3_prod legs without the guard are NaN; the reference is
the guarded leg (scissor 1.0E-10 Ha; Anantha 26 Nov 2026 ~06:55 IST, "Use 1e-10 guard. Yes.";
validation/v4/SA_Cl/diag_sc1e-10/NAN_GUARD.md). The 1.3e-7 number is the 10.8.3-vs-10.0.3 linopt result of
validation/optic1083/RESULT.md (a), measured with file_cmp() of validation/optic1083/reruns/check_rerun.py, which is
imported here unchanged (max |diff| per value column over all rows of a linopt file / max |column| of the reference).

Checks
  1. NaN gate (tools/optic_nan_check.py, imported unchanged): both legs' six linopt files and OPTIC.nc, with
     require_nc (h5py): PASS for both.
  2. Consistency: the test input equals the VM optic_A3prod_gsr.in byte for byte (when --vm-gsr-input is given) and
     differs from the reference input only in the wfkfile line; logs show the expected OPTIC versions and
     "Calculation completed"; every "scissors shift" in both logs is the input scissor; OPTIC.nc nband_sum, scissor and
     linopt_components equal; the energy axis differs by <= 1.1e-6 relative (10.8.3 converts Ha to eV with CODATA 2018,
     +1.03e-7, plus the es16.6 print rounding; accepted as build-neutral on 16 Nov, validation/optic1083/RESULT.md).
  3. Text, as written: every linopt file, values within LIMIT of the file maximum (file_cmp max_rel_to_file_max).
     Also reported: the number of differing value tokens and of 'excess' tokens (difference > LIMIT x the file
     maximum), and the largest excess difference in units of the last printed digit of the reference token (es16.6:
     10**(exponent - 6)). In SA_SO4's 33 file one such unit is 8.5e-7 of the file maximum (17 absorption
     coefficient rows >= 100; 1.10e-7 / 1.18e-7 in the 11 / 22 files), so a single print-rounding flip there exceeds
     1.3e-7 (SA_Cl: 7.8e-7 / 8.9e-7 in its 11 / 22 files).
  4. OPTIC.nc linopt_epsilon (full precision): max |diff| / max |ref| over the array, and per component (components
     above 1e-3 of the array maximum; the others vanish by symmetry and are reported by their largest |value|).
  5. Information only: n and Delta n at 532 / 1064 / 1550 nm and at the lowest omega from OPTIC.nc (eigenvalues of
     the symmetric Re eps tensor, linear interpolation on wmesh, as validation/v4/cmp_routes.py); every other common
     numeric OPTIC.nc dataset that differs (wmesh: CODATA; date).

Verdict lines (the last two lines of stdout; exit 0 whenever they were written, exit 2 if the check could not run):
  VERDICT PASS|FAIL      as written: 1 and 2 OK, text (3) and OPTIC.nc (4) within LIMIT of max.
  NC_DECISIVE PASS|FAIL  for the lead's reading if VERDICT fails on the text alone: 1, 2 and 4 OK and every excess
                         text token differs by <= 1 unit of its last printed digit (print rounding). Not a plan
                         criterion: whether it may replace the as-written text limit is the lead's decision.

usage (msi env py: numpy + h5py; check_rerun.py and optic_nan_check.py next to this file):
  python3 -I cmp_a3prod_1083.py --ref-dir D --ref-stem S --ref-log L --test-dir D --test-stem S --test-log L
      [--vm-gsr-input F] [--limit 1.3e-7] [--expect-ref-version 10.0.3] [--expect-test-version 10.8.3] --json OUT
"""
import argparse
import difflib
import hashlib
import json
import os
import re
import sys
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True

HC = 1239.84198                                   # eV nm, as scripts/optic_analysis.py and validation/v4/cmp_routes.py
TAGS = ["0001_0001", "0002_0002", "0003_0003", "0002_0003", "0001_0003", "0001_0002"]   # lin_comp 11,22,33,23,13,12
ENERGY_REL_MAX = 1.1e-6


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def leg_files(d, stem):
    return [os.path.join(d, f"{stem}_{t}-linopt.out") for t in TAGS] + [os.path.join(d, f"{stem}_OPTIC.nc")]


def value_tokens(path):
    """value tokens (column 2 onwards) of every numeric row, as printed"""
    out = []
    for line in open(path):
        s = line.strip()
        if s and not s.startswith("#"):
            out.extend(s.split()[1:])
    return out


def ulp_of(tok):
    """one unit of the last printed digit of an es16.6 token (d.dddddd E+xx)"""
    m = re.match(r"^[+-]?\d\.(\d+)[eE]([+-]\d+)$", tok)
    if not m:
        return None
    return 10.0 ** (int(m.group(2)) - len(m.group(1)))


def text_ulps(a, b, limit):
    """a = test, b = reference. Differing value tokens; those whose difference exceeds limit x the file maximum of b
    (the file_cmp scale) are the 'excess' tokens, measured in units of the last printed digit of b's token."""
    ta, tb = value_tokens(a), value_tokens(b)
    if len(ta) != len(tb):
        return dict(n_tokens=(len(ta), len(tb)), note="token counts differ")
    fmax = max((abs(float(y)) for y in tb), default=0.0)
    nd, nx, worst, unparsed = 0, 0, 0.0, 0
    for x, y in zip(ta, tb):
        if x == y:
            continue
        nd += 1
        d = abs(float(x) - float(y))
        if d <= limit * fmax:
            continue
        nx += 1
        u = ulp_of(y)
        if u is None:
            unparsed += 1
            continue
        worst = max(worst, d / u)
    return dict(n_tokens=len(ta), n_differing_tokens=nd, n_excess_tokens=nx, excess_max_last_digit_units=worst,
                unparsed=unparsed)


def scissor_of_input(path):
    m = re.search(r"^\s*scissor\s*=\s*([-\d.eEdD+]+)", open(path).read(), re.M)
    return float(m.group(1).replace("d", "e").replace("D", "e")) if m else None


def log_info(path):
    s = open(path, errors="replace").read()
    mv = re.search(r"\.Version\s+(\S+)\s+of OPTIC", s)
    sc = [float(x) for x in re.findall(r"scissors shift:\s+([-\d.E+]+)", s)]
    return dict(version=mv.group(1) if mv else None, completed="Calculation completed" in s, scissors_shift=sc)


def nc_info(path):
    import h5py
    import numpy as np
    with h5py.File(path, "r") as f:
        r = dict(version=f.attrs["abinit_version"].decode(), nband_sum=int(f["nband_sum"][()]),
                 scissor=float(f["scissor"][()]), components=[int(c) for c in f["linopt_components"][()]],
                 w=f["wmesh"][()], eps=f["linopt_epsilon"][()])
        num = {}
        for k in f:
            d = f[k]
            if not isinstance(d, h5py.Dataset) or d.dtype.kind not in "fiu" or d.size == 0:
                continue
            if str(d.attrs.get("NAME", b"")).find("This is a netCDF dimension") >= 0:
                continue
            num[k] = np.asarray(d[()], dtype=float)
        r["numeric"] = num
    return r


def eps_tensor(r, e):
    import numpy as np
    w = r["w"][1:]
    t = np.full((3, 3), np.nan)
    for c, i in zip(r["components"], range(len(r["components"]))):
        a, b = int(str(c)[0]) - 1, int(str(c)[1]) - 1
        row = r["eps"][0, i, 1:, 0]
        t[a, b] = t[b, a] = row[0] if e is None else float(np.interp(e, w, row))
    return t


def n_dn(t):
    import numpy as np
    if not np.isfinite(t).all():                 # NaN/Inf (the gate reports it): no derived values
        return [float("nan")] * 3, float("nan")
    n = np.sqrt(np.linalg.eigvalsh(t))
    return n.tolist(), float(n[-1] - n[0])


def run(A):
    import numpy as np
    from check_rerun import file_cmp            # validation/optic1083/reruns/check_rerun.py, md5 317c0a9b, unchanged
    import optic_nan_check as gate              # tools/optic_nan_check.py, md5 e0d17c33, unchanged

    out = dict(label="SA_SO4 V4 A3_prod: msi 10.8.3 rerun vs guarded VM leg", limit=A.limit,
               ref=dict(dir=A.ref_dir, stem=A.ref_stem), test=dict(dir=A.test_dir, stem=A.test_stem),
               tools=dict(cmp=md5(os.path.abspath(__file__)), check_rerun=md5(os.path.join(HERE, "check_rerun.py")),
                          optic_nan_check=md5(os.path.join(HERE, "optic_nan_check.py"))))
    rf, tf = leg_files(A.ref_dir, A.ref_stem), leg_files(A.test_dir, A.test_stem)

    # 1. NaN gate on both legs, OPTIC.nc read (h5py)
    g = {}
    for name, files in (("ref", rf), ("test", tf)):
        d = gate.check_paths(files, require_nc=True)
        g[name] = dict(status=d["status"], summary=d["summary"], n_checked=d["n_checked"], n_bad=d["n_bad"],
                       bad=d["bad"], unchecked=d["unchecked"], missing=d["missing"])
    out["nan_gate"] = g
    gate_ok = all(v["status"] == "PASS" and v["n_checked"] == 7 for v in g.values())

    # 2. consistency
    c = {}
    rin, tin = os.path.join(A.ref_dir, A.ref_stem + ".in"), os.path.join(A.test_dir, A.test_stem + ".in")
    c["test_input_md5"], c["ref_input_md5"] = md5(tin), md5(rin)
    if A.vm_gsr_input:
        c["vm_gsr_input_md5"] = md5(A.vm_gsr_input)
        c["test_input_equals_vm_gsr_input"] = open(tin, "rb").read() == open(A.vm_gsr_input, "rb").read()
    diff = [l for l in difflib.unified_diff(open(rin).read().splitlines(), open(tin).read().splitlines(), lineterm="", n=0)
            if l[:1] in "+-" and not l.startswith(("+++", "---"))]
    c["input_diff_vs_ref"] = diff
    c["input_diff_only_wfkfile"] = all(re.match(r"^[+-] wfkfile\s*=", l) for l in diff)
    sc_in = scissor_of_input(tin)
    c["scissor_input_Ha"] = sc_in
    lr, lt = log_info(os.path.join(A.ref_dir, A.ref_log)), log_info(os.path.join(A.test_dir, A.test_log))
    c["ref_log"], c["test_log"] = lr, lt
    nr, nt = nc_info(rf[-1]), nc_info(tf[-1])
    c["nc"] = dict(ref_version=nr["version"], test_version=nt["version"], nband_sum=(nr["nband_sum"], nt["nband_sum"]),
                   scissor=(nr["scissor"], nt["scissor"]), components=(nr["components"], nt["components"]))
    wr, wt = nr["w"], nt["w"]
    c["wmesh_rel_max"] = float(np.abs(wt[1:] / wr[1:] - 1).max()) if wr.shape == wt.shape else None
    cmp_ = [file_cmp(t, r) for t, r in zip(tf[:-1], rf[:-1])]
    c["text_energy_rel_max"] = max(x.get("energy_max_rel", 1.0) for x in cmp_)
    c["text_energy_abs_max_eV"] = max(x.get("energy_max_abs_eV", 1.0) for x in cmp_)
    checks = dict(
        test_input_equals_vm_gsr_input=c.get("test_input_equals_vm_gsr_input", True),
        input_diff_only_wfkfile=c["input_diff_only_wfkfile"],
        ref_version=lr["version"] == A.expect_ref_version and nr["version"] == A.expect_ref_version,
        test_version=lt["version"] == A.expect_test_version and nt["version"] == A.expect_test_version,
        completed=lr["completed"] and lt["completed"],
        scissor=(sc_in is not None and bool(lr["scissors_shift"]) and bool(lt["scissors_shift"])
                 and all(abs(x - sc_in) <= 1e-16 + 1e-9 * abs(sc_in) for x in lr["scissors_shift"] + lt["scissors_shift"])
                 and abs(nr["scissor"] - sc_in) <= 1e-9 * abs(sc_in) and abs(nt["scissor"] - sc_in) <= 1e-9 * abs(sc_in)),
        nband_sum=nr["nband_sum"] == nt["nband_sum"],
        components=nr["components"] == nt["components"] == [11, 22, 33, 23, 13, 12],
        energy_axis=(c["wmesh_rel_max"] is not None and c["wmesh_rel_max"] <= ENERGY_REL_MAX
                     and c["text_energy_rel_max"] <= ENERGY_REL_MAX),
        rows=all(isinstance(x["rows"], int) for x in cmp_))
    c["checks"] = checks
    out["consistency"] = c
    cons_ok = all(checks.values())

    # 3. text, as written (file_cmp of check_rerun.py), plus last-digit units
    txt = []
    for t, r, x in zip(tf[:-1], rf[:-1], cmp_):
        u = text_ulps(t, r, A.limit)
        txt.append(dict(file=os.path.basename(t), ref=os.path.basename(r), rows=x["rows"],
                        identical_value_rows=x.get("identical_value_rows"),
                        max_rel_to_file_max=x.get("max_rel_to_file_max"), energy_max_abs_eV=x.get("energy_max_abs_eV"),
                        energy_max_rel=x.get("energy_max_rel"), **u))
    text_worst = max((x["max_rel_to_file_max"] if x["max_rel_to_file_max"] is not None else 1.0) for x in txt)
    ulp_worst = max(x.get("excess_max_last_digit_units", 1e9) for x in txt)
    # the excess tokens (difference > limit x file max) all differ by at most one unit of the last printed digit
    ulp_ok = all(x.get("unparsed", 1) == 0 and "note" not in x for x in txt) and ulp_worst <= 1.0 + 1e-9
    out["text"] = dict(files=txt, worst_rel_to_file_max=text_worst, limit=A.limit, ok=text_worst <= A.limit,
                       n_excess_tokens=sum(x.get("n_excess_tokens", 0) for x in txt),
                       excess_worst_last_digit_units=ulp_worst, excess_within_one_last_digit=ulp_ok)

    # 4. OPTIC.nc linopt_epsilon at full precision
    er, et = nr["eps"], nt["eps"]
    if er.shape != et.shape:
        raise SystemExit(f"linopt_epsilon shapes differ: {er.shape} vs {et.shape}")
    m = float(np.abs(er).max())
    rel = float(np.abs(et - er).max() / m)
    pc, small = {}, {}
    for i, comp in enumerate(nr["components"]):
        mc = float(np.abs(er[:, i]).max())
        if mc > 1e-3 * m:
            pc[str(comp)] = float(np.abs(et[:, i] - er[:, i]).max() / mc)
        else:
            small[str(comp)] = float(max(mc, np.abs(et[:, i]).max()))
    pc_worst = max(pc.values()) if pc else 0.0
    out["optic_nc"] = dict(linopt_epsilon_rel=rel, per_component_rel=pc, per_component_worst=pc_worst,
                           vanishing_components_max_abs=small, limit=A.limit, ok=max(rel, pc_worst) <= A.limit)

    # 5. information
    info = {}
    for name, e in {"532nm": HC / 532.0, "1064nm": HC / 1064.0, "1550nm": HC / 1550.0, "lowest_omega": None}.items():
        (n_r, dn_r), (n_t, dn_t) = n_dn(eps_tensor(nr, e)), n_dn(eps_tensor(nt, e))
        info[name] = dict(n_ref=n_r, n_test=n_t, n_max_abs_diff=float(np.abs(np.array(n_r) - np.array(n_t)).max()),
                          dn_ref=dn_r, dn_test=dn_t, dn_abs_diff=abs(dn_r - dn_t))
    differ = {}
    for k in sorted(set(nr["numeric"]) & set(nt["numeric"])):
        x, y = nr["numeric"][k], nt["numeric"][k]
        if x.shape != y.shape:
            differ[k] = "shape differs"
        elif not np.array_equal(x, y):
            differ[k] = float(np.abs(x - y).max())
    info["optic_nc_numeric_datasets_that_differ"] = differ
    info["optic_nc_only_in_ref"] = sorted(set(nr["numeric"]) - set(nt["numeric"]))
    info["optic_nc_only_in_test"] = sorted(set(nt["numeric"]) - set(nr["numeric"]))
    out["information"] = info

    out["verdict"] = "PASS" if gate_ok and cons_ok and out["text"]["ok"] and out["optic_nc"]["ok"] else "FAIL"
    out["nc_decisive"] = "PASS" if gate_ok and cons_ok and out["optic_nc"]["ok"] and ulp_ok else "FAIL"
    return out


def main():
    ap = argparse.ArgumentParser()
    for k in ("ref-dir", "ref-stem", "ref-log", "test-dir", "test-stem", "test-log", "json"):
        ap.add_argument("--" + k, required=True)
    ap.add_argument("--vm-gsr-input")
    ap.add_argument("--limit", type=float, default=1.3e-7)
    ap.add_argument("--expect-ref-version", default="10.0.3")
    ap.add_argument("--expect-test-version", default="10.8.3")
    A = ap.parse_args()
    try:
        out = run(A)
    except BaseException as e:                  # noqa: BLE001  (any failure: no verdict, exit 2)
        traceback.print_exc()
        print(f"CANNOT_RUN {type(e).__name__}: {e}")
        return 2
    with open(A.json, "w") as f:
        json.dump(out, f, indent=1, default=float)
    g, c, t, n = out["nan_gate"], out["consistency"]["checks"], out["text"], out["optic_nc"]
    print(f"nan_gate ref {g['ref']['summary']} | test {g['test']['summary']}")
    print("consistency " + ", ".join(f"{k} {'ok' if v else 'NOT OK'}" for k, v in c.items()))
    print(f"   wmesh rel {out['consistency']['wmesh_rel_max']:.2e}, text energy rel {out['consistency']['text_energy_rel_max']:.2e}"
          f" (abs {out['consistency']['text_energy_abs_max_eV']:.1e} eV), limit {ENERGY_REL_MAX:.1e}")
    for x in t["files"]:
        print(f"text {x['file']}: rows {x['rows']}, identical value rows {x['identical_value_rows']}, max rel to file max "
              f"{x['max_rel_to_file_max']:.2e}, differing tokens {x.get('n_differing_tokens')}, above the limit "
              f"{x.get('n_excess_tokens')} (worst {x.get('excess_max_last_digit_units', float('nan')):.2f} last-digit units)")
    print(f"text worst {t['worst_rel_to_file_max']:.2e} (limit {t['limit']:.1e}) {'ok' if t['ok'] else 'FAIL'}; "
          f"{t['n_excess_tokens']} token(s) above the limit, all within one last printed digit: "
          f"{t['excess_within_one_last_digit']}")
    print(f"OPTIC.nc linopt_epsilon rel {n['linopt_epsilon_rel']:.2e}, per component worst {n['per_component_worst']:.2e} "
          f"(limit {n['limit']:.1e}) {'ok' if n['ok'] else 'FAIL'}; vanishing components max |eps| "
          f"{max(n['vanishing_components_max_abs'].values(), default=0.0):.1e}")
    for k in ("532nm", "1064nm", "1550nm", "lowest_omega"):
        v = out["information"][k]
        print(f"info {k}: n diff {v['n_max_abs_diff']:.1e}, dn {v['dn_ref']:.6f} vs {v['dn_test']:.6f} (diff {v['dn_abs_diff']:.1e})")
    print(f"info OPTIC.nc datasets that differ: {out['information']['optic_nc_numeric_datasets_that_differ']}")
    print(f"VERDICT {out['verdict']} (as written: linopt text and OPTIC.nc linopt_epsilon within {A.limit:.1e} of max; "
          f"NaN gates; consistency)")
    print(f"NC_DECISIVE {out['nc_decisive']} (OPTIC.nc within {A.limit:.1e}, text differences <= 1 unit of the last "
          f"printed digit; information for the lead, not a plan criterion)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
