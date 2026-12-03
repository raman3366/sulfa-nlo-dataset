#!/usr/bin/env python3
"""Per-rerun acceptance checks of the ABINIT 10.8.3 optic reruns (do_antiresonant .FALSE., SHG route (R+AR)/2,
plan D5 option (i)): reports/PLAN_2026-11-16_decisions.md §3, "Every later rerun".

The method is the M1 (d) one of ../m1/compare_m1.py (salt(), nc_read(), numrows(), file_cmp()); those functions are
copied here unchanged because compare_m1.py parses its arguments at import time.

Plan criteria
  1. static |(R+AR) - 2R| <= 0.4 % of max|2R| over every computed component (not the per-component ratio, which fails
     where R ~ 0). R = OPTIC.nc shg_chi2tot, R+AR = shg_chi2full, real parts at the first text-grid point
     (OPTIC.nc wmesh index 1).
  2. --archive (only where the scissor is unchanged): R within 1e-6 of each archived 10.0.3 ChiTotRe/Im file's maximum
     (column 2 = chi * 1e7, as compare_m1.py), per component and part.
  3. --linopt (with --archive; the first rerun per system keeps the linear part): every linopt file within 1e-6 of
     its maximum. The energy column is reported: 10.8.3 converts Ha to eV with CODATA 2018, one unit of the last
     printed digit of es15.6 above ~10 eV, accepted as build-neutral on 16 Nov (../RESULT.md, "Lead's decision").
  Lead's decision 16 Nov 2026 15:25 IST (RERUN_CHECKS.md): criterion 1 is also evaluated at omega = 0 (wmesh index 0),
  where R+AR = 2R holds exactly, and that value decides PASS/FAIL; the E1 value is kept for the record ("ok_at_E1").
Information only (no criterion): the signed (R+AR) - 2R at the first three grid points and its linear extrapolation
to omega -> 0 ("static_omega_trend_info").
Consistency (not plan criteria, reported for the record): the ChiTotRe/Im text files equal OPTIC.nc shg_chi2full
(column 2 * 1e-7) within 1e-6 of each file's maximum; the input has do_antiresonant .FALSE. and the same nonlinear
components as OPTIC.nc; the log shows optic 10.8.3, the "Will not use the antiresonant approximation" line and
"Calculation completed".

usage (msi py env, needs numpy + h5py):
  python -I check_rerun.py --label L --run-dir D --stem S [--archive-dir A --archive-stem AS [--linopt]] --out J
"""
import argparse
import glob
import json
import os
import re

import numpy as np


def numrows(path):
    """as compare_m1.py"""
    out = []
    for l in open(path):
        s = l.strip()
        if s and not s.startswith("#"):
            out.append(s.split())
    return out


def file_cmp(a, b):
    """as compare_m1.py: text rows of two optic output files, max |diff| per column / max |col| of b"""
    ra, rb = numrows(a), numrows(b)
    if len(ra) != len(rb):
        return dict(a=a, b=b, rows=(len(ra), len(rb)), ok=False, note="row counts differ")
    same = sum(x == y for x, y in zip(ra, rb))
    same_v = sum(x[1:] == y[1:] for x, y in zip(ra, rb))
    xa, xb = np.array(ra, float), np.array(rb, float)
    col = [float(np.abs(xa[:, j] - xb[:, j]).max() / max(np.abs(xb[:, j]).max(), 1e-300)) for j in range(1, xa.shape[1])]
    de = float(np.abs(xa[:, 0] - xb[:, 0]).max())
    nz = np.abs(xb[:, 0]) > 0
    der = float(np.abs(xa[nz, 0] / xb[nz, 0] - 1).max()) if nz.any() else 0.0
    return dict(a=os.path.basename(a), b=b, rows=len(ra), identical_rows=same, identical_value_rows=same_v,
                energy_max_abs_eV=de, energy_max_rel=der,
                max_rel_to_file_max=max(col) if col else 0.0, ok=bool(de <= 2e-6 and (max(col) if col else 0) <= 1e-6))


def nc_read(path):
    """as compare_m1.py"""
    import h5py
    with h5py.File(path, "r") as f:
        comps = [int(x) for x in f["shg_components"][()]]
        g = lambda k: f[k][()][0, :, :, 0] + 1j * f[k][()][0, :, :, 1]  # noqa: E731
        return dict(version=f.attrs["abinit_version"].decode(), do_ar=int(f["do_antiresonant"][()]), comps=comps,
                    w=f["wmesh"][()], R=g("shg_chi2tot"), full=g("shg_chi2full"))


def tag(c):
    return "_".join(f"{int(x):04d}" for x in str(c))


def nc_vs_text(nc, i, path, part, which):
    """max |nc[which] * 1e7 - column 2| / max |column 2| on the text energies (compare_m1.py salt() mapping)"""
    rows = np.array(numrows(path), float)
    idx = np.searchsorted(nc["w"], rows[:, 0] - 1e-5)
    if np.abs(nc["w"][idx] - rows[:, 0]).max() > 2e-5:
        raise SystemExit(f"{path}: wmesh does not match the text energies")
    fn = np.real if part == "Re" else np.imag
    return float(np.abs(fn(nc[which][i, idx]) / 1e-7 - rows[:, 1]).max() / np.abs(rows[:, 1]).max()), len(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--label", required=True)
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--stem", required=True)
    ap.add_argument("--archive-dir")
    ap.add_argument("--archive-stem")
    ap.add_argument("--linopt", action="store_true")
    ap.add_argument("--out", required=True)
    A = ap.parse_args()
    RUN = lambda *p: os.path.join(A.run_dir, *p)  # noqa: E731
    out = dict(label=A.label, run_dir=A.run_dir, stem=A.stem)

    # ---- input and log
    inp = open(RUN(A.stem + ".in")).read()
    m_ar = re.search(r"do_antiresonant\s*=\s*\.(\w+)\.", inp, re.I)
    m_nl = re.search(r"^\s*nonlin_comp\s*=\s*([\d,\s]+)", inp, re.M)
    m_sc = re.search(r"^\s*scissor\s*=\s*([-\d.eE+]+)", inp, re.M)
    in_comps = [int(x) for x in m_nl.group(1).replace(",", " ").split()] if m_nl else []
    log = open(RUN(A.stem + ".log")).read()
    mv = re.search(r"\.Version\s+(\S+)\s+of OPTIC", log)
    out["input_log"] = dict(do_antiresonant=m_ar.group(1) if m_ar else None, nonlin_comp=in_comps,
                            scissor_Ha=float(m_sc.group(1)) if m_sc else None,
                            optic_version=mv.group(1) if mv else None,
                            ar_line="Will not use the antiresonant approximation" in log,
                            completed="Calculation completed" in log)

    nc = nc_read(RUN(A.stem + "_OPTIC.nc"))
    il = out["input_log"]
    il.update(nc_version=nc["version"], nc_do_antiresonant=nc["do_ar"], nc_components=nc["comps"])
    il["ok"] = bool(il["do_antiresonant"] and il["do_antiresonant"].upper() == "FALSE" and nc["do_ar"] == 0 and
                    il["optic_version"] == "10.8.3" and il["ar_line"] and il["completed"] and in_comps == nc["comps"])

    # ---- 1. static (R+AR) - 2R (compare_m1.py salt())
    i1 = 1
    twoR = {c: 2 * nc["R"][i, i1].real for i, c in enumerate(nc["comps"])}
    full = {c: nc["full"][i, i1].real for i, c in enumerate(nc["comps"])}
    big = max(abs(v) for v in twoR.values())
    st = {str(c): dict(R_plus_AR=full[c], two_R=twoR[c], diff_of_max_2R=abs(full[c] - twoR[c]) / big,
                       ratio=(full[c] / (twoR[c] / 2) if twoR[c] else None)) for c in nc["comps"]}
    worst_c = max(st, key=lambda k: st[k]["diff_of_max_2R"])
    out["static_RAR_minus_2R"] = dict(E_eV=float(nc["w"][i1]), max_abs_2R=big, components=st,
                                      worst=st[worst_c]["diff_of_max_2R"], worst_component=worst_c, limit=0.004,
                                      ok_at_E1=all(v["diff_of_max_2R"] <= 0.004 for v in st.values()))
    # Lead's decision, 16 Nov 2026 15:25 IST (RERUN_CHECKS.md, "Test of that inference"): R+AR = 2 x the even part of
    # R, so the identity is exact only at omega = 0 (OPTIC.nc wmesh index 0); at E1 the odd part of R adds ~ omega.
    # Both are reported; the omega = 0 value decides, against the same 0.4 % of max|2R| (max|2R| taken at E1, as before).
    if float(nc["w"][0]) != 0.0:
        raise SystemExit(f"wmesh[0] = {nc['w'][0]} is not 0: the omega = 0 check cannot be made")
    z = {str(c): abs(nc["full"][i, 0].real - 2 * nc["R"][i, 0].real) / big for i, c in enumerate(nc["comps"])}
    worst_z = max(z, key=z.get)
    s0 = out["static_RAR_minus_2R"]
    s0.update(omega0_diff_of_max_2R=z, omega0_worst=z[worst_z], omega0_worst_component=worst_z,
              ok=all(v <= 0.004 for v in z.values()))

    # ---- information only (no criterion): signed ((R+AR) - 2R) / max|2R(static)| at wmesh 1..3 and its linear
    #      extrapolation to omega -> 0 (R+AR cancels the odd-in-omega part of R, so the difference grows ~ omega)
    tr = {}
    for i, c in enumerate(nc["comps"]):
        s = [float((nc["full"][i, k].real - 2 * nc["R"][i, k].real) / big) for k in (1, 2, 3)]
        b, a = np.polyfit(nc["w"][1:4], s, 1)
        tr[str(c)] = dict(signed_at_E1_E2_E3=s, extrapolated_omega0=float(a))
    out["static_omega_trend_info"] = dict(E_eV=[float(x) for x in nc["w"][1:4]], components=tr,
                                          worst_abs_extrapolated_omega0=max(abs(v["extrapolated_omega0"])
                                                                            for v in tr.values()))

    # ---- consistency: ChiTot text files = shg_chi2full; first text energy = wmesh[1]
    cons, nrows = {}, set()
    for i, c in enumerate(nc["comps"]):
        for part in ("Re", "Im"):
            d, n = nc_vs_text(nc, i, RUN(f"{A.stem}_{tag(c)}-ChiTot{part}.out"), part, "full")
            cons[f"{c} {part}"] = d
            nrows.add(n)
    e0 = float(np.array(numrows(RUN(f"{A.stem}_{tag(nc['comps'][0])}-ChiTotRe.out"))[0][0]))
    out["chitot_text_vs_nc_full"] = dict(max_rel_to_file_max=cons, worst=max(cons.values()), text_rows=sorted(nrows),
                                         first_text_E_eV=e0, static_index_matches=abs(e0 - nc["w"][i1]) <= 2e-5,
                                         ok=max(cons.values()) <= 1e-6 and abs(e0 - nc["w"][i1]) <= 2e-5)

    # ---- 2. R vs the archived 10.0.3 ChiTotRe/Im (unchanged scissor only)
    if A.archive_dir:
        rchk = {}
        for i, c in enumerate(nc["comps"]):
            for part in ("Re", "Im"):
                ref = os.path.join(A.archive_dir, f"{A.archive_stem}_{tag(c)}-ChiTot{part}.out")
                d, _ = nc_vs_text(nc, i, ref, part, "R")
                rchk[f"{c} {part}"] = d
        wk = max(rchk, key=rchk.get)
        out["R_vs_archive_10.0.3"] = dict(archive_dir=A.archive_dir, archive_stem=A.archive_stem, n_files=len(rchk),
                                          max_rel_to_file_max=rchk, worst=rchk[wk], worst_file=wk, limit=1e-6,
                                          ok=all(v <= 1e-6 for v in rchk.values()))
        # ---- 3. linopt vs archive (first rerun per system)
        if A.linopt:
            lin = [file_cmp(f, os.path.join(A.archive_dir, f"{A.archive_stem}_" + os.path.basename(f)[len(A.stem) + 1:]))
                   for f in sorted(glob.glob(RUN(f"{A.stem}_*-linopt.out")))]
            out["linopt_vs_archive"] = dict(
                files=lin, n_files=len(lin),
                worst_value_rel=max(f.get("max_rel_to_file_max", 1.0) for f in lin),
                worst_energy_abs_eV=max(f.get("energy_max_abs_eV", 1.0) for f in lin),
                worst_energy_rel=max(f.get("energy_max_rel", 1.0) for f in lin),
                values_ok=len(lin) == 6 and all(f.get("max_rel_to_file_max", 1.0) <= 1e-6 for f in lin),
                identical_value_rows=all(f.get("identical_value_rows") == f["rows"] for f in lin))

    out["ok_plan_checks"] = bool(out["static_RAR_minus_2R"]["ok"] and
                                 (out["R_vs_archive_10.0.3"]["ok"] if A.archive_dir else True) and
                                 (out["linopt_vs_archive"]["values_ok"] if A.archive_dir and A.linopt else True))
    out["ok_consistency"] = bool(il["ok"] and out["chitot_text_vs_nc_full"]["ok"])

    def js(x):
        if isinstance(x, dict):
            return {str(k): js(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)):
            return [js(v) for v in x]
        if isinstance(x, (np.floating, np.integer, np.bool_)):
            return x.item()
        return x

    json.dump(js(out), open(A.out, "w"), indent=1)
    s = out["static_RAR_minus_2R"]
    print(f"== {A.label}: plan checks {'PASS' if out['ok_plan_checks'] else 'FAIL'}, consistency "
          f"{'OK' if out['ok_consistency'] else 'NOT OK'}")
    print(f"   input/log: {il}")
    print(f"   static (E {s['E_eV']:.6f} eV): worst |(R+AR)-2R| {100 * s['worst']:.3f} % of max|2R| ({s['worst_component']})")
    print(f"   static at omega = 0 (decides): worst {100 * s['omega0_worst']:.4f} % ({s['omega0_worst_component']}); "
          f"{'PASS' if s['ok'] else 'FAIL'} (limit 0.4 %); at E1 {'PASS' if s['ok_at_E1'] else 'over 0.4 % (for the record)'}")
    for c, v in s["components"].items():
        t0 = out["static_omega_trend_info"]["components"][c]["extrapolated_omega0"]
        print(f"     {c}: (R+AR)/R {v['ratio']:.4f}, |(R+AR)-2R| {100 * v['diff_of_max_2R']:.3f} % "
              f"(info: linear extrapolation to omega 0: {100 * t0:+.4f} %)")
    t = out["chitot_text_vs_nc_full"]
    print(f"   ChiTot text vs nc full: worst {t['worst']:.1e}; first text E {t['first_text_E_eV']:.6f} eV, rows {t['text_rows']}")
    if A.archive_dir:
        r = out["R_vs_archive_10.0.3"]
        print(f"   R vs archive: worst {r['worst']:.2e} of file max ({r['worst_file']}), {r['n_files']} files")
        if A.linopt:
            l = out["linopt_vs_archive"]
            print(f"   linopt vs archive: {l['n_files']} files, values worst {l['worst_value_rel']:.1e}, energy worst "
                  f"{l['worst_energy_abs_eV']:.1e} eV (rel {l['worst_energy_rel']:.2e}), value rows identical "
                  f"{l['identical_value_rows']}")
            for f in l["files"]:
                print(f"     {f['a']}: rows {f['rows']}, identical value rows {f.get('identical_value_rows')}, "
                      f"max rel {f.get('max_rel_to_file_max', 0):.1e}, dE {f.get('energy_max_abs_eV', 0):.1e}")


if __name__ == "__main__":
    main()
