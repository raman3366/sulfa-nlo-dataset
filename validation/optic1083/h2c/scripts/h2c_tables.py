#!/usr/bin/env python3
"""H2C (SA_H2PO4 nb14 band extension) tables from the optic_analysis.py JSONs; nothing is fitted or extrapolated.

1. nb14 scan 644 / 1012 / 1288 (1420-band EVK, archived r2_final conv nb14): max|d| (modulus of complex d, pm/V,
   calculation frame) at static (lowest omega), 1550 and 1064 nm; Delta n at 1064, 532, 546 nm and at the lowest omega;
   Kleinman spreads at the lowest omega; steps a -> b relative to the larger nband_sum (as nband_scan_summary.py /
   scan_doubling.py).
2. Continuity at nband_sum 1012: nb14 EVK vs the M4 production EVK (1116 bands, r3-final-20261115), both NC scissor
   0.044926 Ha, 10.8.3 .FALSE.: max|d|, every computed d_il (complex difference / max|d|), Delta n, principal n.
3. Combined band table (information only): M4 253/506/759/1012 (production EVK) and nb14 644/1012/1288.

usage: python -I h2c_tables.py --nb14 DIR --m4 DIR --json OUT > OUT.txt
"""
import argparse
import json
import os

PTS = ("static", "1550", "1064")
LPTS = ("1064", "532", "546", "lowest_omega")


def res(path):
    a = json.load(open(path))["results"]
    return a[0] if isinstance(a, list) else a


def chi_at(r, p):
    c = r["chi2"]
    return c["static"] if p == "static" else c["at"][p]


def row(r):
    out = dict(nband_sum=r["optic_parameters"]["nband_sum"], scissor=r["optic_parameters"]["scissor"],
               route=r["shg_normalisation"]["route"], nband_optics=r["system"]["nband_optics"])
    for p in PTS:
        a = chi_at(r, p)
        out[f"max_abs_d_{p}"] = a["max_abs_d_pm_V"]
        out[f"comp_{p}"] = a["max_abs_d_component"]
        out[f"E_{p}_eV"] = a["E_eV"]
        out[f"d_{p}"] = a["d_pm_V"]
    for p in LPTS:
        L = r["linear"]["at"][p]
        out[f"delta_n_{p}"] = L["delta_n"]
        out[f"n_{p}"] = L["n_principal"]
    out["kleinman"] = {k["voigt"]: k["spread"] for k in r["chi2"]["kleinman_lowest_omega"] if k["status"] == "ok"}
    return out


def step(a, b):
    s = {}
    for p in PTS:
        s[f"max_abs_d_{p}"] = (b[f"max_abs_d_{p}"] - a[f"max_abs_d_{p}"]) / b[f"max_abs_d_{p}"]
        comps = {}
        for k in b[f"d_{p}"]:
            da, db = complex(*a[f"d_{p}"][k]), complex(*b[f"d_{p}"][k])
            if abs(da) == 0 and abs(db) == 0:
                continue
            comps[k] = dict(change_of_max_b=abs(db - da) / b[f"max_abs_d_{p}"], re_a=da.real, re_b=db.real,
                            re_sign_change=da.real * db.real < 0)
        w = max(comps, key=lambda k: comps[k]["change_of_max_b"])
        s[f"components_{p}"] = comps
        s[f"worst_component_{p}"] = [w, comps[w]["change_of_max_b"]]
        s[f"re_sign_changes_{p}"] = [k for k in comps if comps[k]["re_sign_change"]]
    for p in LPTS:
        s[f"delta_n_{p}"] = (b[f"delta_n_{p}"] - a[f"delta_n_{p}"]) / b[f"delta_n_{p}"]
        s[f"delta_n_{p}_abs"] = b[f"delta_n_{p}"] - a[f"delta_n_{p}"]
        s[f"n_{p}_max_abs"] = max(abs(x - y) for x, y in zip(a[f"n_{p}"], b[f"n_{p}"]))
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nb14", required=True)
    ap.add_argument("--m4", required=True)
    ap.add_argument("--json", required=True)
    A = ap.parse_args()
    nb = {n: row(res(os.path.join(A.nb14, f"optic_hse_nbs{n}_analysis.json"))) for n in (644, 1012, 1288)}
    m4 = {n: row(res(os.path.join(A.m4, f"optic_hse_nbs{n}_analysis.json"))) for n in (253, 506, 759)}
    m4[1012] = row(res(os.path.join(A.m4, "optic_hse_analysis.json")))
    for d in (nb, m4):
        for n, r in d.items():
            assert r["nband_sum"] == n and abs(r["scissor"] - 0.044926) < 1e-9 and r["route"] == "(R+AR)/2", (n, r)
    steps = {"644->1288 (doubling, plan 7.2 (a))": step(nb[644], nb[1288]),
             "1012->1288": step(nb[1012], nb[1288]), "644->1012": step(nb[644], nb[1012]),
             "M4 1012 -> nb14 1012 (continuity: EVK 1116 -> 1420 bands)": step(m4[1012], nb[1012]),
             "M4 506 -> nb14 1012 (= M4 7.2 (a) step on the nb14 EVK top)": step(m4[506], nb[1012]),
             "M4 1012 -> nb14 1288 (production value -> 1288)": step(m4[1012], nb[1288])}
    P = print
    P("SA_H2PO4 H2C nb14 band extension: optic 10.8.3 do_antiresonant .FALSE., route (R+AR)/2 (chi_scale 0.5), NC scissor "
      "0.044926 Ha; calculation frame x || a, y || b, z = x cross y (Pc, point group m); d in pm/V, max|d| = modulus of "
      "complex d; step a -> b = (X_b - X_a)/X_b; component change = |d_b - d_a| / max|d|_b")
    P(f"{'run':>14} {'nb_opt':>6} " + " ".join(f"{'max|d| ' + p:>13} {'c':>3}" for p in PTS) +
      f" {'dn1064':>8} {'dn532':>8} {'dn_stat':>8}  Kleinman spreads at lowest omega (%)")
    for lab, d in (("M4", m4), ("nb14", nb)):
        for n in sorted(d):
            r = d[n]
            k = ", ".join(f"{v} {100 * s:.1f}" for v, s in r["kleinman"].items())
            P(f"{lab + ' ' + str(n):>14} {r['nband_optics']:>6} " +
              " ".join(f"{r['max_abs_d_' + p]:>13.4f} {r['comp_' + p]:>3}" for p in PTS) +
              f" {r['delta_n_1064']:>8.5f} {r['delta_n_532']:>8.5f} {r['delta_n_lowest_omega']:>8.5f}  {k}")
    for name, s in steps.items():
        P(f"step {name}:")
        P("  max|d|: " + ", ".join(f"{p} {100 * s['max_abs_d_' + p]:+.2f} %" for p in PTS) +
          "; Delta n: " + ", ".join(f"{p} {100 * s['delta_n_' + p]:+.2f} % ({s['delta_n_' + p + '_abs']:+.5f})"
                                     for p in LPTS) +
          "; max |dn_principal| " + ", ".join(f"{p} {s['n_' + p + '_max_abs']:.5f}" for p in ("1064", "532")))
        for p in PTS:
            c = s[f"components_{p}"]
            P(f"  {p:>6} components (% of max|d|_b): " +
              ", ".join(f"{k} {100 * v['change_of_max_b']:.1f}" for k, v in
                        sorted(c.items(), key=lambda kv: -kv[1]["change_of_max_b"])) +
              f"; Re sign changes: {', '.join(s['re_sign_changes_' + p]) or 'none'}")
    P("Re d at 1064 nm (pm/V), M4 253/506/759/1012 | nb14 644/1012/1288:")
    for k in sorted(k for k in nb[1288]["d_1064"] if abs(complex(*nb[1288]["d_1064"][k])) > 0):
        P(f"  {k}: " + " / ".join(f"{m4[n]['d_1064'][k][0]:+.4f}" for n in sorted(m4)) + " | " +
          " / ".join(f"{nb[n]['d_1064'][k][0]:+.4f}" for n in sorted(nb)))
    json.dump(dict(nb14=nb, m4=m4, steps=steps, inputs=dict(nb14=A.nb14, m4=A.m4)), open(A.json, "w"), indent=1)


if __name__ == "__main__":
    main()
