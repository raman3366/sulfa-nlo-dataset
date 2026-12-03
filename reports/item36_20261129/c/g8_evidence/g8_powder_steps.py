#!/usr/bin/env python3
"""g8_powder_steps.py -- item 3.6 G8 evidence: band change of the SAN powder ratio <d_par^2>(SA_NO3)/<d_par^2>(KDP)
in the production convention of results/summary.csv row powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_ar1083
(1.14 %): validation/optic1083/RERUN_CHECKS.md "Steps of the powder ratio, relative to the larger nband_sum", i.e.
step a -> b = (r_b - r_a) / r_b (the scan_doubling.py convention for max|d|). r_b / r_a - 1 is printed beside it.

Reads only JSONs written by the unchanged validation/optic1083/s18/san_powder_benchmark.py (efd951c4; KDP_a_Fdd2
reference) and by reports/item36_20261129/c/powder_kdpb.py (KDP_b_ice reference); computes nothing but ratios of
the numbers in them. The powder average is rotation-invariant (each tensor in its own calculation frame; SA_NO3
frame x || a, y || b, z = x cross y, Cc, point group m).

Regression first (STOP on mismatch): the production series 462/693/924 must give the recorded steps
(RERUN_CHECKS.md and the summary.csv row: 1064 nm +1.14 / -5.17 / +6.01 %, 1550 nm +1.07 / -5.12 %, static
+1.05 / -5.04 % for 462->924 / 693->924 / 462->693, two decimals).

usage (repo mirror root as cwd):
  python -I -B g8_powder_steps.py --spb LABEL NBS SPB_JSON [...] --kdpb LABEL NBS POWDER_KDPB_JSON SAMPLE [...]
         --pairs 462:924,693:924,462:693 --out-json J --out-txt T
  LABEL groups a series (e.g. production_xKDPa, optB88_xKDPa, optB88_xKDPb); the series named production_xKDPa is
  the regression series.
"""
import argparse
import hashlib
import json
import sys

POINTS = ("1064", "1550", "static")
UPPER = 5.0            # upper edge of the x2 window around the measured 2.5 x KDP (san_powder_benchmark.py)
RECORDED = {("1064", 462, 924): 1.14, ("1064", 693, 924): -5.17, ("1064", 462, 693): 6.01,
            ("1550", 462, 924): 1.07, ("1550", 693, 924): -5.12, ("static", 462, 924): 1.05,
            ("static", 693, 924): -5.04}


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spb", nargs=3, action="append", default=[], metavar=("LABEL", "NBS", "JSON"))
    ap.add_argument("--kdpb", nargs=4, action="append", default=[], metavar=("LABEL", "NBS", "JSON", "SAMPLE"))
    ap.add_argument("--pairs", default="462:924,693:924,462:693")
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--out-txt", required=True)
    A = ap.parse_args()
    S = {}
    for lab, n, js in A.spb:
        P = json.load(open(js))["points"]
        S.setdefault(lab, {})[int(n)] = dict(file=js, md5=md5(js), v={k: dict(
            powder_ratio=P[k]["powder_ratio"], with_Im=P[k]["powder_ratio_complex"],
            perp=P[k]["powder_ratio_perp"]) for k in POINTS})
    for lab, n, js, smp in A.kdpb:
        P = json.load(open(js))["samples"][smp]["vs_KDP_b_ice"]
        S.setdefault(lab, {})[int(n)] = dict(file=js, md5=md5(js), sample=smp, v={k: dict(
            powder_ratio=P[k]["powder_ratio"], with_Im=P[k]["powder_ratio_with_Im"],
            perp=P[k]["powder_ratio_perp"]) for k in POINTS})
    pairs = [tuple(int(x) for x in p.split(":")) for p in A.pairs.split(",") if p]
    out = dict(script="reports/item36_20261129/c/g8_evidence/g8_powder_steps.py",
               convention="step a -> b = (r_b - r_a) / r_b x 100 (relative to the larger nband_sum; RERUN_CHECKS.md, "
                          "summary.csv powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_ar1083); also r_b/r_a - 1",
               frame="SA_NO3 calculation frame x || a, y || b, z = x cross y (Cc, point group m); powder average "
                     "rotation-invariant", upper_edge_x2_window=UPPER, series={})
    L = ["SAN powder ratio band steps (" + out["convention"] + ")"]
    for lab in S:
        ser = dict(files={n: dict(file=S[lab][n]["file"], md5=S[lab][n]["md5"],
                                  **({"sample": S[lab][n]["sample"]} if "sample" in S[lab][n] else {}))
                          for n in sorted(S[lab])}, values={}, steps={}, above_upper={})
        L.append(f"\n{lab}: " + "; ".join(f"{n} {S[lab][n]['file']} ({S[lab][n]['md5'][:8]}"
                                          + (f", sample {S[lab][n]['sample']}" if "sample" in S[lab][n] else "") + ")"
                                          for n in sorted(S[lab])))
        for k in POINTS:
            ser["values"][k] = {n: S[lab][n]["v"][k] for n in sorted(S[lab])}
            ser["above_upper"][k] = {n: S[lab][n]["v"][k]["powder_ratio"] > UPPER for n in sorted(S[lab])}
            L.append(f"  {k:>6}: ratio " + ", ".join(f"{n} {S[lab][n]['v'][k]['powder_ratio']:.4f}" for n in sorted(S[lab]))
                     + " | with Im " + ", ".join(f"{n} {S[lab][n]['v'][k]['with_Im']:.4f}" for n in sorted(S[lab]))
                     + " | perp " + ", ".join(f"{n} {S[lab][n]['v'][k]['perp']:.4f}" for n in sorted(S[lab]))
                     + " | > 5.0: " + ", ".join(f"{n} {'yes' if ser['above_upper'][k][n] else 'NO'}"
                                                for n in sorted(S[lab])))
            for a, b in pairs:
                if a not in S[lab] or b not in S[lab]:
                    continue
                st = {}
                for q in ("powder_ratio", "with_Im", "perp"):
                    ra, rb = S[lab][a]["v"][k][q], S[lab][b]["v"][k][q]
                    st[q] = dict(a=ra, b=rb, rel_to_larger_pct=100 * (rb - ra) / rb, b_over_a_minus_1_pct=100 * (rb / ra - 1))
                ser["steps"].setdefault(k, {})[f"{a}->{b}"] = st
                s = st["powder_ratio"]
                L.append(f"          {a} -> {b}: {s['a']:.4f} -> {s['b']:.4f}: {s['rel_to_larger_pct']:+.2f} % (production "
                         f"convention), {s['b_over_a_minus_1_pct']:+.2f} % (b/a - 1); with Im "
                         f"{st['with_Im']['rel_to_larger_pct']:+.2f} %; perp {st['perp']['rel_to_larger_pct']:+.2f} %")
        out["series"][lab] = ser
    if "production_xKDPa" in out["series"]:
        st = out["series"]["production_xKDPa"]["steps"]
        reg = {f"{k} {a}->{b}": (round(st[k][f"{a}->{b}"]["powder_ratio"]["rel_to_larger_pct"], 2), v)
               for (k, a, b), v in RECORDED.items() if k in st and f"{a}->{b}" in st[k]}
        bad = {x: y for x, y in reg.items() if y[0] != y[1]}
        out["regression_production"] = dict(recorded=RECORDED.__repr__(), got=reg, ok=not bad)
        if bad:
            sys.exit(f"[g8_powder_steps] STOP: production steps differ from the recorded ones: {bad}")
        L.insert(1, f"regression: production 462/693/924 steps reproduce the recorded RERUN_CHECKS.md / summary.csv values "
                    f"({len(reg)} of {len(RECORDED)} checked, two decimals): PASS")
    json.dump(out, open(A.out_json, "w"), indent=1)
    open(A.out_txt, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
