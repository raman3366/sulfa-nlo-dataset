#!/usr/bin/env python3
"""Candidate summary.csv rows for the NC-recipe HSE06 gaps and the UV edges (go/no-go decision Q3, 29 Nov 2026).

  python3 scripts/make_nc_gap_rows.py [OUT_CSV]      (repo root as cwd; default results/stage2/NC_gap_rows_candidate.csv)

Decision Q3 (Anantha, 29 Nov 2026, reports/decisions/2026-11-29_DECISIONS.md): the go/no-go HSE gap column is the NC
recipe (decision D1 option b, 16 Nov; reports/PLAN_2026-11-16_decisions.md section 1); add the NC gap rows, including
SA_Cl's US Gamma PBE term. This script writes, for the eight go/no-go systems:
  * SA_Cl E_gap_Gamma_PBE_US: the one recipe input that is not a summary.csv row, read from the archived QE output
    (first SCF of the 13 Nov US Gamma-tricks HSE run; source choice in SOURCE_NOTE below);
  * <ID> E_gap_HSE06_NC_recipe: the recipe value, computed by eg_hse_nc() of scripts/gonogo_table.py (imported, not
    copied) from the traced summary.csv rows (+ the SA_Cl row above);
  * <ID> UV_edge_HSE06_NC_recipe: HANDOVER Stage 2 deliverable lambda = hc / E_g(HSE06), the constant parsed from
    HANDOVER.md by gonogo_table.constants(), applied to the gap as the gap row prints it (one rounding).
Checks: the recipe reproduces the worked values of PLAN_2026-11-16 section 1 (KDP_c, SA_H2PO4, SA_ClO4) and of
validation/hse_nc_crosscheck/SA_SO4/RESULT.md, parsed from their text; no (system, quantity) is in summary.csv yet.
Header and column order = results/summary.csv; csv.writer(lineterminator='\\r\\n'); git_commit = current short HEAD.
Nothing is appended to results/summary.csv (the lead appends with tools/append_rows.py).
"""
import csv
import hashlib
import inspect
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import gonogo_table as G  # noqa: E402  (eg_hse_nc, Book, Row, parse_csv_bytes, constants, fnum, HEADER)

DATE = "2026-11-29"
OUT_DEFAULT = "results/stage2/NC_gap_rows_candidate.csv"
DEC = "reports/decisions/2026-11-29_DECISIONS.md"
PLAN = "reports/PLAN_2026-11-16_decisions.md"
SYSTEMS = G.SYSTEMS                     # KDP_a, KDP_b, KDP_c, SA_NO3, SA_H2PO4, SA_ClO4, SA_Cl, SA_SO4
Q_GAP, Q_UV, Q_US = "E_gap_HSE06_NC_recipe", "UV_edge_HSE06_NC_recipe", "E_gap_Gamma_PBE_US"

# SA_Cl US Gamma PBE gap: the run the records treat as final
US_FINAL = "/root/sulfa-nlo-archive/v1_c3_final/runs/SA_Cl/02_qe_electronic/hse_gap.seg0.out"
US_FINAL_REMOTE = "snlo-v1:/data/runs/SA_Cl/02_qe_electronic/hse_gap.seg0.out"
US_CANCELLED = "/root/sulfa-nlo-archive/v1_c2_hse_k111/hse_gap.seg0.out"
US_CANCELLED_TWIN = ("/root/sulfa-nlo-archive/v1_c3_final/runs/SA_Cl/02_qe_electronic/"
                     "hse_gap.c4k111-20261113-cancelled.seg0.out")
NC_PARTNER = "validation/hse_nc_crosscheck/SA_Cl/hse_nc_e90.seg0.out"


def md5(p, n=8):
    return hashlib.md5(open(p, "rb").read()).hexdigest()[:n]


def homo_lumo(path):
    """(HOMO, LUMO, strings) of the first 'highest occupied, lowest unoccupied level' line (the PBE SCF that precedes
    the EXX loop) and whether the run uses QE's gamma-point algorithms."""
    t = open(path).read()
    m = re.search(r"highest occupied, lowest unoccupied level \(ev\):\s+(\S+)\s+(\S+)", t)
    assert m, path
    return float(m.group(1)), float(m.group(2)), m.group(1), m.group(2), "gamma-point specific algorithms are used" in t


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else OUT_DEFAULT
    os.chdir(REPO)
    head = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True, check=True).stdout.strip()
    raw = open(G.SUMMARY, "rb").read()
    rows, anomalies, _ = G.parse_csv_bytes(raw)
    header = next(csv.reader([raw.decode().splitlines()[0]]))
    assert header == G.HEADER, header
    have = {(r.system, r.quantity) for r in rows}
    dec = open(DEC, encoding="utf-8").read()
    assert re.search(r"HSE gap column: \*\*NC recipe\*\* \(D1 option b, 16 Nov\); add the NC gap rows incl\. SA_Cl's "
                     r"US Γ PBE term", dec), "decision Q3 wording not found"
    C = G.constants()
    # eg_hse_nc() is cited by the md5 of its own source text (gonogo_table.py itself is edited for other columns)
    g_src = inspect.getsource(G.eg_hse_nc)
    g_md5 = hashlib.md5(g_src.encode()).hexdigest()[:8]
    h_src = subprocess.run(["git", "show", "HEAD:scripts/gonogo_table.py"], capture_output=True, text=True).stdout
    g_in_head = g_src in h_src
    plan_us = re.search(r"SA_Cl's US Γ-run PBE gap is ([\d.]+) eV \(`([^`]+)`\)", open(PLAN, encoding="utf-8").read())
    assert plan_us and plan_us.group(2) == US_CANCELLED, plan_us and plan_us.groups()

    # ---- SA_Cl US Gamma PBE term (decision Q3) ---------------------------------------------------------------
    h, l, hs, ls, gam = homo_lumo(US_FINAL)
    h2, l2, hs2, ls2, gam2 = homo_lumo(US_CANCELLED)
    hn, ln, hns, lns, gamn = homo_lumo(NC_PARTNER)
    assert gam and gamn and not gam2, (gam, gamn, gam2)          # final US and NC partner both Gamma tricks
    assert md5(US_CANCELLED, 32) == md5(US_CANCELLED_TWIN, 32)    # v1_c2_hse_k111 = the run tagged cancelled
    us = round(l - h, 4)
    us_c = round(l2 - h2, 4)
    nc_row = [r for r in rows if r.system == "SA_Cl" and r.quantity == "E_gap_Gamma_PBE_NC"][-1]
    assert abs(G.fnum(nc_row.value) - round(ln - hn, 4)) < 1e-9, (nc_row.value, ln - hn)
    us_fields = [
        "SA_Cl", Q_US, "%.4f" % us, "eV",
        "PBE, SSSP 1.3 US/PAW 70/560 Ry; k 1x1x1 (Gamma tricks); nbnd 288; relaxed geometry; first SCF of the 13 Nov "
        "US Gamma-tricks HSE06 run (QE 7.5; the HSE part never finished); the US partner of E_gap_Gamma_PBE_NC "
        "(whose NC input was made from the production US Gamma-tricks input)",
        "%s (md5 %s; %s)" % (US_FINAL, md5(US_FINAL), US_FINAL_REMOTE), DATE, head,
        "decision Q3 (Anantha, 29 Nov 2026, %s): the NC gap recipe's US Gamma PBE term of SA_Cl; %s - %s eV (lowest "
        "unoccupied - highest occupied at Gamma, PBE SCF before the EXX loop); NC - US at Gamma %+.4f eV (NC %s, "
        "summary.csv L%d); source choice: this is the run the records treat as final, the Gamma-tricks run v1 restarted "
        "23:47 IST 13 Nov after the complex k111 run was cancelled (PROGRESS.md 2026-11-13 rows; the cancelled run's "
        "outputs sit beside it as hse_gap.c4k111-20261113-cancelled.seg*.out = %s, md5 %s), the file "
        "validation/hse_nc_crosscheck/SA_Cl/RESULT.md uses, and the same Gamma-tricks setup as the NC partner; the "
        "cancelled k111 run gives %s - %s = %.4f eV (the value %s section 1 quotes: %s eV from that file), %+.4f eV from "
        "this row" % (DEC, ls, hs, G.fnum(nc_row.value) - us, nc_row.value, nc_row.line, US_CANCELLED, md5(US_CANCELLED),
                      ls2, hs2, us_c, PLAN, plan_us.group(1), us_c - us)]
    assert float(plan_us.group(1)) == us_c, (plan_us.group(1), us_c)
    cand_file = out
    us_row = G.Row(1, us_fields, origin=cand_file)
    book = G.Book(rows, [us_row])

    # ---- NC-recipe gaps and UV edges --------------------------------------------------------------------------
    outrows = [us_fields]
    vals = {}
    for s in SYSTEMS:
        for q in (Q_GAP, Q_UV):
            assert (s, q) not in have, (s, q)
        val, used, rec, miss = G.eg_hse_nc(book, s)
        assert val is not None and not miss, (s, miss)
        vals[s] = val
        pbe = used[0]
        assert pbe.quantity == "E_gap_PBE_band_edges"
        kind = (re.match(r"\s*(indirect|direct)", pbe.note or "") or [None, "?"])[1]
        dnc = [u for u in used if u.quantity == "Delta_HSE_NC"][0]
        kset = re.search(r"(Gamma|\d+ k \([^)]*\)|\d+ k)", dnc.level_of_theory)
        srcs = []
        for u in used:
            p, m5 = G.first_path(u.source_file)
            if u.origin == G.SUMMARY:
                loc = "results/summary.csv L%d %s" % (u.line, u.quantity)
            else:
                loc = "%s %s (this file)" % (u.origin, u.quantity)
            if p and not m5 and os.path.isfile(p):
                srcs.append("%s (%s md5 %s)" % (loc, p, md5(p)))
            else:
                srcs.append("%s (%s)" % (loc, u.source_file.split(" (")[0]))
        old = [r for r in rows if r.system == s and r.quantity == "E_gap_HSE06_estimate"]
        oldtxt = ("; 30 Oct US-Delta row E_gap_HSE06_estimate %s eV (L%d), NC recipe %+.4f eV from it"
                  % (old[-1].value, old[-1].line, val - G.fnum(old[-1].value)) if old else
                  "; no US-Delta HSE row for this system")
        lot = ("HSE06 band gap by the NC recipe (%s section 1, decision D1 option b, 16 Nov; go/no-go decision Q3, "
               "29 Nov 2026): %s; band-edge PBE gap from QE (SSSP 1.3 US/PAW 70/560 Ry, PBE+D3(BJ) relaxed geometry); "
               "Delta_HSE^NC from QE HSE06 with PseudoDojo NC-SR 0.4.1 PBE, 90 Ry (%s); derived here, no new compute"
               % (PLAN, rec, kset.group(1) if kset else dnc.level_of_theory))
        note = ("decision Q3 (Anantha, 29 Nov 2026, %s): the go/no-go HSE gap column; %s band-edge gap (L%d: %s), so the "
                "%s Delta_HSE^NC is applied to the %s gap (PLAN section 1); computed by eg_hse_nc() of "
                "scripts/gonogo_table.py (function source md5 %s%s) from the rows in source_file%s"
                % (DEC, kind, pbe.line, pbe.note.strip(), kset.group(1) if kset else "k-set", kind, g_md5,
                   ", as committed at %s" % head if g_in_head else ", working copy", oldtxt))
        outrows.append([s, Q_GAP, "%.4f" % val, "eV", lot, "; ".join(srcs), DATE, head, note])
        g = float("%.4f" % val)
        uv = C["uv_hc"] / g
        assert f"{round(uv, 3):.0f}" == f"{uv:.0f}", (s, uv)       # the 3-decimal row shows the same whole nm
        outrows.append([s, Q_UV, "%.3f" % uv, "nm",
                        "UV cut-off estimate lambda = %g / E_g(HSE06, NC recipe) (%s) with E_g = %s eV (%s row of this "
                        "file); periodic HSE06 only (HANDOVER: no gas-phase ion pairs for gaps or UV edges)"
                        % (C["uv_hc"], C["src_uv"], "%.4f" % val, Q_GAP),
                        "%s %s (this file); %s" % (cand_file, Q_GAP, "; ".join(srcs)), DATE, head,
                        "HANDOVER Stage 2 deliverable (UV cut-off estimate per system) and the go/no-go UV edge column "
                        "(decision Q3, 29 Nov 2026); %.3f nm, shown as %.0f nm; from the %s HSE06 gap (NC recipe)"
                        % (uv, uv, kind)])
    # ---- checks against the worked values in the plan and the SA_SO4 result (parsed, not typed) ---------------
    P = open(PLAN, encoding="utf-8").read()
    want = {"KDP_c": "KDP_c_midH", "SA_H2PO4": "SA_H2PO4", "SA_ClO4": "SA_ClO4"}
    got = re.findall(r"(KDP_c|SA_H2PO4|SA_ClO4) [\d.]+ \+ [\d.]+ \+ [\d.]+ = \*\*([\d.]+) eV\*\*", P)
    assert len(got) == 3, got
    for k, v in got:
        assert round(vals[want[k]], 4) == float(v), (k, vals[want[k]], v)
    R = G.norm(open("validation/hse_nc_crosscheck/SA_SO4/RESULT.md", encoding="utf-8").read())
    m = re.search(r"= ([\d.]+) \+ ([\d.]+) \+ ([\d.]+) = ([\d.]+) eV", R)
    assert m and round(vals["SA_SO4"], 4) == float(m.group(4)), (vals["SA_SO4"], m and m.group(4))
    keys = [(r[0], r[1]) for r in outrows]
    assert len(keys) == len(set(keys))
    assert (("SA_Cl", Q_US) not in have)
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\r\n")
        w.writerow(G.HEADER)
        for r in outrows:
            assert len(r) == len(G.HEADER) and all(r[i] for i in (0, 1, 2, 5, 7)), r[:3]
            assert "[PENDING" not in r[8]
            w.writerow(r)
    print("%d rows -> %s (git_commit %s; eg_hse_nc() source md5 %s, %s)" % (len(outrows), out, head, g_md5,
                                                                          "= HEAD" if g_in_head else "NOT in HEAD"))
    for s in SYSTEMS:
        print("  %-11s E_g(HSE06, NC) %.4f eV  UV %.3f nm" % (s, vals[s], C["uv_hc"] / float("%.4f" % vals[s])))


if __name__ == "__main__":
    main()
