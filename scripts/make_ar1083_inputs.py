#!/usr/bin/env python3
"""optic inputs of the ABINIT 10.8.3 (R+AR)/2 reruns (reports/PLAN_2026-11-16_decisions.md §2 M5, M2, M3, M4; §3),
each a scripted copy of a recorded production input. Edits, and nothing else:
  * file names: ddk_?o_1WF<n> -> ddk_?o_EVK.nc and nscf_fullbzo_WFK -> nscf_fullbzo_GSR.nc (the EVK route, KDP_a
    132/132 byte-identical, validation/optic_evk_rerun) where the source still names the 1WF/WFK files;
  * do_antiresonant = .FALSE. after nband_sum (10.8.3 nlinopt with the anti-resonant terms; true chi(2) = file / 2,
    applied by scripts/optic_analysis.py from the input and the optic log);
  * scissor: only for the HSE runs, the NC protocol value read from results/stage2/<ID>/scissor_nc.json
    (scissor_Ha, scissor_plus300meV_Ha, scissor_minus300meV_Ha), written as %.10f like the production inputs;
    pbe (0), expedge and the conv runs keep their scissor;
  * nonlin_comp: only where the step names it (M5: the 8 components allowed in point group 2 for SA_ClO4, from
    optic_analysis.point_group/projector on gs.abi, the subset confirmed by validation (d); M4: the 10 components
    allowed in point group m for SA_H2PO4, derived the same way, = validation (d2); S1-8: the 10 point-group-m
    components of SA_NO3 (Cc), derived the same way, validation/optic1083/s18/no3_allowed.json); M2/M3 keep the
    production component lists.
  * P6/P7 (KDP_b_ice, piserver, one job per component, plan §2): each production input is split into one input per
    component, written as <stem>_lin<ij>.in (num_lin_comp = 1, num_nonlin_comp = 0) and <stem>_shg<ijk>.in
    (num_lin_comp = 0, num_nonlin_comp = 1), the production lists (6 linear + 18 SHG) one by one; outputs merge by
    dropping "_lin<ij>"/"_shg<ijk>" from the file names (validation/optic1083/p6/SPLIT.md).
  * nband_sum: only where the step names it (S18scan, plan §7.2 (a): the SA_NO3 band scan from the S1-8 hse source,
    nband_sum 231/462/693 = 2.75/5.5/8.25 x nocc 84, as M5's 253/506/759 = 2.75/5.5/8.25 x nocc 92 for SA_ClO4;
    with the S1-8 924 point, 462 -> 924 is the last doubling). The output then differs from the S1-8 optic_hse.in
    in nband_sum only.
  * S2X / H2C (s2 lane 2, reports/PLAN_quality_novelty_2026-11-17.md 1.9 (a) and the lead's SA_H2PO4 contingency, 17 Nov):
    one input per component in the P6/P7 form (s2: 16 GB, 1 rank, 12-h Spot windows; a job of <= ~1.5 h). S2X: SA_NO3
    experimental-edge optic from the V2 EVK, nband_sum 924, the 10 point-group-m components, scissor from
    results/stage3/SA_NO3/expedge_ar1083/scissor_expedge.json (scripts/scissor_expedge_nc.py). H2C: SA_H2PO4 on the
    archived nb14 EVK (1420 bands), nband_sum 644 / 1012 / 1288 (7 / 11 / 14 x nocc 92), NC scissor, 10 point-group-m
    components; templates (__SCISSOR_..._HA__) are filled with the scissor value.
  * S36 (item 3.6, reports/item36_20261129/DESIGN.md §4 and §10 A4): SA_NO3 on the optB88-vdW geometry
    (conv/optb88/SA_NO3, G0-checked), the S1-8 recipe from conv/optb88/SA_NO3/03_abinit_optics/optic_hse.in
    (= systems/SA_NO3 optic_hse.in 25133cc6, checked): O1 optic_hse.in at the optB88 NC scissor
    (conv/optb88/SA_NO3/scissor_nc.json scissor_Ha; = S1-8 optic_hse.in f8e13d8f except the scissor line), O2
    optic_hse_prodsc.in at the production NC scissor (results/stage2/SA_NO3/scissor_nc.json; checked to be a byte copy
    of f8e13d8f), O3 optic_hse_nbs462.in at the optB88 scissor (= S18scan nbs462 af8d051c except the scissor line).
    The set refuses to run until finish_scissor.sh has written the optB88 scissor_nc.json (no placeholder value), and
    checks that file's sources (the item-3.6 NC HSE and delta_NC outputs, md5 as recorded) before writing anything.
usage (repo root): python3 scripts/make_ar1083_inputs.py SET [--allowed-subsets]
  SET = m5 | m2 | m3 | m4 | p9 | m6 | p6 | p7 | s18 | s18scan | s2x | h2c | s36
  --allowed-subsets (not the default; only if the lead/Anantha choose it): M2/M3 nonlin_comp = the point-group-allowed
  components (KDP_c -42m: 123,213,312; KDP_a mm2: 113,223,311,322,333), the plan §3 "symmetry-allowed component
  subsets" efficiency (KDP_c n1); about 1/6 (KDP_c) and 1/4 (KDP_a) of the 18-component cost.
Writes the inputs and, per target folder, INPUTS_MD5.txt and INPUTS_DIFF.txt (source md5 + unified diff), appending
or replacing the entries of this SET."""
import difflib
import hashlib
import json
import os
import re
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
CLO4_ALLOWED = ["123", "112", "211", "222", "233", "213", "323", "312"]   # point group 2 (P2_1), y unique
KDPC_ALLOWED = ["123", "213", "312"]                                      # -42m (I-42d), optic_analysis.projector
KDPA_ALLOWED = ["113", "223", "311", "322", "333"]                        # mm2 (Fdd2)
H2PO4_ALLOWED = ["111", "122", "133", "113", "223", "212", "311", "322", "333", "313"]  # m (Pc), mirror _|_ y (M4)
NO3_ALLOWED = ["111", "122", "133", "113", "223", "212", "311", "322", "333", "313"]    # m (Cc), mirror _|_ y (S1-8)
# S36 (item 3.6): the optB88-geometry scissor file and the S1-8 / S18scan inputs the set is checked against
S36_SC = "conv/optb88/SA_NO3/scissor_nc.json"
S36_SRC = "conv/optb88/SA_NO3/03_abinit_optics/optic_hse.in"
S36_DIR = "results/stage3/SA_NO3/optb88_ar1083"
S36_REF = {"src": ("systems/SA_NO3/03_abinit_optics/optic_hse.in", "25133cc6d40398ff2810f9b585355be4"),
           "o2": ("results/stage3/SA_NO3/production_ar1083/optic_hse.in", "f8e13d8f82a2e7763af8d82fb0398a1d"),
           "o3": ("results/stage3/SA_NO3/production_ar1083/optic_hse_nbs462.in", "af8d051cb9764edbd7adcb4b49b147d8")}
S36_SOURCES = {"qe_hse_nc": "conv/optb88/SA_NO3/scissor/nc_hse/hse_nc_e90.out",
               "delta_qe": "conv/optb88/SA_NO3/scissor/nc_hse/hse_nc_e90.out",
               "delta_abinit": "conv/optb88/SA_NO3/scissor/delta_nc/gamma_pbeo_GSR_eigenvalues.txt"}


def die(m):
    sys.exit("make_ar1083_inputs: " + m)


def rd(f):
    with open(os.path.join(ROOT, f)) as fh:
        return fh.read()


def sub1(pat, rep, s, n=1):
    t, k = re.subn(pat, rep, s, flags=re.M)
    if k != n:
        die(f"pattern {pat!r}: {k} matches, expected {n}")
    return t


def to_evk(s):
    if "_EVK.nc" in s:
        if "nscf_fullbzo_GSR.nc" not in s:
            die("EVK names without the GSR file")
        return s
    s = sub1(r"'ddk_([xyz])o_1WF\d+'", r"'ddk_\1o_EVK.nc'", s, 3)
    return sub1(r"'nscf_fullbzo_WFK'", "'nscf_fullbzo_GSR.nc'", s)


def ar_false(s):
    if "do_antiresonant" in s:
        die("source already sets do_antiresonant")
    return sub1(r"^( nband_sum  = \d+\n)", r"\g<1> do_antiresonant = .FALSE.,\n", s)


def set_scissor(s, ha):
    if re.search(r"^ scissor    = __SCISSOR_[A-Z_]+_HA__,\n", s, re.M):   # make_inputs.py template (expedge, nb14)
        return sub1(r"^( scissor    = )__SCISSOR_[A-Z_]+_HA__,\n", r"\g<1>%.10f,\n" % ha, s)
    return sub1(r"^( scissor    = )[-0-9.eEdD]+,\n", r"\g<1>%.10f,\n" % ha, s)


def set_nbs(s, n):
    return sub1(r"^( nband_sum  = )\d+\n", r"\g<1>%d\n" % n, s)


def set_nonlin(s, comps):
    prod = re.search(r"^ nonlin_comp = ([0-9,]+)\n", s, re.M).group(1).rstrip(",").split(",")
    keep = [c for c in prod if c in comps]
    if len(keep) != len(comps):
        die(f"components {comps} not all in the source list {prod}")
    return sub1(r"^ num_nonlin_comp = \d+,\n nonlin_comp = [0-9,]+\n",
                " num_nonlin_comp = %d,\n nonlin_comp = %s,\n" % (len(keep), ",".join(keep)), s)


def set_lin(s, comps):
    prod = re.search(r"^ lin_comp = ([0-9,]+)\n", s, re.M).group(1).rstrip(",").split(",")
    if not set(comps) <= set(prod):
        die(f"linear components {comps} not all in the source list {prod}")
    new = " num_lin_comp = %d,\n lin_comp = %s,\n" % (len(comps), ",".join(comps)) if comps else " num_lin_comp = 0,\n"
    return sub1(r"^ num_lin_comp = \d+,\n lin_comp = [0-9,]+\n", new, s)


def set_one_nonlin(s, comps):
    """P6/P7 split: num_nonlin_comp = 0 or one component of the source list (the tested 10.8.3 forms: M1 b3, T1 lin)."""
    prod = re.search(r"^ nonlin_comp = ([0-9,]+)\n", s, re.M).group(1).rstrip(",").split(",")
    if len(comps) > 1 or not set(comps) <= set(prod):
        die(f"split job components {comps}: not 0 or 1 of the source list {prod}")
    new = " num_nonlin_comp = 1,\n nonlin_comp = %s,\n" % comps[0] if comps else " num_nonlin_comp = 0,\n"
    return sub1(r"^ num_nonlin_comp = \d+,\n nonlin_comp = [0-9,]+\n", new, s)


def nc_scissor(sid, key, path=None):
    path = path or f"results/stage2/{sid}/scissor_nc.json"
    j = json.loads(rd(path))
    return float(j[key]), f"{path}:{key} = {j[key]}"


def spec(sid, src, out, sc_key=None, comps=None, lin=None, nbs=None, sc_file=None):
    return dict(sid=sid, src=src, out=out, sc_key=sc_key, comps=comps, lin=lin, nbs=nbs, sc_file=sc_file)


# P6/P7 (plan §2: KDP_b optic one job per component): the production lists of results/stage3/KDP_b_ice/production
KDPB_LIN = ["11", "22", "33", "23", "13", "12"]
KDPB_SHG = ["111", "122", "133", "123", "113", "112", "211", "222", "233", "223", "213", "212", "311", "322", "333",
            "323", "313", "312"]


def split(sid, v, sc_key, lin, shg):
    src = f"results/stage3/{sid}/production/optic_{v}.in"
    out = f"results/stage3/{sid}/production_ar1083/optic_{v}_%s.in"
    return ([spec(sid, src, out % f"lin{c}", sc_key, [], [c]) for c in lin] +
            [spec(sid, src, out % f"shg{c}", sc_key, [c], []) for c in shg])


LIN6 = ["11", "22", "33", "23", "13", "12"]


def split1(sid, src, out, sc_key, lin, shg, nbs=None, sc_file=None):
    """One input per component (P6/P7 form) from any source; out has one %s for lin<ij> / shg<ijk>."""
    return ([spec(sid, src, out % f"lin{c}", sc_key, [], [c], nbs, sc_file) for c in lin] +
            [spec(sid, src, out % f"shg{c}", sc_key, [c], [], nbs, sc_file) for c in shg])


SETS = {
    "m5": [spec("SA_ClO4", f"results/stage3/SA_ClO4/production/optic_hse_nbs{n}.in",
                f"results/stage3/SA_ClO4/production_ar1083/optic_hse_nbs{n}.in", "scissor_Ha", CLO4_ALLOWED)
           for n in (253, 506, 759)],
    "m2": [spec("KDP_c_midH", "results/stage3/KDP_c_midH/production/optic_pbe.in",
                "results/stage3/KDP_c_midH/production_ar1083/optic_pbe.in"),
           spec("KDP_c_midH", "results/stage3/KDP_c_midH/expedge/optic_expedge.in",
                "results/stage3/KDP_c_midH/expedge_ar1083/optic_expedge.in")] +
          [spec("KDP_c_midH", f"results/conv/{s}/KDP_c_midH/{f}.in", f"results/conv_ar1083/{s}/KDP_c_midH/{f}.in")
           for s, f in (("ecut48", "optic_pbe"), ("ecut52", "optic_pbe"), ("k45", "optic_pbe"),
                        ("broad", "optic_pbe"), ("broad", "optic_pbe_b0p001"), ("broad", "optic_pbe_b0p004"),
                        ("nb11", "optic_pbe_nbs96"), ("nb11", "optic_pbe_nbs160"), ("nb11", "optic_pbe_nbs240"),
                        ("nb11", "optic_pbe_nbs320"))],
    "m3": [spec("KDP_c_midH", f"results/stage3/KDP_c_midH/production/optic_{v}.in",
                f"results/stage3/KDP_c_midH/production_ar1083/optic_{v}.in", k)
           for v, k in (("hse", "scissor_Ha"), ("hse_plus300meV", "scissor_plus300meV_Ha"),
                        ("hse_minus300meV", "scissor_minus300meV_Ha"))] +
          [spec("KDP_a_Fdd2", "results/stage3/KDP_a_Fdd2/production/optic_pbe.in",
                "results/stage3/KDP_a_Fdd2/production_ar1083/optic_pbe.in"),
           spec("KDP_a_Fdd2", "results/stage3/KDP_a_Fdd2/expedge/optic_expedge.in",
                "results/stage3/KDP_a_Fdd2/expedge_ar1083/optic_expedge.in")],
    # M4 (plan §2, msi, after M3): SA_H2PO4 production 1012-band hse / pbe / +-300 meV, then the nbs 253/506/759 scan
    # at the NC scissor (as M5); the 10 point-group-m components (optic_analysis point_group/projector on gs.abi,
    # = validation (d2)); pbe keeps scissor 0
    "m4": [spec("SA_H2PO4", f"results/stage3/SA_H2PO4/production/optic_{v}.in",
                f"results/stage3/SA_H2PO4/production_ar1083/optic_{v}.in", k, H2PO4_ALLOWED)
           for v, k in (("hse", "scissor_Ha"), ("pbe", None), ("hse_plus300meV", "scissor_plus300meV_Ha"),
                        ("hse_minus300meV", "scissor_minus300meV_Ha"),
                        ("hse_nbs253", "scissor_Ha"), ("hse_nbs506", "scissor_Ha"), ("hse_nbs759", "scissor_Ha"))],
    # P9 (plan §2 P9, §7.3; Anantha 16 Nov: SA_ClO4 at 1012 bands with a stated uncertainty unless the quota allows A):
    # SA_ClO4 archived (old, 1116-band) EVK, the production nband_sum 1012, hse / pbe / +-300 meV at the NC scissor, the
    # 8 point-group-2 components (as M5); pbe keeps scissor 0. Run on s1 (c2d-highmem-8) as one 4-rank job per input
    "p9": [spec("SA_ClO4", f"results/stage3/SA_ClO4/production/optic_{v}.in",
                f"results/stage3/SA_ClO4/production_ar1083/optic_{v}.in", k, CLO4_ALLOWED)
           for v, k in (("hse", "scissor_Ha"), ("pbe", None), ("hse_plus300meV", "scissor_plus300meV_Ha"),
                        ("hse_minus300meV", "scissor_minus300meV_Ha"))],
    # M6 (plan §2 M6, run on piserver as M2/M3 were): KDP_a hse / +-300 meV at its NC scissor
    # (results/stage2/KDP_a_Fdd2/scissor_nc.json), production component lists (lead, 16 Nov ~19:20 IST)
    "m6": [spec("KDP_a_Fdd2", f"results/stage3/KDP_a_Fdd2/production/optic_{v}.in",
                f"results/stage3/KDP_a_Fdd2/production_ar1083/optic_{v}.in", k)
           for v, k in (("hse", "scissor_Ha"), ("hse_plus300meV", "scissor_plus300meV_Ha"),
                        ("hse_minus300meV", "scissor_minus300meV_Ha"))],
    # P6 / P7 (plan §2, piserver, 11.2/12.2 GB peak, run alone): KDP_b_ice optic_pbe (scissor 0), then hse / +-300 meV
    # at its NC scissor (results/stage2/KDP_b_ice/scissor_nc.json); one job per component of the production lists
    "p6": split("KDP_b_ice", "pbe", None, KDPB_LIN, KDPB_SHG),
    "p7": [sp for v, k in (("hse", "scissor_Ha"), ("hse_plus300meV", "scissor_plus300meV_Ha"),
                           ("hse_minus300meV", "scissor_minus300meV_Ha"))
           for sp in split("KDP_b_ice", v, k, KDPB_LIN, KDPB_SHG)],
    # S1-8 (plan §2 S1-8 "P8", §3): SA_NO3 production optic from the V2 EVK (skdt2 s3, nband 1020, nbdbuf 96, 100 k),
    # the production nband_sum 924 (= 1020 - 96), hse / pbe / +-300 meV at the NC scissor (scissor_nc.json; the
    # sources hold the US 0.0604938 Ha), pbe keeps 0; the 10 point-group-m components (Cc, mirror _|_ y; optic_analysis
    # point_group/projector on gs.abi = ABINIT's symrel, validation/optic1083/s18/no3_allowed.json). One 4-rank job per
    # input on s1 (c2d-highmem-8)
    "s18": [spec("SA_NO3", f"systems/SA_NO3/03_abinit_optics/optic_{v}.in",
                 f"results/stage3/SA_NO3/production_ar1083/optic_{v}.in", k, NO3_ALLOWED)
            for v, k in (("hse", "scissor_Ha"), ("pbe", None), ("hse_plus300meV", "scissor_plus300meV_Ha"),
                         ("hse_minus300meV", "scissor_minus300meV_Ha"))],
    # S18scan (plan §7.2 (a), approved by Anantha 16 Nov: band acceptance on max|d| < 5 % over the last doubling): the
    # SA_NO3 nband_sum scan 231/462/693 (2.75/5.5/8.25 x nocc 84, as M5) from the S1-8 hse source, same EVK, NC scissor
    # and 10 point-group-m components; only nband_sum differs from the S1-8 optic_hse.in (924). On s1, chained behind
    # the queued P9 runs (vm/s18scan_s1.py)
    "s18scan": [spec("SA_NO3", "systems/SA_NO3/03_abinit_optics/optic_hse.in",
                     f"results/stage3/SA_NO3/production_ar1083/optic_hse_nbs{n}.in", "scissor_Ha", NO3_ALLOWED, nbs=n)
                for n in (231, 462, 693)],
    # S2X (s2 lane 2, plan 2026-11-17 item 1.9 (a)): SA_NO3 experimental-edge optic (E_exp 4.56 eV, SAN 272 nm cut-off)
    # from the V2 EVK, nband_sum 924 as S1-8, the 10 point-group-m components, one input per component (6 lin + 10 SHG)
    "s2x": split1("SA_NO3", "systems/SA_NO3/03_abinit_optics/optic_expedge.in",
                  "results/stage3/SA_NO3/expedge_ar1083/optic_expedge_%s.in", "scissor_Ha", LIN6, NO3_ALLOWED,
                  sc_file="results/stage3/SA_NO3/expedge_ar1083/scissor_expedge.json"),
    # H2C (lead 17 Nov, contingency if the M4 506 -> 1012 check fails): SA_H2PO4 on the archived nb14 EVK (r2_final conv
    # nb14: 1420 bands, 63 k), NC scissor 0.044926 Ha, nband_sum 644 / 1012 / 1288 (1012 = the continuity point with M4;
    # 644 -> 1288 the doubling), the 10 point-group-m components (M4), one input per component
    "h2c": [sp for n in (644, 1012, 1288)
            for sp in split1("SA_H2PO4", "results/conv/nb14/SA_H2PO4/optic_hse.in",
                             f"results/stage3/SA_H2PO4/nb14_ar1083/optic_hse_nbs{n}_%s.in", "scissor_Ha", LIN6,
                             H2PO4_ALLOWED, nbs=n)],
    # S36 (item 3.6, DESIGN.md §4 / §10 A4; on s8): O1 = S1-8 hse at the optB88 NC scissor, O2 = S1-8 hse at the
    # production NC scissor (byte copy of f8e13d8f, the geometry-only comparison), O3 = nbs462 at the optB88 scissor
    # (band check G8, 462 -> 924); all from the optB88 EVK, the 10 point-group-m components
    "s36": [spec("SA_NO3", S36_SRC, f"{S36_DIR}/optic_hse.in", "scissor_Ha", NO3_ALLOWED, sc_file=S36_SC),
            spec("SA_NO3", S36_SRC, f"{S36_DIR}/optic_hse_prodsc.in", "scissor_Ha", NO3_ALLOWED),
            spec("SA_NO3", S36_SRC, f"{S36_DIR}/optic_hse_nbs462.in", "scissor_Ha", NO3_ALLOWED, nbs=462,
                 sc_file=S36_SC)],
}


def md5s(s):
    return hashlib.md5(s.encode()).hexdigest()


def s36_precheck():
    """the optB88 scissor file exists, is the item-3.6 one and its sources are the recorded outputs; the source
    optic input is the production one (no geometry in optic inputs: G0)"""
    if not os.path.exists(os.path.join(ROOT, S36_SC)):
        die(f"s36: {S36_SC} not found: run conv/optb88/SA_NO3/finish_scissor.sh once the NC HSE (piserver) and "
            "delta_NC (msi) runs are done; the set is never written with a placeholder scissor")
    j = json.loads(rd(S36_SC))
    if j.get("system") != "SA_NO3" or "optB88-vdW geometry (item 3.6)" not in j.get("note", ""):
        die(f"s36: {S36_SC} is not the item-3.6 SA_NO3 scissor (system {j.get('system')!r}, note {j.get('note')!r})")
    if not str(j.get("plan_6_3_check", "")).startswith("pass"):
        die(f"s36: {S36_SC} plan_6_3_check = {j.get('plan_6_3_check')!r}")
    src = j.get("sources", {})
    for k, p in S36_SOURCES.items():
        if src.get(k) != p:
            die(f"s36: {S36_SC} sources.{k} = {src.get(k)!r}, expected {p!r}")
        if md5s(rd(p)) != src.get(k + "_md5"):
            die(f"s36: {p} md5 {md5s(rd(p))} != {S36_SC} sources.{k}_md5 {src.get(k + '_md5')}")
    for p, want in S36_REF.values():
        if md5s(rd(p)) != want:
            die(f"s36: {p} md5 {md5s(rd(p))}, expected {want}")
    if rd(S36_SRC) != rd(S36_REF["src"][0]):
        die(f"s36: {S36_SRC} differs from {S36_REF['src'][0]}")


def s36_check(pending):
    """before anything is written: O2 = f8e13d8f byte for byte; O1 and O3 differ from f8e13d8f / af8d051c in the
    scissor line only, and that line holds the optB88 scissor_Ha"""
    ha = float(json.loads(rd(S36_SC))["scissor_Ha"])
    out = {os.path.basename(sp["out"]): t for sp, _, t, _ in pending}
    if md5s(out["optic_hse_prodsc.in"]) != S36_REF["o2"][1]:
        die(f"s36: optic_hse_prodsc.in md5 {md5s(out['optic_hse_prodsc.in'])} is not {S36_REF['o2'][1]}")
    for name, ref in (("optic_hse.in", "o2"), ("optic_hse_nbs462.in", "o3")):
        a, b = rd(S36_REF[ref][0]).split("\n"), out[name].split("\n")
        diff = [(x, y) for x, y in zip(a, b) if x != y]
        if len(a) != len(b) or len(diff) > 1 or any(not x.startswith(" scissor    = ") for x, _ in diff):
            die(f"s36: {name} vs {S36_REF[ref][0]}: lines other than the scissor line differ: {diff}")
        line = next(l for l in b if l.startswith(" scissor    = "))
        if line != " scissor    = %.10f," % ha:
            die(f"s36: {name} scissor line {line!r} does not hold scissor_Ha {ha}")
        print(f"s36 check: {name} = {S36_REF[ref][0]} ({S36_REF[ref][1][:8]}) except the scissor line" +
              ("" if diff else " (no line differs: the optB88 and production scissors agree to 1e-10 Ha)"))
    print(f"s36 check: optic_hse_prodsc.in = {S36_REF['o2'][0]} byte for byte ({S36_REF['o2'][1][:8]})")

argv = [a for a in sys.argv[1:] if a != "--allowed-subsets"]
SUBSETS = "--allowed-subsets" in sys.argv[1:]
if len(argv) != 1 or argv[0] not in SETS:
    die(f"usage: make_ar1083_inputs.py {{{'|'.join(SETS)}}} [--allowed-subsets]")
SET = argv[0]
if SUBSETS:
    for sp in SETS[SET]:
        if sp["comps"] is None:
            sp["comps"] = KDPC_ALLOWED if sp["sid"] == "KDP_c_midH" else KDPA_ALLOWED if sp["sid"] == "KDP_a_Fdd2" else None
records = {}
pending = []          # every input of the set is made and checked before the first one is written
if SET == "s36":
    s36_precheck()
for sp in SETS[SET]:
    src = rd(sp["src"])
    t = ar_false(to_evk(src))
    why = []
    if sp["nbs"]:
        t = set_nbs(t, sp["nbs"])
        why.append(f"nband_sum = {sp['nbs']}")
    if sp["sc_key"]:
        ha, why_sc = nc_scissor(sp["sid"], sp["sc_key"], sp.get("sc_file"))
        t = set_scissor(t, ha)
        why.append("scissor " + why_sc)
    if sp["lin"] is not None:   # P6/P7 split: one component per job
        t = set_lin(set_one_nonlin(t, sp["comps"]), sp["lin"])
        why.append("one job per component: lin_comp = [%s], nonlin_comp = [%s]" % (",".join(sp["lin"]),
                                                                                  ",".join(sp["comps"])))
    elif sp["comps"]:
        t = set_nonlin(t, sp["comps"])
        why.append("nonlin_comp = point-group-allowed subset")
    if re.search(r"__\w+__", t):
        die(f"{sp['src']}: template placeholder left in the input")
    pending.append((sp, src, t, why))
if SET == "s36":
    s36_check(pending)
for sp, src, t, why in pending:
    os.makedirs(os.path.dirname(os.path.join(ROOT, sp["out"])), exist_ok=True)
    with open(os.path.join(ROOT, sp["out"]), "w") as fh:
        fh.write(t)
    m_src, m_out = hashlib.md5(src.encode()).hexdigest(), hashlib.md5(t.encode()).hexdigest()
    d = os.path.dirname(sp["out"])
    diff = "".join(difflib.unified_diff(src.splitlines(True), t.splitlines(True), sp["src"], sp["out"]))
    records.setdefault(d, []).append((os.path.basename(sp["out"]), m_out, sp["src"], m_src, why, diff))
    print(f"{m_out}  {sp['out']}  (source {sp['src']} {m_src}; {'; '.join(why) or 'EVK names + do_antiresonant only'})")

for d, recs in records.items():
    for fname, fmt in (("INPUTS_MD5.txt", lambda r: f"{r[1]}  {r[0]}  [{SET}] source {r[2]} md5 {r[3]}\n"),
                       ("INPUTS_DIFF.txt", lambda r: f"### [{SET}] {r[0]} md5 {r[1]} (source {r[2]} md5 {r[3]}; "
                                                      f"{'; '.join(r[4]) or 'EVK names + do_antiresonant only'})\n{r[5]}\n")):
        p = os.path.join(ROOT, d, fname)
        old = open(p).read() if os.path.exists(p) else ""
        names = {r[0] for r in recs}
        if fname == "INPUTS_MD5.txt":
            keep = [l for l in old.splitlines(True) if l.split()[1:2] and l.split()[1] not in names]
        else:
            blocks = re.split(r"(?m)^(?=### )", old)
            keep = [b for b in blocks if b and not any(f"] {n} md5" in b.split("\n")[0] for n in names)]
        with open(p, "w") as fh:
            fh.write("".join(keep) + "".join(fmt(r) for r in recs))
