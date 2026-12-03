#!/usr/bin/env python3
"""Candidate results/summary.csv rows for the LF chi(2) pilot, Q3 salt part, SA_NO3, under Anantha's ruling G11-A
(1 Dec 2026, reports/decisions/2026-12-01_G11_Q3_ruling.md): information rows, not appended here.

Modelled on make_step1_rows_candidate.py (KDP_a step 1: same lot/source/note structure, the quantities point group m
has) with the HEAD check and --test mode of validation/q2_SA_SO4_rithpc_20261129/analysis_sciss0/make_rows_SA_SO4_sciss0.py.

usage (Pi, repository root):
  python3 -I validation/lf_chi2_pilot/make_q3_rows_candidate.py [--test OUT.csv]
Default: writes validation/lf_chi2_pilot/RESULT_q3_rows_candidate.csv with git_commit = HEAD, and stops (writing
nothing) unless HEAD holds every cited repository file unchanged: run it after the commit that holds them. It also
stops unless the cited Pi archive of the msi analysis folder (MSI_ARCH, copied from MSI with rsync -a) holds
MD5SUMS.msi with the md5 read on msi (MSI_SUMS_MD5) and every file it lists passes (verifier fix, 1 Dec 2026).
--test OUT.csv: a trial before that commit; writes OUT.csv (never the candidate path) and lists the cited files HEAD
does not hold yet and the archive's problems. Its git_commit is only a placeholder (HEAD at the trial), so OUT.csv is
never appended.
Verifier fixes, 1 Dec 2026: the G4'(d) clause gives both routes' values (:.2e) and the limit instead of a "<=" bound
rounded below the value (":.1e" printed 4.95e-7 as "<= 4.9e-07"); source_file names the Pi archive of the msi folder.

Every value is formatted from validation/lf_chi2_pilot/RESULT_q3_SA_NO3.json (analyse_q3.py --g11-ruling, run on msi).
Checked first: its script_md5 and refs_md5 = the repository files; g11_ruling applied with a clean convention check and
the ruling file's md5; G1-G9 PASS and G11 FAIL as written; the main .abo, its input, the ChiTotRe files and the guarded
optic input in the Pi archive = the md5 in the JSON (and in the pull's MD5SUMS.pull). Header and column order from
results/summary.csv; csv.writer, lineterminator '\\r\\n'.
Rows (frame: SA_NO3 calculation frame x || a, y || b, z = x cross y; Cc, point group m, mirror perpendicular to y):
  1 R_LF_static_LDA_KP_powder                 R2: R_LF,KP (powder, frame-free), the salt-part number
  2 R_LF_static_LDA_KP_ratio_T_to_KDP_a       R8: T = R_LF,KP(SA_NO3, 924) / R_LF,KP(KDP_a, 440), the PLAN 6.5 20 % test
  3 R_LF_static_LDA_<Voigt list>              R1: per component, components >= 10 % of the largest DFPT |d|
  4 d_static_DFPT_LDA_full_mproj_<6 indep.>   the numerator (Kleinman-symmetric by construction)
  5 d_static_IPA_LDA_nbs924_<10 m comps>      the denominator
Step 1's R_LF_static_LDA_d36_d14 row has no analogue for point group m (no tetragonal frame); T_max (R2's max-|d|
component against KDP_a's d36) is in the note of row 2 as information.
"""
import csv
import hashlib
import io
import json
import os
import re
import subprocess
import sys

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
P = "validation/lf_chi2_pilot"
RES = f"{P}/RESULT_q3_SA_NO3.json"
RULING = "reports/decisions/2026-12-01_G11_Q3_ruling.md"
R3DOC = "reports/decisions/2026-11-29_DECISIONS.md"
ARCH = "/root/sulfa-nlo-archive/skdt3/s6/q3_SA_NO3/runs"          # Pi copy of the s6 run tree (pulled 1 Dec, md5)
ORIG = "snlo-s6:/data/runs/validation/lf_chi2_pilot/q3_SA_NO3"   # original machine path (gcp-skdt-3)
MSI = "msi:/data/runs/validation/lf_chi2_pilot/q3_analysis/ruling_20261201"
# verifier 1 Dec: the rows cite the Pi archive copy of the msi analysis folder (original path in brackets); the default
# run requires it (md5 on both ends): MD5SUMS.msi = the msi file (md5 read on msi 1 Dec 2026) and every line passes
MSI_ARCH = "/root/sulfa-nlo-archive/msi/q3_analysis_ruling_20261201"
MSI_SUMS_MD5 = "fdaffc7c4ccd3b6747fed55fb4c9d91c"
CAND = os.path.join(REPO, P, "RESULT_q3_rows_candidate.csv")
FLIPKEY = "sign_flips_stated_beside_R_LF_(ruling G11-A)"
TEST = "--test" in sys.argv
if (TEST and len(sys.argv) != 3) or (not TEST and len(sys.argv) != 1):
    sys.exit(__doc__)
OUT = os.path.abspath(sys.argv[sys.argv.index("--test") + 1]) if TEST else CAND
assert not (TEST and OUT == CAND), "--test must not write the candidate path"


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def git(*a):
    return subprocess.run(["git", "-C", REPO, *a], capture_output=True, text=True, check=True).stdout


def msi_archive_problems(res_md5, script_md5):
    """[] when MSI_ARCH holds the msi folder: MD5SUMS.msi = MSI_SUMS_MD5 and every line passes (the line
    ../repo/validation/lf_chi2_pilot/analyse_q3.py, the msi repo copy, against this repository's file), and the folder's
    RESULT json and analyse_q3.py lines = the ones the rows cite. Otherwise the list of problems."""
    sums = os.path.join(MSI_ARCH, "MD5SUMS.msi")
    if not os.path.isfile(sums):
        return [f"{sums} missing (msi folder not archived on the Pi yet)"]
    bad = [] if md5(sums) == MSI_SUMS_MD5 else [f"MD5SUMS.msi md5 {md5(sums)} != msi {MSI_SUMS_MD5}"]
    listed = dict(l.split(None, 1)[::-1] for l in open(sums) if l.strip())
    listed = {p_.strip(): m_ for p_, m_ in listed.items()}
    for p_, m_ in listed.items():
        f = os.path.join(REPO, p_[len("../repo/"):]) if p_.startswith("../repo/") else os.path.join(MSI_ARCH, p_)
        if not os.path.isfile(f) or md5(f) != m_:
            bad.append(f"{p_}: missing or md5 != MD5SUMS.msi ({m_[:8]})")
    if listed.get("RESULT_q3_SA_NO3.json") != res_md5:
        bad.append(f"MD5SUMS.msi RESULT_q3_SA_NO3.json {listed.get('RESULT_q3_SA_NO3.json')} != {RES} {res_md5}")
    if listed.get(f"../repo/{P}/analyse_q3.py") != script_md5:
        bad.append(f"MD5SUMS.msi analyse_q3.py {listed.get(f'../repo/{P}/analyse_q3.py')} != script_md5 {script_md5}")
    return bad


VOI = {"11": 1, "22": 2, "33": 3, "23": 4, "32": 4, "13": 5, "31": 5, "12": 6, "21": 6}
voigt = lambda c: f"d{c[0]}{VOI[c[1:]]}"  # noqa: E731   d_ijk -> d_il (Voigt), e.g. 113 -> d15, 212 -> d26
f4 = lambda v: f"{v:.4f}"  # noqa: E731
f6 = lambda v: f"{v:.6f}"  # noqa: E731

# ------------------------------------------------------------------------------------------------ the result file
D = json.load(open(os.path.join(REPO, RES)))
res_md5 = md5(os.path.join(REPO, RES))
assert D["script_md5"] == md5(os.path.join(REPO, P, "analyse_q3.py")), "RESULT json was not made by this analyse_q3.py"
for r_, m_ in D["refs_md5"].items():
    assert md5(os.path.join(REPO, r_)) == m_, f"refs_md5 {r_}: repository file differs from the one the analysis read"
G, R, gp = D["gates"], D["reported"], D["gates_pass"]
U = D["g11_ruling"]
C = U["convention_check"]
assert U["ruling"] == "G11-A" and U["file"] == RULING and U["md5"] == md5(os.path.join(REPO, RULING)) == \
    D["refs_md5"][RULING]
assert U["applies"] is True and C["clean"] is True and U["status"].startswith("applied")
assert U["verdict_under_ruling"].startswith("PASS under ruling G11-A"), U["verdict_under_ruling"]
assert gp["G11_sign"] is False and all(v is True for k, v in gp.items() if k != "G11_sign"), gp
assert D["verdict"].startswith("FAIL: G11_sign (G11 fails as written; ruling G11-A"), D["verdict"]
assert G["G11_sign"]["ruling_G11_A"]["applies"] is True
r1, r2, r8 = R["R1_R_LF_per_component"], R["R2_powder_and_max_component"], R["R8_section_6_5_test"]
assert r8["usable_under_ruling_G11_A"] is True and r8["usable_only_after_verdict_PASS"] is False
flips = r2[FLIPKEY]
assert flips == r1[FLIPKEY] == r8[FLIPKEY] and [f["component"] for f in flips] == C["observed_flips_over_all_m"]
assert C["observed_flips_in_G11_set"] == C["observed_flips_over_all_m"]  # no flip outside G11's set
for k in ("R3_IPA_Kleinman_static", "R3b_IPA_forbidden_max_rel", "R4_full_minus_PEAD_and_k_trend", "R7_gap_evidence_linear"):
    assert k in R, k
nbs = r1["nband_sum"]
NB = [str(n) for n in sorted(int(x) for x in R["R3_IPA_Kleinman_static"])]          # ascending: 462, 693, 924
assert NB[-1] == str(nbs)
sel = r1["selected_components_>=10pct_of_largest_DFPT"]
assert sel == G["G11_sign"]["selected_components"]
allc = list(r1["all_components"])                                                    # the 10 m components
assert list(R["R4_full_minus_PEAD_and_k_trend"]["q3_k554"]["full_projected"]) == allc
# Voigt labels: the same as analyse_q3.py's Kleinman labels (R3)
for lab in R["R3_IPA_Kleinman_static"][str(nbs)]:
    m_ = re.match(r"(d\d\d)/(d\d\d) = d(\d{3})/d(\d{3})$", lab)
    assert m_ and voigt(m_.group(3)) == m_.group(1) and voigt(m_.group(4)) == m_.group(2), lab

# ------------------------------------------------------------------------------- run files on the Pi = the JSON
mp = D["dfpt_points"]["k554"]
assert mp["label"] == "q3_k554" and mp["job"] == "LFC2-NO3q3-main"
runs_msi = D["inputs"]["runs"]
pi = lambda p: os.path.join(ARCH, os.path.relpath(p, runs_msi))  # noqa: E731
pull = dict(l.split()[::-1] for l in open(os.path.join(ARCH, "MD5SUMS.pull")) if l.strip())
abo = pi(mp["abo"])
assert md5(abo) == mp["abo_md5"] == pull[os.path.relpath(abo, ARCH)]
abi = os.path.join(os.path.dirname(abo), "q3_k554.abi")
assert md5(abi) == mp["input_copies_md5"]["dfpt/q3_k554.abi"] == pull[os.path.relpath(abi, ARCH)]
ipa_dir = pi(D["inputs"]["ipa_dir"])
o924 = D["ipa"]["optic"][str(nbs)]
assert o924["complete"] is True and o924["guard"]["ok"] is True
gin = pi(o924["guard"]["input"])
assert md5(gin) == o924["guard"]["md5"] == o924["guard"]["md5_pin"] == pull[os.path.relpath(gin, ARCH)]
for c, m_ in o924["ChiTotRe_md5"].items():
    f = os.path.join(ipa_dir, f"{o924['stem']}_{int(c[0]):04d}_{int(c[1]):04d}_{int(c[2]):04d}-ChiTotRe.out")
    assert md5(f) == m_ == pull[os.path.relpath(f, ARCH)], c
# settings read from the inputs that ran (Pi copies, md5-checked above)
t_abi = open(abi).read()
gv = lambda v, t=t_abi: re.search(rf"^\s*{v}\s+([^#\n]+)", t, re.M).group(1).split()  # noqa: E731
ngkpt, ecut, ngfft, nocc, ixc = gv("ngkpt"), gv("ecut")[0], gv("ngfft"), gv("nband")[0], gv("ixc")[0]
assert gv("kptopt7") == ["2"] and gv("optdriver7") == ["5"] and gv("usepead7") == ["0"] and gv("usepead8") == ["1"]
assert ixc == "-1012" and float(ecut) == mp["ecut_Ha"] and " ".join(ngfft) == mp["ngfft_expected"]
nel = {float(x) for x in re.findall(r"nelect:\s+([0-9.Ee+-]+),", open(abo).read())}
assert len(nel) == 1 and 2 * int(nocc) == nel.pop() and int(nocc) == D["ipa"]["gap_LDA_eV"]["VB_index_1based"]
t_opt = open(gin).read()
sc_ = re.search(r"^\s*scissor\s*=\s*([0-9.Ee+-]+)", t_opt, re.M).group(1)
assert float(sc_) == 1.0e-10 and int(re.search(r"^\s*nband_sum\s*=\s*(\d+)", t_opt, re.M).group(1)) == nbs
t_nscf = open(os.path.join(ipa_dir, "nscf_ibz.abi")).read()
nb_nscf, nbdbuf = gv("nband", t_nscf)[0], gv("nbdbuf", t_nscf)[0]
assert int(nb_nscf) - int(nbdbuf) == nbs and gv("ngkpt", t_nscf) == ngkpt
kmesh = "x".join(ngkpt)
assert mp["label"] == "q3_k" + "".join(ngkpt)
full_bz = D["ipa"]["a1_fullbz_nkpt"]
assert len(set(full_bz)) == 1
w1 = R["IPA_row_energies_eV"][0]
for p_ in (D["queue"]["LFC2-NO3q3-main"], D["queue"]["LFC2-NO3q3-ipa_optic"]):
    assert json.load(open(pi(os.path.join(p_["dir"], "status.json"))))["host"] == ORIG.split(":")[0]

# ------------------------------------------------------------------------------------ KDP_a denominator = its row
with open(os.path.join(REPO, "results", "summary.csv"), newline="") as f:
    summ = list(csv.reader(f))
header = summ[0]
kd = [r for r in summ[1:] if r[0] == "KDP_a_Fdd2" and r[1] == "R_LF_static_LDA_KP_powder"]
assert len(kd) == 1 and kd[0][2] == f4(r8["denominator"]["R_LF_KP_KDP_a_nbs440"]) == "0.6999", kd
mm = json.load(open(os.path.join(REPO, P, "RESULT_step1_KDPa_mm2.json")))
assert mm["R_LF"]["440"]["full_mm2_projected"]["R_LF_KP"] == r8["denominator"]["R_LF_KP_KDP_a_nbs440"]
assert md5(os.path.join(REPO, P, "RESULT_step1_KDPa_mm2.json"))[:8] in r8["denominator"]["source"]
assert not [r for r in summ[1:] if r[0] == "SA_NO3" and r[1].startswith("R_LF")], "SA_NO3 R_LF rows already present"

# -------------------------------------------------------------------------------------------------- text pieces
head = git("rev-parse", "--short", "HEAD").strip()
date = "2026-12-01"
frame = ("SA_NO3 calculation frame x||a, y||b, z = x cross y (Cc, point group m, mirror perpendicular to y; Cartesian "
         "operations E and diag(1,-1,1) read from the .abo)")
assert D["frame"].startswith("SA_NO3 calculation frame: x || a, y || b, z = x cross y")
lot = (f"ABINIT 10.0.3; LDA PW92 (ixc {ixc}) on both sides; PseudoDojo NC-SR LDA v0.4 (commit ed48f671; H, C, N, O, S); "
       f"SA_NO3 PBE+D3(BJ) production geometry; ecut {ecut} Ha; k {kmesh} Gamma ({mp['half_BZ_k']} half-BZ / "
       f"{full_bz[0]} full-BZ); ngfft {ngfft[0]}; no scissor; numerator full DFPT (usepead 0) projected onto m; "
       f"denominator IPA optic 10.0.3 A1 route, nband_sum {nbs}, static (R+AR)/2 = 2 chi(w1) - chi(2 w1) (optic scissor "
       "1e-10 Ha guard, 0 of record)")
src = (f"{RES} (md5 {res_md5[:8]}; analyse_q3.py {D['script_md5'][:8]} --g11-ruling {RULING} ({U['md5'][:8]}); inputs "
       f"{ARCH} (MD5SUMS.pull {md5(os.path.join(ARCH, 'MD5SUMS.pull'))[:8]}) [{ORIG}]: dfpt/main/dfpt/q3_k554.abo "
       f"({mp['abo_md5'][:8]}) and ipa/SA_NO3/03_abinit_optics/{o924['stem']}_*-ChiTotRe.out; analysis {MSI_ARCH} "
       f"(MD5SUMS.msi {MSI_SUMS_MD5[:8]}) [{MSI}])")
info = ("INFORMATION (PLAN 6.5 LF pilot, Q3 salt part SA_NO3; diagnostic at the LDA gap, not a go/no-go or production "
        "number)")
RUL = f"Anantha ruling G11-A, 1 Dec 2026, {RULING}"
R3 = f"Anantha ruling R3, 29 Nov 2026, {R3DOC}"
fl = flips[0]
assert len(flips) == 1
c0 = fl["component"]
flip = (f"sign flip stated beside R_LF ({RUL}): {voigt(c0)} = d{c0} DFPT {fl['d_DFPT_pm_per_V']:+.6f} / IPA "
        f"{fl['d_IPA_pm_per_V']:+.6f} pm/V, opposite signs (|d_DFPT| {100 * fl['DFPT_rel_to_largest_DFPT_abs_d']:.1f} % of "
        f"the largest DFPT |d|, |d_IPA| {100 * fl['IPA_rel_to_largest_IPA_abs_d']:.1f} % of the largest IPA |d|; "
        f"R_LF({voigt(c0)}) {fl['R_LF']:+.4f})")
pats = C["patterns"]
pat_txt = "; ".join(f"{k}: {{{', '.join(v['flips_m_allowed'])}}}" for k, v in pats.items())
st = C["stability"][c0]
dv, iv = st["DFPT_pm_per_V"], st["IPA_static_pm_per_V_by_nband_sum"]
alp = C["global_convention_AlP"]
n_agree = len(sel) - len(C["observed_flips_in_G11_set"])
conv = (f"G11 FAILS as written (sign(d_DFPT) = sign(d_IPA) for every m component >= 10 % of the largest DFPT |d|: "
        f"d{c0} flips, the other {n_agree} agree; over all {len(allc)} m components only d{c0} flips); convention "
        f"check clean (computed in analyse_q3.py, g11_ruling): the flip set {{{', '.join(C['observed_flips_over_all_m'])}}} "
        f"is none of the sets these would flip ({pat_txt}); d{c0} keeps its sign in every DFPT run (k "
        f"3x3x2/4x4x3/{kmesh} at 42 Ha, 4x4x3 at 48 Ha; full projected and PEAD: {min(dv.values()):+.4f} to "
        f"{max(dv.values()):+.4f} pm/V) and at every IPA nband_sum ({'/'.join(NB)}: "
        + "/".join(f"{iv[n]:+.4f}" for n in NB) + f" pm/V); AlP optic/DFPT normalisation positive in all "
        f"{alp['n_ratios']} runs/routes ({alp['file']}; k6, nband_sum 38: "
        f"{alp['design_reference_k6_nbs38_nlinopt_R_over_DFPT']:+.3f}); treated as the local-field (DFPT) vs IPA "
        f"difference of d{c0}")
assert all(x in dv for x in ("q3_k332 (42 Ha) full, projected", "q3_k443 (42 Ha) full, projected",
                              f"q3_k{''.join(ngkpt)} (42 Ha) full, projected", "q3_k443_ec48 (48 Ha) full, projected"))
g10 = G["G10_ipa_bands_reported"]
assert g10["within_limit"] is True
lo, mid = NB[0], NB[1]
bands = (f"G10 (reported): largest |d_IPA| ({'/'.join(voigt(g10['largest_component'][n]) for n in NB)} at nband_sum "
         f"{'/'.join(NB)}) {100 * g10[f'change_{lo}_to_{nbs}']:+.2f} % from nband_sum {lo} to {nbs}, "
         f"{100 * g10[f'change_{mid}_to_{nbs}']:+.2f} % from {mid} to {nbs} ({g10['status']})")
g4m = G["G4p_dfpt_tensor"]["per_run"]["q3_k554"]
assert G["G4p_dfpt_tensor"]["pass"] is True and G["G4p_dfpt_tensor"]["gated_run"] == "q3_k554"
# verifier 1 Dec: (d) gives both routes' values at 3 significant digits and the limit, not a rounded-down "<=" bound
# (4.95e-7 printed with :.1e read "<= 4.9e-07", below the value it bounded)
g4d, g4d_lim = g4m["d_anaddb_max_abs_voigt_minus_cart"], G["G4p_dfpt_tensor"]["limits"]["G4d_half_ulp_pm_per_V"]
assert set(g4d) == {"full", "pead"} and G["G4p_dfpt_tensor"]["d"] is True and all(v <= g4d_lim for v in g4d.values())
proj = (f"G4' (b) (reported): full-route m-forbidden part {g4m['b_full_forbidden_rel_to_largest']:.1e} of the largest at "
        f"{kmesh}, projected out; (a) largest change of an m-allowed element by the projection "
        f"{g4m['a_projection_allowed_change_max_abs_pm_per_V']:.1e} pm/V; (c) PEAD reduced-matrix invariance "
        f"{g4m['c_pead_reduced_invariance_rel_max']:.1e} (limit 1e-6, accepted 29 Nov); (d) anaddb Voigt - Cartesian "
        f"max |diff| {g4d['full']:.2e}/{g4d['pead']:.2e} pm/V (full/PEAD), limit {g4d_lim:.0e} pm/V (half the last "
        "printed digit)")
gates = "G1-G9 PASS (analyse_q3.py, DESIGN_Q3_SA_NO3.md section 5), G10 reported, G11 as stated"
btc = r1["band_trend_per_component"]
comp_trend = f"nband_sum {'/'.join(NB)} per component: " + ", ".join(
    f"{voigt(c)} " + "/".join(f4(btc[c][n]) for n in NB) for c in sel)
d_ipa = {n: D["ipa"]["optic"][n]["d_static"] for n in NB}
ipa_trend = f"nband_sum {'/'.join(NB)} per component: " + ", ".join(
    f"{voigt(c)} " + "/".join(f6(d_ipa[n][c]) for n in NB) for c in allc) + " pm/V"
tm = r8["T_matched_band_fractions"]
tm_keys = sorted(tm, key=lambda k: -int(k.split("/")[0]))                           # 924/440, 693/330, 462/220
out_sel = [c for c in allc if c not in sel]
R4m = R["R4_full_minus_PEAD_and_k_trend"]["q3_k554"]
pc = r1["all_components"]

# DFPT tensor: Kleinman-symmetric by construction (permutation spread 0); the 6 independent m components
perm = {"212": "122", "313": "133", "311": "113", "322": "223"}
dpm = R4m["full_projected"]
assert mp["routes"]["full"]["perm_spread_rel_information"] == 0.0
assert all(dpm[a] == dpm[b] for a, b in perm.items())
ind = [c for c in allc if c not in perm]
assert ind == ["111", "122", "133", "113", "223", "333"], ind
kl = R["R3_IPA_Kleinman_static"][str(nbs)]
g8, g9 = G["G8_k_convergence"], G["G9_ecut"]
assert g8["pass"] is True and g9["pass"] is True

rows = [
    ["SA_NO3", "R_LF_static_LDA_KP_powder", f4(r2["R_LF_KP"]), "-",
     lot + "; powder average (scripts/optics_tools.powder, frame-independent)", src, date, head,
     f"{info}; R_LF,KP = (<d_par^2>_DFPT/<d_par^2>_IPA)^1/2, <d_par^2> {f6(r2['dpar2_DFPT'])}/{f6(r2['dpar2_IPA'])} "
     f"(pm/V)^2 (intensity ratio {f4(r2['intensity_ratio'])}, information); the salt-part number against the KDP_a "
     f"reference R_LF,KP {kd[0][2]} (row KDP_a_Fdd2 R_LF_static_LDA_KP_powder; {R3}): T = "
     f"{f4(r8['T_KP'])} (row R_LF_static_LDA_KP_ratio_T_to_KDP_a); nband_sum {'/'.join(NB)}: "
     + "/".join(f4(r2["band_trend_R_LF_KP"][n]) for n in NB)
     + f"; PEAD numerator (R4): {f4(r2['R_LF_KP_PEAD_numerator'])}; with the IPA tensor projected onto m: "
     f"{f4(r2['R_LF_KP_with_IPA_projected_(information)'])}; max-|d_DFPT| component "
     + " = ".join(voigt(c) for c in r2["max_abs_d_DFPT_tied_components_(Kleinman)"])
     + " (Kleinman-tied): R_LF " + "/".join(f4(v) for v in r2["R_LF_tied_components"].values())
     + f"; {flip}; {conv}; {gates}; {bands}; {proj}"],
    ["SA_NO3", "R_LF_static_LDA_KP_ratio_T_to_KDP_a", f4(r8["T_KP"]), "-",
     lot + "; T = R_LF,KP(SA_NO3, nband_sum " + str(nbs) + ") / R_LF,KP(KDP_a_Fdd2, nband_sum 440; KDP_a protocol as its "
     "row), both powder averages (scripts/optics_tools.powder, frame-independent)", src, date, head,
     f"{info}; PLAN 6.5 test on the d ratio, not on the intensity ({R3}): |T - 1| = {f4(r8['abs_T_minus_1'])}, "
     f"{r8['statement']}; T^2 = {f4(r8['T_KP_squared_powder_intensity_factor'])} (factor on the powder intensity "
     f"ratio, information); numerator R_LF,KP(SA_NO3) {f4(r2['R_LF_KP'])} (row R_LF_static_LDA_KP_powder); denominator "
     f"R_LF,KP(KDP_a) {kd[0][2]} ({r8['denominator']['source']} = row KDP_a_Fdd2 R_LF_static_LDA_KP_powder); T at matched "
     f"band fractions {', '.join(tm_keys)}: " + "/".join(f4(tm[k]["T"]) for k in tm_keys)
     + f"; T with both PEAD numerators {f4(r8['T_PEAD_both']['T'])}; T_max = R_LF({voigt(r8['T_max']['component'])}, "
     f"the max-|d_DFPT| SA_NO3 component) / R_LF(d36, KDP_a {f4(r8['T_max']['KDP_a_R_LF_d36'])}) = "
     f"{f4(r8['T_max']['T'])} (" + ", ".join(f"{voigt(c)}: {f4(v)}" for c, v in
                                             r8["T_max"]["T_for_each_tied_component"].items())
     + "; frame- and component-dependent, information only); R7 indicative gap bound on T (linear evidence, xx/yy/zz): "
     + "/".join(f"{100 * r8['beside_it']['R7_indicative_bound_on_T_rel'][n]:+.2f}" for n in ("xx", "yy", "zz"))
     + f" %; {flip}; {conv}; {gates}; {bands}; diagnostic only (DESIGN section 8 A (i)): no go/no-go number changes"],
    ["SA_NO3", "R_LF_static_LDA_" + "_".join(voigt(c) for c in sel), "/".join(f4(r1["R_LF"][c]) for c in sel), "-",
     lot + "; " + frame, src, date, head,
     f"{info}; per component " + "/".join(voigt(c) for c in sel) + " = " + "/".join(f"d{c}" for c in sel)
     + " (components >= 10 % of the largest DFPT |d|; Voigt d_il, l: 11->1 22->2 33->3 23->4 13->5 12->6); "
     + "; ".join(f"{voigt(c)} = d{c} ({100 * pc[c]['num_rel_to_num_largest']:.1f} % of the largest DFPT |d|, outside the "
                 f"set): R_LF {f4(pc[c]['R_LF'])}, DFPT {pc[c]['d_num']:+.6f} / IPA {pc[c]['d_IPA']:+.6f} pm/V" for c in out_sel)
     + f"; {flip}; {conv}; PEAD numerator (R4): " + "/".join(f4(r1["R_LF_PEAD_numerator"][c]) for c in sel)
     + f"; {comp_trend}; {gates}; {bands}; {proj}"],
    ["SA_NO3", "d_static_DFPT_LDA_full_mproj_" + "_".join(voigt(c) for c in ind), "/".join(f6(dpm[c]) for c in ind),
     "pm/V",
     f"ABINIT 10.0.3 nonlinear DFPT (optdriver 5, usepead 0, E-field triple); LDA PW92 (ixc {ixc}); PseudoDojo NC-SR LDA "
     f"v0.4 (ed48f671); SA_NO3 PBE+D3(BJ) production geometry; ecut {ecut} Ha; k {kmesh} Gamma half BZ (kptopt 2, "
     f"{mp['half_BZ_k']} k); ngfft {ngfft[0]}; nband nocc ({nocc}); no scissor; run on {ORIG.split(':')[0]} "
     f"(gcp-skdt-3); " + frame, src, date, head,
     f"{info}; " + "/".join(f"d{c}" for c in ind) + "; "
     + ", ".join(f"{voigt(b)} = {voigt(a)}" for a, b in perm.items())
     + " (permutation-symmetric by construction); "
     + f"{proj}; G8 4x4x3 -> {kmesh} (max |change| {100 * max(abs(v) for v in g8['d_change_rel'].values()):.3f} %) and "
     f"G9 42 -> 48 Ha at 4x4x3 (max |change| {100 * max(abs(v) for v in g9['d_change_rel'].values()):.4f} %) PASS; "
     "PEAD (DS8) " + "/".join(f6(R4m["pead"][c]) for c in ind) + "; full - PEAD (R4) "
     + "/".join(f"{100 * R4m['full_minus_pead_rel'][c]:+.2f}" for c in ind) + f" %; {flip}"],
    ["SA_NO3", f"d_static_IPA_LDA_nbs{nbs}_" + "_".join(voigt(c) for c in allc),
     "/".join(f6(d_ipa[str(nbs)][c]) for c in allc), "pm/V",
     f"ABINIT 10.0.3 optic (IPA, length gauge; A1 wfk_optics_fullbz route); LDA PW92 (ixc {ixc}); PseudoDojo NC-SR LDA "
     f"v0.4 (ed48f671); SA_NO3 PBE+D3(BJ) production geometry; ecut {ecut} Ha; k {kmesh} Gamma ({full_bz[0]} full-BZ); "
     f"ngfft {ngfft[0]}; NSCF {nb_nscf} bands (nbdbuf {nbdbuf}); nband_sum {nbs}; scissor {sc_} Ha guard (0 of record; "
     f"DESIGN_Q3_SA_NO3.md NaN-guard note); static d = (2 chi(w1) - chi(2 w1))/2, w1 = {w1:.6f} eV; run on "
     f"{ORIG.split(':')[0]} (gcp-skdt-3); " + frame, src, date, head,
     f"{info}; " + "/".join(f"d{c}" for c in allc) + "; m-forbidden elements "
     f"{R['R3b_IPA_forbidden_max_rel']['max_abs_over_largest_allowed']:.1e} of the largest allowed (all 18 computed; R3b); "
     "Kleinman " + ", ".join(f"{lab.split(' = ')[0]} {f4(v)}" for lab, v in kl.items())
     + f" (R3; the DFPT tensor is Kleinman-symmetric, this one is not); {ipa_trend}; {bands}; guarded optic input "
     f"{o924['stem']}.in md5 {o924['guard']['md5'][:8]} = its pin; {flip}"],
]

# git_commit = HEAD, which must hold every cited or compared repository file as it is now (--test: report only)
cited = sorted(set(D["refs_md5"]) | {RES, f"{P}/analyse_q3.py", f"{P}/make_q3_rows_candidate.py", RULING, R3DOC,
                                      f"{P}/DESIGN_Q3_SA_NO3.md", f"{P}/RESULT_step1_KDPa_mm2.json"})
missing = []
for p in cited:
    blob = subprocess.run(["git", "-C", REPO, "show", f"HEAD:{p}"], capture_output=True).stdout
    if hashlib.md5(blob).hexdigest() != md5(os.path.join(REPO, p)):
        missing.append(p)
if missing and not TEST:
    sys.exit(f"STOP: HEAD {head} does not hold {len(missing)} cited file(s) as they are now (commit them first; --test "
             f"OUT.csv for a trial): " + ", ".join(missing))
arch_bad = msi_archive_problems(res_md5, D["script_md5"])
if arch_bad and not TEST:
    sys.exit(f"STOP: the cited Pi archive {MSI_ARCH} is not a verified copy of {MSI} (rsync -a the msi folder to it "
             f"first, md5 on both ends): " + "; ".join(arch_bad))
buf = io.StringIO()
w = csv.writer(buf, lineterminator="\r\n")
w.writerow(header)
for r in rows:
    assert len(r) == len(header), (len(r), len(header))
    assert "[PENDING" not in r[-1] and all(r[i] for i in (2, 5, 7))
    w.writerow(r)
open(OUT, "w", newline="").write(buf.getvalue())
print(f"wrote {OUT} ({len(rows)} rows + header; git_commit {head}; "
      + ("TEST, placeholder git_commit, never append this file; " if TEST else "")
      + (f"HEAD does not hold {len(missing)} of {len(cited)} cited files yet: {', '.join(missing)}"
         if missing else f"HEAD holds all {len(cited)} cited files")
      + (f"; msi archive NOT ready: {'; '.join(arch_bad)}" if arch_bad else f"; msi archive {MSI_ARCH} MSI_ARCHIVE_MD5_OK")
      + ")")
for r in rows:
    print("\n".join(f"  {h}: {v}" for h, v in zip(header, r)))
    print()
