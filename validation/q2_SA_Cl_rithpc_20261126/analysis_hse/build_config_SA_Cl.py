"""Rebuild results/stage5/dfpt_eps_lf_config_SA_Cl_20261129.json with the SA_Cl hse case added (30 Nov 2026).

Extends analysis_sciss0/build_config_SA_Cl.py (29 Nov, commit 1945f0d): SA_ClO4 control copied unchanged, SA_Cl sciss0
rebuilt from the same files and asserted equal to the committed case, SA_Cl hse added with settings read from the
rit-hpc input/output files (no typed numbers). The scissor of the hse case is checked four ways: the E-field inputs'
dfpt_sciss (all three), the merged DDB title and DDB headers, the IPA optic input/analysis scissor, and the NC HSE
scissor of record (results/stage2/SA_Cl/scissor_nc.json, the source of summary.csv row SA_Cl scissor_NC).
usage (Pi, repository root): python3 -I validation/q2_SA_Cl_rithpc_20261126/analysis_hse/build_config_SA_Cl.py
"""
import hashlib, json, re, subprocess, sys
REPO = "/root/workspace/R012_sulfa-nlo"
AB = "/root/sulfa-nlo-archive/rit-hpc/autobackup"
OPTIC_ARCH = "/root/sulfa-nlo-archive/msi/v4_reruns/SA_Cl/run"
BASE = "1945f0d"  # commit of the sciss0 config
PREV = "results/stage5/dfpt_eps_lf_config_KDP_b_20261119.json"
OUT = "results/stage5/dfpt_eps_lf_config_SA_Cl_20261129.json"
NCSC = "results/stage2/SA_Cl/scissor_nc.json"
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
ff = lambda s: float(s.replace("D", "E").replace("d", "e"))


def kv(path):
    d = {}
    for l in open(path):
        l = l.split("#")[0].strip()
        if not l:
            continue
        t = l.split(None, 1)
        if len(t) == 2 and re.match(r"^[a-z_0-9]+$", t[0]) and t[0] not in d:
            d[t[0]] = t[1].strip()
    return d


CASES = ("sciss0", "hse")
ef = {(c, a): kv(f"{AB}/SA_Cl-dfpt_efield_{a}_{c}/work/efield_{a}_{c}.abi") for c in CASES for a in "xyz"}
keys = ("ngkpt", "kptopt", "nshiftk", "shiftk", "nband", "ecut", "tolvrs", "ixc", "getwfk_filepath")
for k in keys:  # the same E-field settings in all six inputs
    vals = {ef[ca].get(k) for ca in ef}
    if len(vals) != 1:
        sys.exit(f"STOP: efield inputs disagree on {k}: {vals}")
for c in CASES:  # one dfpt_sciss string per case
    vals = {ef[(c, a)].get("dfpt_sciss") for a in "xyz"}
    if len(vals) != 1:
        sys.exit(f"STOP: {c} efield inputs disagree on dfpt_sciss: {vals}")
e = ef[("sciss0", "x")]
ddk = kv(f"{AB}/SA_Cl-dfpt_ddk_x/work/ddk_x.abi")
nscf = kv(f"{AB}/SA_Cl-dfpt_nscf_half/work/nscf_half.abi")
assert ddk["ngkpt"] == e["ngkpt"] == nscf["ngkpt"] and ddk["nband"] == e["nband"] == nscf["nband"]
assert ddk["tolwfr"] == nscf["tolwfr"]
steps = ("nscf_half", "ddk_x", "ddk_y", "ddk_z") + tuple(f"efield_{a}_{c}" for c in CASES for a in "xyz")
ver = {open(f"{AB}/SA_Cl-dfpt_{j}/work/{j}.abo").read().splitlines()[1] for j in steps}
assert len(ver) == 1, ver
ver = re.search(r"Version (\S+) of ABINIT", ver.pop()).group(1)
abo = open(f"{AB}/SA_Cl-dfpt_nscf_half/work/nscf_half.abo").read()
nelect = float(re.search(r"nelect:\s*([0-9.E+-]+)", abo).group(1))
assert int(e["nband"]) == round(nelect / 2), (e["nband"], nelect)
nk = set()
for c in CASES:
    ddb = open(f"{REPO}/results/stage5/SA_Cl/eps_{c}_DDB").read()
    nk.add(int(re.search(r"^\s*nkpt\s+(\d+)", ddb, flags=re.M).group(1)))
assert len(nk) == 1, nk
nkpt = nk.pop()
job = json.load(open(f"{AB}/SA_Cl-dfpt_nscf_half/queue/job.json"))["commands"][0]
abmd5 = re.search(r"= ([0-9a-f]{32}) \]", job).group(1)
gso = dict((n, m) for m, n in re.findall(r"([0-9a-f]{32})  (gso_\w+)", job))
gate = lambda j: re.search(r"= ([0-9a-f]{32}) \]", json.load(open(f"{AB}/SA_Cl-dfpt_{j}/queue/job.json"))["commands"][0]).group(1)
for j in steps[1:]:
    assert gate(j) == abmd5, j  # every DDK / E-field step gated on the same abinit build
mgs = {gate(f"mrgddb_{c}") for c in CASES}; ans = {gate(f"anaddb_{c}") for c in CASES}
assert len(mgs) == 1 and len(ans) == 1, (mgs, ans)
mg, an = mgs.pop(), ans.pop()
eig = json.load(open(f"{AB}/SA_Cl-dfpt_eigcheck/work/eig_check_vs_s6.json"))
assert eig["verdict"] == "PASS"
nps = set()
for j in steps[1:]:
    for l in open(f"{AB}/SA_Cl-dfpt_{j}/queue/logs/step0.seg0.log"):
        m = re.search(r" NP=(\d+) ", l)
        if m:
            nps.add(int(m.group(1)))
assert len(nps) == 1, nps
np_ = nps.pop()
# run dates (UTC) of every step of the chain, from the queue status files
days = set()
for j in steps + tuple(f"{s}_{c}" for s in ("mrgddb", "anaddb") for c in CASES):
    for h in json.load(open(f"{AB}/SA_Cl-dfpt_{j}/queue/status.json"))["history"]:
        if h["event"] in ("started", "ended"):
            days.add(h["t"][:10])
d0, d1 = min(days), max(days)
assert d0[:8] == d1[:8] == "2026-11-", (d0, d1)
dates = f"{int(d0[8:])}-{int(d1[8:])} Nov 2026"
# cell lengths (angstrom) from rprim rows of the E-field input (acell 3*1.0 angstrom)
txt = open(f"{AB}/SA_Cl-dfpt_efield_x_sciss0/work/efield_x_sciss0.abi").read()
assert re.search(r"^acell 3\*1\.0 angstrom", txt, flags=re.M)
rows = re.search(r"^rprim\s*\n((?:\s+[-0-9.]+\s+[-0-9.]+\s+[-0-9.]+\s*\n){3})", txt, flags=re.M).group(1).split("\n")[:3]
R = [[float(x) for x in r.split()] for r in rows]
assert all(abs(R[i][j]) == 0.0 for i in range(3) for j in range(3) if i != j), R  # orthorhombic, rows along x, y, z
a, b, c = R[0][0], R[1][1], R[2][2]
ipa = {"sciss0": "results/stage3/SA_Cl/msi_reruns_ar1083/optic_pbe_analysis.json",
       "hse": "results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_analysis.json"}
J = {k: json.load(open(f"{REPO}/{p}"))["results"][0] for k, p in ipa.items()}
op = {k: J[k]["optic_parameters"] for k in J}
sy = J["sciss0"]["symmetry"]
nocc = J["sciss0"]["system"]["nocc"]
for k in J:
    assert J[k]["system"]["nocc"] == int(e["nband"]) and J[k]["symmetry"] == sy
    assert op[k]["nband_sum"] == op["sciss0"]["nband_sum"]  # same band sum in both IPA references
sh = e["shiftk"].split()
assert e["nshiftk"] == "1" and all(float(x) == 0.0 for x in sh)
# --- the hse scissor, four ways
s_in = ef[("hse", "x")]["dfpt_sciss"]                       # string in the three E-field inputs
ddbh = open(f"{REPO}/results/stage5/SA_Cl/eps_hse_DDB").read()
s_title = re.search(r"dfpt_sciss\s+([0-9.Ee+-]+)\s*Ha", "\n".join(ddbh.splitlines()[:8])).group(1)
s_hdr = re.findall(r"^\s*dfpt_sciss\s+(\S+)", ddbh, flags=re.M)
assert len(s_hdr) == 1
s_hdr = s_hdr[0]
optin = open(f"{OPTIC_ARCH}/optic_hse/optic_hse.in").read()
s_optin = re.search(r"^\s*scissor\s*=\s*([0-9.Ee+-]+)", optin, flags=re.M).group(1)
meta = open(f"{OPTIC_ARCH}/optic_hse/run_meta_optic_hse.txt").read()
assert re.search(r"input md5 (\w+)", meta).group(1) == md5(f"{OPTIC_ARCH}/optic_hse/optic_hse.in")
NC = json.load(open(f"{REPO}/{NCSC}"))
summ = [r for r in __import__("csv").reader(open(f"{REPO}/results/summary.csv", newline=""))
        if r[:2] == ["SA_Cl", "scissor_NC"]]
assert len(summ) == 1 and NCSC in summ[0][5] and f"scissor {NC['scissor_Ha']} Ha" in summ[0][8], summ
setj = json.load(open(f"{REPO}/validation/q2_SA_Cl_s6/set_dfpt_sciss_SA_Cl.json"))
assert setj["new_Ha"] == s_in, (setj["new_Ha"], s_in)
for a_ in "xyz":
    f_ = f"efield_{a_}_hse.abi"
    assert md5(f"{AB}/SA_Cl-dfpt_efield_{a_}_hse/work/{f_}") == next(x["md5_after"] for x in setj["files"] if x["file"] == f_)
vals = {"E-field inputs dfpt_sciss": s_in, "merged DDB title": s_title, "DDB header dfpt_sciss": s_hdr,
        "optic_hse.in scissor": s_optin, "optic_hse_analysis.json scissor": repr(op["hse"]["scissor"]),
        f"{NCSC} scissor_Ha": repr(NC["scissor_Ha"])}
fl = {k: ff(v) for k, v in vals.items()}
if len(set(fl.values())) != 1:
    sys.exit(f"STOP: hse scissors differ: {vals}")
sc_hse = fl["E-field inputs dfpt_sciss"]
scissor_check = ("dfpt_sciss and optic scissor equal the NC HSE scissor of record exactly (as written: "
                 + "; ".join(f"{k} {v}" for k, v in vals.items())
                 + f"; all parse to the same double, |difference| 0 Ha; {NCSC} also gives scissor_eV {NC['scissor_eV']}; "
                 f"summary.csv row SA_Cl scissor_NC cites {NCSC})")
base = json.loads(subprocess.run(["git", "-C", REPO, "show", f"{BASE}:{OUT}"], capture_output=True, text=True,
                                 check=True).stdout)
prev = json.load(open(f"{REPO}/{PREV}"))
assert base["systems"]["SA_ClO4"] == prev["systems"]["SA_ClO4"]
src = lambda c: (f"rit-hpc:/data/runs/q2_SA_Cl/SA_Cl/05_abinit_dfpt_eps (main copy: nscf_half, mrgddb, anaddb; DDK and E-field "
                 f"lanes rit-hpc:/data/runs/q2_SA_Cl/lanes/dfpt_<step>/SA_Cl/05_abinit_dfpt_eps); archive "
                 f"/root/sulfa-nlo-archive/rit-hpc/autobackup/SA_Cl-dfpt_anaddb_{c}/work (keeper copy, md5 both ends, "
                 f"MD5SUMS {md5(f'{AB}/SA_Cl-dfpt_anaddb_{c}/work/MD5SUMS')[:8]})")
cases = [
    {"case": "sciss0", "emacro": "results/stage5/SA_Cl/emacro_cart.txt", "section": "sciss0",
     "anaddb_nc": "results/stage5/SA_Cl/anaddb_eps_sciss0_anaddb.nc", "ddb": "results/stage5/SA_Cl/eps_sciss0_DDB",
     "expect_sciss_Ha": ff(ef[("sciss0", "x")]["dfpt_sciss"]),
     "ipa": ipa["sciss0"], "ipa_sciss_Ha": float(op["sciss0"]["scissor"]),
     "ipa_label": (f"ABINIT 10.8.3 optic PBE, scissor {op['sciss0']['scissor']:g} Ha guard (0 of record; owner's NaN rule 26 Nov), "
                   f"nband_sum {op['sciss0']['nband_sum']} ({op['sciss0']['nband_sum'] // nocc} x nocc); V4 A3 route on the s3 "
                   f"production IBZ WFK; msi rerun, archive {OPTIC_ARCH}/optic_pbe"),
     "source": src("sciss0")},
    {"case": "hse", "emacro": "results/stage5/SA_Cl/emacro_cart.txt", "section": "hse",
     "anaddb_nc": "results/stage5/SA_Cl/anaddb_eps_hse_anaddb.nc", "ddb": "results/stage5/SA_Cl/eps_hse_DDB",
     "expect_sciss_Ha": sc_hse, "scissor_note": f"(NC HSE scissor, {NCSC})", "scissor_check": scissor_check,
     "ipa": ipa["hse"], "ipa_sciss_Ha": float(op["hse"]["scissor"]),
     "ipa_label": (f"ABINIT 10.8.3 optic, NC scissor {op['hse']['scissor']:g} Ha, nband_sum {op['hse']['nband_sum']} "
                   f"({op['hse']['nband_sum'] // nocc} x nocc); V4 A3 route on the s3 production IBZ WFK; msi rerun, archive "
                   f"{OPTIC_ARCH}/optic_hse"),
     "source": src("hse")},
]
cfg = {
 "note": ("29 Nov 2026 (sciss0), 30 Nov 2026 (hse added): stage-5 DFPT eps_inf (local fields included, static) vs the IPA "
          "optic eps at its lowest frequency (0.00816 eV), same scissor, for SA_Cl from the rit-hpc Q2 chain, cases sciss0 "
          f"(dfpt_sciss 0) and hse (NC HSE scissor {sc_hse:g} Ha, {NCSC}); scripts/dfpt_eps_lf.py unchanged "
          f"({md5(f'{REPO}/scripts/dfpt_eps_lf.py')[:8]}). SA_ClO4 is the control, copied unchanged from {PREV} (must reproduce "
          "its committed rows). The SA_Cl sciss0 IPA reference carries the optic scissor guard 1e-10 Ha in place of 0 (owner's "
          "NaN rule, 26 Nov 2026: effect <= 1.3e-8 relative, validation/v4/SA_Cl/diag_sc1e-10/NAN_GUARD.md); the script's "
          "scissor check (|scissor - ipa_sciss_Ha| <= 5e-8) takes ipa_sciss_Ha = 1e-10 as given, so no script change is needed. "
          "Run dates in dfpt_settings are UTC. Static eps_inf only."),
 "systems": {
  "SA_ClO4": prev["systems"]["SA_ClO4"],
  "SA_Cl": {
   "frame": (f"calculation frame x||a ({a:.4f} A), y||b ({b:.4f} A), z||c ({c:.3f} A) of the orthorhombic Pbnb "
             f"({sy['spacegroup']}) cell (point group {sy['pointgroup']}, eps diagonal)"),
   "dfpt_settings": (f"ABINIT {ver} DFPT (PBE), k {e['ngkpt'].replace(' ', 'x')} Gamma-centred half (kptopt {e['kptopt']}, "
                     f"{nkpt} k), nband nocc ({e['nband']}), ecut {e['ecut']} Ha, tolvrs {float(e['tolvrs']):.0e} "
                     f"(E-field; DDK and NSCF tolwfr {float(ddk['tolwfr']):.0e}); PBE+D3(BJ) fixed-cell geometry at the X-ray cell "
                     f"(= the V4 optics input); GS = s3's V4 gso (gso_DEN {gso['gso_DEN'][:8]}, gso_WFK {gso['gso_WFK'][:8]}), "
                     f"NSCF half rerun on rit-hpc (eigenvalues = s6's to {eig['max_abs_delta_Ha']:.1e} Ha); rit-hpc "
                     f"(own hardware), ABINIT {ver} {abmd5[:8]} (mrgddb {mg[:8]}, anaddb {an[:8]}), {np_} ranks "
                     f"(DDK, E-field), {dates}"),
   "out": "results/stage5/SA_Cl/eps_inf_lf_vs_ipa",
   "cases": cases,
  }
 }
}
# the committed parts stay as they were: control, frame, settings, and the sciss0 case
B = base["systems"]["SA_Cl"]
assert cfg["systems"]["SA_ClO4"] == base["systems"]["SA_ClO4"], "SA_ClO4 control changed"
for k in ("frame", "dfpt_settings", "out"):
    assert cfg["systems"]["SA_Cl"][k] == B[k], (k, cfg["systems"]["SA_Cl"][k], B[k])
assert len(B["cases"]) == 1 and cases[0] == B["cases"][0], "sciss0 case changed"
json.dump(cfg, open(f"{REPO}/{OUT}", "w"), indent=1)
print(f"SA_ClO4, SA_Cl frame/dfpt_settings/out and the sciss0 case = {BASE}:{OUT}; hse case added:")
print(json.dumps(cases[1], indent=1))
