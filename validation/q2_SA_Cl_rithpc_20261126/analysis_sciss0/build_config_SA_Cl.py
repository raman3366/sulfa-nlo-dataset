"""Build results/stage5/dfpt_eps_lf_config_SA_Cl_20261129.json: SA_ClO4 control copied unchanged from the latest
config, SA_Cl sciss0 with settings read from the rit-hpc input/output files (no typed numbers)."""
import json, re, sys
REPO = "/root/workspace/R012_sulfa-nlo"
AB = "/root/sulfa-nlo-archive/rit-hpc/autobackup"
PREV = "results/stage5/dfpt_eps_lf_config_KDP_b_20261119.json"
OUT = "results/stage5/dfpt_eps_lf_config_SA_Cl_20261129.json"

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

ef = {a: kv(f"{AB}/SA_Cl-dfpt_efield_{a}_sciss0/work/efield_{a}_sciss0.abi") for a in "xyz"}
keys = ("ngkpt", "kptopt", "nshiftk", "shiftk", "nband", "ecut", "tolvrs", "dfpt_sciss", "ixc", "getwfk_filepath")
for k in keys:
    vals = {ef[a].get(k) for a in "xyz"}
    if len(vals) != 1:
        sys.exit(f"STOP: efield inputs disagree on {k}: {vals}")
e = ef["x"]
ddk = kv(f"{AB}/SA_Cl-dfpt_ddk_x/work/ddk_x.abi")
nscf = kv(f"{AB}/SA_Cl-dfpt_nscf_half/work/nscf_half.abi")
assert ddk["ngkpt"] == e["ngkpt"] == nscf["ngkpt"] and ddk["nband"] == e["nband"] == nscf["nband"]
assert ddk["tolwfr"] == nscf["tolwfr"]
ver = {open(f"{AB}/SA_Cl-dfpt_{j}/work/{j}.abo").read().splitlines()[1] for j in
       ("nscf_half", "ddk_x", "ddk_y", "ddk_z", "efield_x_sciss0", "efield_y_sciss0", "efield_z_sciss0")}
assert len(ver) == 1, ver
ver = re.search(r"Version (\S+) of ABINIT", ver.pop()).group(1)
abo = open(f"{AB}/SA_Cl-dfpt_nscf_half/work/nscf_half.abo").read()
nelect = float(re.search(r"nelect:\s*([0-9.E+-]+)", abo).group(1))
assert int(e["nband"]) == round(nelect / 2), (e["nband"], nelect)
ddb = open(f"{REPO}/results/stage5/SA_Cl/eps_sciss0_DDB").read()
nkpt = int(re.search(r"^\s*nkpt\s+(\d+)", ddb, flags=re.M).group(1))
job = json.load(open(f"{AB}/SA_Cl-dfpt_nscf_half/queue/job.json"))["commands"][0]
abmd5 = re.search(r"= ([0-9a-f]{32}) \]", job).group(1)
gso = dict((n, m) for m, n in re.findall(r"([0-9a-f]{32})  (gso_\w+)", job))
mg = re.search(r"= ([0-9a-f]{32}) \]", json.load(open(f"{AB}/SA_Cl-dfpt_mrgddb_sciss0/queue/job.json"))["commands"][0]).group(1)
an = re.search(r"= ([0-9a-f]{32}) \]", json.load(open(f"{AB}/SA_Cl-dfpt_anaddb_sciss0/queue/job.json"))["commands"][0]).group(1)
eig = json.load(open(f"{AB}/SA_Cl-dfpt_eigcheck/work/eig_check_vs_s6.json"))
assert eig["verdict"] == "PASS"
nps = set()
for j in ("ddk_x", "ddk_y", "ddk_z", "efield_x_sciss0", "efield_y_sciss0", "efield_z_sciss0"):
    for l in open(f"{AB}/SA_Cl-dfpt_{j}/queue/logs/step0.seg0.log"):
        m = re.search(r" NP=(\d+) ", l)
        if m:
            nps.add(int(m.group(1)))
assert len(nps) == 1, nps
np_ = nps.pop()
# cell lengths (angstrom) from rprim rows of the E-field input (acell 3*1.0 angstrom)
txt = open(f"{AB}/SA_Cl-dfpt_efield_x_sciss0/work/efield_x_sciss0.abi").read()
assert re.search(r"^acell 3\*1\.0 angstrom", txt, flags=re.M)
rows = re.search(r"^rprim\s*\n((?:\s+[-0-9.]+\s+[-0-9.]+\s+[-0-9.]+\s*\n){3})", txt, flags=re.M).group(1).split("\n")[:3]
R = [[float(x) for x in r.split()] for r in rows]
assert all(abs(R[i][j]) == 0.0 for i in range(3) for j in range(3) if i != j), R  # orthorhombic, rows along x, y, z
a, b, c = R[0][0], R[1][1], R[2][2]
ipa_path = "results/stage3/SA_Cl/msi_reruns_ar1083/optic_pbe_analysis.json"
J = json.load(open(f"{REPO}/{ipa_path}"))["results"][0]
op, sy = J["optic_parameters"], J["symmetry"]
nocc = J["system"]["nocc"]
assert J["system"]["nocc"] == int(e["nband"])
dfpt_sciss = float(e["dfpt_sciss"])
sh = e["shiftk"].split()
assert e["nshiftk"] == "1" and all(float(x) == 0.0 for x in sh)
prev = json.load(open(f"{REPO}/{PREV}"))
cfg = {
 "note": ("29 Nov 2026: stage-5 DFPT eps_inf (local fields included, static) vs the IPA optic eps at its lowest frequency "
          "(0.00816 eV), same scissor, for SA_Cl from the rit-hpc Q2 chain, case sciss0 only (the NC-scissor case hse is "
          "still running on rit-hpc and is added later); scripts/dfpt_eps_lf.py unchanged (313ea5b5). SA_ClO4 is the control, "
          f"copied unchanged from {PREV} (must reproduce its committed rows). The SA_Cl IPA reference carries the optic scissor "
          "guard 1e-10 Ha in place of 0 (owner's NaN rule, 26 Nov 2026: effect <= 1.3e-8 relative, "
          "validation/v4/SA_Cl/diag_sc1e-10/NAN_GUARD.md); the script's scissor check (|scissor - ipa_sciss_Ha| <= 5e-8) "
          "takes ipa_sciss_Ha = 1e-10 as given, so no script change is needed. Static eps_inf only."),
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
                     "(DDK, E-field), 26-29 Nov 2026"),
   "out": "results/stage5/SA_Cl/eps_inf_lf_vs_ipa",
   "cases": [
    {"case": "sciss0", "emacro": "results/stage5/SA_Cl/emacro_cart.txt", "section": "sciss0",
     "anaddb_nc": "results/stage5/SA_Cl/anaddb_eps_sciss0_anaddb.nc", "ddb": "results/stage5/SA_Cl/eps_sciss0_DDB",
     "expect_sciss_Ha": dfpt_sciss,
     "ipa": ipa_path, "ipa_sciss_Ha": float(op["scissor"]),
     "ipa_label": (f"ABINIT 10.8.3 optic PBE, scissor {op['scissor']:g} Ha guard (0 of record; owner's NaN rule 26 Nov), "
                   f"nband_sum {op['nband_sum']} ({op['nband_sum'] // nocc} x nocc); V4 A3 route on the s3 production IBZ WFK; "
                   "msi rerun, archive /root/sulfa-nlo-archive/msi/v4_reruns/SA_Cl/run/optic_pbe"),
     "source": ("rit-hpc:/data/runs/q2_SA_Cl/SA_Cl/05_abinit_dfpt_eps (main copy: nscf_half, mrgddb, anaddb; DDK and E-field "
                "lanes rit-hpc:/data/runs/q2_SA_Cl/lanes/dfpt_<step>/SA_Cl/05_abinit_dfpt_eps); archive "
                "/root/sulfa-nlo-archive/rit-hpc/autobackup/SA_Cl-dfpt_anaddb_sciss0/work (keeper copy, md5 both ends, "
                "MD5SUMS 8bb66847)")}
   ]
  }
 }
}
json.dump(cfg, open(f"{REPO}/{OUT}", "w"), indent=1)
print(json.dumps(cfg["systems"]["SA_Cl"], indent=1))
