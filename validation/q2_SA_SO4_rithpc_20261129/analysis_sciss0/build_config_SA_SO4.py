"""Build results/stage5/dfpt_eps_lf_config_SA_SO4_20261201.json: SA_ClO4 control copied unchanged from the latest config,
SA_SO4 sciss0 with settings read from the rit-hpc / s9 input and output files (no typed numbers).

Modelled on validation/q2_SA_Cl_rithpc_20261126/analysis_sciss0/build_config_SA_Cl.py (29 Nov) with the later checks of
../../q2_SA_Cl_rithpc_20261126/analysis_hse/build_config_SA_Cl.py (30 Nov): every DDK / E-field step gated on the same
abinit build, run dates from the queue status files (UTC), gates = msi's ABINIT env of record.
Layout for the hse case (added later without changing the sciss0 bytes): `frame`, `dfpt_settings` and `out` describe only
what both cases share (geometry, k, bands, GS, NSCF and DDK on rit-hpc, binaries); everything that belongs to the sciss0
E-field legs (machines, dates, the s9 leg) is inside the sciss0 case (`efield_runs`, `source`). An hse builder can then
assert SA_ClO4, frame, dfpt_settings, out and the sciss0 case equal to this file and append its own case.
usage (Pi, repository root): python3 -I validation/q2_SA_SO4_rithpc_20261129/analysis_sciss0/build_config_SA_SO4.py
"""
import csv, hashlib, json, re, sys
REPO = "/root/workspace/R012_sulfa-nlo"
AB = "/root/sulfa-nlo-archive/rit-hpc/autobackup"
S9 = "/root/sulfa-nlo-archive/skdt2/s9/results/q2_z_sciss0"
OPTIC_ARCH = "/root/sulfa-nlo-archive/msi/v4_reruns/SA_SO4/run"
HERE = "validation/q2_SA_SO4_rithpc_20261129/analysis_sciss0"
PREV = "results/stage5/dfpt_eps_lf_config_SA_Cl_20261129.json"   # latest config holding the SA_ClO4 control
PREV0 = "results/stage5/dfpt_eps_lf_config_KDP_b_20261119.json"  # the control's origin (SA_Cl's builders copied it from here)
OUT = "results/stage5/dfpt_eps_lf_config_SA_SO4_20261201.json"
IPA = "results/stage3/SA_SO4/msi_reruns_ar1083/optic_pbe_analysis.json"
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


def span(days):  # sorted set of 'YYYY-MM-DD' (UTC) -> '29-30 Nov 2026' / '30 Nov-1 Dec 2026'
    d0, d1 = min(days), max(days)
    mon = {"11": "Nov", "12": "Dec"}
    assert d0[:4] == d1[:4] == "2026" and d0[5:7] in mon and d1[5:7] in mon, (d0, d1)
    if d0 == d1:
        return f"{int(d0[8:])} {mon[d0[5:7]]} 2026"
    if d0[5:7] == d1[5:7]:
        return f"{int(d0[8:])}-{int(d1[8:])} {mon[d0[5:7]]} 2026"
    return f"{int(d0[8:])} {mon[d0[5:7]]}-{int(d1[8:])} {mon[d1[5:7]]} 2026"


def run_days(status_path):
    return {h["t"][:10] for h in json.load(open(status_path))["history"] if h["event"] in ("started", "ended")}


EF = tuple(f"efield_{a}_sciss0" for a in "xyz")
ef = {a: kv(f"{AB}/SA_SO4-dfpt_efield_{a}_sciss0/work/efield_{a}_sciss0.abi") for a in "xyz"}
keys = ("ngkpt", "kptopt", "nshiftk", "shiftk", "nband", "ecut", "tolvrs", "dfpt_sciss", "ixc", "getwfk_filepath")
for k in keys:
    vals = {ef[a].get(k) for a in "xyz"}
    if len(vals) != 1:
        sys.exit(f"STOP: efield inputs disagree on {k}: {vals}")
e = ef["x"]
assert ff(e["dfpt_sciss"]) == 0.0, e["dfpt_sciss"]
ddk = {a: kv(f"{AB}/SA_SO4-dfpt_ddk_{a}/work/ddk_{a}.abi") for a in "xyz"}
nscf = kv(f"{AB}/SA_SO4-dfpt_nscf_half/work/nscf_half.abi")
for a in "xyz":
    assert ddk[a]["ngkpt"] == e["ngkpt"] == nscf["ngkpt"] and ddk[a]["nband"] == e["nband"] == nscf["nband"]
    assert ddk[a]["tolwfr"] == nscf["tolwfr"] and ddk[a]["ecut"] == e["ecut"] == nscf["ecut"]
# the abinit outputs of every step of this case (DDK y = its seg0 .abo and the restart .abo that converged)
abos = ([f"{AB}/SA_SO4-dfpt_nscf_half/work/nscf_half.abo"] + [f"{AB}/SA_SO4-dfpt_ddk_{a}/work/ddk_{a}.abo" for a in "xyz"]
        + [f"{AB}/SA_SO4-dfpt_ddk_y/work/ddk_y_restart.abo"] + [f"{AB}/SA_SO4-dfpt_{j}/work/{j}.abo" for j in EF])
ver = {open(p).read().splitlines()[1] for p in abos}
assert len(ver) == 1, ver
ver = re.search(r"Version (\S+) of ABINIT", ver.pop()).group(1)
abo = open(f"{AB}/SA_SO4-dfpt_nscf_half/work/nscf_half.abo").read()
nelect = float(re.search(r"nelect:\s*([0-9.E+-]+)", abo).group(1))
assert int(e["nband"]) == round(nelect / 2), (e["nband"], nelect)
ddb = open(f"{REPO}/results/stage5/SA_SO4/eps_sciss0_DDB").read()
nkpt = int(re.search(r"^\s*nkpt\s+(\d+)", ddb, flags=re.M).group(1))
# binaries: one abinit build gates every step on rit-hpc and the s9 leg; = msi's ABINIT env of record
job = json.load(open(f"{AB}/SA_SO4-dfpt_nscf_half/queue/job.json"))["commands"][0]
abmd5 = re.search(r"= ([0-9a-f]{32}) \]", job).group(1)
gso = dict((n, m) for m, n in re.findall(r"([0-9a-f]{32})  (gso_\w+)", job))
gate = lambda p: re.search(r"= ([0-9a-f]{32}) \]", json.load(open(p))["commands"][0]).group(1)
for j in ("ddk_x", "ddk_y", "ddk_z") + EF:
    assert gate(f"{AB}/SA_SO4-dfpt_{j}/queue/job.json") == abmd5, j
assert gate(f"{S9}/queue/job.json") == abmd5, "s9 z_sciss0 gate"
mg = gate(f"{AB}/SA_SO4-dfpt_mrgddb_sciss0/queue/job.json")
an = gate(f"{AB}/SA_SO4-dfpt_anaddb_sciss0/queue/job.json")
msi = dict(l.split()[::-1] for l in open(f"{REPO}/{HERE}/binaries_md5_msi.txt") if not l.startswith("#"))
assert (abmd5, mg, an) == (msi["abinit"], msi["mrgddb"], msi["anaddb"]), (abmd5, mg, an, msi)
eig = json.load(open(f"{AB}/SA_SO4-dfpt_eigcheck/work/eig_check_vs_s6.json"))
assert eig["verdict"] == "PASS"
# ranks: NP of every run segment (rit-hpc queue logs; s9 queue log for the z leg)
def nps(logs):
    s = set()
    for p in logs:
        for l in open(p):
            m = re.search(r" NP=(\d+) ", l)
            if m:
                s.add(int(m.group(1)))
    return s
import glob
np_nscf = nps(glob.glob(f"{AB}/SA_SO4-dfpt_nscf_half/queue/logs/*.log"))
np_ddk = nps([p for a in "xyz" for p in glob.glob(f"{AB}/SA_SO4-dfpt_ddk_{a}/queue/logs/*.log")])
np_ef = nps([p for a in "xy" for p in glob.glob(f"{AB}/SA_SO4-dfpt_efield_{a}_sciss0/queue/logs/*.log")])
np_s9 = nps(glob.glob(f"{S9}/queue/logs/*.log"))
assert len(np_nscf) == len(np_ddk) == len(np_ef) == len(np_s9) == 1, (np_nscf, np_ddk, np_ef, np_s9)
assert np_ef == np_s9 == np_ddk, (np_ddk, np_ef, np_s9)
np_nscf, np_dfpt = np_nscf.pop(), np_ddk.pop()
s9st = json.load(open(f"{S9}/queue/status.json"))
assert s9st["host"] == "snlo-s9" and s9st["state"] == "done" and s9st["layout"]["ranks"] == np_dfpt
rzst = json.load(open(f"{AB}/SA_SO4-dfpt_efield_z_sciss0/queue/status.json"))
rzlog = open(f"{AB}/SA_SO4-dfpt_efield_z_sciss0/queue/logs/step0.seg0.log").read()
assert "[abinit_restart] dfpt_efield_z_sciss0: DONE " in rzlog and "dfpt_efield_z_sciss0: done already" in rzlog
assert rzst["restarts"] == 0 and len([h for h in rzst["history"] if h["event"] == "ended"]) == 1
# s9 machine type, from the s9 README of the package (the leg's run order) and PROGRESS (not typed here)
s9md = open(f"{REPO}/validation/q2_SA_SO4_rithpc_20261129/s9/README.md").read()
assert "t2d-standard-32" in s9md and "gcp-skdt-2" in s9md
# probe: s9's x_sciss0 nstep-1 run reproduced rit-hpc's first ETOT line exactly
probe = open("/root/sulfa-nlo-archive/skdt2/s9/predelete_20261201/small/runs/q2_SA_SO4/_probe/SA_SO4/05_abinit_dfpt_eps/"
             "probe_etot1.txt").read().split()
ritx = next(l for l in open(f"{AB}/SA_SO4-dfpt_efield_x_sciss0/work/efield_x_sciss0.abo") if l.startswith("-ETOT  1 ")).split()
assert probe == ritx, (probe, ritx)
# s9's z leg read the same NSCF WFK and DDK x/y/z 1WF as rit-hpc: tools/q2so4_xfer_s9.sh (md5 on rit-hpc = Pi relay = s9),
# and s9's pre-delete inventory has the same md5s in the z lane (make_rows_SA_SO4_sciss0.py checks each hop and its time)
xl = open("/root/sulfa-nlo-archive/logs/q2so4_xfer_s9.log").read().splitlines()
assert xl[-1] == "XFER_ALL_OK", xl[-1]
xm = re.match(r"(\S+) all 4 files on s9: nscf_halfo_WFK ([0-9a-f]{32}); ddk_xo_1WF541 ([0-9a-f]{32}); ddk_yo_1WF542 "
              r"([0-9a-f]{32}); ddk_zo_1WF543 ([0-9a-f]{32});\s*$", xl[-2])
ZL = "/data/runs/q2_SA_SO4/lanes/dfpt_efield_z_sciss0/SA_SO4/05_abinit_dfpt_eps/"
inv = dict(l.rstrip("\n").split("\t") for l in open("/root/sulfa-nlo-archive/skdt2/s9/predelete_20261201/MD5_ALL.vm.tsv")
           if l.startswith(ZL))
assert [inv[ZL + n] for n in ("nscf_halfo_WFK", "ddk_xo_1WF541", "ddk_yo_1WF542", "ddk_zo_1WF543")] == list(xm.groups()[1:])
x_md5 = " / ".join(m[:8] for m in xm.groups()[1:])
# dates (UTC) from the queue status files
d_nscf_ddk = set().union(*[run_days(f"{AB}/SA_SO4-dfpt_{j}/queue/status.json") for j in ("nscf_half", "ddk_x", "ddk_y", "ddk_z")])
d_ef_rit = set().union(*[run_days(f"{AB}/SA_SO4-dfpt_{j}/queue/status.json") for j in EF[:2]])
d_ef_s9 = run_days(f"{S9}/queue/status.json")
d_mrg = set().union(*[run_days(f"{AB}/SA_SO4-dfpt_{j}/queue/status.json") for j in ("mrgddb_sciss0", "anaddb_sciss0")])
# cell lengths (angstrom) from the rprim rows of the E-field input (acell 3*1.0 angstrom)
txt = open(f"{AB}/SA_SO4-dfpt_efield_x_sciss0/work/efield_x_sciss0.abi").read()
assert re.search(r"^acell 3\*1\.0 angstrom", txt, flags=re.M)
rows = re.search(r"^rprim\s*\n((?:\s+[-0-9.]+\s+[-0-9.]+\s+[-0-9.]+\s*\n){3})", txt, flags=re.M).group(1).split("\n")[:3]
R = [[float(x) for x in r.split()] for r in rows]
assert all(abs(R[i][j]) == 0.0 for i in range(3) for j in range(3) if i != j), R  # orthorhombic, rows along x, y, z
a, b, c = R[0][0], R[1][1], R[2][2]
# the frame as SA_SO4's committed rows state it (summary.csv Delta_n_static_IPA_v4_ar1083), checked against this cell
summ = list(csv.reader(open(f"{REPO}/results/summary.csv", newline="")))
rr = [r for r in summ[1:] if r[:2] == ["SA_SO4", "Delta_n_static_IPA_v4_ar1083"]]
assert len(rr) == 1
fm = re.search(r"calculation frame x\|\|a, y\|\|b, z\|\|c \(([^()]*)\)", rr[0][4])
frame_par = fm.group(1)
ma = re.match(r"a (\S+), b (\S+), c (\S+) A, ", frame_par)
assert ma.groups() == (f"{a:.4f}", f"{b:.4f}", f"{c:.3f}"), (ma.groups(), a, b, c)
assert "A3 route: wfk_ddk EVKs on the production IBZ WFK (snlo-s6" in rr[0][4]
J = json.load(open(f"{REPO}/{IPA}"))["results"][0]
op, sy = J["optic_parameters"], J["symmetry"]
nocc = J["system"]["nocc"]
assert nocc == int(e["nband"]) and sy["pointgroup"] == "mmm" and sy["spacegroup"] == "Pbcn"
assert f"spglib standard symbol {sy['spacegroup']}; point group {sy['pointgroup']}: eps diagonal" in frame_par
assert float(op["scissor"]) == 1e-10  # the NaN guard (0 of record), validation/v4/SA_SO4/GUARD_20261126.md
optin = open(f"{OPTIC_ARCH}/optic_pbe/optic_pbe.in").read()
assert ff(re.search(r"^\s*scissor\s*=\s*([0-9.Ee+-]+)", optin, flags=re.M).group(1)) == float(op["scissor"])
assert int(re.search(r"^\s*nband_sum\s*=\s*(\d+)", optin, flags=re.M).group(1)) == op["nband_sum"]
meta = open(f"{OPTIC_ARCH}/optic_pbe/run_meta_optic_pbe.txt").read()
assert re.search(r"input md5 (\w+)", meta).group(1) == md5(f"{OPTIC_ARCH}/optic_pbe/optic_pbe.in")
optic_md5 = re.search(r"optic \S+ \(md5 ([0-9a-f]{32})\)", meta).group(1)
assert "GUARD" in open(f"{REPO}/validation/v4/SA_SO4/GUARD_20261126.md").read()
sh = e["shiftk"].split()
assert e["nshiftk"] == "1" and all(float(x) == 0.0 for x in sh)
prev = json.load(open(f"{REPO}/{PREV}")); prev0 = json.load(open(f"{REPO}/{PREV0}"))
assert prev["systems"]["SA_ClO4"] == prev0["systems"]["SA_ClO4"]
mdsum = md5(f"{AB}/SA_SO4-dfpt_anaddb_sciss0/work/MD5SUMS")
s9pull = md5(f"{S9}/lane/MD5SUMS.pull")
cfg = {
 "note": ("1 Dec 2026 (sciss0): stage-5 DFPT eps_inf (local fields included, static) vs the IPA optic eps at its lowest "
          "frequency (0.00816 eV), same scissor, for SA_SO4 from the rit-hpc Q2 chain (the E-field z leg of sciss0 was "
          "computed on s9 and imported into rit-hpc's lane), case sciss0 only (the NC-scissor case hse is still running and "
          f"is added later); scripts/dfpt_eps_lf.py unchanged ({md5(f'{REPO}/scripts/dfpt_eps_lf.py')[:8]}). SA_ClO4 is the "
          f"control, copied unchanged from {PREV} (= {PREV0}; must reproduce its committed rows). The SA_SO4 IPA reference "
          "carries the optic scissor guard 1e-10 Ha in place of 0 (owner's NaN rule, 26 Nov 2026, "
          "validation/v4/SA_SO4/GUARD_20261126.md; effect measured on SA_Cl <= 1.3e-8 relative, "
          "validation/v4/SA_Cl/diag_sc1e-10/NAN_GUARD.md); the script's scissor check (|scissor - ipa_sciss_Ha| <= 5e-8) "
          "takes ipa_sciss_Ha = 1e-10 as given, so no script change is needed. dfpt_settings holds what the cases share; "
          "the E-field machines and dates of a case are in its efield_runs. Run dates are UTC. Static eps_inf only."),
 "systems": {
  "SA_ClO4": prev["systems"]["SA_ClO4"],
  "SA_SO4": {
   "frame": f"calculation frame x||a, y||b, z||c ({frame_par})",
   "dfpt_settings": (f"ABINIT {ver} DFPT (PBE), k {e['ngkpt'].replace(' ', 'x')} Gamma-centred half (kptopt {e['kptopt']}, "
                     f"{nkpt} k), nband nocc ({e['nband']}), ecut {e['ecut']} Ha, tolvrs {float(e['tolvrs']):.0e} "
                     f"(E-field; DDK and NSCF tolwfr {float(ddk['x']['tolwfr']):.0e}); PBE+D3(BJ) fixed-cell geometry at the "
                     f"X-ray cell (= the V4 optics input); GS = s6's V4 gso (gso_DEN {gso['gso_DEN'][:8]}, gso_WFK "
                     f"{gso['gso_WFK'][:8]}), NSCF half ({np_nscf} ranks) rerun on rit-hpc (eigenvalues = s6's V4 IBZ NSCF to "
                     f"{eig['max_abs_delta_Ha']:.1e} Ha), DDK x/y/z on rit-hpc ({np_dfpt} ranks), {span(d_nscf_ddk)}; rit-hpc "
                     f"(own hardware), ABINIT {ver} {abmd5[:8]} (mrgddb {mg[:8]}, anaddb {an[:8]}) = msi's ABINIT env of record"),
   "out": "results/stage5/SA_SO4/eps_inf_lf_vs_ipa",
   "cases": [
    {"case": "sciss0", "emacro": "results/stage5/SA_SO4/emacro_cart.txt", "section": "sciss0",
     "anaddb_nc": "results/stage5/SA_SO4/anaddb_eps_sciss0_anaddb.nc", "ddb": "results/stage5/SA_SO4/eps_sciss0_DDB",
     "expect_sciss_Ha": ff(e["dfpt_sciss"]),
     "ipa": IPA, "ipa_sciss_Ha": float(op["scissor"]),
     "ipa_label": (f"ABINIT 10.8.3 optic PBE (md5 {optic_md5[:8]}), scissor {op['scissor']:g} Ha guard (0 of record; owner's "
                   f"NaN rule 26 Nov), nband_sum {op['nband_sum']} ({op['nband_sum'] // nocc} x nocc); V4 A3 route on the s6 "
                   f"production IBZ WFK; msi rerun, archive {OPTIC_ARCH}/optic_pbe"),
     "efield_runs": (f"E-field x/y on rit-hpc (own hardware), {np_dfpt} ranks, {span(d_ef_rit)}; E-field z on snlo-s9 "
                     f"(gcp-skdt-2, t2d-standard-32, on-demand), {np_dfpt} ranks, {span(d_ef_s9)}, imported into rit-hpc's "
                     f"lane (rit-hpc's own z job then exited DONE without computing); ABINIT {ver} {abmd5[:8]} on both "
                     "machines (job md5 gate); s9's x_sciss0 probe (nstep 1) printed rit-hpc's first ETOT line exactly; "
                     "s9 read the same NSCF WFK and DDK x/y/z 1WF as rit-hpc (md5 on rit-hpc = Pi relay = s9: "
                     f"{x_md5}; tools/q2so4_xfer_s9.sh XFER_ALL_OK {xm.group(1)}); mrgddb and anaddb on rit-hpc, {span(d_mrg)}"),
     "source": ("rit-hpc:/data/runs/q2_SA_SO4/SA_SO4/05_abinit_dfpt_eps (main copy: nscf_half, mrgddb, anaddb; DDK and "
                "E-field lanes rit-hpc:/data/runs/q2_SA_SO4/lanes/dfpt_<step>/SA_SO4/05_abinit_dfpt_eps; E-field z computed "
                "at s9:/data/runs/q2_SA_SO4/lanes/dfpt_efield_z_sciss0/SA_SO4/05_abinit_dfpt_eps, Pi copy "
                f"{S9} (lane MD5SUMS.pull {s9pull[:8]})); archive "
                f"{AB}/SA_SO4-dfpt_anaddb_sciss0/work (keeper copy, md5 both ends, MD5SUMS {mdsum[:8]})")}
   ]
  }
 }
}
json.dump(cfg, open(f"{REPO}/{OUT}", "w"), indent=1)
print(json.dumps(cfg["systems"]["SA_SO4"], indent=1))
