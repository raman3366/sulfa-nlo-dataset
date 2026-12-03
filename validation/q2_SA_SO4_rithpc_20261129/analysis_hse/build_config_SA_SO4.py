"""Rewrite results/stage5/dfpt_eps_lf_config_SA_SO4_20261201.json with the SA_SO4 hse case added (2 Dec 2026).

As ../../q2_SA_Cl_rithpc_20261126/analysis_hse/build_config_SA_Cl.py did for SA_Cl (30 Nov): the config of record keeps its
name and gains the hse case. The committed parts stay as they are:
  1. the committed sciss0 builder (../analysis_sciss0/build_config_SA_SO4.py) is rerun unchanged except its output path
     (one line, into a temporary file); its output must equal the committed config (f5243d1) byte for byte, so the SA_ClO4
     control, frame, dfpt_settings, out and the sciss0 case are re-derived from the run files, not copied;
  2. those parts are taken from it and asserted equal to f5243d1; only "note" changes.
The hse case is added with settings read from the run files (no typed numbers): E-field x/y hse on rit-hpc, E-field z hse
on snlo-s10 (imported into rit-hpc's lane), mrgddb/anaddb hse on rit-hpc. Its scissor is checked in every written form: the
three E-field inputs' dfpt_sciss, the merged DDB title and DDB header, the IPA optic input and analysis JSON, and the NC HSE
scissor of record (results/stage2/SA_SO4/scissor_nc.json, the source of summary.csv row SA_SO4 scissor_NC).
usage (Pi, repository root): python3 -I validation/q2_SA_SO4_rithpc_20261129/analysis_hse/build_config_SA_SO4.py
"""
import csv, hashlib, json, os, re, subprocess, sys, tempfile
REPO = "/root/workspace/R012_sulfa-nlo"
AB = "/root/sulfa-nlo-archive/rit-hpc/autobackup"
S10 = "/root/sulfa-nlo-archive/skdt3/s10/results/q2_z_hse"
S10INV = "/root/sulfa-nlo-archive/skdt3/s10/predelete_20261201"
XLOG9 = "/root/sulfa-nlo-archive/logs/q2so4_xfer_s9.log"
XLOG10 = "/root/sulfa-nlo-archive/logs/q2so4_xfer_s10.log"
OPTIC_ARCH = "/root/sulfa-nlo-archive/msi/v4_reruns/SA_SO4/run"
PKG = "validation/q2_SA_SO4_rithpc_20261129"
HERE = f"{PKG}/analysis_hse"
B0 = f"{PKG}/analysis_sciss0/build_config_SA_SO4.py"
BASE = "f5243d1"  # commit of the sciss0 config
OUT = "results/stage5/dfpt_eps_lf_config_SA_SO4_20261201.json"
NCSC = "results/stage2/SA_SO4/scissor_nc.json"
IPA = "results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_analysis.json"
IPA0 = "results/stage3/SA_SO4/msi_reruns_ar1083/optic_pbe_analysis.json"
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
ff = lambda s: float(s.replace("D", "E").replace("d", "e"))
git = lambda *a: subprocess.run(["git", "-C", REPO, *a], capture_output=True, text=True, check=True).stdout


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


def span(days):  # sorted set of 'YYYY-MM-DD' (UTC) -> '1-2 Dec 2026' / '30 Nov-1 Dec 2026' (as the sciss0 builder)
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


# --- 1. the committed sciss0 builder, rerun unchanged except its output path, reproduces the committed config exactly
git("diff", "--quiet", "HEAD", "--", B0)  # check=True: stops if the sciss0 builder differs from HEAD
src0 = open(f"{REPO}/{B0}").read()
old_line = 'json.dump(cfg, open(f"{REPO}/{OUT}", "w"), indent=1)'
assert src0.count(old_line) == 1
with tempfile.TemporaryDirectory() as T:
    open(f"{T}/b0.py", "w").write(src0.replace(old_line, 'json.dump(cfg, open(sys.argv[1], "w"), indent=1)'))
    subprocess.run(["python3", "-I", f"{T}/b0.py", f"{T}/cfg0.json"], cwd=REPO, check=True, capture_output=True)
    cfg0_bytes = open(f"{T}/cfg0.json", "rb").read()
base_bytes = subprocess.run(["git", "-C", REPO, "show", f"{BASE}:{OUT}"], capture_output=True, check=True).stdout
assert cfg0_bytes == base_bytes, "the sciss0 builder no longer reproduces the committed config"
cfg0 = json.loads(cfg0_bytes)
S0 = cfg0["systems"]["SA_SO4"]
assert [c["case"] for c in S0["cases"]] == ["sciss0"]
# --- 2. the hse E-field inputs (x/y: rit-hpc lanes; z: rit-hpc's z lane = the input s10 ran, checked below)
efh = {a: kv(f"{AB}/SA_SO4-dfpt_efield_{a}_hse/work/efield_{a}_hse.abi") for a in "xyz"}
ef0 = {a: kv(f"{AB}/SA_SO4-dfpt_efield_{a}_sciss0/work/efield_{a}_sciss0.abi") for a in "xyz"}
keys = ("ngkpt", "kptopt", "nshiftk", "shiftk", "nband", "ecut", "tolvrs", "ixc", "getwfk_filepath")
for k in keys:  # the same E-field settings in all six inputs (sciss0 and hse)
    vals = {d.get(k) for d in list(efh.values()) + list(ef0.values())}
    if len(vals) != 1:
        sys.exit(f"STOP: efield inputs disagree on {k}: {vals}")
s_in = {efh[a]["dfpt_sciss"] for a in "xyz"}
if len(s_in) != 1:
    sys.exit(f"STOP: hse efield inputs disagree on dfpt_sciss: {s_in}")
s_in = s_in.pop()
setj = json.load(open(f"{REPO}/{PKG}/set_dfpt_sciss_SA_SO4.json"))
assert setj["new_Ha"] == s_in, (setj["new_Ha"], s_in)
after = {x["file"]: x["md5_after"] for x in setj["files"]}
for a in "xyz":  # the inputs that ran = the NC-scissor fill of record (z: rit-hpc's lane copy and s10's inventory)
    assert md5(f"{AB}/SA_SO4-dfpt_efield_{a}_hse/work/efield_{a}_hse.abi") == after[f"efield_{a}_hse.abi"], a
pdel = dict(l.split()[::-1] for l in open(f"{S10INV}/MD5SUMS"))
assert md5(f"{S10INV}/MD5_ALL.vm.tsv") == pdel["./MD5_ALL.vm.tsv"]
ZL = "/data/runs/q2_SA_SO4/lanes/dfpt_efield_z_hse/SA_SO4/05_abinit_dfpt_eps/"
inv = dict(l.rstrip("\n").split("\t") for l in open(f"{S10INV}/MD5_ALL.vm.tsv") if l.startswith(ZL))
assert inv[ZL + "efield_z_hse.abi"] == after["efield_z_hse.abi"]
assert md5(f"{AB}/SA_SO4-dfpt_anaddb_hse/work/mrgddb_hse.in") == after["mrgddb_hse.in"]
# the abinit outputs of the hse legs: one ABINIT version (z: the s10 .abo, = the keeper's imported copy)
abos = [f"{AB}/SA_SO4-dfpt_efield_{a}_hse/work/efield_{a}_hse.abo" for a in "xyz"]
assert md5(abos[2]) == md5(f"{S10}/lane/05_abinit_dfpt_eps/efield_z_hse.abo")
ver = {open(p).read().splitlines()[1] for p in abos}
assert len(ver) == 1, ver
ver = re.search(r"Version (\S+) of ABINIT", ver.pop()).group(1)
assert f"ABINIT {ver} DFPT (PBE)" in S0["dfpt_settings"]
# --- 3. binaries: rit-hpc x/y hse and mrgddb/anaddb hse gates and the s10 z gate = msi's ABINIT env of record
gate = lambda p: re.search(r"= ([0-9a-f]{32}) \]", json.load(open(p))["commands"][0]).group(1)
msi = dict(l.split()[::-1] for l in open(f"{REPO}/{HERE}/binaries_md5_msi.txt") if not l.startswith("#"))
for j in ("efield_x_hse", "efield_y_hse", "efield_z_hse"):
    assert gate(f"{AB}/SA_SO4-dfpt_{j}/queue/job.json") == msi["abinit"], j
assert gate(f"{S10}/queue/job.json") == msi["abinit"], "s10 z_hse gate"
assert gate(f"{AB}/SA_SO4-dfpt_mrgddb_hse/queue/job.json") == msi["mrgddb"]
assert gate(f"{AB}/SA_SO4-dfpt_anaddb_hse/queue/job.json") == msi["anaddb"]
abmd5 = msi["abinit"]
assert f"ABINIT {ver} {abmd5[:8]} (mrgddb {msi['mrgddb'][:8]}, anaddb {msi['anaddb'][:8]})" in S0["dfpt_settings"]
# --- 4. ranks (queue logs), the s10 run, rit-hpc's no-op z job
def nps(logs):
    s = set()
    for p in logs:
        for l in open(p):
            m = re.search(r" NP=(\d+) ", l)
            if m:
                s.add(int(m.group(1)))
    return s
import glob
np_rit = nps([p for a in "xy" for p in glob.glob(f"{AB}/SA_SO4-dfpt_efield_{a}_hse/queue/logs/*.log")])
np_s10 = nps(glob.glob(f"{S10}/queue/logs/*.log"))
np_ddk = int(re.search(r"DDK x/y/z on rit-hpc \((\d+) ranks\)", S0["dfpt_settings"]).group(1))
assert np_rit == np_s10 == {np_ddk}, (np_rit, np_s10, np_ddk)
st10 = json.load(open(f"{S10}/queue/status.json"))
assert st10["host"] == "snlo-s10" and st10["state"] == "done" and st10["layout"]["ranks"] == np_ddk
rz = json.load(open(f"{AB}/SA_SO4-dfpt_efield_z_hse/queue/status.json"))
rzlog = open(f"{AB}/SA_SO4-dfpt_efield_z_hse/queue/logs/step0.seg0.log").read()
assert "[abinit_restart] dfpt_efield_z_hse: DONE " in rzlog and "dfpt_efield_z_hse: done already" in rzlog
assert rz["state"] == "done" and rz["restarts"] == 0 and len([h for h in rz["history"] if h["event"] == "ended"]) == 1
# s10's machine type: the package README and the PROGRESS row of the leg (not typed here)
s10md = open(f"{REPO}/{PKG}/s10/README.md").read()
assert "t2d-standard-32" in s10md and "gcp-skdt-3" in s10md
prog = open(f"{REPO}/PROGRESS.md").read()
assert re.search(r"^\| 2026-12-01 18:55 IST \| SA_SO4 Q2 \(s10, rit-hpc\) \| leg z_hse DONE on s10 .*snlo-s10 t2d-standard-32, "
                 r"ABINIT 10\.0\.3 be6b0e90, 20 ranks", prog, flags=re.M)
# s10's probe: x_sciss0 with nstep 1 printed rit-hpc's first ETOT line exactly
PROBE = f"{S10INV}/small/runs/q2_SA_SO4/_probe/SA_SO4/05_abinit_dfpt_eps/probe_etot1.txt"
assert md5(PROBE) == dict(l.rstrip("\n").split("\t") for l in open(f"{S10INV}/MD5_ALL.vm.tsv")
                          if l.startswith("/data/runs/q2_SA_SO4/_probe/"))[
    "/data/runs/q2_SA_SO4/_probe/SA_SO4/05_abinit_dfpt_eps/probe_etot1.txt"]
probe = open(PROBE).read().split()
ritx = next(l for l in open(f"{AB}/SA_SO4-dfpt_efield_x_sciss0/work/efield_x_sciss0.abo") if l.startswith("-ETOT  1 ")).split()
assert probe == ritx, (probe, ritx)
# --- 5. s10's z leg read the same NSCF WFK and DDK x/y/z 1WF as rit-hpc: tools/q2so4_xfer_s10.sh (md5 on rit-hpc = s10;
# rit-hpc's md5 = the s9 relay's hash, taken on rit-hpc after each step had ended, while size + mtime still matched);
# s10's pre-delete inventory has the same md5s in the z_hse lane (make_rows_SA_SO4_hse.py checks each hop)
x10 = open(XLOG10).read().splitlines()
assert x10[-1].startswith("XFER10_ALL_OK "), x10[-1]
xall = next(l for l in x10 if " all 4 files on s10: " in l)
xm = re.match(r"(\S+) all 4 files on s10: nscf_halfo_WFK ([0-9a-f]{32}); ddk_xo_1WF541 ([0-9a-f]{32}); ddk_yo_1WF542 "
              r"([0-9a-f]{32}); ddk_zo_1WF543 ([0-9a-f]{32});\s*$", xall)
names = ("nscf_halfo_WFK", "ddk_xo_1WF541", "ddk_yo_1WF542", "ddk_zo_1WF543")
assert [inv[ZL + n] for n in names] == list(xm.groups()[1:])
x9 = open(XLOG9).read().splitlines()
x9m = re.match(r"(\S+) all 4 files on s9: nscf_halfo_WFK ([0-9a-f]{32}); ddk_xo_1WF541 ([0-9a-f]{32}); ddk_yo_1WF542 "
               r"([0-9a-f]{32}); ddk_zo_1WF543 ([0-9a-f]{32});\s*$", x9[-2])
assert x9[-1] == "XFER_ALL_OK" and x9m.groups()[1:] == xm.groups()[1:]
x_md5 = " / ".join(m[:8] for m in xm.groups()[1:])
x10_end = x10[-1].split()[1]
# --- 6. dates (UTC) from the queue status files
d_ef_rit = set().union(*[run_days(f"{AB}/SA_SO4-dfpt_efield_{a}_hse/queue/status.json") for a in "xy"])
d_ef_s10 = run_days(f"{S10}/queue/status.json")
d_mrg = set().union(*[run_days(f"{AB}/SA_SO4-dfpt_{j}/queue/status.json") for j in ("mrgddb_hse", "anaddb_hse")])
# --- 7. the IPA reference at the same NC scissor, and the scissor in every written form
J = json.load(open(f"{REPO}/{IPA}"))["results"][0]
J0 = json.load(open(f"{REPO}/{IPA0}"))["results"][0]
op = J["optic_parameters"]
nocc = J["system"]["nocc"]
assert nocc == int(efh["x"]["nband"]) and J["symmetry"] == J0["symmetry"] and J["system"] == J0["system"]
assert op["nband_sum"] == J0["optic_parameters"]["nband_sum"] and op["nband_sum"] % nocc == 0
optin = open(f"{OPTIC_ARCH}/optic_hse/optic_hse.in").read()
s_optin = re.search(r"^\s*scissor\s*=\s*([0-9.Ee+-]+)", optin, flags=re.M).group(1)
assert int(re.search(r"^\s*nband_sum\s*=\s*(\d+)", optin, flags=re.M).group(1)) == op["nband_sum"]
meta = open(f"{OPTIC_ARCH}/optic_hse/run_meta_optic_hse.txt").read()
assert re.search(r"input md5 (\w+)", meta).group(1) == md5(f"{OPTIC_ARCH}/optic_hse/optic_hse.in")
optic_md5 = re.search(r"optic \S+ \(md5 ([0-9a-f]{32})\)", meta).group(1)
assert optic_md5[:8] in S0["cases"][0]["ipa_label"]  # the same optic binary as the sciss0 (PBE) reference
ddbh = open(f"{REPO}/results/stage5/SA_SO4/eps_hse_DDB").read()
s_title = re.search(r"dfpt_sciss\s+([0-9.Ee+-]+)\s*Ha", "\n".join(ddbh.splitlines()[:8])).group(1)
s_hdr = re.findall(r"^\s*dfpt_sciss\s+(\S+)", ddbh, flags=re.M)
assert len(s_hdr) == 1
s_hdr = s_hdr[0]
nkpt_h = int(re.search(r"^\s*nkpt\s+(\d+)", ddbh, flags=re.M).group(1))
assert f"(kptopt {efh['x']['kptopt']}, {nkpt_h} k)" in S0["dfpt_settings"]  # the merged hse DDB has the shared k set
NC = json.load(open(f"{REPO}/{NCSC}"))
summ = [r for r in csv.reader(open(f"{REPO}/results/summary.csv", newline="")) if r[:2] == ["SA_SO4", "scissor_NC"]]
assert len(summ) == 1 and NCSC in summ[0][5] and f"scissor {NC['scissor_Ha']} Ha" in summ[0][8], summ
vals = {"E-field inputs dfpt_sciss": s_in, "merged DDB title": s_title, "DDB header dfpt_sciss": s_hdr,
        "optic_hse.in scissor": s_optin, "optic_hse_analysis.json scissor": repr(op["scissor"]),
        f"{NCSC} scissor_Ha": repr(NC["scissor_Ha"])}
fl = {k: ff(v) for k, v in vals.items()}
if len(set(fl.values())) != 1:
    sys.exit(f"STOP: hse scissors differ: {vals}")
sc_hse = fl["E-field inputs dfpt_sciss"]
scissor_check = ("dfpt_sciss and optic scissor equal the NC HSE scissor of record exactly (as written: "
                 + "; ".join(f"{k} {v}" for k, v in vals.items())
                 + f"; all parse to the same double, |difference| 0 Ha; {NCSC} also gives scissor_eV {NC['scissor_eV']}; "
                 f"summary.csv row SA_SO4 scissor_NC cites {NCSC})")
mdsum = md5(f"{AB}/SA_SO4-dfpt_anaddb_hse/work/MD5SUMS")
s10pull = md5(f"{S10}/lane/MD5SUMS.pull")
hse = {"case": "hse", "emacro": "results/stage5/SA_SO4/emacro_cart.txt", "section": "hse",
       "anaddb_nc": "results/stage5/SA_SO4/anaddb_eps_hse_anaddb.nc", "ddb": "results/stage5/SA_SO4/eps_hse_DDB",
       "expect_sciss_Ha": sc_hse, "scissor_note": f"(NC HSE scissor, {NCSC})", "scissor_check": scissor_check,
       "ipa": IPA, "ipa_sciss_Ha": float(op["scissor"]),
       "ipa_label": (f"ABINIT 10.8.3 optic (md5 {optic_md5[:8]}), NC scissor {op['scissor']:g} Ha, nband_sum "
                     f"{op['nband_sum']} ({op['nband_sum'] // nocc} x nocc); V4 A3 route on the s6 production IBZ WFK; msi "
                     f"rerun, archive {OPTIC_ARCH}/optic_hse"),
       "efield_runs": (f"E-field x/y on rit-hpc (own hardware), {np_ddk} ranks, {span(d_ef_rit)}; E-field z on snlo-s10 "
                       f"(gcp-skdt-3, t2d-standard-32, on-demand), {np_ddk} ranks, {span(d_ef_s10)}, imported into rit-hpc's "
                       f"lane (rit-hpc's own z job then exited DONE without computing); ABINIT {ver} {abmd5[:8]} on both "
                       "machines (job md5 gate); s10's x_sciss0 probe (nstep 1) printed rit-hpc's first ETOT line exactly; "
                       "s10 read the same NSCF WFK and DDK x/y/z 1WF as rit-hpc (md5 on rit-hpc = s10: "
                       f"{x_md5}; tools/q2so4_xfer_s10.sh XFER10_ALL_OK {x10_end}); mrgddb and anaddb on rit-hpc, "
                       f"{span(d_mrg)}"),
       "source": ("rit-hpc:/data/runs/q2_SA_SO4/SA_SO4/05_abinit_dfpt_eps (main copy: nscf_half, mrgddb, anaddb; DDK and "
                  "E-field lanes rit-hpc:/data/runs/q2_SA_SO4/lanes/dfpt_<step>/SA_SO4/05_abinit_dfpt_eps; E-field z computed "
                  "at s10:/data/runs/q2_SA_SO4/lanes/dfpt_efield_z_hse/SA_SO4/05_abinit_dfpt_eps, Pi copy "
                  f"{S10} (lane MD5SUMS.pull {s10pull[:8]})); archive "
                  f"{AB}/SA_SO4-dfpt_anaddb_hse/work (keeper copy, md5 both ends, MD5SUMS {mdsum[:8]})")}
note = ("1 Dec 2026 (sciss0), 2 Dec 2026 (hse added): stage-5 DFPT eps_inf (local fields included, static) vs the IPA optic "
        "eps at its lowest frequency (0.00816 eV), same scissor, for SA_SO4 from the rit-hpc Q2 chain, cases sciss0 "
        f"(dfpt_sciss 0) and hse (NC HSE scissor {sc_hse:g} Ha, {NCSC}); the E-field z leg of sciss0 was computed on s9 and "
        "that of hse on s10, each imported into rit-hpc's lane; scripts/dfpt_eps_lf.py unchanged "
        f"({md5(f'{REPO}/scripts/dfpt_eps_lf.py')[:8]}). SA_ClO4 is the control, copied unchanged from "
        "results/stage5/dfpt_eps_lf_config_SA_Cl_20261129.json (= results/stage5/dfpt_eps_lf_config_KDP_b_20261119.json; "
        "must reproduce its committed rows). The SA_SO4 sciss0 IPA reference carries the optic scissor guard 1e-10 Ha in "
        "place of 0 (owner's NaN rule, 26 Nov 2026, validation/v4/SA_SO4/GUARD_20261126.md; effect measured on SA_Cl <= "
        "1.3e-8 relative, validation/v4/SA_Cl/diag_sc1e-10/NAN_GUARD.md); the script's scissor check (|scissor - "
        "ipa_sciss_Ha| <= 5e-8) takes ipa_sciss_Ha = 1e-10 as given, so no script change is needed. dfpt_settings holds "
        f"what the cases share; the E-field machines and dates of a case are in its efield_runs. {OUT} was rewritten in place "
        f"by {HERE}/build_config_SA_SO4.py: everything but this note equals {BASE} except the added hse case. Run dates are "
        "UTC. Static eps_inf only.")
cfg = {"note": note, "systems": {"SA_ClO4": cfg0["systems"]["SA_ClO4"],
                                 "SA_SO4": {"frame": S0["frame"], "dfpt_settings": S0["dfpt_settings"], "out": S0["out"],
                                            "cases": [S0["cases"][0], hse]}}}
# the committed parts stay as they were: only "note" changes, and the hse case is appended
base = json.loads(base_bytes)
assert list(cfg) == list(base) and list(cfg["systems"]) == list(base["systems"])
assert cfg["systems"]["SA_ClO4"] == base["systems"]["SA_ClO4"], "SA_ClO4 control changed"
B = base["systems"]["SA_SO4"]
assert list(cfg["systems"]["SA_SO4"]) == list(B)
for k in ("frame", "dfpt_settings", "out"):
    assert cfg["systems"]["SA_SO4"][k] == B[k], k
assert len(B["cases"]) == 1 and cfg["systems"]["SA_SO4"]["cases"][0] == B["cases"][0], "sciss0 case changed"
assert cfg["note"] != base["note"]
json.dump(cfg, open(f"{REPO}/{OUT}", "w"), indent=1)
print(f"the sciss0 builder reproduces {BASE}:{OUT} byte for byte; SA_ClO4, SA_SO4 frame/dfpt_settings/out and the sciss0 "
      f"case = {BASE}; only note changed; hse case added:")
print(json.dumps(hse, indent=1))
