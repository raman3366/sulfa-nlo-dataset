"""Candidate summary.csv rows for SA_SO4 stage-5 DFPT eps_inf, case sciss0, from the dfpt_eps_lf.py output and the run files.
Modelled on validation/q2_SA_Cl_rithpc_20261126/analysis_sciss0/make_rows_SA_Cl_sciss0.py (same two quantities, units,
value formats and note structure) with the later checks of ../../q2_SA_Cl_rithpc_20261126/analysis_hse/make_rows_SA_Cl_hse.py
(merge check run here, binaries = msi's env of record, IPA value = the committed IPA row, HEAD check). Every number is read
from a file.

usage (Pi, repository root):
  python3 -I validation/q2_SA_SO4_rithpc_20261129/analysis_sciss0/make_rows_SA_SO4_sciss0.py [--test OUT.csv]
Default: writes results/stage5/SA_SO4/candidate_rows_sciss0.csv with git_commit = HEAD, and stops (writing nothing) unless
HEAD holds every cited repository file unchanged: run it after the commit that holds them, as SA_Cl's rows cite 1945f0d.
--test OUT.csv (as ../../q2_SA_Cl_rithpc_20261126/analysis_hse/make_rows_SA_Cl_hse.py --test): a trial run before that
commit; writes OUT.csv (never the candidate path) and lists the cited files HEAD does not hold yet. Its git_commit is only
a placeholder (HEAD at the trial), so OUT.csv is never appended.
Later cases (hse) are appended after this case in the JSON and the config; this script reads only cases[0] (= sciss0), so a
later recheck can run it unchanged with --test (as ../../q2_SA_Cl_rithpc_20261126/analysis_hse/recheck_sciss0_rows.sh)."""
import csv, glob, hashlib, io, json, os, re, subprocess, sys
REPO = "/root/workspace/R012_sulfa-nlo"
AB = "/root/sulfa-nlo-archive/rit-hpc/autobackup"
S9 = "/root/sulfa-nlo-archive/skdt2/s9/results/q2_z_sciss0"
PROBE = ("/root/sulfa-nlo-archive/skdt2/s9/predelete_20261201/small/runs/q2_SA_SO4/_probe/SA_SO4/05_abinit_dfpt_eps/"
         "probe_etot1.txt")
HERE = "validation/q2_SA_SO4_rithpc_20261129/analysis_sciss0"
R5 = "results/stage5/SA_SO4"
PKG = "validation/q2_SA_SO4_rithpc_20261129"
XLOG = "/root/sulfa-nlo-archive/logs/q2so4_xfer_s9.log"
INV = "/root/sulfa-nlo-archive/skdt2/s9/predelete_20261201/MD5_ALL.vm.tsv"
CAND = f"{REPO}/{R5}/candidate_rows_sciss0.csv"
TEST = "--test" in sys.argv
OUT = os.path.abspath(sys.argv[sys.argv.index("--test") + 1]) if TEST else CAND
assert not (TEST and OUT == CAND), "--test must not write the candidate path"
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
ff = lambda s: float(s.replace("D", "E").replace("d", "e"))
git = lambda *a: subprocess.run(["git", "-C", REPO, *a], capture_output=True, text=True, check=True).stdout
D = json.load(open(f"{REPO}/{R5}/eps_inf_lf_vs_ipa.json"))
cfg_path = D["config"]
cfg = json.load(open(f"{REPO}/{cfg_path}"))
S = cfg["systems"]["SA_SO4"]
c = D["cases"][0]; cc = S["cases"][0]   # sciss0 is the first case; a later hse case is appended after it
assert c["case"] == "sciss0" == cc["case"]
assert c["scissor_Ha"] == 0.0 == cc["expect_sciss_Ha"] and c["ipa"]["scissor_Ha"] == cc["ipa_sciss_Ha"]
d, i, lf = c["dfpt"], c["ipa"], c["lf_change_pct"]
assert md5(f"{REPO}/{d['anaddb_nc']}") == d["anaddb_nc_md5"] and md5(f"{REPO}/{d['emacro_file']}") == d["emacro_md5"]
assert md5(f"{REPO}/{d['ddb']}") == d["ddb_md5"] and md5(f"{REPO}/{i['json']}") == i["json_md5"]
# the four keeper files = the copies here
kmd = dict(l.split()[::-1] for l in open(f"{AB}/SA_SO4-dfpt_anaddb_sciss0/work/MD5SUMS"))
for f in ("anaddb_eps_sciss0.abi", "anaddb_eps_sciss0.abo", "anaddb_eps_sciss0_anaddb.nc", "eps_sciss0_DDB"):
    assert md5(f"{REPO}/{R5}/{f}") == kmd[f], f
ctl = json.load(open(f"{REPO}/{R5}/control_SA_ClO4/eps_inf_lf_vs_ipa.json"))
ctl_dn = [f"{x['dfpt']['principal']['delta_n']:.5f}" for x in ctl["cases"]]
assert ctl_dn == [f"{x['control_delta_n']:.5f}" for x in cfg["systems"]["SA_ClO4"]["cases"]]
e = d["eps_cart"]
off = max(abs(e[k]) for k in ("xy", "xz", "yz"))
lab = {0: "x = a", 1: "y = b", 2: "z = c"}
def axes(P):
    out = []
    for col in P["axes_columns"]:
        k = max(range(3), key=lambda j: abs(col[j])); assert abs(abs(col[k]) - 1) < 1e-12
        out.append(k)
    return out
ad, ai = axes(d["principal"]), axes(i["principal"])
assert ad == ai, (ad, ai)  # same axis order in DFPT and IPA: the principal comparison is axis by axis
assert sorted(ad) == [0, 1, 2]  # principal axes = a, b, c (the frame text says so)
nd = d["principal"]["n"]; ni = i["principal"]["n"]
pn = " / ".join(f"{n:.5f} ({lab[k]})" for n, k in zip(nd, ad))
short = {0: "x", 1: "y", 2: "z"}
order = "/".join(short[k] for k in ad)
# --- convergence and restart facts (E-field x/y on rit-hpc, z on s9; DDK x/y/z on rit-hpc)
def conv_ef(p):
    t = open(p).read()
    assert t.count("Calculation completed.") == 1
    m = re.findall(r"At SCF step\s+(\d+)\s+vres2\s+=\s+([0-9.E+-]+) < tolvrs=\s*([0-9.E+-]+) =>converged", t)
    assert len(m) == 1
    return int(m[0][0]), m[0][1], m[0][2]
def conv_ddk(p):
    t = open(p).read()
    assert t.count("Calculation completed.") == 1
    m = re.findall(r"At SCF step\s+(\d+)\s+max residual=\s+([0-9.E+-]+) < tolwfr=\s*([0-9.E+-]+) =>converged", t)
    assert len(m) == 1
    return int(m[0][0]), m[0][1], m[0][2]
vres = [conv_ef(f"{AB}/SA_SO4-dfpt_efield_{a}_sciss0/work/efield_{a}_sciss0.abo") for a in "xyz"]
assert len({v[2] for v in vres}) == 1
assert md5(f"{AB}/SA_SO4-dfpt_efield_z_sciss0/work/efield_z_sciss0.abo") == md5(f"{S9}/lane/05_abinit_dfpt_eps/efield_z_sciss0.abo")
ddk = {a: conv_ddk(f"{AB}/SA_SO4-dfpt_ddk_{a}/work/ddk_{a}.abo") for a in "xz"}
ddk["y"] = conv_ddk(f"{AB}/SA_SO4-dfpt_ddk_y/work/ddk_y_restart.abo")
assert len({v[2] for v in ddk.values()}) == 1
# DDK y: seg0 clean stop (abinit.exit) before convergence, then RESTART from its own 1WF
y0 = open(f"{AB}/SA_SO4-dfpt_ddk_y/work/ddk_y.abo").read()
assert 'Exit has been requested from file "abinit.exit"' in y0 and "=>converged" not in y0
y0_et = re.findall(r"^\s*-?ETOT\s+(\d+)\s+(\S+)\s+(\S+)\s+(\S+)", y0, flags=re.M)
y0_it, y0_res = int(y0_et[-1][0]), y0_et[-1][3]
yl1 = open(f"{AB}/SA_SO4-dfpt_ddk_y/queue/logs/step0.seg1.log").read()
assert re.search(r"\[abinit_restart\] dfpt_ddk_y: RESTART ddk_y_restart\.abi \(clean stop before convergence in ddk_y\.abo", yl1)
yr_in = open(f"{AB}/SA_SO4-dfpt_ddk_y/work/ddk_y_restart.abi").read()
assert re.search(r"^ird1wf 1", yr_in, flags=re.M)
st = {j: json.load(open(f"{AB}/SA_SO4-dfpt_{j}/queue/status.json")) for j in
      ("ddk_x", "ddk_y", "ddk_z", "efield_x_sciss0", "efield_y_sciss0")}
st["efield_z_sciss0 (s9)"] = json.load(open(f"{S9}/queue/status.json"))
rst = {j: s["restarts"] for j, s in st.items()}
assert rst == {"ddk_x": 0, "ddk_y": 1, "ddk_z": 0, "efield_x_sciss0": 0, "efield_y_sciss0": 0, "efield_z_sciss0 (s9)": 0}, rst
for j, s in st.items():  # one fresh START each (DDK y: START + one RESTART)
    ev = [h for h in s["history"] if h["event"] == "started"]
    assert [h["restart"] for h in ev] == ([False, True] if j == "ddk_y" else [False]), (j, ev)
for j in ("ddk_x", "ddk_z", "efield_x_sciss0", "efield_y_sciss0"):
    assert re.search(rf"\[abinit_restart\] dfpt_{j}: START {j}\.abi \(no \.abo yet\)",
                     open(f"{AB}/SA_SO4-dfpt_{j}/queue/logs/step0.seg0.log").read()), j
assert "[abinit_restart] dfpt_efield_z_sciss0: START efield_z_sciss0.abi (no .abo yet)" in open(f"{S9}/queue/logs/step0.seg0.log").read()
s9 = st["efield_z_sciss0 (s9)"]
assert s9["host"] == "snlo-s9" and s9["state"] == "done"
s9_h = sum(h["seconds"] for h in s9["history"] if h["event"] == "ended") / 3600
rz = json.load(open(f"{AB}/SA_SO4-dfpt_efield_z_sciss0/queue/status.json"))
rz_s = [h["seconds"] for h in rz["history"] if h["event"] == "ended"]
assert len(rz_s) == 1 and "dfpt_efield_z_sciss0: DONE " in open(f"{AB}/SA_SO4-dfpt_efield_z_sciss0/queue/logs/step0.seg0.log").read()
# s9 probe: its first ETOT line of x_sciss0 = rit-hpc's
pr = open(PROBE).read().split()
rx = next(l for l in open(f"{AB}/SA_SO4-dfpt_efield_x_sciss0/work/efield_x_sciss0.abo") if l.startswith("-ETOT  1 ")).split()
assert pr == rx, (pr, rx)
# s9's z leg read the same NSCF WFK and DDK x/y/z 1WF as rit-hpc's E-field lanes: tools/q2so4_xfer_s9.sh hashed each file on
# rit-hpc after its step had ended, relayed it via the Pi and checked the md5 on s9; s9's pre-delete inventory has the same md5
# in the z lane; rit-hpc's E-field x/y/z lanes link the same source files (LINKS.txt)
xl = open(XLOG).read().splitlines()
assert xl[-1] == "XFER_ALL_OK", xl[-1]
xm = re.match(r"(\S+) all 4 files on s9: nscf_halfo_WFK ([0-9a-f]{32}); ddk_xo_1WF541 ([0-9a-f]{32}); ddk_yo_1WF542 "
              r"([0-9a-f]{32}); ddk_zo_1WF543 ([0-9a-f]{32});\s*$", xl[-2])
x_all_t = xm.group(1)
XF = {"nscf_halfo_WFK": ("nscf_half", xm.group(2), "/data/runs/q2_SA_SO4/SA_SO4/05_abinit_dfpt_eps/nscf_halfo_WFK")}
XF.update({f"ddk_{a}o_1WF54{n}": (f"ddk_{a}", xm.group(3 + k), f"/data/runs/q2_SA_SO4/lanes/dfpt_ddk_{a}/SA_SO4/05_abinit_dfpt_eps/"
                                  f"ddk_{a}o_1WF54{n}") for k, (a, n) in enumerate(zip("xyz", "123"))})
pdel = dict(l.split()[::-1] for l in open(f"{os.path.dirname(INV)}/MD5SUMS"))
assert md5(INV) == pdel["./MD5_ALL.vm.tsv"]
ZL = "/data/runs/q2_SA_SO4/lanes/dfpt_efield_z_sciss0/SA_SO4/05_abinit_dfpt_eps/"
inv = dict(l.rstrip("\n").split("\t") for l in open(INV) if l.startswith(ZL))
lk = dict(l.split() for l in open(f"{REPO}/{PKG}/LINKS.txt") if len(l.split()) == 2 and not l.startswith("#"))
for name, (step, m5, src) in XF.items():
    mr = [re.match(r"(\S+) ", l).group(1) for l in xl if re.search(rf" {name}: md5 on rit-hpc [0-9a-f]{{32}}, ", l)]
    assert mr and all(f" {name}: md5 on rit-hpc {m5}, " in l for l in xl if f" {name}: md5 on rit-hpc " in l), name
    t_end = max(h["t"] for h in json.load(open(f"{AB}/SA_SO4-dfpt_{step}/queue/status.json"))["history"] if h["event"] == "ended")
    assert min(mr) > t_end, (name, mr, t_end)  # hashed after the step that writes it had ended (DDK y: after its restart)
    assert any(l.endswith(f" {name}: on s9 /data/runs/q2_SA_SO4/_xfer/{name}, md5 {m5} = rit-hpc") for l in xl), name
    assert any(f" {name}: hard-linked into {ZL[len('/data/runs/q2_SA_SO4/'):].rstrip('/')} " in l for l in xl), name
    assert inv[ZL + name] == m5, name
    assert all(lk[f"/data/runs/q2_SA_SO4/lanes/dfpt_efield_{a}_sciss0/SA_SO4/05_abinit_dfpt_eps/{name}"] == src for a in "xyz"), name
x_md5 = "/".join(XF[n][1][:8] for n in ("nscf_halfo_WFK", "ddk_xo_1WF541", "ddk_yo_1WF542", "ddk_zo_1WF543"))
# the inputs that ran = the staged package (STAGING_MD5SUMS); the keeper copies = their MD5SUMS; s9's z input = s9 inventory
stg = {}
for l in open(f"{REPO}/{PKG}/STAGING_MD5SUMS"):
    m_, p_ = l.split()
    if p_.startswith("./SA_SO4/05_abinit_dfpt_eps/"):
        stg[p_.rsplit("/", 1)[1]] = m_
ran = {"nscf_half.abi": f"{AB}/SA_SO4-dfpt_nscf_half/work"}
ran.update({f"ddk_{a}.abi": f"{AB}/SA_SO4-dfpt_ddk_{a}/work" for a in "xyz"})
ran.update({f"efield_{a}_sciss0.abi": f"{AB}/SA_SO4-dfpt_efield_{a}_sciss0/work" for a in "xyz"})
ran.update({f: f"{AB}/SA_SO4-dfpt_anaddb_sciss0/work" for f in ("mrgddb_sciss0.in", "anaddb_eps_sciss0.abi")})
for f, w in ran.items():
    kk = dict(l.split()[::-1] for l in open(f"{w}/MD5SUMS"))
    assert md5(f"{w}/{f}") == kk[f] == stg[f], (f, md5(f"{w}/{f}"), kk.get(f), stg.get(f))
assert inv[ZL + "efield_z_sciss0.abi"] == stg["efield_z_sciss0.abi"]
# DDK y's restart input = ddk_y.abi + the two restart lines (abinit_restart.py) + the title suffix
ya = open(f"{AB}/SA_SO4-dfpt_ddk_y/work/ddk_y.abi").read().splitlines()
yb = open(f"{AB}/SA_SO4-dfpt_ddk_y/work/ddk_y_restart.abi").read().splitlines()
yadd = [l for l in yb[1:] if re.match(r'^(ird1wf 1\b|indata_prefix "ddk_y_rs")', l)]
assert yb[0].startswith(ya[0] + " - RESTART") and len(yadd) == 2 and [l for l in yb[1:] if l not in yadd] == ya[1:]
# job edits on rit-hpc (scheduling only): each job.json that ran vs the committed package job and the kept pre-edit copies;
# the s9 job = the committed s9 package job, unedited
jdiff = lambda a, b: sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))
EDIT = {"pre_3lane_20261129": ["depends_on", "note"], "pre_timeout_20261130": ["timeout_h"]}
edited = {s: {} for s in EDIT}
JOBS = ("nscf_half", "eigcheck", "ddk_x", "ddk_y", "ddk_z", "link_ddk", "efield_x_sciss0", "efield_y_sciss0",
        "efield_z_sciss0", "mrgddb_sciss0", "anaddb_sciss0")
for j in JOBS:
    q = f"{AB}/SA_SO4-dfpt_{j}/queue"
    pres = [s for s in EDIT if os.path.exists(f"{q}/job.json.{s}")]
    assert {f for f in os.listdir(q) if f.startswith("job.json")} == {"job.json"} | {f"job.json.{s}" for s in pres}, j
    chain = ([json.load(open(f"{REPO}/{PKG}/jobs/SA_SO4-dfpt_{j}.json"))] + [json.load(open(f"{q}/job.json.{s}")) for s in pres]
             + [json.load(open(f"{q}/job.json"))])
    if pres:
        assert jdiff(chain[0], chain[1]) == [], j  # the first kept copy = the package job
    for k, s in enumerate(pres):
        assert jdiff(chain[1 + k], chain[2 + k]) == EDIT[s], (j, s, jdiff(chain[1 + k], chain[2 + k]))
        edited[s][j] = (chain[1 + k], chain[2 + k])
    if not pres:
        assert jdiff(chain[0], chain[-1]) == [], j
assert sorted(edited["pre_3lane_20261129"]) == ["ddk_x", "ddk_y", "ddk_z"], edited
assert sorted(edited["pre_timeout_20261130"]) == ["ddk_z", "efield_x_sciss0", "efield_y_sciss0", "efield_z_sciss0"], edited
for j, (o, n) in edited["pre_3lane_20261129"].items():
    assert n["depends_on"] == [x for x in o["depends_on"] if x != "SA_Cl-dfpt_efield_z_hse"] != o["depends_on"], j
    assert n["note"].startswith(o["note"]) and n["note"].endswith("job.json.pre_3lane_20261129 kept"), j
dshort = lambda L: ", ".join(x.replace("SA_SO4-dfpt_", "").replace("SA_Cl-dfpt_", "SA_Cl ") for x in L)
dep_o, dep_n = (dshort(edited["pre_3lane_20261129"]["ddk_x"][k]["depends_on"]) for k in (0, 1))
assert all(dshort(o["depends_on"]) == dep_o and dshort(n["depends_on"]) == dep_n for o, n in edited["pre_3lane_20261129"].values())
def dlab(s):  # 'pre_3lane_20261129' -> '29 Nov' (from the kept file's name)
    assert s[-8:-4] == "2026" and s[-4:-2] == "11", s
    return f"{int(s[-2:])} Nov"
tmo = {j: (o["timeout_h"], n["timeout_h"]) for j, (o, n) in edited["pre_timeout_20261130"].items()}
assert len({tmo[f"efield_{a}_sciss0"] for a in "xyz"}) == 1
t_ef, t_dz = tmo["efield_x_sciss0"], tmo["ddk_z"]
assert not [f for f in os.listdir(f"{S9}/queue") if f.startswith("job.json.")]
assert jdiff(json.load(open(f"{REPO}/{PKG}/s9/SA_SO4-dfpt_efield_z_sciss0.json")), json.load(open(f"{S9}/queue/job.json"))) == []
prog = open(f"{REPO}/PROGRESS.md").read()
assert re.search(r"^\| 2026-11-29 12:54 IST \| SA_Cl Q2 \+ SA_SO4 Q2 \(rit-hpc\) \| queue dependencies changed .*"
                 r"job\.json\.pre_3lane_20261129 kept", prog, flags=re.M)
assert re.search(r"^\| 2026-11-30 05:19 IST \| SA_SO4 Q2 \(rit-hpc\) \| timeout_h raised .*\.pre_timeout_20261130", prog, flags=re.M)
# merge check (exact) and E-E off-diagonal noise, ddb_merge_check.py of this folder
mc = subprocess.run(["python3", "-I", f"{REPO}/{HERE}/ddb_merge_check.py", "--sciss-from",
                     f"{AB}/SA_SO4-dfpt_efield_x_sciss0/work/efield_x_sciss0.abi", f"{REPO}/{R5}/eps_sciss0_DDB"]
                    + [f"{AB}/SA_SO4-dfpt_efield_{a}_sciss0/work/efield_{a}_sciss0o_DDB" for a in "xyz"],
                    capture_output=True, text=True, check=True).stdout
assert mc.rstrip().endswith("MERGE_CHECK PASS"), mc
noise = re.search(r"max \|element\| over lanes (\S+) \(reduced\); largest change of any eps_ij if another lane's value "
                  r"were kept (\S+)", mc).groups()
title = re.search(r"\| (SA_SO4 DFPT eps_inf, dfpt_sciss \S+ Ha) \|", mc).group(1)
mrg_in = open(f"{AB}/SA_SO4-dfpt_anaddb_sciss0/work/mrgddb_sciss0.in").read().split()
lanes_in = mrg_in[mrg_in.index("3") + 1:]
assert lanes_in == [f"efield_{a}_sciss0o_DDB" for a in "xyz"], lanes_in
links = open(f"{REPO}/{HERE}/rithpc_mrgddb_links_sciss0.txt").read()
assert all(re.search(rf"^/data/runs/q2_SA_SO4/SA_SO4/05_abinit_dfpt_eps/{l} -> /data/runs/q2_SA_SO4/lanes/dfpt_{l[:-5]}/SA_SO4/"
                     rf"05_abinit_dfpt_eps/{l}$", links, flags=re.M) for l in lanes_in), lanes_in
# parity (q2_parity.py on the read-only view, run_parity_sciss0.sh)
par = json.load(open(f"{REPO}/{R5}/q2_parity_sciss0.json"))
eig = par["eigcheck"]; assert eig["verdict"] == "PASS"
for s in ("dfpt_efield_x_sciss0", "dfpt_efield_y_sciss0", "dfpt_efield_z_sciss0"):
    assert par["steps"][s]["completed"] and par["steps"][s]["mpi_nproc"] == 20
peak = [par["memory"][f"dfpt_efield_{a}_sciss0"]["peak_rss_sum_GiB"] for a in "xyz"]
# binaries: rit-hpc and s9 job gates = msi's ABINIT env of record
msi = dict(l.split()[::-1] for l in open(f"{REPO}/{HERE}/binaries_md5_msi.txt") if not l.startswith("#"))
gate = lambda p: re.search(r"= ([0-9a-f]{32}) \]", json.load(open(p))["commands"][0]).group(1)
assert all(gate(f"{AB}/SA_SO4-dfpt_{j}/queue/job.json") == msi["abinit"]
           for j in ("nscf_half", "ddk_x", "ddk_y", "ddk_z", "efield_x_sciss0", "efield_y_sciss0", "efield_z_sciss0"))
assert gate(f"{S9}/queue/job.json") == msi["abinit"]
assert gate(f"{AB}/SA_SO4-dfpt_mrgddb_sciss0/queue/job.json") == msi["mrgddb"]
assert gate(f"{AB}/SA_SO4-dfpt_anaddb_sciss0/queue/job.json") == msi["anaddb"]
# settings, frame (from the config, which reads them from the run files)
abmd5 = re.search(r"ABINIT 10\.0\.3 ([0-9a-f]{8})", S["dfpt_settings"]).group(1)
assert abmd5 == msi["abinit"][:8]
nranks = re.search(r"DDK x/y/z on rit-hpc \((\d+) ranks\)", S["dfpt_settings"]).group(1)
assert int(nranks) == s9["layout"]["ranks"] == 20
kgrid = re.search(r"k (\S+) Gamma-centred half \(kptopt (\d+), (\d+) k\)", S["dfpt_settings"])
nb = re.search(r"nband nocc \((\d+)\)", S["dfpt_settings"]).group(1)
ecut = re.search(r"ecut (\S+) Ha", S["dfpt_settings"]).group(1)
frame = re.match(r"calculation frame (x\|\|a, y\|\|b, z\|\|c \(.*\))$", S["frame"]).group(1)
lot = (f"ABINIT 10.0.3 DFPT (PBE, local fields included) dfpt_sciss 0; k {kgrid.group(1)} Gamma-centred half (kptopt "
       f"{kgrid.group(2)}, {kgrid.group(3)} k); nband nocc ({nb}); ecut {ecut} Ha; calculation frame {frame}")
# summary.csv: the committed SA_SO4 rows state the same frame; the IPA PBE Delta n is the one in the IPA row's note
summ = list(csv.reader(open(f"{REPO}/results/summary.csv", newline="")))
hdr = summ[0]
row = lambda s_, q: [x for x in summ[1:] if x[0] == s_ and x[1] == q]
ri = row("SA_SO4", "Delta_n_static_IPA_v4_ar1083")
assert len(ri) == 1 and f"calculation frame {frame}" in ri[0][4]
assert f"PBE (scissor 1e-10 Ha guard, 0 of record): {i['principal']['delta_n']:.5f}" in ri[0][8]
nc = f"{REPO}/{R5}/anaddb_eps_sciss0_anaddb.nc"
mdsum = md5(f"{AB}/SA_SO4-dfpt_anaddb_sciss0/work/MD5SUMS")
s9pull = md5(f"{S9}/lane/MD5SUMS.pull")
src = (f"{R5}/anaddb_eps_sciss0_anaddb.nc (md5 {md5(nc)[:8]}; emacro_cart; rit-hpc:/data/runs/q2_SA_SO4/SA_SO4/05_abinit_dfpt_eps; "
       f"archive {AB}/SA_SO4-dfpt_anaddb_sciss0/work, MD5SUMS {mdsum[:8]}; E-field z leg computed on snlo-s9 at "
       f"s9:/data/runs/q2_SA_SO4/lanes/dfpt_efield_z_sciss0/SA_SO4/05_abinit_dfpt_eps, Pi copy {S9}, lane MD5SUMS.pull "
       f"{s9pull[:8]})")
# other salts' sciss0 LF change of Delta n, from their committed rows; their sciss0 IPA band sums from their configs
others = []
for sysn in ("SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl"):
    r = row(sysn, "Delta_n_static_DFPT_sciss0")
    assert len(r) == 1
    others.append(f"{sysn} {re.search(r'local fields change Delta n by ([-+0-9.]+ %)', r[0][8]).group(1)}")
mult = {}
for cf, sysn in (("results/stage5/dfpt_eps_lf_config_20261118.json", "SA_NO3"),
                 ("results/stage5/dfpt_eps_lf_config_20261118.json", "SA_ClO4"),
                 ("results/stage5/dfpt_eps_lf_config_SA_Cl_20261129.json", "SA_Cl")):
    k = next(x for x in json.load(open(f"{REPO}/{cf}"))["systems"][sysn]["cases"] if x["case"] == "sciss0")
    Jo = json.load(open(f"{REPO}/{k['ipa']}"))["results"][0]
    q = Jo["optic_parameters"]["nband_sum"] / Jo["system"]["nocc"]
    assert q == int(q)
    mult[sysn] = int(q)
assert mult["SA_NO3"] == mult["SA_ClO4"]
# IPA band residual: the PBE (guard) band scan 1368 -> 1824 at the same scissor as this IPA reference
_b0 = json.load(open(f"{REPO}/results/stage3/SA_SO4/msi_reruns_ar1083/optic_pbe_nbs1368_analysis.json"))["results"][0]
_b1 = json.load(open(f"{REPO}/{i['json']}"))["results"][0]
assert i["json"] == "results/stage3/SA_SO4/msi_reruns_ar1083/optic_pbe_analysis.json"
assert _b0["optic_parameters"]["scissor"] == _b1["optic_parameters"]["scissor"] == i["scissor_Ha"]
nb0, nb1 = _b0["optic_parameters"]["nband_sum"], _b1["optic_parameters"]["nband_sum"]
assert nb1 == i["nband_sum"]
L0, L1 = _b0["linear"]["at"]["lowest_omega"], _b1["linear"]["at"]["lowest_omega"]
_rel = [100 * (L1["re_eps"][k] - L0["re_eps"][k]) / L0["re_eps"][k] for k in ("xx", "yy", "zz")]
bres_eps = max(_rel, key=abs)
bres_dn = 100 * (L1["delta_n"] - L0["delta_n"]) / L0["delta_n"]
assert i["nband_sum"] % int(nb) == 0
runs = (f"machines: E-field x/y on rit-hpc (own hardware), E-field z on snlo-s9 (gcp-skdt-2, t2d-standard-32, "
        f"{s9_h:.2f} h), imported into rit-hpc's lane while rit-hpc's own z job was still queued (that job then found the "
        f"converged .abo and exited DONE in {rz_s[0]:.0f} s without computing); ABINIT 10.0.3 {abmd5} on both (job md5 "
        f"gates), {nranks} ranks; s9's x_sciss0 probe (nstep 1) printed rit-hpc's first E-field x ETOT line exactly "
        f"(2DEtotal {pr[2]} Ha, difference 0); s9's z leg read the same NSCF WFK and DDK x/y/z 1WF as rit-hpc's E-field lanes "
        f"(nscf_halfo_WFK/ddk_x/y/zo_1WF md5 {x_md5} on rit-hpc = Pi relay = s9, each hashed on rit-hpc after its step had "
        f"ended; tools/q2so4_xfer_s9.sh XFER_ALL_OK {x_all_t}, log {XLOG}; s9 inventory {INV}) and the same "
        f"efield_z_sciss0.abi ({stg['efield_z_sciss0.abi'][:8]}); every DDK and E-field step 'Calculation completed.' and converged (DDK x/y/z "
        f"{ddk['x'][0]}/{y0_it}+{ddk['y'][0]}/{ddk['z'][0]} iterations to tolwfr {float(ddk['x'][2]):.0e}; E-field x/y/z vres2 "
        f"{vres[0][1]}/{vres[1][1]}/{vres[2][1]} < tolvrs {vres[0][2]} in {vres[0][0]}/{vres[1][0]}/{vres[2][0]} iterations); "
        f"DDK y was stopped cleanly by abinit.exit after {y0_it} iterations (residual {y0_res}) and resumed from its own 1WF "
        f"(abinit_restart.py RESTART, ird1wf 1), converging in {ddk['y'][0]} more; DDK x/z and E-field x/y/z each ran once "
        f"from scratch in one segment (restarts 0); mrgddb merged {'/'.join(lanes_in)} (the lane files themselves, main-copy "
        f"symlinks checked read-only on rit-hpc; merged DDB = the three lane DDBs element by element; the E-E off-diagonal "
        f"noise elements present in more than one lane (<= {float(noise[0]):.1e}, reduced) take the last lane's value, effect "
        f"on eps <= {float(noise[1]):.1e}; title '{title}', = the E-field inputs' dfpt_sciss and the merged and lane DDB "
        f"headers exactly; {HERE}/ddb_merge_check.py); NSCF eigenvalues = s6's V4 IBZ NSCF to {eig['max_abs_delta_Ha']:.1e} Ha "
        f"(eigcheck PASS, {eig['matched']} k, tol {eig['tol_Ha']:g} Ha); E-field peak memory {'/'.join(f'{x:.1f}' for x in peak)} GiB "
        f"(q2_parity.py, {R5}/q2_parity_sciss0.json); inputs that ran = the staged package ({PKG}/STAGING_MD5SUMS: "
        f"nscf_half, DDK x/y/z, E-field x/y/z, mrgddb, anaddb; DDK y's restart input = ddk_y.abi + ird1wf 1 / indata_prefix); "
        f"job edits on rit-hpc, scheduling only (every other job field = the committed package jobs, {PKG}/jobs and s9/): "
        f"DDK x/y/z depends_on [{dep_o}] -> [{dep_n}] {dlab('pre_3lane_20261129')} (SA_Cl efield_y_hse as a 3rd E-field "
        f"lane; PROGRESS 2026-11-29 12:54 IST; job.json.pre_3lane_20261129 kept), timeout_h ddk_z {t_dz[0]:g} -> {t_dz[1]:g} h "
        f"and E-field x/y/z_sciss0 {t_ef[0]:g} -> {t_ef[1]:g} h {dlab('pre_timeout_20261130')} (PROGRESS 2026-11-30 05:19 IST; "
        f"job.json.pre_timeout_20261130 kept); SA_SO4 has no earlier DFPT run, so no DDK or E-field step has a step-by-step "
        f"reference run; the cross-machine checks are the s9 probe (E-field x, first SCF step) and the md5-equal inputs of the "
        f"z leg (abinit md5 on rit-hpc and s9 and rit-hpc's mrgddb/anaddb md5 = msi's ABINIT env of record, "
        f"{HERE}/binaries_md5_msi.txt)")
note1 = (f"diagonal (point group mmm; off-diagonals {off:.0e}); principal n {pn}; DDB-derived eps vs emacro_cart (15-digit "
         f"ncdump text) {d['ddb_check_max_abs_diff']:.1e}; {runs}")
note2 = (f"static birefringence with local fields (n_max - n_min = n_{short[ad[2]]} - n_{short[ad[0]]}; principal n {pn}); "
         f"DDB-derived eps vs emacro_cart (15-digit ncdump text) {d['ddb_check_max_abs_diff']:.1e}; IPA optic at the lowest "
         f"frequency ({i['E_eV']:.5f} eV), scissor {i['scissor_Ha']:g} Ha guard (0 of record; owner's NaN rule 26 Nov, "
         f"validation/v4/SA_SO4/GUARD_20261126.md; effect measured on SA_Cl <= 1.3e-8): Delta n {i['principal']['delta_n']:.5f} "
         f"(n {' '.join(f'{x:.5f}' for x in ni)} (ABINIT 10.8.3 optic PBE, nband_sum {i['nband_sum']} = "
         f"{i['nband_sum'] // int(nb)} x nocc; {i['json']}, md5 {i['json_md5'][:8]}; = the PBE value in the note of row "
         f"Delta_n_static_IPA_v4_ar1083)); IPA band residual (the DFPT step needs no empty bands): in the PBE (guard) band scan "
         f"static Re eps changes by {bres_eps:+.2f} % (max over xx/yy/zz) and Delta n by {bres_dn:+.2f} % from {nb0} to {nb1} "
         f"bands (results/stage3/SA_SO4/msi_reruns_ar1083/optic_pbe_nbs1368_analysis.json vs optic_pbe_analysis.json); the "
         f"sciss0 IPA references of SA_NO3 and SA_ClO4 use {mult['SA_NO3']} x nocc, SA_Cl's {mult['SA_Cl']} x nocc; local "
         f"fields change Delta n by {lf['delta_n']:+.1f} % (principal eps {'/'.join(f'{x:+.1f}' for x in lf['principal_eps'])} % "
         f"({order}); principal n {'/'.join(f'{x:+.2f}' for x in lf['principal_n'])} %; mean eps {lf['mean_eps']:+.2f} %); "
         f"other salts at sciss0: {', '.join(others)}; scripts/dfpt_eps_lf.py, config {cfg_path} (SA_ClO4 control reproduced "
         f"{'/'.join(ctl_dn)}); {R5}/eps_inf_lf_vs_ipa.json; machines rit-hpc (NSCF, DDK, E-field x/y, mrgddb, anaddb) and "
         f"snlo-s9 (E-field z), ABINIT 10.0.3 {abmd5}, {nranks} ranks")
# git_commit = HEAD, which must hold every cited or compared repository file as it is now (--test: report only)
head = git("rev-parse", "--short", "HEAD").strip()
cited = [f"{R5}/{f}" for f in ("anaddb_eps_sciss0_anaddb.nc", "anaddb_eps_sciss0.abo", "anaddb_eps_sciss0.abi",
                               "eps_sciss0_DDB", "emacro_cart.txt", "eps_inf_lf_vs_ipa.json", "eps_inf_lf_vs_ipa.txt",
                               "q2_parity_sciss0.json", "control_SA_ClO4/eps_inf_lf_vs_ipa.json")]
cited += [cfg_path, "scripts/dfpt_eps_lf.py", i["json"], "results/stage3/SA_SO4/msi_reruns_ar1083/optic_pbe_nbs1368_analysis.json",
          f"{HERE}/ddb_merge_check.py", f"{HERE}/binaries_md5_msi.txt", f"{HERE}/rithpc_mrgddb_links_sciss0.txt",
          f"{HERE}/make_rows_SA_SO4_sciss0.py", "validation/v4/SA_SO4/GUARD_20261126.md"]
cited += [f"{PKG}/STAGING_MD5SUMS", f"{PKG}/LINKS.txt", "tools/q2so4_xfer_s9.sh", f"{PKG}/s9/SA_SO4-dfpt_efield_z_sciss0.json"]
cited += [f"{PKG}/jobs/SA_SO4-dfpt_{j}.json" for j in JOBS]
assert len(set(cited)) == len(cited)
missing = []
for p in cited:
    blob = subprocess.run(["git", "-C", REPO, "show", f"HEAD:{p}"], capture_output=True).stdout
    if hashlib.md5(blob).hexdigest() != md5(f"{REPO}/{p}"):
        missing.append(p)
if missing and not TEST:
    sys.exit(f"STOP: HEAD {head} does not hold {len(missing)} cited file(s) as they are now (commit them first; --test OUT.csv "
             f"for a trial): " + ", ".join(missing))
rows = [
    ["SA_SO4", "eps_inf_DFPT_xx_yy_zz_sciss0", f"{e['xx']:.5f}/{e['yy']:.5f}/{e['zz']:.5f}", "-", lot, src,
     "2026-12-01", head, note1],
    ["SA_SO4", "Delta_n_static_DFPT_sciss0", f"{d['principal']['delta_n']:.5f}", "-", lot, src, "2026-12-01", head, note2],
]
buf = io.StringIO(); w = csv.writer(buf, lineterminator="\r\n")
w.writerow(hdr)
for r in rows:
    assert len(r) == len(hdr)
    w.writerow(r)
open(OUT, "w", newline="").write(buf.getvalue())
print(f"wrote {OUT} (git_commit {head}; "
      + ("TEST, placeholder git_commit, never append this file; " if TEST else "")
      + (f"HEAD does not hold {len(missing)} of {len(cited)} cited files yet: {', '.join(missing)}"
         if missing else f"HEAD holds all {len(cited)} cited files") + ")")
for r in rows:
    print("\n".join(f"  {h}: {v}" for h, v in zip(hdr, r))); print()
