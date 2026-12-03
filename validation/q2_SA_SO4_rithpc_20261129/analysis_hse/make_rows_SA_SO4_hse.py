"""Candidate summary.csv rows for SA_SO4 stage-5 DFPT eps_inf, case hse (NC HSE scissor), from the dfpt_eps_lf.py output
and the run files. Modelled on ../../q2_SA_Cl_rithpc_20261126/analysis_hse/make_rows_SA_Cl_hse.py (same two quantities,
units, value formats and note structure as SA_Cl's hse rows) with the checks of ../analysis_sciss0/make_rows_SA_SO4_sciss0.py
(merge check run here, binaries = msi's env of record, the imported z leg's inputs and its transfer, the inputs that ran =
the staged package and the keeper MD5SUMS, job edits against the committed package jobs and the kept .pre_* copies,
convergence and restart lines, HEAD check). Every number is read from a file.

usage (Pi, repository root):
  python3 -I validation/q2_SA_SO4_rithpc_20261129/analysis_hse/make_rows_SA_SO4_hse.py [--test OUT.csv]
Default: writes results/stage5/SA_SO4/candidate_rows_hse.csv with git_commit = HEAD, and stops (writing nothing) unless HEAD
holds every cited or compared repository file unchanged: run it after the commit that holds them.
--test OUT.csv: a trial run before that commit; writes OUT.csv (never the candidate path) and lists the cited files HEAD
does not hold yet. Its git_commit is only a placeholder (HEAD at the trial), so OUT.csv is never appended."""
import csv, glob, hashlib, io, json, os, re, subprocess, sys
REPO = "/root/workspace/R012_sulfa-nlo"
AB = "/root/sulfa-nlo-archive/rit-hpc/autobackup"
S10 = "/root/sulfa-nlo-archive/skdt3/s10/results/q2_z_hse"
S10INV = "/root/sulfa-nlo-archive/skdt3/s10/predelete_20261201"
INV = f"{S10INV}/MD5_ALL.vm.tsv"
PROBE = f"{S10INV}/small/runs/q2_SA_SO4/_probe/SA_SO4/05_abinit_dfpt_eps/probe_etot1.txt"
XLOG9 = "/root/sulfa-nlo-archive/logs/q2so4_xfer_s9.log"
XLOG10 = "/root/sulfa-nlo-archive/logs/q2so4_xfer_s10.log"
PULL = "/root/sulfa-nlo-archive/rit-hpc/runs/q2_SA_SO4"   # formal pull (pull_q2_rithpc.sh, PULL_Q2_OK); required
PKG = "validation/q2_SA_SO4_rithpc_20261129"
HERE = f"{PKG}/analysis_hse"
H0 = f"{PKG}/analysis_sciss0"
R5 = "results/stage5/SA_SO4"
CAND = f"{REPO}/{R5}/candidate_rows_hse.csv"
TEST = "--test" in sys.argv
OUT = os.path.abspath(sys.argv[sys.argv.index("--test") + 1]) if TEST else CAND
assert not (TEST and OUT == CAND), "--test must not write the candidate path"
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
ff = lambda s: float(s.replace("D", "E").replace("d", "e"))
git = lambda *a: subprocess.run(["git", "-C", REPO, *a], capture_output=True, text=True, check=True).stdout
kmd = lambda w: dict(l.split()[::-1] for l in open(f"{w}/MD5SUMS"))
D = json.load(open(f"{REPO}/{R5}/eps_inf_lf_vs_ipa.json"))
cfg_path = D["config"]
cfg = json.load(open(f"{REPO}/{cfg_path}"))
S = cfg["systems"]["SA_SO4"]
assert [x["case"] for x in D["cases"]] == ["sciss0", "hse"] == [x["case"] for x in S["cases"]]
byc = {x["case"]: x for x in D["cases"]}; cc = {x["case"]: x for x in S["cases"]}
c = byc["hse"]
assert c["scissor_Ha"] == cc["hse"]["expect_sciss_Ha"] and c["ipa"]["scissor_Ha"] == cc["hse"]["ipa_sciss_Ha"]
d, i, lf = c["dfpt"], c["ipa"], c["lf_change_pct"]
assert md5(f"{REPO}/{d['anaddb_nc']}") == d["anaddb_nc_md5"] and md5(f"{REPO}/{d['emacro_file']}") == d["emacro_md5"]
assert md5(f"{REPO}/{d['ddb']}") == d["ddb_md5"] and md5(f"{REPO}/{i['json']}") == i["json_md5"]
assert d["anaddb_nc"] == f"{R5}/anaddb_eps_hse_anaddb.nc" and d["ddb"] == f"{R5}/eps_hse_DDB" and d["section"] == "hse"
# the four keeper files = the copies here
k_an = kmd(f"{AB}/SA_SO4-dfpt_anaddb_hse/work")
for f in ("anaddb_eps_hse.abi", "anaddb_eps_hse.abo", "anaddb_eps_hse_anaddb.nc", "eps_hse_DDB"):
    assert md5(f"{REPO}/{R5}/{f}") == k_an[f], f
# sciss0 in this run = the committed rows (numbers unchanged by adding hse)
summ = list(csv.reader(open(f"{REPO}/results/summary.csv", newline="")))
hdr = summ[0]
row = lambda s_, q: [x for x in summ[1:] if x[0] == s_ and x[1] == q]
s0 = byc["sciss0"]["dfpt"]
r0 = row("SA_SO4", "Delta_n_static_DFPT_sciss0"); r0e = row("SA_SO4", "eps_inf_DFPT_xx_yy_zz_sciss0")
assert len(r0) == len(r0e) == 1
assert r0[0][2] == f"{s0['principal']['delta_n']:.5f}"
assert r0e[0][2] == "/".join(f"{s0['eps_cart'][k]:.5f}" for k in ("xx", "yy", "zz"))
lf0 = byc["sciss0"]["lf_change_pct"]["delta_n"]
assert f"local fields change Delta n by {lf0:+.1f} %" in r0[0][8]
dn0 = s0["principal"]["delta_n"]
ctl = json.load(open(f"{REPO}/{R5}/control_SA_ClO4_20261202/eps_inf_lf_vs_ipa.json"))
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
# --- convergence and restart facts: E-field x/y hse on rit-hpc, z hse on s10; the DDKs shared with sciss0
def conv(p, kind):
    t = open(p).read()
    assert t.count("Calculation completed.") == 1, p
    pat = (r"At SCF step\s+(\d+)\s+vres2\s+=\s+([0-9.E+-]+) < tolvrs=\s*([0-9.E+-]+) =>converged" if kind == "ef" else
           r"At SCF step\s+(\d+)\s+max residual=\s+([0-9.E+-]+) < tolwfr=\s*([0-9.E+-]+) =>converged")
    m = re.findall(pat, t)
    assert len(m) == 1, p
    return int(m[0][0]), m[0][1], m[0][2]
ZABO = f"{AB}/SA_SO4-dfpt_efield_z_hse/work/efield_z_hse.abo"
vres = [conv(f"{AB}/SA_SO4-dfpt_efield_{a}_hse/work/efield_{a}_hse.abo", "ef") for a in "xyz"]
assert len({v[2] for v in vres}) == 1
assert md5(ZABO) == md5(f"{S10}/lane/05_abinit_dfpt_eps/efield_z_hse.abo")
ddk = {a: conv(f"{AB}/SA_SO4-dfpt_ddk_{a}/work/ddk_{a}.abo", "ddk") for a in "xz"}
ddk["y"] = conv(f"{AB}/SA_SO4-dfpt_ddk_y/work/ddk_y_restart.abo", "ddk")
assert len({v[2] for v in ddk.values()}) == 1
y0 = open(f"{AB}/SA_SO4-dfpt_ddk_y/work/ddk_y.abo").read()
assert 'Exit has been requested from file "abinit.exit"' in y0 and "=>converged" not in y0
y0_it = int(re.findall(r"^\s*-?ETOT\s+(\d+)\s", y0, flags=re.M)[-1])
st = {j: json.load(open(f"{AB}/SA_SO4-dfpt_{j}/queue/status.json")) for j in ("efield_x_hse", "efield_y_hse")}
st["efield_z_hse (s10)"] = json.load(open(f"{S10}/queue/status.json"))
rst = {j: s["restarts"] for j, s in st.items()}
assert set(rst.values()) == {0}, rst
for j, s in st.items():  # one fresh START each, one segment, ended rc 0 without a stop reason
    ev = [h for h in s["history"] if h["event"] == "started"]
    en = [h for h in s["history"] if h["event"] == "ended"]
    assert [h["restart"] for h in ev] == [False] and [(h["rc"], h["stop_reason"]) for h in en] == [(0, None)], (j, ev, en)
for a in "xy":
    assert re.search(rf"\[abinit_restart\] dfpt_efield_{a}_hse: START efield_{a}_hse\.abi \(no \.abo yet\)",
                     open(f"{AB}/SA_SO4-dfpt_efield_{a}_hse/queue/logs/step0.seg0.log").read()), a
    assert not [h for h in st[f"efield_{a}_hse"]["history"] if h["event"] == "adopted"], a
assert "[abinit_restart] dfpt_efield_z_hse: START efield_z_hse.abi (no .abo yet)" in open(f"{S10}/queue/logs/step0.seg0.log").read()
s10 = st["efield_z_hse (s10)"]
assert s10["host"] == "snlo-s10" and s10["state"] == "done"
s10_h = sum(h["seconds"] for h in s10["history"] if h["event"] == "ended") / 3600
# s10's runner service was restarted once during the leg and adopted the running job (the same pid; abinit not restarted)
s10_start = [h for h in s10["history"] if h["event"] == "started"][0]
s10_ad = [h for h in s10["history"] if h["event"] == "adopted"]
assert len(s10_ad) == 1 and s10_ad[0]["pid"] == s10_start["pid"], s10_ad
assert md5(f"{S10INV}/boot_side/runner_journal.txt") == dict(
    l.split()[::-1] for l in open(f"{S10INV}/boot_side/MD5SUMS.vm"))["runner_journal.txt"]
rj = open(f"{S10INV}/boot_side/runner_journal.txt").read()
assert re.search(rf"{s10_ad[0]['t']} stopping the runner; running jobs keep running and are adopted on restart", rj)
assert re.search(rf"Unit process {s10_start['pid']} \(bash\) remains running after unit stopped", rj)
rit_h = {a: sum(h["seconds"] for h in st[f"efield_{a}_hse"]["history"] if h["event"] == "ended") / 3600 for a in "xy"}
rz = json.load(open(f"{AB}/SA_SO4-dfpt_efield_z_hse/queue/status.json"))
rz_s = [h["seconds"] for h in rz["history"] if h["event"] == "ended"]
rzlog = open(f"{AB}/SA_SO4-dfpt_efield_z_hse/queue/logs/step0.seg0.log").read()
assert len(rz_s) == 1 and rz["state"] == "done" and "[abinit_restart] dfpt_efield_z_hse: DONE " in rzlog
assert "dfpt_efield_z_hse: done already" in rzlog
# the imported z lane files = the s10 pull (machine-tagged log and memlog)
kz = kmd(f"{AB}/SA_SO4-dfpt_efield_z_hse/work")
s10l = dict(l.split()[::-1] for l in open(f"{S10}/lane/MD5SUMS.pull"))
for kf, sf in (("efield_z_hse.abo", "efield_z_hse.abo"), ("efield_z_hseo_DDB", "efield_z_hseo_DDB"),
               ("efield_z_hseo_OUT.nc", "efield_z_hseo_OUT.nc"), ("dfpt_efield_z_hse.s10.seg0.log", "dfpt_efield_z_hse.seg0.log"),
               ("mem_dfpt_efield_z_hse.s10.seg0.txt", "mem_dfpt_efield_z_hse.seg0.txt")):
    assert kz[kf] == s10l[f"05_abinit_dfpt_eps/{sf}"] == md5(f"{S10}/lane/05_abinit_dfpt_eps/{sf}"), kf
# s10 probe: its first ETOT line of x_sciss0 = rit-hpc's
pr = open(PROBE).read().split()
assert md5(PROBE) == dict(l.rstrip("\n").split("\t") for l in open(INV) if "/_probe/" in l)[
    "/data/runs/q2_SA_SO4/_probe/SA_SO4/05_abinit_dfpt_eps/probe_etot1.txt"]
rx = next(l for l in open(f"{AB}/SA_SO4-dfpt_efield_x_sciss0/work/efield_x_sciss0.abo") if l.startswith("-ETOT  1 ")).split()
assert pr == rx, (pr, rx)
# s10's z leg read the same NSCF WFK and DDK x/y/z 1WF as rit-hpc's E-field lanes. tools/q2so4_xfer_s10.sh took rit-hpc's md5
# from the s9 relay's cache while size + mtime on rit-hpc still matched; the s9 relay had hashed each file on rit-hpc after its
# step had ended; the md5 on s10 equalled it; s10's pre-delete inventory has the same md5 in the z_hse lane; the s10 checker's
# stat of the originals on rit-hpc (1 Dec) shows the same size and mtime; rit-hpc's E-field x/y/z hse lanes link the same files
x10 = open(XLOG10).read().splitlines(); x9 = open(XLOG9).read().splitlines()
assert x10[-1].startswith("XFER10_ALL_OK ") and x9[-1] == "XFER_ALL_OK", (x10[-1], x9[-1])
x10_end = x10[-1].split()[1]
xm = re.match(r"(\S+) all 4 files on s10: nscf_halfo_WFK ([0-9a-f]{32}); ddk_xo_1WF541 ([0-9a-f]{32}); ddk_yo_1WF542 "
              r"([0-9a-f]{32}); ddk_zo_1WF543 ([0-9a-f]{32});\s*$", next(l for l in x10 if " all 4 files on s10: " in l))
XF = {"nscf_halfo_WFK": ("nscf_half", xm.group(2), "/data/runs/q2_SA_SO4/SA_SO4/05_abinit_dfpt_eps/nscf_halfo_WFK")}
XF.update({f"ddk_{a}o_1WF54{n}": (f"ddk_{a}", xm.group(3 + k), f"/data/runs/q2_SA_SO4/lanes/dfpt_ddk_{a}/SA_SO4/05_abinit_dfpt_eps/"
                                  f"ddk_{a}o_1WF54{n}") for k, (a, n) in enumerate(zip("xyz", "123"))})
pdel = dict(l.split()[::-1] for l in open(f"{S10INV}/MD5SUMS"))
assert md5(INV) == pdel["./MD5_ALL.vm.tsv"] and md5(f"{S10INV}/rit_hpc_stat.tsv") == pdel["./rit_hpc_stat.tsv"]
ZL = "/data/runs/q2_SA_SO4/lanes/dfpt_efield_z_hse/SA_SO4/05_abinit_dfpt_eps/"
inv = dict(l.rstrip("\n").split("\t") for l in open(INV) if l.startswith(ZL))
rstat = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(f"{S10INV}/rit_hpc_stat.tsv")}
lk = dict(l.split() for l in open(f"{REPO}/{PKG}/LINKS.txt") if len(l.split()) == 2 and not l.startswith("#"))
for name, (step, m5, src) in XF.items():
    m10 = [re.match(rf"\S+ {name}: md5 ([0-9a-f]{{32}}), (\d+) B, mtime (\d+) \(s9 state \.rit = \.done\)$", l) for l in x10]
    m10 = [m.groups() for m in m10 if m]
    assert m10 and {g[0] for g in m10} == {m5} and len({g[1:] for g in m10}) == 1, (name, m10)
    size, mtime = m10[0][1:]
    assert rstat[name][1:4] == [size, mtime, "1"] and rstat[name][4] == src, (name, rstat[name])
    mr = [re.match(r"(\S+) ", l).group(1) for l in x9 if f" {name}: md5 on rit-hpc " in l]
    assert mr and all(f" {name}: md5 on rit-hpc {m5}, {size} B" in l for l in x9 if f" {name}: md5 on rit-hpc " in l), name
    t_end = max(h["t"] for h in json.load(open(f"{AB}/SA_SO4-dfpt_{step}/queue/status.json"))["history"] if h["event"] == "ended")
    assert min(mr) > t_end, (name, mr, t_end)  # hashed after the step that writes it had ended (DDK y: after its restart)
    assert any(l.endswith(f" {name}: on s10 /data/runs/q2_SA_SO4/_xfer/{name}, md5 {m5} = rit-hpc") for l in x10), name
    assert any(f" {name}: DONE (md5 {m5}, {size} B) hard-linked into lanes/dfpt_efield_z_hse/SA_SO4/05_abinit_dfpt_eps " in l
               for l in x10), name
    assert inv[ZL + name] == m5, name
    assert all(lk[f"/data/runs/q2_SA_SO4/lanes/dfpt_efield_{a}_hse/SA_SO4/05_abinit_dfpt_eps/{name}"] == src for a in "xyz"), name
x_md5 = "/".join(XF[n][1][:8] for n in ("nscf_halfo_WFK", "ddk_xo_1WF541", "ddk_yo_1WF542", "ddk_zo_1WF543"))
# the inputs that ran = the staged package (STAGING_MD5SUMS) = the NC-scissor fill of record (set_dfpt_sciss md5_after);
# the keeper copies = their MD5SUMS; s10's z input = s10 inventory = the s10 staging list
stg = {}
for l in open(f"{REPO}/{PKG}/STAGING_MD5SUMS"):
    m_, p_ = l.split()
    if p_.startswith("./SA_SO4/05_abinit_dfpt_eps/"):
        stg[p_.rsplit("/", 1)[1]] = m_
setj = json.load(open(f"{REPO}/{PKG}/set_dfpt_sciss_SA_SO4.json"))
after = {x["file"]: x["md5_after"] for x in setj["files"]}
ran = {f"efield_{a}_hse.abi": f"{AB}/SA_SO4-dfpt_efield_{a}_hse/work" for a in "xyz"}
ran.update({f: f"{AB}/SA_SO4-dfpt_anaddb_hse/work" for f in ("mrgddb_hse.in", "anaddb_eps_hse.abi")})
for f, w in ran.items():
    assert md5(f"{w}/{f}") == kmd(w)[f] == stg[f], (f, md5(f"{w}/{f}"), kmd(w).get(f), stg.get(f))
    if f in after:
        assert stg[f] == after[f], f
s10stg = dict(l.split()[::-1] for l in open(f"{REPO}/{PKG}/s10/STAGING_S10_MD5SUMS"))
assert inv[ZL + "efield_z_hse.abi"] == stg["efield_z_hse.abi"] == s10stg["./lanes/dfpt_efield_z_hse/SA_SO4/05_abinit_dfpt_eps/efield_z_hse.abi"]
# job edits on rit-hpc (scheduling only): each job.json that ran vs the committed package job and the kept pre-edit copies;
# the s10 job = the committed s10 package job, unedited
jdiff = lambda a, b: sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))
EDIT = {"pre_3lane_20261129": ["depends_on", "note"], "pre_timeout_20261130": ["timeout_h"]}
edited = {s: {} for s in EDIT}
JOBS = ("nscf_half", "eigcheck", "ddk_x", "ddk_y", "ddk_z", "link_ddk", "efield_x_hse", "efield_y_hse", "efield_z_hse",
        "mrgddb_hse", "anaddb_hse")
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
assert sorted(edited["pre_timeout_20261130"]) == ["ddk_z", "efield_x_hse", "efield_y_hse", "efield_z_hse"], edited
tmo = {j: (o["timeout_h"], n["timeout_h"]) for j, (o, n) in edited["pre_timeout_20261130"].items()}
assert len({tmo[f"efield_{a}_hse"] for a in "xyz"}) == 1
t_ef = tmo["efield_x_hse"]
assert not [f for f in os.listdir(f"{S10}/queue") if f.startswith("job.json.")]
assert jdiff(json.load(open(f"{REPO}/{PKG}/s10/SA_SO4-dfpt_efield_z_hse.json")), json.load(open(f"{S10}/queue/job.json"))) == []
prog = open(f"{REPO}/PROGRESS.md").read()
assert re.search(r"^\| 2026-11-29 12:54 IST \| SA_Cl Q2 \+ SA_SO4 Q2 \(rit-hpc\) \| queue dependencies changed .*"
                 r"job\.json\.pre_3lane_20261129 kept", prog, flags=re.M)
assert re.search(r"^\| 2026-11-30 05:19 IST \| SA_SO4 Q2 \(rit-hpc\) \| timeout_h raised .*6 E-fields 40 → 60 h.*"
                 r"\.pre_timeout_20261130", prog, flags=re.M)
assert re.search(r"^\| 2026-12-01 18:55 IST \| SA_SO4 Q2 \(s10, rit-hpc\) \| leg z_hse DONE on s10 .*Imported into rit-hpc's "
                 r"lane while its z_hse was `queued`.*snlo-s10 t2d-standard-32, ABINIT 10\.0\.3 be6b0e90, 20 ranks", prog, flags=re.M)
# merge check (exact) and E-E off-diagonal noise: ../analysis_sciss0/ddb_merge_check.py, unchanged
mc = subprocess.run(["python3", "-I", f"{REPO}/{H0}/ddb_merge_check.py", "--sciss-from",
                     f"{AB}/SA_SO4-dfpt_efield_x_hse/work/efield_x_hse.abi", f"{REPO}/{R5}/eps_hse_DDB"]
                    + [f"{AB}/SA_SO4-dfpt_efield_{a}_hse/work/efield_{a}_hseo_DDB" for a in "xyz"],
                    capture_output=True, text=True, check=True).stdout
assert mc.rstrip().endswith("MERGE_CHECK PASS"), mc
noise = re.search(r"max \|element\| over lanes (\S+) \(reduced\); largest change of any eps_ij if another lane's value "
                  r"were kept (\S+)", mc).groups()
title = re.search(r"\| (SA_SO4 DFPT eps_inf, dfpt_sciss \S+ Ha) \|", mc).group(1)
mrg_in = open(f"{AB}/SA_SO4-dfpt_anaddb_hse/work/mrgddb_hse.in").read().split()
lanes_in = mrg_in[mrg_in.index("3") + 1:]
assert lanes_in == [f"efield_{a}_hseo_DDB" for a in "xyz"], lanes_in
links = open(f"{REPO}/{HERE}/rithpc_mrgddb_links_hse.txt").read()
assert all(re.search(rf"^/data/runs/q2_SA_SO4/SA_SO4/05_abinit_dfpt_eps/{l} -> /data/runs/q2_SA_SO4/lanes/dfpt_{l[:-5]}/SA_SO4/"
                     rf"05_abinit_dfpt_eps/{l}$", links, flags=re.M) for l in lanes_in), lanes_in
for a in "xyz":  # the lane DDB md5 on rit-hpc = the keeper copy
    assert re.search(rf"^{kmd(f'{AB}/SA_SO4-dfpt_efield_{a}_hse/work')[f'efield_{a}_hseo_DDB']}  /data/runs/q2_SA_SO4/lanes/"
                     rf"dfpt_efield_{a}_hse/SA_SO4/05_abinit_dfpt_eps/efield_{a}_hseo_DDB$", links, flags=re.M), a
for f in ("eps_hse_DDB", "anaddb_eps_hse_anaddb.nc", "anaddb_eps_hse.abo"):
    assert re.search(rf"^{k_an[f]}  /data/runs/q2_SA_SO4/SA_SO4/05_abinit_dfpt_eps/{f}$", links, flags=re.M), f
# parity (q2_parity.py on the read-only view, run_parity_hse.sh)
par = json.load(open(f"{REPO}/{R5}/q2_parity_hse.json"))
eig = par["eigcheck"]; assert eig["verdict"] == "PASS"
for s in ("dfpt_efield_x_hse", "dfpt_efield_y_hse", "dfpt_efield_z_hse"):
    assert par["steps"][s]["completed"] and par["steps"][s]["mpi_nproc"] == 20
    assert par["steps"][s]["iterations"] == vres["xyz".index(s[12])][0]
peak = [par["memory"][f"dfpt_efield_{a}_hse"]["peak_rss_sum_GiB"] for a in "xyz"]
# z leg on s10: peak swap in use from its own memlog (s10 pull, covered by MD5SUMS.pull); rit-hpc has no swap
_ml = [l.split() for l in open(f"{S10}/lane/05_abinit_dfpt_eps/mem_dfpt_efield_z_hse.seg0.txt") if not l.startswith("#")]
swap_z = max((int(r[5]) - int(r[6])) / 1048576 for r in _ml if int(r[5]) > 0)
# binaries: rit-hpc and s10 job gates = msi's ABINIT env of record
msi = dict(l.split()[::-1] for l in open(f"{REPO}/{HERE}/binaries_md5_msi.txt") if not l.startswith("#"))
gate = lambda p: re.search(r"= ([0-9a-f]{32}) \]", json.load(open(p))["commands"][0]).group(1)
assert all(gate(f"{AB}/SA_SO4-dfpt_{j}/queue/job.json") == msi["abinit"]
           for j in ("nscf_half", "ddk_x", "ddk_y", "ddk_z", "efield_x_hse", "efield_y_hse", "efield_z_hse"))
assert gate(f"{S10}/queue/job.json") == msi["abinit"]
assert gate(f"{AB}/SA_SO4-dfpt_mrgddb_hse/queue/job.json") == msi["mrgddb"]
assert gate(f"{AB}/SA_SO4-dfpt_anaddb_hse/queue/job.json") == msi["anaddb"]
# settings, frame (from the config, which reads them from the run files); the NC scissor of record
abmd5 = re.search(r"ABINIT 10\.0\.3 ([0-9a-f]{8})", S["dfpt_settings"]).group(1)
assert abmd5 == msi["abinit"][:8]
nranks = re.search(r"DDK x/y/z on rit-hpc \((\d+) ranks\)", S["dfpt_settings"]).group(1)
assert int(nranks) == s10["layout"]["ranks"] == 20
kgrid = re.search(r"k (\S+) Gamma-centred half \(kptopt (\d+), (\d+) k\)", S["dfpt_settings"])
nb = re.search(r"nband nocc \((\d+)\)", S["dfpt_settings"]).group(1)
ecut = re.search(r"ecut (\S+) Ha", S["dfpt_settings"]).group(1)
frame = re.match(r"calculation frame (x\|\|a, y\|\|b, z\|\|c \(.*\))$", S["frame"]).group(1)
NCS = "results/stage2/SA_SO4/scissor_nc.json"
NC = json.load(open(f"{REPO}/{NCS}"))
assert c["scissor_Ha"] == NC["scissor_Ha"] == i["scissor_Ha"]
assert ff(setj["new_Ha"]) == c["scissor_Ha"] and f"dfpt_sciss {setj['new_Ha']} Ha" in title
lot = (f"ABINIT 10.0.3 DFPT (PBE, local fields included) dfpt_sciss {c['scissor_Ha']:g} Ha (NC HSE scissor "
       f"{NC['scissor_eV']:.4f} eV, {NCS}); k {kgrid.group(1)} Gamma-centred half (kptopt {kgrid.group(2)}, {kgrid.group(3)} k); "
       f"nband nocc ({nb}); ecut {ecut} Ha; calculation frame {frame}")
assert lot.split("; k ", 1)[1] == r0[0][4].split("; k ", 1)[1]  # k, bands, ecut and frame = the committed sciss0 rows
ri = row("SA_SO4", "Delta_n_static_IPA_v4_ar1083")
assert len(ri) == 1 and ri[0][2] == f"{i['principal']['delta_n']:.5f}" and f"{i['json']} (md5 {i['json_md5'][:8]})" in ri[0][5]
assert f"calculation frame {frame}" in ri[0][4] and f"NC HSE scissor {c['scissor_Ha']:.7f} Ha" in ri[0][4]
nc = f"{REPO}/{R5}/anaddb_eps_hse_anaddb.nc"
mdsum = md5(f"{AB}/SA_SO4-dfpt_anaddb_hse/work/MD5SUMS")
s10pull = md5(f"{S10}/lane/MD5SUMS.pull")
src = (f"{R5}/anaddb_eps_hse_anaddb.nc (md5 {md5(nc)[:8]}; emacro_cart; rit-hpc:/data/runs/q2_SA_SO4/SA_SO4/05_abinit_dfpt_eps; "
       f"archive {AB}/SA_SO4-dfpt_anaddb_hse/work, MD5SUMS {mdsum[:8]}; E-field z leg computed on snlo-s10 at "
       f"s10:/data/runs/q2_SA_SO4/lanes/dfpt_efield_z_hse/SA_SO4/05_abinit_dfpt_eps, Pi copy {S10}, lane MD5SUMS.pull "
       f"{s10pull[:8]}")
# formal pull (pull_q2_rithpc.sh, PULL_Q2_OK), if made: its hse files = the keeper copies byte for byte
pull_note = ""
# required since the review of 2 Dec: the verified --test rows cite the pull (MD5SUMS 937dd877)
assert os.path.exists(f"{PULL}/MD5SUMS"), f"formal pull missing: {PULL}"
assert md5(f"{PULL}/MD5SUMS").startswith("937dd877"), "formal pull MD5SUMS changed"
if os.path.exists(f"{PULL}/MD5SUMS"):
    pm = {p[2:] if p.startswith("./") else p: m for m, p in (l.split(None, 1) for l in open(f"{PULL}/MD5SUMS").read().splitlines())}
    pairs = [(f"SA_SO4/05_abinit_dfpt_eps/{f}", f"{AB}/SA_SO4-dfpt_anaddb_hse/work/{f}")
             for f in ("eps_hse_DDB", "anaddb_eps_hse_anaddb.nc", "anaddb_eps_hse.abo", "anaddb_eps_hse.abi", "mrgddb_hse.in")]
    pairs += [(f"lanes/dfpt_efield_{a}_hse/SA_SO4/05_abinit_dfpt_eps/{f}", f"{AB}/SA_SO4-dfpt_efield_{a}_hse/work/{f}")
              for a in "xyz" for f in (f"efield_{a}_hse.abo", f"efield_{a}_hseo_DDB")]
    for p_, k_ in pairs:
        assert pm[p_] == md5(f"{PULL}/{p_}") == md5(k_), p_
    src += f"; formal pull {PULL}, MD5SUMS {md5(f'{PULL}/MD5SUMS')[:8]}"
    pull_note = f" (formal pull {PULL}: the {len(pairs)} hse files compared = the keeper copies)"
src += ")"
# other salts' LF change of Delta n at their HSE scissor, from their committed Delta_n_static_DFPT_hse rows
others = []
for sysn in ("SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl"):
    r = row(sysn, "Delta_n_static_DFPT_hse")
    assert len(r) == 1
    x = f"{sysn} {re.search(r'local fields change Delta n by ([-+0-9.]+ %)', r[0][8]).group(1)}"
    sc = re.search(r"dfpt_sciss \S+ Ha \((\w+ )?HSE scissor", r[0][4]).group(1)
    if not sc:  # SA_H2PO4's _hse row uses the US scissor; its NC-scissor row is _hse_nc
        rn = row(sysn, "Delta_n_static_DFPT_hse_nc"); assert len(rn) == 1
        x += (f" (US scissor; NC-scissor row Delta_n_static_DFPT_hse_nc "
              f"{re.search(r'local fields change Delta n by ([-+0-9.]+ %)', rn[0][8]).group(1)})")
    others.append(x)
# IPA nband_sum of the other salts' HSE-scissor references, as multiples of nocc (from their configs)
mult = {}
for cf, sysn in (("results/stage5/dfpt_eps_lf_config_20261118.json", "SA_NO3"),
                 ("results/stage5/dfpt_eps_lf_config_20261118.json", "SA_ClO4"),
                 ("results/stage5/dfpt_eps_lf_config_SA_Cl_20261129.json", "SA_Cl")):
    k = next(x for x in json.load(open(f"{REPO}/{cf}"))["systems"][sysn]["cases"] if x["case"] == "hse")
    Jo = json.load(open(f"{REPO}/{k['ipa']}"))["results"][0]
    q = Jo["optic_parameters"]["nband_sum"] / Jo["system"]["nocc"]
    assert q == int(q)
    mult[sysn] = int(q)
assert mult["SA_NO3"] == mult["SA_ClO4"]
# IPA band residual: the HSE-scissor band scan 1368 -> 1824 (the IPA reference is the 1824 point of that scan)
NBS = "results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_nbs1368_analysis.json"
_b0 = json.load(open(f"{REPO}/{NBS}"))["results"][0]
_b1 = json.load(open(f"{REPO}/{i['json']}"))["results"][0]
assert i["json"] == "results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_analysis.json"
assert _b0["optic_parameters"]["scissor"] == _b1["optic_parameters"]["scissor"] == i["scissor_Ha"]
nb0, nb1 = _b0["optic_parameters"]["nband_sum"], _b1["optic_parameters"]["nband_sum"]
assert nb1 == i["nband_sum"]
L0, L1 = _b0["linear"]["at"]["lowest_omega"], _b1["linear"]["at"]["lowest_omega"]
_rel = [100 * (L1["re_eps"][k] - L0["re_eps"][k]) / L0["re_eps"][k] for k in ("xx", "yy", "zz")]
bres_eps = max(_rel, key=abs)
bres_dn = 100 * (L1["delta_n"] - L0["delta_n"]) / L0["delta_n"]
assert i["nband_sum"] % int(nb) == 0
runs = (f"machines: E-field x/y hse on rit-hpc (own hardware; {rit_h['x']:.2f} / {rit_h['y']:.2f} h), E-field z hse on snlo-s10 "
        f"(gcp-skdt-3, t2d-standard-32, {s10_h:.2f} h), imported into rit-hpc's lane while rit-hpc's own z_hse job was still "
        f"queued (that job then found the converged .abo and exited DONE in {rz_s[0]:.0f} s without computing); ABINIT 10.0.3 "
        f"{abmd5} on both (job md5 gates), {nranks} ranks; s10's x_sciss0 probe (nstep 1) printed rit-hpc's first E-field "
        f"x_sciss0 ETOT line exactly (2DEtotal {pr[2]} Ha, difference 0); s10's z leg read the same NSCF WFK and DDK x/y/z 1WF "
        f"as rit-hpc's E-field lanes (nscf_halfo_WFK/ddk_x/y/zo_1WF md5 {x_md5} on rit-hpc = s10: tools/q2so4_xfer_s10.sh "
        f"used the s9 relay's rit-hpc hashes, each taken after its step had ended, while size and mtime on rit-hpc still "
        f"matched; XFER10_ALL_OK {x10_end}, log {XLOG10}; s10 inventory {INV}) and the same efield_z_hse.abi "
        f"({stg['efield_z_hse.abi'][:8]}); every hse E-field step 'Calculation completed.' and converged (E-field x/y/z vres2 "
        f"{vres[0][1]}/{vres[1][1]}/{vres[2][1]} < tolvrs {vres[0][2]} in {vres[0][0]}/{vres[1][0]}/{vres[2][0]} iterations); "
        f"each ran once from scratch in one segment (restarts 0/0/0; abinit_restart START, no .abo yet; s10's runner service "
        f"was restarted once during the z leg and adopted the running job, which went on uninterrupted); inputs that ran = "
        f"the NC-scissor fill of record (md5 = {PKG}/set_dfpt_sciss_SA_SO4.json md5_after = {PKG}/STAGING_MD5SUMS); DDK 1WF "
        f"shared with sciss0 (DDK x/y/z {ddk['x'][0]}/{y0_it}+{ddk['y'][0]}/{ddk['z'][0]} iterations to tolwfr "
        f"{float(ddk['x'][2]):.0e}; DDK y stopped cleanly by abinit.exit and resumed from its own 1WF); mrgddb merged "
        f"{'/'.join(lanes_in)} (the lane files themselves, main-copy symlinks checked read-only on rit-hpc; merged DDB = the "
        f"three lane DDBs element by element; the E-E off-diagonal noise elements present in more than one lane (<= "
        f"{float(noise[0]):.1e}, reduced) take the last lane's value, effect on eps <= {float(noise[1]):.1e}; title '{title}', "
        f"= the E-field inputs' dfpt_sciss and the merged and lane DDB headers exactly; {H0}/ddb_merge_check.py); NSCF "
        f"eigenvalues = s6's V4 IBZ NSCF to {eig['max_abs_delta_Ha']:.1e} Ha (eigcheck PASS, {eig['matched']} k, tol "
        f"{eig['tol_Ha']:g} Ha); E-field peak memory {'/'.join(f'{x:.1f}' for x in peak)} GiB (q2_parity.py, "
        f"{R5}/q2_parity_hse.json; x, y on rit-hpc without swap; z = RSS on s10 with up to {swap_z:.1f} GiB of swap in use "
        f"in the end phase, {S10}/lane/05_abinit_dfpt_eps/mem_dfpt_efield_z_hse.seg0.txt, no OOM); job edits on rit-hpc, scheduling only (every other job field = the committed package "
        f"jobs, {PKG}/jobs and s10/): timeout_h E-field x/y/z_hse {t_ef[0]:g} -> {t_ef[1]:g} h 30 Nov (PROGRESS 2026-11-30 "
        f"05:19 IST; job.json.pre_timeout_20261130 kept), and the DDK edits stated in the sciss0 rows; SA_SO4 has no earlier "
        f"DFPT run, so no E-field step has a step-by-step reference run; the cross-machine checks are the s10 probe "
        f"(E-field x_sciss0, first SCF step) and the md5-equal inputs of the z leg (abinit md5 on rit-hpc and s10 and "
        f"rit-hpc's mrgddb/anaddb md5 = msi's ABINIT env of record, {HERE}/binaries_md5_msi.txt){pull_note}")
note1 = (f"diagonal (point group mmm; off-diagonals {off:.0e}); principal n {pn}; DDB-derived eps vs emacro_cart (15-digit "
         f"ncdump text) {d['ddb_check_max_abs_diff']:.1e}; vs sciss0 (committed row eps_inf_DFPT_xx_yy_zz_sciss0 {r0e[0][2]}) "
         f"the NC scissor changes eps xx/yy/zz by "
         + "/".join(f"{100 * (e[k] - s0['eps_cart'][k]) / s0['eps_cart'][k]:+.1f}" for k in ("xx", "yy", "zz"))
         + f" %; {runs}")
note2 = (f"static birefringence with local fields (n_max - n_min = n_{short[ad[2]]} - n_{short[ad[0]]}; principal n {pn}); "
         f"DDB-derived eps vs emacro_cart (15-digit ncdump text) {d['ddb_check_max_abs_diff']:.1e}; IPA optic at the lowest "
         f"frequency ({i['E_eV']:.5f} eV), same NC scissor {i['scissor_Ha']:g} Ha: Delta n {i['principal']['delta_n']:.5f} "
         f"(n {' '.join(f'{x:.5f}' for x in ni)} (ABINIT 10.8.3 optic, nband_sum {i['nband_sum']} = "
         f"{i['nband_sum'] // int(nb)} x nocc; {i['json']}, md5 {i['json_md5'][:8]}; = row Delta_n_static_IPA_v4_ar1083)); "
         f"IPA band residual (the DFPT step needs no empty bands): in this HSE-scissor band scan static Re eps changes by "
         f"{bres_eps:+.2f} % (max over xx/yy/zz) and Delta n by {bres_dn:+.2f} % from {nb0} to {nb1} bands ({NBS} vs "
         f"optic_hse_analysis.json); the HSE-scissor IPA references of SA_NO3 and SA_ClO4 use {mult['SA_NO3']} x nocc, SA_Cl's "
         f"{mult['SA_Cl']} x nocc; local fields change Delta n by {lf['delta_n']:+.1f} % (principal eps "
         f"{'/'.join(f'{x:+.1f}' for x in lf['principal_eps'])} % ({order}); principal n "
         f"{'/'.join(f'{x:+.2f}' for x in lf['principal_n'])} %; mean eps {lf['mean_eps']:+.2f} %); at sciss0 {lf0:+.1f} %; "
         f"the NC scissor changes the DFPT Delta n by {100 * (d['principal']['delta_n'] - dn0) / dn0:+.1f} % (sciss0 "
         f"{dn0:.5f}); other salts at their HSE scissor: {', '.join(others)}; scripts/dfpt_eps_lf.py, config {cfg_path} "
         f"(SA_ClO4 control reproduced {'/'.join(ctl_dn)}; SA_SO4 sciss0 numbers = its committed rows); "
         f"{R5}/eps_inf_lf_vs_ipa.json; machines rit-hpc (E-field x/y, mrgddb, anaddb; NSCF and DDK shared with sciss0) and "
         f"snlo-s10 (E-field z), ABINIT 10.0.3 {abmd5}, {nranks} ranks")
# git_commit = HEAD, which must hold every cited or compared repository file as it is now (--test: report only)
head = git("rev-parse", "--short", "HEAD").strip()
cited = [f"{R5}/{f}" for f in ("anaddb_eps_hse_anaddb.nc", "anaddb_eps_hse.abo", "anaddb_eps_hse.abi", "eps_hse_DDB",
                               "emacro_cart.txt", "eps_inf_lf_vs_ipa.json", "eps_inf_lf_vs_ipa.txt", "q2_parity_hse.json",
                               "control_SA_ClO4_20261202/eps_inf_lf_vs_ipa.json")]
cited += [cfg_path, "scripts/dfpt_eps_lf.py", i["json"], NBS, NCS, f"{H0}/ddb_merge_check.py", f"{HERE}/binaries_md5_msi.txt",
          f"{HERE}/rithpc_mrgddb_links_hse.txt", f"{HERE}/ddb_merge_check_hse.txt", f"{HERE}/make_rows_SA_SO4_hse.py"]
cited += [f"{PKG}/STAGING_MD5SUMS", f"{PKG}/LINKS.txt", f"{PKG}/set_dfpt_sciss_SA_SO4.json", "tools/q2so4_xfer_s10.sh",
          "tools/q2so4_xfer_s9.sh", f"{PKG}/s10/SA_SO4-dfpt_efield_z_hse.json", f"{PKG}/s10/STAGING_S10_MD5SUMS",
          f"{PKG}/s10/README.md", f"{PKG}/q2_parity.py"]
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
    ["SA_SO4", "eps_inf_DFPT_xx_yy_zz_hse", f"{e['xx']:.5f}/{e['yy']:.5f}/{e['zz']:.5f}", "-", lot, src,
     "2026-12-02", head, note1],
    ["SA_SO4", "Delta_n_static_DFPT_hse", f"{d['principal']['delta_n']:.5f}", "-", lot, src, "2026-12-02", head, note2],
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
