"""Candidate summary.csv rows for SA_Cl stage-5 DFPT eps_inf, case hse (NC HSE scissor), from the dfpt_eps_lf.py output
and the run files. Modelled on analysis_sciss0/make_rows_SA_Cl_sciss0.py; every number is read from a file.

usage (Pi, repository root, after the commit that holds the source files):
  python3 -I validation/q2_SA_Cl_rithpc_20261126/analysis_hse/make_rows_SA_Cl_hse.py [--test OUT.csv]
git_commit = HEAD; the script stops unless HEAD holds every cited repository file unchanged (--test skips that check
and writes OUT.csv instead, for a trial run before the commit)."""
import csv, hashlib, io, json, re, subprocess, sys
REPO = "/root/workspace/R012_sulfa-nlo"
AB = "/root/sulfa-nlo-archive/rit-hpc/autobackup"
PULL = "/root/sulfa-nlo-archive/rit-hpc/runs/q2_SA_Cl"
HERE = "validation/q2_SA_Cl_rithpc_20261126/analysis_hse"
TEST = "--test" in sys.argv
OUT = sys.argv[sys.argv.index("--test") + 1] if TEST else f"{REPO}/results/stage5/SA_Cl/candidate_rows_hse.csv"
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
ff = lambda s: float(s.replace("D", "E").replace("d", "e"))
git = lambda *a: subprocess.run(["git", "-C", REPO, *a], capture_output=True, text=True, check=True).stdout
D = json.load(open(f"{REPO}/results/stage5/SA_Cl/eps_inf_lf_vs_ipa.json"))
cfg_path = D["config"]
cfg = json.load(open(f"{REPO}/{cfg_path}"))
S = cfg["systems"]["SA_Cl"]
cc = {c["case"]: c for c in S["cases"]}
byc = {c["case"]: c for c in D["cases"]}
assert [c["case"] for c in D["cases"]] == ["sciss0", "hse"]
c = byc["hse"]
assert c["scissor_Ha"] == cc["hse"]["expect_sciss_Ha"] and c["ipa"]["scissor_Ha"] == cc["hse"]["ipa_sciss_Ha"]
d, i, lf = c["dfpt"], c["ipa"], c["lf_change_pct"]
# sciss0 in this run = the committed rows (numbers unchanged by adding hse)
summ = list(csv.reader(open(f"{REPO}/results/summary.csv", newline="")))
hdr = summ[0]
row = lambda s_, q: [x for x in summ[1:] if x[0] == s_ and x[1] == q]
s0 = byc["sciss0"]["dfpt"]
r0 = row("SA_Cl", "Delta_n_static_DFPT_sciss0"); r0e = row("SA_Cl", "eps_inf_DFPT_xx_yy_zz_sciss0")
assert len(r0) == len(r0e) == 1
assert r0[0][2] == f"{s0['principal']['delta_n']:.5f}"
assert r0e[0][2] == "/".join(f"{s0['eps_cart'][k]:.5f}" for k in ("xx", "yy", "zz"))
dn0 = s0["principal"]["delta_n"]
ctl = json.load(open(f"{REPO}/results/stage5/SA_Cl/control_SA_ClO4_20261130/eps_inf_lf_vs_ipa.json"))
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
nd = d["principal"]["n"]; ni = i["principal"]["n"]
pn = " / ".join(f"{n:.5f} ({lab[k]})" for n, k in zip(nd, ad))
short = {0: "x", 1: "y", 2: "z"}
order = "/".join(short[k] for k in ad)
# --- convergence and restart facts of the hse E-field steps
vres, starts, rst, segs = [], [], [], []
for a in "xyz":
    j = f"efield_{a}_hse"
    t = open(f"{AB}/SA_Cl-dfpt_{j}/work/{j}.abo").read()
    assert t.count("Calculation completed.") == 1
    m = re.findall(r"At SCF step\s+(\d+)\s+vres2\s+=\s+([0-9.E+-]+) < tolvrs=\s*([0-9.E+-]+) =>converged", t)
    assert len(m) == 1
    vres.append((int(m[0][0]), m[0][1], m[0][2]))
    st = json.load(open(f"{AB}/SA_Cl-dfpt_{j}/queue/status.json"))
    rst.append(st["restarts"])
    ev = [h for h in st["history"] if h["event"] == "started"]
    segs.append(len(ev))
    assert all(not h["restart"] for h in ev)
    log = open(f"{AB}/SA_Cl-dfpt_{j}/queue/logs/step0.seg0.log").read()
    starts.append(re.search(r"\[abinit_restart\] dfpt_" + j + r": (\w+) " + j + r"\.abi \(([^)]*)\)", log).groups())
assert len({v[2] for v in vres}) == 1
fresh = all(s == ("START", "no .abo yet") for s in starts) and rst == [0, 0, 0] and segs == [1, 1, 1]
# the inputs that ran = the filled NC-scissor inputs of record
setj = json.load(open(f"{REPO}/validation/q2_SA_Cl_s6/set_dfpt_sciss_SA_Cl.json"))
inp_ok = all(md5(f"{AB}/SA_Cl-dfpt_efield_{a}_hse/work/efield_{a}_hse.abi") ==
             next(x["md5_after"] for x in setj["files"] if x["file"] == f"efield_{a}_hse.abi") for a in "xyz")
assert inp_ok
yj = f"{AB}/SA_Cl-dfpt_efield_y_hse/queue"
dep_new = json.load(open(f"{yj}/job.json"))["depends_on"]; dep_old = json.load(open(f"{yj}/job.json.pre_3lane_20261129"))["depends_on"]
assert dep_old != dep_new
# DDK steps shared with sciss0 (the hse E-fields read the same three DDK 1WF)
ddkit, ddkrr = [], []
for a in "xyz":
    t = open(f"{AB}/SA_Cl-dfpt_ddk_{a}/work/ddk_{a}.abo").read()
    assert "Calculation completed." in t
    m = re.search(r"At SCF step\s+(\d+)\s+max residual=\s+([0-9.E+-]+) < tolwfr=\s*([0-9.E+-]+) =>converged", t)
    ddkit.append(int(m.group(1))); ddktol = m.group(3)
    ddkrr.append(json.load(open(f"{AB}/SA_Cl-dfpt_ddk_{a}/queue/status.json"))["restarts"])
# merge check (exact) and E-E off-diagonal noise, from analysis_hse/ddb_merge_check.py
mc = subprocess.run(["python3", "-I", f"{REPO}/{HERE}/ddb_merge_check.py", "--sciss-from",
                     f"{AB}/SA_Cl-dfpt_efield_x_hse/work/efield_x_hse.abi", f"{REPO}/results/stage5/SA_Cl/eps_hse_DDB"]
                    + [f"{AB}/SA_Cl-dfpt_efield_{a}_hse/work/efield_{a}_hseo_DDB" for a in "xyz"],
                    capture_output=True, text=True, check=True).stdout
assert mc.rstrip().endswith("MERGE_CHECK PASS"), mc
noise = re.search(r"max \|element\| over lanes (\S+) \(reduced\); largest change of any eps_ij if another lane's value "
                  r"were kept (\S+)", mc).groups()
title = re.search(r"\| (SA_Cl DFPT eps_inf, dfpt_sciss \S+ Ha) \|", mc).group(1)
mrg_in = open(f"{AB}/SA_Cl-dfpt_anaddb_hse/work/mrgddb_hse.in").read().split()
lanes_in = mrg_in[mrg_in.index("3") + 1:]
links = open(f"{PULL}/SA_Cl/05_abinit_dfpt_eps/LINKS.ls").read()
assert all(re.search(rf"^\./{l} -> /data/runs/q2_SA_Cl/lanes/dfpt_{l[:-5]}/SA_Cl/05_abinit_dfpt_eps/{l}$", links, flags=re.M)
           for l in lanes_in), lanes_in
# formal pull + parity (q2_parity.py on the pull_q2_rithpc.sh tree)
par = json.load(open(f"{REPO}/results/stage5/SA_Cl/q2_parity_vs_s6.json"))
assert par["dest"] == PULL and md5(f"{REPO}/results/stage5/SA_Cl/q2_parity_vs_s6.json") == md5(f"{PULL}/parity_vs_s6.json")
ddkx0 = all(v == 0 for v in par["ddk_x"]["abs_diff"].values())
ncomp = sum(1 for k in par["ddk_x"]["abs_diff"] if k.startswith("component "))
eigmax = par["eigcheck"]["max_abs_delta_Ha"]
pull_md5 = md5(f"{PULL}/MD5SUMS")
# ddk_x ETOT lines of every iteration vs s6 (columns: iteration, 2DEtotal, dE, residual)
et = lambda p: [l.split() for l in open(p) if re.match(r"^\s*-?ETOT\s+\d+\s", l)]
er = et(f"{PULL}/lanes/dfpt_ddk_x/SA_Cl/05_abinit_dfpt_eps/ddk_x.abo")
es = et(f"{REPO}/validation/q2_SA_Cl_rithpc_20261126/ref_s6/ddk_x.abo")
assert len(er) == len(es)
hist_same = all(a[1:3] == b[1:3] and a[4:] == b[4:] for a, b in zip(er, es))  # iteration, 2DEtotal, residual columns
de_max = max(abs(ff(a[3]) - ff(b[3])) for a, b in zip(er, es))
# binaries: rit-hpc gates = msi's ABINIT env of record (analysis_hse/binaries_md5_msi.txt)
msi = dict(l.split()[::-1] for l in open(f"{REPO}/{HERE}/binaries_md5_msi.txt") if not l.startswith("#"))
gate = lambda j: re.search(r"= ([0-9a-f]{32}) \]", json.load(open(f"{AB}/SA_Cl-dfpt_{j}/queue/job.json"))["commands"][0]).group(1)
assert all(gate(f"efield_{a}_hse") == msi["abinit"] for a in "xyz")
assert gate("mrgddb_hse") == msi["mrgddb"] and gate("anaddb_hse") == msi["anaddb"]
bins_same = True
# settings, frame, scissor of record
abmd5 = re.search(r"ABINIT 10\.0\.3 ([0-9a-f]{8})", S["dfpt_settings"]).group(1)
assert abmd5 == msi["abinit"][:8]
nranks = re.search(r"(\d+) ranks", S["dfpt_settings"]).group(1)
kgrid = re.search(r"k (\S+) Gamma-centred half \(kptopt (\d+), (\d+) k\)", S["dfpt_settings"])
nb = re.search(r"nband nocc \((\d+)\)", S["dfpt_settings"]).group(1)
ecut = re.search(r"ecut (\S+) Ha", S["dfpt_settings"]).group(1)
frame_m = re.search(r"x\|\|a \((\S+) A\), y\|\|b \((\S+) A\), z\|\|c \((\S+) A\) of the orthorhombic (\S+) \((\S+)\) cell \(point group (\S+),", S["frame"])
A, B, C, SG1, SG2, PG = frame_m.groups()
NCS = "results/stage2/SA_Cl/scissor_nc.json"
NC = json.load(open(f"{REPO}/{NCS}"))
assert c["scissor_Ha"] == NC["scissor_Ha"] == i["scissor_Ha"]
lot = (f"ABINIT 10.0.3 DFPT (PBE, local fields included) dfpt_sciss {c['scissor_Ha']:g} Ha (NC HSE scissor "
       f"{NC['scissor_eV']} eV, {NCS}); k {kgrid.group(1)} Gamma-centred half (kptopt {kgrid.group(2)}, {kgrid.group(3)} k); "
       f"nband nocc ({nb}); ecut {ecut} Ha; calculation frame x||a, y||b, z||c (a {A}, b {B}, c {C} A; orthorhombic "
       f"{SG1} ({SG2}), point group {PG}: eps diagonal)")
nc = f"{REPO}/results/stage5/SA_Cl/anaddb_eps_hse_anaddb.nc"
mdsum = md5(f"{AB}/SA_Cl-dfpt_anaddb_hse/work/MD5SUMS")
assert md5(nc) == d["anaddb_nc_md5"]
src = (f"results/stage5/SA_Cl/anaddb_eps_hse_anaddb.nc (md5 {md5(nc)[:8]}; emacro_cart; "
       f"rit-hpc:/data/runs/q2_SA_Cl/SA_Cl/05_abinit_dfpt_eps; archive "
       f"/root/sulfa-nlo-archive/rit-hpc/autobackup/SA_Cl-dfpt_anaddb_hse/work, MD5SUMS {mdsum[:8]}; formal pull "
       f"{PULL}, MD5SUMS {pull_md5[:8]})")
# other salts' LF change of Delta n at their HSE scissor, from their committed Delta_n_static_DFPT_hse rows
others = []
for sysn in ("SA_NO3", "SA_H2PO4", "SA_ClO4"):
    r = row(sysn, "Delta_n_static_DFPT_hse")
    assert len(r) == 1
    x = f"{sysn} {re.search(r'local fields change Delta n by ([-+0-9.]+ %)', r[0][8]).group(1)}"
    sc = re.search(r"dfpt_sciss \S+ Ha \((\w+ )?HSE scissor", r[0][4]).group(1)
    if not sc:  # SA_H2PO4's _hse row uses the US scissor; its NC-scissor row is _hse_nc
        rn = row(sysn, "Delta_n_static_DFPT_hse_nc"); assert len(rn) == 1
        x += (f" (US scissor; NC-scissor row Delta_n_static_DFPT_hse_nc "
              f"{re.search(r'local fields change Delta n by ([-+0-9.]+ %)', rn[0][8]).group(1)})")
    others.append(x)
# IPA nband_sum of the other salts' NC references, as multiples of nocc
oth_nb = []
for sysn in ("SA_NO3", "SA_ClO4"):
    Jo = json.load(open(f"{REPO}/results/stage3/{sysn}/production_ar1083/optic_hse_analysis.json"))["results"][0]
    oth_nb.append(Jo["optic_parameters"]["nband_sum"] / Jo["system"]["nocc"])
assert oth_nb[0] == oth_nb[1] and oth_nb[0] == int(oth_nb[0])
# IPA band residual, HSE-scissor band scan 1224 -> 1632 (the IPA reference is the 1632 point of that scan)
_b0 = json.load(open(f"{REPO}/results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_nbs1224_analysis.json"))["results"][0]
_b1 = json.load(open(f"{REPO}/{i['json']}"))["results"][0]
assert i["json"] == "results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_analysis.json"
assert _b0["optic_parameters"]["scissor"] == _b1["optic_parameters"]["scissor"] == i["scissor_Ha"]
nb0, nb1 = _b0["optic_parameters"]["nband_sum"], _b1["optic_parameters"]["nband_sum"]
assert nb1 == i["nband_sum"]
L0, L1 = _b0["linear"]["at"]["lowest_omega"], _b1["linear"]["at"]["lowest_omega"]
_rel = [100 * (L1["re_eps"][k] - L0["re_eps"][k]) / L0["re_eps"][k] for k in ("xx", "yy", "zz")]
bres_eps = max(_rel, key=abs)
bres_dn = 100 * (L1["delta_n"] - L0["delta_n"]) / L0["delta_n"]
# the IPA Delta n here = the committed IPA row of the same optic run
ri = row("SA_Cl", "Delta_n_static_IPA_v4_ar1083")
assert len(ri) == 1 and ri[0][2] == f"{i['principal']['delta_n']:.5f}" and i["json"] in ri[0][5]
assert i["nband_sum"] % int(nb) == 0
runs = (f"machine rit-hpc (own hardware), ABINIT 10.0.3 {abmd5}, {nranks} ranks; every hse E-field step "
        f"'Calculation completed.' and converged (E-field x/y/z vres2 {vres[0][1]}/{vres[1][1]}/{vres[2][1]} < tolvrs "
        f"{vres[0][2]} in {vres[0][0]}/{vres[1][0]}/{vres[2][0]} iterations)"
        + ("; each hse E-field ran once from scratch, one segment, no power-cut restart (restarts 0/0/0; abinit_restart "
           "START, no .abo yet)" if fresh else "")
        + f"; inputs = the NC-scissor fill of record (md5 = validation/q2_SA_Cl_s6/set_dfpt_sciss_SA_Cl.json md5_after); "
        f"E-field y_hse ran as a 3rd lane (the lead changed only its depends_on, plus an annotation in its note field, 29 Nov; job.json.pre_3lane_20261129 kept); "
        f"DDK 1WF shared with sciss0 (DDK x/y/z {ddkit[0]}/{ddkit[1]}/{ddkit[2]} iterations to tolwfr "
        f"{float(ddktol):.0e}; rerun {ddkrr[0]}/{ddkrr[1]}/{ddkrr[2]} x from scratch after power cuts); mrgddb merged "
        f"{'/'.join(lanes_in)} (the lane files themselves, main-copy symlinks per LINKS.ls; merged DDB = the three lane "
        f"DDBs element by element; the E-E off-diagonal noise elements present in more than one lane (<= {float(noise[0]):.1e}, "
        f"reduced) take the last lane's value, effect on eps <= {float(noise[1]):.1e}; title '{title}', = the E-field "
        f"inputs' dfpt_sciss and the merged and lane DDB headers exactly; {HERE}/ddb_merge_check.py); NSCF eigenvalues "
        f"= s6's to {eigmax:.1e} Ha"
        + (f"; ddk_x = s6's ddk_x in the iteration count, the converged and non-variational 2DEtotal, ek2, the f-sum ratio "
           f"and the {ncomp} energy components (q2_parity.py on the formal pull, results/stage5/SA_Cl/q2_parity_vs_s6.json), "
           f"and in the 2DEtotal and residual columns of all {len(er)} ETOT lines (printed dE column differs by <= "
           f"{de_max:.1e} Ha, round-off)" if ddkx0 and hist_same else "")
        + ("; the E-field step has no cross-machine reference (rit-hpc abinit/mrgddb/anaddb binaries md5 = msi's ABINIT "
           f"env of record, {HERE}/binaries_md5_msi.txt)" if bins_same else ""))
note1 = (f"diagonal (point group {PG}; off-diagonals {off:.0e}); principal n {pn}; DDB-derived eps vs emacro_cart (15-digit ncdump text) "
         f"{d['ddb_check_max_abs_diff']:.1e}; vs sciss0 (committed row eps_inf_DFPT_xx_yy_zz_sciss0 {r0e[0][2]}) the NC "
         f"scissor changes eps xx/yy/zz by "
         + "/".join(f"{100 * (e[k] - s0['eps_cart'][k]) / s0['eps_cart'][k]:+.1f}" for k in ("xx", "yy", "zz"))
         + f" %; {runs}")
note2 = (f"static birefringence with local fields (n_max - n_min = n_{short[ad[2]]} - n_{short[ad[0]]}; principal n {pn}); "
         f"DDB-derived eps vs emacro_cart (15-digit ncdump text) {d['ddb_check_max_abs_diff']:.1e}; IPA optic at the lowest frequency ({i['E_eV']:.5f} eV), "
         f"same NC scissor {i['scissor_Ha']:g} Ha: Delta n {i['principal']['delta_n']:.5f} (n "
         f"{' '.join(f'{x:.5f}' for x in ni)} (ABINIT 10.8.3 optic, nband_sum {i['nband_sum']} = "
         f"{i['nband_sum'] // int(nb)} x nocc; {i['json']}, md5 {i['json_md5'][:8]}; = row Delta_n_static_IPA_v4_ar1083)); "
         f"IPA band residual (the DFPT step needs no empty bands): in this HSE-scissor band scan static Re eps changes by "
         f"{bres_eps:+.2f} % (max over xx/yy/zz) and Delta n by {bres_dn:+.2f} % from {nb0} to {nb1} bands "
         f"(results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_nbs1224_analysis.json vs optic_hse_analysis.json), SA_NO3 and "
         f"SA_ClO4 IPA use {int(oth_nb[0])} x nocc; local fields change Delta n by {lf['delta_n']:+.1f} % (principal eps "
         f"{'/'.join(f'{x:+.1f}' for x in lf['principal_eps'])} % ({order}); principal n "
         f"{'/'.join(f'{x:+.2f}' for x in lf['principal_n'])} %; mean eps {lf['mean_eps']:+.2f} %); at sciss0 "
         f"{byc['sciss0']['lf_change_pct']['delta_n']:+.1f} %; the NC scissor changes the DFPT Delta n by "
         f"{100 * (d['principal']['delta_n'] - dn0) / dn0:+.1f} % (sciss0 {dn0:.5f}); other salts at their HSE scissor: "
         f"{', '.join(others)}; scripts/dfpt_eps_lf.py, config {cfg_path} (SA_ClO4 control reproduced {'/'.join(ctl_dn)}; "
         f"SA_Cl sciss0 numbers = its committed rows); results/stage5/SA_Cl/eps_inf_lf_vs_ipa.json; machine rit-hpc, "
         f"ABINIT 10.0.3 {abmd5}, {nranks} ranks")
# git_commit = HEAD, which must hold every cited repository file as it is now
head = git("rev-parse", "--short", "HEAD").strip()
cited = ["results/stage5/SA_Cl/anaddb_eps_hse_anaddb.nc", "results/stage5/SA_Cl/anaddb_eps_hse.abo",
         "results/stage5/SA_Cl/anaddb_eps_hse.abi", "results/stage5/SA_Cl/eps_hse_DDB", "results/stage5/SA_Cl/emacro_cart.txt",
         "results/stage5/SA_Cl/eps_inf_lf_vs_ipa.json", "results/stage5/SA_Cl/eps_inf_lf_vs_ipa.txt",
         "results/stage5/SA_Cl/q2_parity_vs_s6.json", "results/stage5/SA_Cl/control_SA_ClO4_20261130/eps_inf_lf_vs_ipa.json",
         cfg_path, "scripts/dfpt_eps_lf.py", i["json"], f"{HERE}/ddb_merge_check.py", f"{HERE}/binaries_md5_msi.txt",
         f"{HERE}/make_rows_SA_Cl_hse.py", NCS]
if not TEST:
    for p in cited:
        blob = subprocess.run(["git", "-C", REPO, "show", f"HEAD:{p}"], capture_output=True).stdout
        if hashlib.md5(blob).hexdigest() != md5(f"{REPO}/{p}"):
            sys.exit(f"STOP: HEAD {head} does not hold {p} as it is now (commit the files first)")
rows = [
    ["SA_Cl", "eps_inf_DFPT_xx_yy_zz_hse", f"{e['xx']:.5f}/{e['yy']:.5f}/{e['zz']:.5f}", "-", lot, src,
     "2026-11-30", head, note1],
    ["SA_Cl", "Delta_n_static_DFPT_hse", f"{d['principal']['delta_n']:.5f}", "-", lot, src, "2026-11-30", head, note2],
]
buf = io.StringIO(); w = csv.writer(buf, lineterminator="\r\n")
w.writerow(hdr)
for r in rows:
    assert len(r) == len(hdr)
    w.writerow(r)
open(OUT, "w", newline="").write(buf.getvalue())
print(f"wrote {OUT} (git_commit {head}{', TEST: HEAD check skipped' if TEST else ', HEAD holds all cited files'})")
for r in rows:
    print("\n".join(f"  {h}: {v}" for h, v in zip(hdr, r))); print()
