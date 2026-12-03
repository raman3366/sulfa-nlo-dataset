"""Candidate summary.csv rows for SA_Cl stage-5 DFPT eps_inf (sciss0) from the dfpt_eps_lf.py output and run files."""
import csv, hashlib, io, json, re, subprocess, sys
REPO = "/root/workspace/R012_sulfa-nlo"
AB = "/root/sulfa-nlo-archive/rit-hpc/autobackup"
SP = sys.argv[1] if len(sys.argv) > 1 else f"{REPO}/results/stage5/SA_Cl"  # dir holding q2_parity_sciss0.json
OUT = f"{REPO}/results/stage5/SA_Cl/candidate_rows_sciss0.csv"
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
D = json.load(open(f"{REPO}/results/stage5/SA_Cl/eps_inf_lf_vs_ipa.json"))
cfg_path = D["config"]
cfg = json.load(open(f"{REPO}/{cfg_path}"))
S = cfg["systems"]["SA_Cl"]
c = D["cases"][0]; assert c["case"] == "sciss0" and c["scissor_Ha"] == 0.0
d, i, lf = c["dfpt"], c["ipa"], c["lf_change_pct"]
ctl = json.load(open(f"{REPO}/results/stage5/SA_Cl/control_SA_ClO4/eps_inf_lf_vs_ipa.json"))
ctl_dn = [f"{x['dfpt']['principal']['delta_n']:.5f}" for x in ctl["cases"]]
e = d["eps_cart"]
off = max(abs(e[k]) for k in ("xy", "xz", "yz"))
# principal axes: label each principal value by its Cartesian axis (mmm: axes = x, y, z)
lab = {0: "x = a", 1: "y = b", 2: "z = c"}
def axes(P):
    out = []
    for col in P["axes_columns"]:
        k = max(range(3), key=lambda j: abs(col[j])); assert abs(abs(col[k]) - 1) < 1e-12
        out.append(k)
    return out
ad, ai = axes(d["principal"]), axes(i["principal"])
assert ad == ai, (ad, ai)  # same axis order in DFPT and IPA, so the principal comparison is axis by axis
nd = d["principal"]["n"]; ni = i["principal"]["n"]
pn = " / ".join(f"{n:.5f} ({lab[k]})" for n, k in zip(nd, ad))
short = {0: "x", 1: "y", 2: "z"}
order = "/".join(short[k] for k in ad)
# convergence facts from the run outputs
vres = []
for a in "xyz":
    t = open(f"{AB}/SA_Cl-dfpt_efield_{a}_sciss0/work/efield_{a}_sciss0.abo").read()
    assert "Calculation completed." in t
    m = re.search(r"At SCF step\s+(\d+)\s+vres2\s+=\s+([0-9.E+-]+) < tolvrs=\s*([0-9.E+-]+) =>converged", t)
    vres.append((int(m.group(1)), m.group(2), m.group(3)))
ddkit = []
for a in "xyz":
    t = open(f"{AB}/SA_Cl-dfpt_ddk_{a}/work/ddk_{a}.abo").read()
    assert "Calculation completed." in t
    m = re.search(r"At SCF step\s+(\d+)\s+max residual=\s+([0-9.E+-]+) < tolwfr=\s*([0-9.E+-]+) =>converged", t)
    ddkit.append(int(m.group(1)))
st = {j: json.load(open(f"{AB}/SA_Cl-dfpt_{j}/queue/status.json")) for j in
      ("ddk_x", "ddk_y", "ddk_z", "efield_x_sciss0", "efield_y_sciss0", "efield_z_sciss0")}
reruns = {j: s["restarts"] for j, s in st.items()}
par = json.load(open(f"{SP}/q2_parity_sciss0.json"))
ddkx0 = all(v == 0 for v in par["ddk_x"]["abs_diff"].values())
eigmax = par["eigcheck"]["max_abs_delta_Ha"]
abmd5 = re.search(r"ABINIT 10\.0\.3 ([0-9a-f]{8})", S["dfpt_settings"]).group(1)
nranks = re.search(r"(\d+) ranks", S["dfpt_settings"]).group(1)
kgrid = re.search(r"k (\S+) Gamma-centred half \(kptopt (\d+), (\d+) k\)", S["dfpt_settings"])
nb = re.search(r"nband nocc \((\d+)\)", S["dfpt_settings"]).group(1)
ecut = re.search(r"ecut (\S+) Ha", S["dfpt_settings"]).group(1)
frame_m = re.search(r"x\|\|a \((\S+) A\), y\|\|b \((\S+) A\), z\|\|c \((\S+) A\) of the orthorhombic (\S+) \((\S+)\) cell \(point group (\S+),", S["frame"])
A, B, C, SG1, SG2, PG = frame_m.groups()
lot = (f"ABINIT 10.0.3 DFPT (PBE, local fields included) dfpt_sciss 0; k {kgrid.group(1)} Gamma-centred half (kptopt "
       f"{kgrid.group(2)}, {kgrid.group(3)} k); nband nocc ({nb}); ecut {ecut} Ha; calculation frame x||a, y||b, z||c "
       f"(a {A}, b {B}, c {C} A; orthorhombic {SG1} ({SG2}), point group {PG}: eps diagonal)")
nc = f"{REPO}/results/stage5/SA_Cl/anaddb_eps_sciss0_anaddb.nc"
mdsum = md5(f"{AB}/SA_Cl-dfpt_anaddb_sciss0/work/MD5SUMS")
src = (f"results/stage5/SA_Cl/anaddb_eps_sciss0_anaddb.nc (md5 {md5(nc)[:8]}; emacro_cart; "
       f"rit-hpc:/data/runs/q2_SA_Cl/SA_Cl/05_abinit_dfpt_eps; archive "
       f"/root/sulfa-nlo-archive/rit-hpc/autobackup/SA_Cl-dfpt_anaddb_sciss0/work, MD5SUMS {mdsum[:8]})")
head = subprocess.run(["git", "-C", REPO, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
# other salts' sciss0 LF change on Delta n, from their committed rows
summ = list(csv.reader(open(f"{REPO}/results/summary.csv", newline="")))
hdr = summ[0]
others = []
for sysn in ("SA_NO3", "SA_H2PO4", "SA_ClO4"):
    r = [x for x in summ[1:] if x[0] == sysn and x[1] == "Delta_n_static_DFPT_sciss0"]
    assert len(r) == 1
    others.append(f"{sysn} {re.search(r'local fields change Delta n by ([-+0-9.]+ %)', r[0][8]).group(1)}")
runs = (f"machine rit-hpc (own hardware), ABINIT 10.0.3 {abmd5}, {nranks} ranks; every DDK and E-field step "
        f"'Calculation completed.' and converged (DDK x/y/z {ddkit[0]}/{ddkit[1]}/{ddkit[2]} iterations to tolwfr 1e-22; "
        f"E-field x/y/z vres2 {vres[0][1]}/{vres[1][1]}/{vres[2][1]} < tolvrs {vres[0][2]} in {vres[0][0]}/{vres[1][0]}/{vres[2][0]} "
        f"iterations); after rit-hpc power cuts DDK x/y/z were rerun {reruns['ddk_x']}/{reruns['ddk_y']}/{reruns['ddk_z']} x and "
        f"E-field x/y {reruns['efield_x_sciss0']}/{reruns['efield_y_sciss0']} x from scratch (abinit_restart.py RERUN, no partial "
        f"1WF reused; each final run one fresh segment); mrgddb merged efield_x/y/z_sciss0o_DDB (merged DDB = the three lane DDBs "
        f"element by element; the E-E off-diagonal noise elements present in more than one lane (<= 6e-14, reduced) take the "
        f"last lane's value, effect on eps <= 3e-16; title dfpt_sciss 0.0000000000 Ha); NSCF eigenvalues = s6's to {eigmax:.1e} Ha"
        + ("; ddk_x = s6's ddk_x in 2DEtotal, ek2, f-sum ratio, the energy components and the ETOT/residual history "
           "(q2_parity.py); the E-field step has no cross-machine reference (rit-hpc abinit/mrgddb/anaddb binaries md5 = msi's "
           "build of record)" if ddkx0 else ""))
_b0 = json.load(open(f"{REPO}/results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_nbs1224_analysis.json"))["results"][0]["linear"]["at"]["lowest_omega"]
_b1 = json.load(open(f"{REPO}/results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_analysis.json"))["results"][0]["linear"]["at"]["lowest_omega"]
_rel = [100 * (_b1["re_eps"][k] - _b0["re_eps"][k]) / _b0["re_eps"][k] for k in ("xx", "yy", "zz")]
bres_eps = max(_rel, key=abs)
bres_dn = 100 * (_b1["delta_n"] - _b0["delta_n"]) / _b0["delta_n"]
assert i["nband_sum"] % int(nb) == 0
note1 = (f"diagonal (point group {PG}; off-diagonals {off:.0e}); principal n {pn}; DDB-derived eps check "
         f"{d['ddb_check_max_abs_diff']:.1e}; {runs}")
note2 = (f"static birefringence with local fields (n_max - n_min = n_x - n_y; principal n {pn}); DDB-derived eps check "
         f"{d['ddb_check_max_abs_diff']:.1e}; IPA optic at the lowest frequency ({i['E_eV']:.5f} eV), scissor "
         f"{i['scissor_Ha']:g} Ha guard (0 of record; owner's NaN rule 26 Nov, effect <= 1.3e-8): Delta n "
         f"{i['principal']['delta_n']:.5f} (n {' '.join(f'{x:.5f}' for x in ni)} (ABINIT 10.8.3 optic PBE, nband_sum "
         f"{i['nband_sum']} = {i['nband_sum'] // int(nb)} x nocc; {i['json']}, md5 {i['json_md5'][:8]})); IPA band residual: in the "
         f"HSE-scissor band scan static Re eps changes by {bres_eps:+.2f} % (max over xx/yy/zz) and Delta n by {bres_dn:+.2f} % "
         f"from 1224 to 1632 bands (results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_nbs1224_analysis.json vs "
         f"optic_hse_analysis.json), SA_NO3 and SA_ClO4 IPA use 11 x nocc; local fields change Delta n by {lf['delta_n']:+.1f} % "
         f"(principal eps {'/'.join(f'{x:+.1f}' for x in lf['principal_eps'])} % ({order}); principal n "
         f"{'/'.join(f'{x:+.2f}' for x in lf['principal_n'])} %; mean eps {lf['mean_eps']:+.2f} %); other salts at sciss0: "
         f"{', '.join(others)}; scripts/dfpt_eps_lf.py, config {cfg_path} (SA_ClO4 control reproduced "
         f"{'/'.join(ctl_dn)}); results/stage5/SA_Cl/eps_inf_lf_vs_ipa.json; machine rit-hpc, ABINIT 10.0.3 {abmd5}, "
         f"{nranks} ranks")
rows = [
    ["SA_Cl", "eps_inf_DFPT_xx_yy_zz_sciss0", f"{e['xx']:.5f}/{e['yy']:.5f}/{e['zz']:.5f}", "-", lot, src,
     "2026-11-29", head, note1],
    ["SA_Cl", "Delta_n_static_DFPT_sciss0", f"{d['principal']['delta_n']:.5f}", "-", lot, src, "2026-11-29", head, note2],
]
buf = io.StringIO(); w = csv.writer(buf, lineterminator="\r\n")
w.writerow(hdr)
for r in rows:
    assert len(r) == len(hdr)
    w.writerow(r)
open(OUT, "w", newline="").write(buf.getvalue())
for r in rows:
    print("\n".join(f"  {h}: {v}" for h, v in zip(hdr, r))); print()
