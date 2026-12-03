#!/usr/bin/env python3
"""End-to-end self-test of analyse_q3.py on SYNTHETIC Q3 run trees (DESIGN_Q3_SA_NO3.md section 8 item 1).

usage: python -I selftest_analyse_q3.py WORKDIR [--repo REPO]
  Writes WORKDIR/<case>/runs (the make_q3_jobs.py run tree: dfpt/{dry332,dry443,main,ec48}/{dfpt,ddb},
  ipa/SA_NO3/03_abinit_optics, _queue/LFC2-NO3q3-*/logs) for a baseline and for one variant per gate, runs
  analyse_q3.analyse() on each and checks (1) the verdict / the gate that must fail, (2) every number the
  baseline must give, computed here independently from the tensors put into the files (exact 6th-moment powder
  average instead of optics_tools' sphere sum; the m projection by the y-parity rule; static d from the printed
  ChiTotRe rows). Nothing outside WORKDIR is written; nothing is deleted.
Formats: every line the parsers read is written in the layout of the real outputs it imitates (ABINIT 10.0.3 .abo:
lf_step1_KDPa_20261124/runs/main/dfpt/step1_k6.abo, SA_NO3 header lines from q3_dryrun_20261129; anaddb .abo; optic
10.0.3 ChiTotRe / linopt; step1.sh / q3_seg.sh .time and start lines; sulfa-runner logs). The numbers are invented
test inputs, not results.
"""
import hashlib
import importlib.util
import itertools
import json
import os
import shutil
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
IDX = list(itertools.product(range(3), repeat=3))
BOHR_ANG, ECB, EPS0 = 0.52917720859, 1.602176487e-19, 8.854187817e-12      # g4_verify.py's nlopt constants
B = "/data/runs/validation/lf_chi2_pilot"
PSPD = f"{B}/psp/ONCVPSP-LDA-PDv0.4_ed48f67_q3"
PSPS = ["H.psp8", "C.psp8", "N.psp8", "O.psp8", "S.psp8"]
DFPT = {"k332": ("dry332", "q3_k332", 8, 10, "96 96 96", 5), "k443": ("dry443", "q3_k443", 17, 26, "96 96 96", 5),
        "k554": ("main", "q3_k554", 33, 51, "96 96 96", 14),
        "k443_ec48": ("ec48", "q3_k443_ec48", 17, 26, "100 100 108", 13)}
M10 = ["111", "122", "133", "113", "223", "212", "311", "322", "333", "313"]
ALL18 = ["111", "122", "133", "123", "113", "112", "211", "222", "233", "223", "213", "212",
         "311", "322", "333", "323", "313", "312"]
OPTIC_TYPES = ("ChiAbs", "ChiIm", "ChiImDec", "ChiRe", "ChiReDec", "ChiTotIm", "ChiTotRe")
KDP_KP = {"440": 0.6999366274528386, "330": 0.6998803174729641, "220": 0.6853527662820796}  # read again below


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def ix(c):
    return tuple(int(x) - 1 for x in c)


def kleinman(vals):
    """fully symmetric Cartesian tensor from {sorted index string: value}"""
    d = np.zeros((3, 3, 3))
    for t in IDX:
        d[t] = vals.get("".join(sorted(str(x + 1) for x in t)), 0.0)
    return d


def m_project(d):            # y-parity rule (mirror perpendicular to y), independent of apply_g4's group average
    return np.array([[[d[i, j, k] if [i, j, k].count(1) % 2 == 0 else 0.0 for k in range(3)] for j in range(3)]
                     for i in range(3)])


def matchings(pos):
    if not pos:
        yield []
        return
    a = pos[0]
    for i in range(1, len(pos)):
        rest = pos[1:i] + pos[i + 1:]
        for mm in matchings(rest):
            yield [(a, pos[i])] + mm


def powder_exact(d):
    """<d_par^2> over the sphere exactly: <e_a..e_f> = (1/105) sum over the 15 pairings of delta products"""
    T6 = np.zeros((3,) * 6)
    for t in itertools.product(range(3), repeat=6):
        T6[t] = sum(all(t[a] == t[b] for a, b in mm) for mm in matchings(list(range(6)))) / 105.0
    return float(np.einsum("ijk,lmn,ijklmn->", d, d, T6))


def lattice(repo):
    si = json.load(open(os.path.join(repo, "systems/SA_NO3/system_info.json")))
    L = np.array(si["frame"]["calc_lattice_A"]) / BOHR_ANG          # rows, Bohr
    return np.round(L, 7)


# --------------------------------------------------------------------------------------------------- writers
def fmt_lat(R):
    G = np.linalg.inv(R).T
    s = "".join(f" R({i + 1})= " + " ".join(f"{x:10.7f}" for x in R[i]) + f"  G({i + 1})= "
                + " ".join(f"{x:10.7f}" for x in G[i]) + "\n" for i in range(3))
    return s + f" Unit cell volume ucvol= {abs(np.linalg.det(R)):14.7E} bohr^3\n"


def echo(nkpt_lines, ngfft, extra=""):
    return ("            natom          48\n"
            f"            ngfft  {ngfft.split()[0]:>11s}{ngfft.split()[1]:>8s}{ngfft.split()[2]:>8s}\n"
            + nkpt_lines + "             nsym           2\n"
            "              ixc       -1012\n"
            "          spgroup           9\n"
            "           symrel      1  0  0   0  1  0   0  0  1       0  1  0   1  0  0   0  0  1\n" + extra)


def psp_lines(pspxc="-1012", bad_dir=False):
    s = ""
    for i, f in enumerate(PSPS):
        d = PSPD.replace("_q3", "") if bad_dir else PSPD
        s += (f"- pspini: atom type   {i + 1}  psp file is {d}/{f}\n"
              f"    8 {pspxc:>7s}    1    4       300   0.00000   pspcod,pspxc,lmax,lloc,mmax,r2well\n")
    return s


def header(n_sg_lines):
    s = ".Version 10.0.3 of ABINIT, released Apr 2024.\n (synthetic test file: selftest_analyse_q3.py)\n"
    for n in range(1, n_sg_lines + 1):
        lab = f" DATASET{n:5d} :" if n_sg_lines > 1 else " Symmetries :"
        s += (f"{lab} space group Cc (#  9); Bravais mC (1-face-center monocl.)\n"
              "     natom =      48  nloc_mem =       1    nspden =       1   nspinor =       1\n"
              "    nsppol =       1      nsym =       2    n1xccc =    2501    ntypat =       5\n")
    return s


def reduced_block(E, Ei):
    s = (" Matrix of third-order derivatives (reduced coordinates)\n before computing the permutations of the "
         "perturbations\n\n     j1       j2       j3              matrix element\n"
         "  dir pert dir pert dir pert           real part           imaginary part\n")
    for a, b, c in IDX:
        s += f"{a + 1:4d}{50:5d}{b + 1:4d}{50:5d}{c + 1:4d}{50:5d}{E[a, b, c]:22.10f}{Ei[a, b, c]:22.10f}\n"
    return s + " \n"


def cart_block(d):
    s = "\n  Non-linear optical susceptibility tensor d (pm/V)\n  in cartesian coordinates\n   i1dir  i2dir  i3dir             d\n"
    for i, j, k in IDX:
        s += f"{i + 1:7d}{j + 1:7d}{k + 1:7d}{d[i, j, k]:21.9f}\n"
    return s + "\n"


def eps_block(e):
    s = ("  Dielectric tensor, in cartesian coordinates,\n     j1       j2             matrix element\n"
         "  dir pert dir pert     real part    imaginary part\n  \n")
    for r in range(3):
        for c in range(3):
            s += f"{r + 1:4d}{50:5d}{c + 1:4d}{50:5d}{e[r][c]:21.10f}{-0.0:21.10f}\n"
        s += "  \n"
    return s


def time_file(peak, rc=0):
    return ("\tCommand being timed: \"abinit\"\n\tElapsed (wall clock) time (h:mm:ss or m:ss): 1:23:45\n"
            f"\tMaximum resident set size (kbytes): {peak // 10}\n\tExit status: {rc}\n"
            f"summed_rss_peak_kB={peak} (15-s samples)\n")


def dfpt_abo(R, nibz, nhalf, ngfft, dF, dP, EF, EP, eps, etot, pspxc="-1012", not_enough=False):
    nk = f"             nkpt1 {nibz:10d}\n" + "".join(f"             nkpt{n} {nhalf:10d}\n" for n in range(2, 9))
    ev = echo(nk, ngfft)
    rng = np.random.default_rng(7)
    s = header(8) + " -outvars: echo values of preprocessed input variables --------\n" + ev + psp_lines(pspxc)
    lat = fmt_lat(R)
    s += ("== DATASET  1 ==================================================================\n"
          "electrons: {nelect:   1.68000000E+02, charge:   0.00000000E+00, occopt:   1.00000000E+00, "
          "tsmear:   1.00000000E-02, }\n" + lat)
    s += "     iter   Etot(hartree)      deltaE(h)  residm     vres2\n"
    for i, x in enumerate((etot + 0.3, etot + 1e-6, etot)):
        s += f" ETOT{i + 1:3d}  {x:.11f}    -1.000E-03 1.000E-10 1.000E-10\n"
    s += (" At SCF step   21       vres2   =  3.30E-19 < tolvrs=  1.00E-18 =>converged.\n" if not not_enough else
          " nstep=  100 was not enough SCF cycles to converge;\n")
    s += ("== DATASET  2 ==================================================================\n" + lat +
          "convergence: {deltae:  0.000E+00, res2:  0.000E+00, residm:  9.970E-23, diffor:  0.000E+00, }\n")
    s += "== DATASET  3 ==================================================================\n" + lat
    s += " At SCF step   16   max residual=  1.00E-22 < tolwfr=  1.00E-22 =>converged.\n" * 3
    s += "== DATASET  4 ==================================================================\n" + lat
    s += " At SCF step   22       vres2   =  4.05E-13 < tolvrs=  1.00E-12 =>converged.\n" * 3 + eps_block(eps)
    s += "== DATASET  5 ==================================================================\n" + lat
    s += " At SCF step    1   max residual=  1.00E-22 < tolwfr=  1.00E-22 =>converged.\n" * 6
    s += "== DATASET  6 ==================================================================\n" + lat
    s += " At SCF step    1   max residual=  1.00E-22 < tolwfr=  1.00E-22 =>converged.\n" * 9
    s += ("== DATASET  7 ==================================================================\n" + lat +
          " --- Third order energy calculation completed --- \n\n" + reduced_block(EF, rng.normal(0, 0.5, (3, 3, 3)))
          + cart_block(dF))
    s += ("== DATASET  8 ==================================================================\n" + lat +
          reduced_block(EP, np.zeros((3, 3, 3))) + cart_block(dP))
    s += (" -outvars: echo values of variables after computation  --------\n" + ev +
          "\n================================================================================\n\n"
          " Calculation completed.\n.Delivered   1 WARNINGs and  44 COMMENTs to log file.\n")
    return s


def anaddb_abo(d, bump=0.0):
    pairs = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
    s = " anaddb (synthetic)\n Non-linear optical coefficients d (pm/V)\n"
    for i in range(3):
        row = [d[i, j, k] for j, k in pairs]
        if i == 2:
            row[2] += bump
        s += "".join(f"{x:12.6f}" for x in row) + "\n"
    return s + "-\n"


def ipa_abo(kind, nkpt=33, etot=None, residm=None, converged=True, pspxc="-1012", fullbz=None):
    ex = "            nband        1020\n           nbdbuf          96\n           tolwfr      1.00000000E-20\n" \
        if kind in ("nscf", "a1") else "            nband          92\n"
    ev = echo(f"             nkpt {nkpt:10d}\n", "96 96 96", ex)
    s = header(1) + " -outvars: echo values of preprocessed input variables --------\n" + ev + psp_lines(pspxc)
    s += ("electrons: {nelect:   1.68000000E+02, charge:   0.00000000E+00, occopt:   1.00000000E+00, "
          "tsmear:   1.00000000E-02, }\n")
    if kind == "gs":
        s += "     iter   Etot(hartree)      deltaE(h)  residm     vres2\n"
        for i, x in enumerate((etot + 0.2, etot)):
            s += f" ETOT{i + 1:3d}  {x:.11f}    -1.000E-03 1.000E-10 1.000E-10\n"
        s += (" At SCF step   19       vres2   =  2.64E-19 < tolvrs=  1.00E-18 =>converged.\n" if converged else
              " nstep=  100 was not enough SCF cycles to converge;\n")
    if kind == "nscf":
        s += f"convergence: {{deltae:  0.000E+00, res2:  0.000E+00, residm:  {residm:.3E}, diffor:  0.000E+00, }}\n"
        if not converged:
            s += "  nstep=    3 was not enough non-SCF iterations to converge;\n"
    if kind == "a1":
        s += f"    nkpt:    {fullbz}\n"
    s += (" -outvars: echo values of variables after computation  --------\n" + ev +
          "\n Calculation completed.\n")
    return s


def chitotre(comp, c1, c2):
    s = (f" #calculated the component:  {comp[0]}  {comp[1]}  {comp[2]}\n #tolerance:    2.000000E-03\n"
         " #broadening:    2.000000E-03Ha\n #scissors shift:    0.000000E+00Ha\n"
         " #energy window:    1.169673E+02eV    4.298469E+00Ha\n # Energy      Tot-Re Chi(-2w,w,w)  Tot-Re Chi(-2w,w,w)\n"
         " # eV          *10^-7 esu        *10^-12 m/V SI units \n # \n")
    for e, c in ((0.008163, c1), (0.016327, c2), (0.024490, 2 * c2 - c1)):
        s += f"       {e:.6f}  {c / 41.88:13.6E}  {c:13.6E}\n"
    return s


def linopt(comp, e1):
    s = (f" #calculated the component:  {comp[0]}  {comp[1]}  of dielectric function\n"
         " #broadening:    0.000000E+00    2.000000E-03\n #scissors shift:    0.000000E+00\n"
         " #energy window:    1.169673E+02eV    4.298469E+00Ha\n\n # Energy(eV)         Im(eps(w))\n"
         "    8.163415E-03    9.910730E-06\n    1.632683E-02    1.982154E-05\n\n # Energy(eV)         Re(eps(w))\n"
         f"    8.163415E-03 {e1:15.6E}\n    1.632683E-02 {e1 * 1.000001:15.6E}\n\n # Energy(eV)         abs(eps(w))\n"
         "    8.163415E-03    3.0E+00\n")
    return s


def runner_log(step, seg, cmd, body, rc=0):
    return (f"[sulfa-runner] 2026-11-29T12:{seg:02d}:00Z host=snlo-s6 env=abinit step={step} segment={seg} restart=0 "
            f"NP=4 cpus=0,1,2,3\n[sulfa-runner] command: {cmd}\n{body}[sulfa-runner] 2026-11-29T12:{seg:02d}:30Z "
            f"exit code {rc}\n")


STAGED_CMD = ("[ \"$(md5sum < \"$(command -v abinit)\" | cut -c1-32)\" = be6b0e900d8b60270cb2c0eaffdc0d72 ] && "
              "echo '...' | md5sum -c --quiet && echo STAGED_MD5_OK || { exit 93; }")


# ---------------------------------------------------------------------------------------------------- model
def model():
    """The invented tensors of the baseline (pm/V; calculation frame; m-symmetric where they should be)."""
    dT = kleinman({"111": 0.35, "122": 0.12, "133": -0.18, "113": 0.41, "223": -0.27, "333": 0.52})
    art = kleinman({"222": 2.5e-4, "112": -1.0e-4, "233": 0.7e-4, "123": 0.5e-4})     # full-route artefact (m-forbidden)
    scale_k = {"k332": 0.98, "k443": 0.996, "k554": 1.0, "k443_ec48": 0.996 * (1 + 2e-5)}
    pead_k = {"k332": 0.90, "k443": 0.95, "k554": 0.975, "k443_ec48": 0.95 * (1 + 2e-5)}
    eps_main = np.array([[2.56, 0.0, 0.27], [0.0, 2.83, 0.0], [0.27, 0.0, 2.57]])
    eps_k = {"k332": eps_main * (1 - 1e-3), "k443": eps_main * (1 - 2e-4), "k554": eps_main,
             "k443_ec48": eps_main * (1 - 2e-4) * (1 + 1e-6)}
    # IPA static d (not Kleinman; m-allowed only), at nband_sum 924; 693 / 462 scaled per component
    dI = {"111": 0.70, "122": 0.26, "133": -0.40, "113": 0.86, "223": -0.58, "212": 0.25, "311": 0.90, "322": -0.55,
          "333": 1.10, "313": -0.37}
    band = {924: 1.0, 693: 1.012, 462: 1.03}
    eps_ipa = {"xx": 3.10, "yy": 3.43, "zz": 3.09, "xz": 0.40, "yz": 0.0, "xy": 0.0}
    return dT, art, scale_k, pead_k, eps_k, dI, band, eps_ipa


def nlopt_fac(R):
    return -3.0 / (2 * abs(np.linalg.det(R))) * 16 * np.pi ** 2 * BOHR_ANG ** 2 * 1e-8 * EPS0 / ECB


def to_red(d, R):
    Minv = np.linalg.inv(R.T / (2 * np.pi))
    return np.einsum("ia,jb,kc,abc->ijk", Minv, Minv, Minv, d)


def build(root, repo, case):
    dT, art, scale_k, pead_k, eps_k, dI, band, eps_ipa = model()
    R = lattice(repo)
    Rz = np.eye(3)
    if case == "frame_rot":   # whole DFPT side in a frame rotated by 5 deg about z: consistent tensors, but the
        cz, sz = np.cos(np.radians(5)), np.sin(np.radians(5))          # mirror is no longer diag(1,-1,1)
        Rz = np.array([[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]])
        R = np.round(R @ Rz.T, 7)
    rot = lambda d: np.einsum("ia,jb,kc,abc->ijk", Rz, Rz, Rz, d)  # noqa: E731
    fac = nlopt_fac(R)
    runs = os.path.join(root, case, "runs")
    os.makedirs(runs)
    inp = os.path.join(repo, "validation/lf_chi2_pilot/inputs_q3_SA_NO3")
    etot = -1234.56789012345
    q = os.path.join(runs, "_queue")
    expect = {"dF": {}, "dP": {}}
    for k, (job, label, nibz, nhalf, ngfft, ranks) in DFPT.items():
        if case == "pending" and k == "k443_ec48":
            continue
        sk = scale_k[k] * (1.04 if (case == "ecut_big" and k == "k443_ec48") else 1.0) * \
            (0.93 if (case == "k_big" and k in ("k443", "k443_ec48")) else 1.0)
        dF = rot(dT * sk + art * (1.0 + 0.1 * list(DFPT).index(k)))
        dP = rot(dT * pead_k[k])
        eps = Rz @ eps_k[k] @ Rz.T
        if case == "eps_xz" and k == "k554":
            eps[0, 2] = eps[2, 0] = eps[0, 2] * 1.006
        EF = to_red(dF / fac, R)
        Y = np.random.default_rng(3).normal(0, 1e-3, (3, 3, 3))
        EF = EF + (Y - np.transpose(Y, (0, 2, 1)))          # zero permutation average: printed d unchanged
        EP = to_red(dP / fac, R)
        if case == "pead_asym" and k == "k554":
            EP = EP.copy()
            EP[0, 0, 0] += 1e-5 * np.abs(EP).max()
        d = os.path.join(runs, "dfpt", job)
        os.makedirs(os.path.join(d, "dfpt"))
        os.makedirs(os.path.join(d, "ddb"))
        txt = dfpt_abo(R, nibz, nhalf, ngfft, dF, dP, EF, EP, eps.tolist(), etot)
        running = case == "main_running" and k == "k554"      # pulled mid-run: DS8 not reached, .time unfinished
        if running:
            txt = txt[:txt.index("== DATASET  8")]
        if case == "nan_dfpt" and k == "k554":                # verifier 29 Nov: one NaN in the DS7 Cartesian d
            old = f"{2:7d}{2:7d}{2:7d}{dF[1, 1, 1]:21.9f}\n"
            assert txt.count(old) == 1
            txt = txt.replace(old, f"{2:7d}{2:7d}{2:7d}{'NaN':>21s}\n")
        open(os.path.join(d, "dfpt", f"{label}.abo"), "w").write(txt)
        shutil.copy(os.path.join(inp, f"{label}.abi"), os.path.join(d, "dfpt", f"{label}.abi"))
        open(os.path.join(d, "dfpt", f"{label}.abi.time"), "w").write(
            "\tCommand being timed: \"abinit\"\n" if running else time_file(25_000_000 if k == "k554" else 9_000_000))
        open(os.path.join(d, "dfpt", f"{label}.abi.log"), "w").write(
            " dataset: 1 , wall: 14:31 [minutes] , cpu: 14:27 [minutes] <<< TIME\n")
        for rt, dd in (("full", dF), ("pead", dP)):
            shutil.copy(os.path.join(inp, f"mrgddb_{label}_{rt}.in"), os.path.join(d, "ddb", f"mrgddb_{label}_{rt}.in"))
            shutil.copy(os.path.join(inp, f"anaddb_{label}_{rt}.abi"), os.path.join(d, "ddb", f"anaddb_{label}_{rt}.abi"))
            if case == "no_anaddb" and k == "k554" and rt == "full":      # verifier 29 Nov: not pulled
                continue
            open(os.path.join(d, "ddb", f"anaddb_{label}_{rt}.abo"), "w").write(
                anaddb_abo(dd, 2e-6 if (case == "anaddb_off" and k == "k554" and rt == "full") else 0.0))
        if case == "memkill" and k == "k554":
            open(os.path.join(d, "dfpt", f"{label}.abi.memkill"), "w").write(
                "2026-11-30T01:00:00Z summed RSS 34500000 kB > MEMLIMIT_KB 34000000: SIGTERM\n")
        exit4 = case == "exit4" and k == "k554"
        jid = f"LFC2-NO3q3-{job}"
        os.makedirs(os.path.join(q, jid, "logs"))
        staged = "" if (case == "no_staged" and k == "k554") else "STAGED_MD5_OK\n"
        open(os.path.join(q, jid, "logs", "step0.seg0.log"), "w").write(runner_log(0, 0, STAGED_CMD, staged))
        open(os.path.join(q, jid, "logs", "step1.seg1.log"), "w").write(runner_log(1, 1, "t0=...; MemAvailable", ""))
        open(os.path.join(q, jid, "logs", "step2.seg2.log"), "w").write(runner_log(
            2, 2, f"MEMLIMIT_KB=34000000 bash {B}/step1.sh abinit {label}.abi dfpt inputs_q3_SA_NO3",
            f"2026-11-29T12:02:00Z start abinit {label}.abi in dfpt (inputs {B}/inputs_q3_SA_NO3, NP={ranks}) "
            f"MEMLIMIT_KB=34000000\n2026-11-29T22:02:00Z end abinit {label}.abi rc={4 if exit4 else 0} wall=10:00:00 "
            "maxrss_kB=1600000\n", rc=4 if exit4 else 0))
        if k == "k443":
            gate = {"peak_kB": {"../dry332/dfpt/q3_k332.abi.time": 9000000, "dfpt/q3_k443.abi.time": 9000000},
                    "nk": [10, 26], "ranks": [5, 5], "target": {"nk": 51, "ranks": 14}, "margin": 1.15,
                    "limit_GB": 32.0, "b_kB_per_rank": 1000000, "p_kB_per_k": 160000.0, "predicted_peak_GB": 22.16,
                    "pass": True}
            open(os.path.join(q, jid, "logs", "step7.seg7.log"), "w").write(runner_log(
                7, 7, f"/usr/bin/python3 -I {B}/mem_extrapolate_q3.py ...", json.dumps(gate) + "\n"))
        json.dump({"state": "done"}, open(os.path.join(q, jid, "status.json"), "w"))
        expect["dF"][k], expect["dP"][k] = dF, dP
    # ---------------- IPA side
    ipa = os.path.join(runs, "ipa", "SA_NO3", "03_abinit_optics")
    os.makedirs(ipa)
    for f in ("gs.abi", "gs_restart.abi", "nscf_ibz.abi", "nscf_ibz_restart.abi", "a1.abi", "optic_ipa_nbs924.in",
              "optic_ipa_nbs693.in", "optic_ipa_nbs462.in"):
        shutil.copy(os.path.join(inp, "ipa/SA_NO3/03_abinit_optics", f), os.path.join(ipa, f))
    t0 = 1.8e9
    e_gs = etot + (2e-8 if case == "gs_energy" else 0.0)
    open(os.path.join(ipa, "gs.abo"), "w").write(ipa_abo("gs", etot=e_gs,
                                                         pspxc="11" if case == "psp_pbe" else "-1012"))
    segs = [("nscf_ibz.abo", "nscf_ibz.abi", 7.4e-10, False), ("nscf_ibz_restart.abo0001", "nscf_ibz_restart.abi", 1.9e-16, False),
            ("nscf_ibz_restart.abo", "nscf_ibz_restart.abi",
             3e-20 if case == "nscf_not_conv" else 9.997e-21, case != "nscf_not_conv")]
    for i, (f, _, rm, cv) in enumerate(segs):
        open(os.path.join(ipa, f), "w").write(ipa_abo("nscf", residm=rm, converged=cv))
        tt = t0 + 3600 * (i + 1) if not (case == "mtime_scrambled" and i == 0) else t0 + 3600 * 9
        os.utime(os.path.join(ipa, f), (tt, tt))
    for f in ("gs.abi", "gs_restart.abi", "nscf_ibz.abi", "nscf_ibz_restart.abi"):
        os.utime(os.path.join(ipa, f), (t0 - 100, t0 - 100))
    os.utime(os.path.join(ipa, "gs.abo"), (t0, t0))
    if case != "pending":
        open(os.path.join(ipa, "a1.abo"), "w").write(ipa_abo("a1", fullbz=100))
        open(os.path.join(ipa, "starspread_A1.txt"), "w").write(
            "a1o_1_EVK.nc: nk 100, stars 33, max eigenvalue spread within a star (bands <= 924) "
            f"{3e-10 if case == 'star' else 0.0:.2e} Ha\n")
    # GSR eigenvalues: occupied 84, gap at k-point 5
    try:
        import h5py
        e = np.zeros((1, 33, 1020))
        for kk in range(33):
            e[0, kk, :84] = np.linspace(-1.0, -0.010 * (1 + 0.01 * kk), 84)
            e[0, kk, 84:] = np.linspace(0.120 + 0.002 * kk, 3.0, 936)
        with h5py.File(os.path.join(ipa, "nscf_ibzo_GSR.nc"), "w") as h:
            h["eigenvalues"] = e
        expect["gap"] = ((e[0, :, 84].min() - e[0, :, 83].max()) * 27.211386245988,
                         ((e[0, :, 84] - e[0, :, 83]).min()) * 27.211386245988)
    except ImportError:
        expect["gap"] = None
    # optic
    expect["dI"] = {}
    for nbs, comps in ((924, ALL18), (693, M10), (462, M10)):
        if case == "pending" and nbs != 924:
            continue
        stem = f"optic_ipa_nbs{nbs}"
        got = {}
        for c in comps:
            v = dI.get(c, 0.0) * band[nbs] * (1.08 if (case == "g10_out" and nbs == 462) else 1.0)
            if c not in dI and case == "ipa_forbidden":
                v = 1e-3
            if case == "sign_flip" and nbs == 924 and c in ("113", "311"):
                v = -v
            if case == "T_near_1":
                v = v * 0.68
            if case == "nan_ipa" and nbs == 924 and c == "123":   # verifier 29 Nov: scissor-0 NaN tie, forbidden comp.
                v = float("nan")
            c1 = 2 * v + 0.004
            c2 = 2 * v + 0.008
            s = chitotre(c, c1, c2)
            r1, r2 = [float(l.split()[2]) for l in s.splitlines()[8:10]]
            got[c] = (2 * r1 - r2) / 2
            for t in OPTIC_TYPES:
                p = os.path.join(ipa, f"{stem}_{int(c[0]):04d}_{int(c[1]):04d}_{int(c[2]):04d}-{t}.out")
                open(p, "w").write(s if t == "ChiTotRe" else f" #calculated the component:  {c[0]}  {c[1]}  {c[2]}\n")
        for n, (i, j) in {"xx": (0, 0), "yy": (1, 1), "zz": (2, 2), "yz": (1, 2), "xz": (0, 2), "xy": (0, 1)}.items():
            open(os.path.join(ipa, f"{stem}_{i + 1:04d}_{j + 1:04d}-linopt.out"), "w").write(
                linopt(f"{i + 1}{j + 1}", eps_ipa[n] if i == j or n == "xz" else 0.0))
        open(os.path.join(ipa, f"{stem}_OPTIC.nc"), "w").write("synthetic")
        open(os.path.join(ipa, f"{stem}.in.log"), "w").write("...\noverall_wall_time:       16197.3\nmpi_procs: 2\n")
        open(os.path.join(ipa, f"{stem}.in.time"), "w").write(time_file(18_000_000))
        expect["dI"][nbs] = got
    for f, pk in (("ab_gs.seg0.log.time", 5_000_000), ("ab_nscf_ibz.seg1.log.time", 24_000_000), ("a1.abi.time", 90_000_000)):
        open(os.path.join(ipa, f), "w").write(time_file(pk))
    # IPA queue logs
    def ipa_job(jid, logs):
        os.makedirs(os.path.join(q, jid, "logs"))
        for name, txt in logs:
            open(os.path.join(q, jid, "logs", name), "w").write(txt)
        json.dump({"state": "done"}, open(os.path.join(q, jid, "status.json"), "w"))
    tree = "STAGED_MD5_OK\nIPA_TREE_OK\n"
    ipa_job("LFC2-NO3q3-ipa_gs", [("step0.seg0.log", runner_log(0, 0, STAGED_CMD, tree +
            "LFC2-NO3q3-ipa_gs: START gs.abi (log ab_gs.seg0.log)\n2026-11-29T12:00:10Z start abinit gs.abi in "
            f"{B}/q3_SA_NO3/ipa/SA_NO3/03_abinit_optics (NP=11) MEMLIMIT_KB=34000000 log ab_gs.seg0.log\n"))])
    nl = []
    for i, (f, inp_, _, _) in enumerate(segs):
        act = "START" if i == 0 else "RESTART"
        nl.append((f"step0.seg{i}.log", runner_log(0, i, STAGED_CMD, tree + f"LFC2-NO3q3-ipa_nscf: {act} {inp_} (log "
                   f"ab_nscf_ibz.seg{i}.log)\n2026-11-29T13:00:10Z start abinit {inp_} in {B}/q3_SA_NO3/ipa/SA_NO3/"
                   f"03_abinit_optics (NP=11) MEMLIMIT_KB=34000000 log ab_nscf_ibz.seg{i}.log\n", rc=75 if i < 2 else 0)))
    nl.append(("step0.seg3.log", runner_log(0, 3, STAGED_CMD, tree + "LFC2-NO3q3-ipa_nscf: done already\n")))
    ipa_job("LFC2-NO3q3-ipa_nscf", nl)
    if case != "pending":
        ipa_job("LFC2-NO3q3-ipa_a1", [("step0.seg0.log", runner_log(0, 0, STAGED_CMD, "STAGED_MD5_OK\n")),
                                      ("step2.seg2.log", runner_log(2, 2, "MEMLIMIT_KB=112000000 bash step1.sh abinit a1.abi",
                                       "2026-11-30T02:00:00Z start abinit a1.abi in . (inputs x, NP=2) MEMLIMIT_KB=112000000\n"))])
        ipa_job("LFC2-NO3q3-ipa_check", [("step0.seg0.log", runner_log(0, 0, "python -I starspread.py", ""))])
    ipa_job("LFC2-NO3q3-ipa_optic", [("step0.seg0.log", runner_log(0, 0, STAGED_CMD, "STAGED_MD5_OK\n")),
                                     ("step2.seg2.log", runner_log(2, 2, "bash step1.sh optic optic_ipa_nbs924.in",
                                      "2026-11-30T05:00:00Z start optic optic_ipa_nbs924.in in . (inputs x, NP=2) "
                                      "MEMLIMIT_KB=30000000\n"))])
    expect["eps_main"], expect["eps_k443"], expect["eps_ipa"] = eps_k["k554"], eps_k["k443"], eps_ipa
    return runs, expect


# ---------------------------------------------------------------------------------------------------- checks
def run_case(AQ, repo, root, case):
    runs, ex = build(root, repo, case)
    qd = [os.path.join(runs, "_queue")]
    doc = AQ.analyse("SA_NO3", runs, os.path.join(runs, "ipa/SA_NO3/03_abinit_optics"), qd, repo)
    json.dump(doc, open(os.path.join(root, case, "OUT.json"), "w"), indent=1)
    return doc, ex


def baseline_checks(doc, ex, repo):
    ok = {}
    rc = lambda a, b, t: abs(a / b - 1) <= t  # noqa: E731
    G, R = doc["gates_pass"], doc["reported"]
    ok["verdict PASS"] = doc["verdict"].startswith("PASS")
    ok["every gate True"] = all(v is True for v in G.values())
    # numerator: projected full route = d_T at main (parity rule) to print precision
    dF = ex["dF"]["k554"]
    num = m_project(dF)
    dI = ex["dI"][924]
    big = np.abs(num).max()
    sel = [c for c in M10 if abs(num[ix(c)]) >= 0.1 * big]
    ok["R1 selection = components >= 10 % (independent)"] = R["R1_R_LF_per_component"]["selected_components_>=10pct_of_largest_DFPT"] == sel
    ok["R1 R_LF per component (1e-7)"] = all(rc(R["R1_R_LF_per_component"]["R_LF"][c], num[ix(c)] / dI[c], 1e-7) for c in sel)
    dIt = np.zeros((3, 3, 3))
    for c, v in dI.items():
        i, j, k = ix(c)
        dIt[i, j, k] = dIt[i, k, j] = v
    kp = (powder_exact(num) / powder_exact(dIt)) ** 0.5
    ok["R2 R_LF,KP = exact 6th-moment average (1e-4)"] = rc(R["R2_powder_and_max_component"]["R_LF_KP"], kp, 1e-4)
    kdp = json.load(open(os.path.join(repo, "validation/lf_chi2_pilot/RESULT_step1_KDPa_mm2.json")))["R_LF"]
    T = kp / kdp["440"]["full_mm2_projected"]["R_LF_KP"]
    r8 = R["R8_section_6_5_test"]
    ok["R8 T_KP = KP / 0.69994 (1e-4)"] = rc(r8["T_KP"], T, 1e-4)
    ok["R8 T^2"] = rc(r8["T_KP_squared_powder_intensity_factor"], T * T, 2e-4)
    ok["R8 statement made iff |T-1| > 0.2"] = (("do not cancel" in r8["statement"]) == (abs(T - 1) > 0.2))
    for n, kn in ((924, "440"), (693, "330"), (462, "220")):
        dn = np.zeros((3, 3, 3))
        for c, v in ex["dI"][n].items():
            i, j, k = ix(c)
            dn[i, j, k] = dn[i, k, j] = v
        tn = (powder_exact(num) / powder_exact(dn)) ** 0.5 / kdp[kn]["full_mm2_projected"]["R_LF_KP"]
        ok[f"R8 T matched {n}/{kn} (1e-4)"] = rc(r8["T_matched_band_fractions"][f"{n}/{kn}"]["T"], tn, 1e-4)
    tp = (powder_exact(m_project(ex["dP"]["k554"])) / powder_exact(dIt)) ** 0.5 / kdp["440"]["pead"]["R_LF_KP"]
    ok["R8 T_PEAD (1e-4)"] = rc(r8["T_PEAD_both"]["T"], tp, 1e-4)
    cm = max([c for c in M10 if abs(abs(num[ix(c)]) - big) <= 1e-9 * big], key=lambda c: abs(dI[c]))
    ok[f"R8 T_max on {cm} / KDP_a d36"] = (r8["T_max"]["component"] == cm and
                                          rc(r8["T_max"]["T"], num[ix(cm)] / dI[cm] / 0.7207383848336762, 1e-7))
    # G4' numbers
    g4 = doc["gates"]["G4p_dfpt_tensor"]["per_run"]["q3_k554"]
    ok["G4'(b) forbidden rel = max|odd-y| / max|d| (1e-6)"] = rc(g4["b_full_forbidden_rel_to_largest"],
                                                                 np.abs(dF - num).max() / np.abs(dF).max(), 1e-6)
    ok["G4'(c) PEAD invariance at print precision (< 1e-8)"] = g4["c_pead_reduced_invariance_rel_max"] < 1e-8
    ok["G4'(c) full route not invariant (> 1e-5, information)"] = g4["c_full_reduced_invariance_rel_max_(information)"] > 1e-5
    ok["G4'(a) ops diag(1,-1,1), projection change <= 1e-12"] = (g4["a_cartesian_ops"] == [[1, -1, 1], [1, 1, 1]] and
                                                                 g4["a_projection_allowed_change_max_rel_per_element"] <= 1e-12)
    ok["reduced -> Cartesian reconstruction <= 2e-9 pm/V (both routes)"] = all(
        v <= 2e-9 for v in g4["reduced_to_cartesian_max_abs_err_pm_per_V_(information)"].values())
    ok["reduced readers agree (own vs g4_review)"] = g4["reduced_readers_agree_(information)"]
    # G8 / G9 / G10 numbers
    g8 = doc["gates"]["G8_k_convergence"]
    d443 = m_project(ex["dF"]["k443"])
    ok["G8 d change = 1/0.996 - 1 for each component"] = all(rc(1 + g8["d_change_rel"][c], num[ix(c)] / d443[ix(c)], 1e-7)
                                                            for c in g8["components"])
    ok["G8 eps change incl. xz"] = all(abs(g8["eps_change_rel"][n] - (1 / (1 - 2e-4) - 1)) < 1e-9 for n in ("xx", "yy", "zz", "xz"))
    g10 = doc["gates"]["G10_ipa_bands_reported"]
    ok["G10 change 462 -> 924 = 1/1.03 - 1"] = abs(g10["change_462_to_924"] - (1 / 1.03 - 1)) < 1e-6
    # R3 / R4 / R5 / R6
    r3 = R["R3_IPA_Kleinman_static"]["924"]
    ok["R3 d15/d31, d24/d32, d12/d26, d13/d35"] = all(rc(r3[lab], dI[a] / dI[b], 1e-9) for lab, a, b in
                                                     (("d15/d31 = d113/d311", "113", "311"), ("d24/d32 = d223/d322", "223", "322"),
                                                      ("d12/d26 = d122/d212", "122", "212"), ("d13/d35 = d133/d313", "133", "313")))
    r4 = R["R4_full_minus_PEAD_and_k_trend"]["q3_k554"]["full_minus_pead_rel"]
    ok["R4 full - PEAD at main = 1/0.975 - 1"] = all(abs(r4[c] - (1 / 0.975 - 1)) < 1e-6 for c in sel)
    r5 = R["R5_LDA_eps_inf_and_gap"]
    ok["R5 eps LDA xx/yy/zz/xz"] = all(abs(r5["eps_LDA_DS4"][n] - ex["eps_main"][i, j]) < 1e-12 for n, (i, j) in
                                       (("xx", (0, 0)), ("yy", (1, 1)), ("zz", (2, 2)), ("xz", (0, 2))))
    ok["R5 PBE reference 2.53539 / 2.79976 / 2.54434 / 0.26806"] = all(
        abs(r5["eps_PBE_sciss0"][n] - v) < 5e-6 for n, v in (("xx", 2.53539), ("yy", 2.79976), ("zz", 2.54434), ("xz", 0.26806)))
    if ex["gap"]:
        ok["R5 LDA gap from GSR (fundamental, direct)"] = (abs(r5["gap_LDA_eV"]["fundamental"] - ex["gap"][0]) < 1e-9 and
                                                          abs(r5["gap_LDA_eV"]["direct_min"] - ex["gap"][1]) < 1e-9)
    r6 = R["R6_R1_LDA_vs_PBE"]["R1_LDA"]
    ok["R6 R1_LDA = (eps_IPA - 1)/(eps_DFPT - 1)"] = all(
        rc(r6[n], (ex["eps_ipa"][n] - 1) / (ex["eps_main"][i, i] - 1), 1e-6) for n, i in (("xx", 0), ("yy", 1), ("zz", 2)))
    r7 = R["R7_gap_evidence_linear"]
    ok["R7 SA_NO3 change -3.96 / -4.57 / -3.68 %, KDP_a -0.63 / -0.89 / -0.78 %"] = (
        [round(100 * r7["this_system"]["change_rel"][n], 2) for n in ("xx", "yy", "zz")] == [-3.96, -4.57, -3.68]
        and [round(100 * r7["KDP_a"]["change_rel"][n], 2) for n in ("xx", "yy", "zz")] == [-0.63, -0.89, -0.78])
    ok["R6 R1_PBE 1.3551 / 1.3417 / 1.3413"] = [round(R["R6_R1_LDA_vs_PBE"]["R1_PBE_sciss0"][n], 4)
                                                for n in ("xx", "yy", "zz")] == [1.3551, 1.3417, 1.3413]
    ipa = doc["ipa"]
    ok["NSCF final segment from the queue log = nscf_ibz_restart.abo"] = ipa["steps"]["nscf"]["final"] == "nscf_ibz_restart.abo"
    ok["G5 diff 0.0"] = doc["gates"]["G5_same_density"]["diff_Ha"] == 0.0
    ok["G7 dry gate read"] = doc["gates"]["G7_memory"]["dry_gate"]["predicted_peak_GB"] == 22.16
    ok["frame stated"] = "x || a, y || b, z = x cross y" in doc["frame"]
    ok["G4'(c) limit status stated (accepted 29 Nov)"] = doc["gates"]["G4p_dfpt_tensor"]["G4c_limit_status"] == "accepted by the owner 29 Nov"
    return ok


CASES = {  # case -> (what must happen)
    "pead_asym": ("G4p_dfpt_tensor", "c"), "anaddb_off": ("G4p_dfpt_tensor", "d"), "frame_rot": ("G4p_dfpt_tensor", "a"),
    "sign_flip": ("G11_sign", None), "memkill": ("G7_memory", None), "exit4": ("G7_memory", None),
    "nscf_not_conv": ("G3_convergence", None),
    "gs_energy": ("G5_same_density", None), "ecut_big": ("G9_ecut", None), "k_big": ("G8_k_convergence", None),
    "star": ("G6_A1_star_spread", None), "psp_pbe": ("G1_pseudopotentials", None),
    "no_staged": ("G1_pseudopotentials", None), "eps_xz": ("G8_k_convergence", None),
}


def main():
    a = sys.argv[1:]
    repo = os.path.abspath(os.path.join(HERE, "..", ".."))
    if "--repo" in a:
        i = a.index("--repo")
        repo = os.path.abspath(a[i + 1])
        a = a[:i] + a[i + 2:]
    if len(a) != 1:
        sys.exit(__doc__)
    root = os.path.abspath(a[0])
    if os.path.exists(root) and os.listdir(root):
        sys.exit(f"STOP: {root} exists and is not empty (nothing is deleted here; give a new folder)")
    os.makedirs(root, exist_ok=True)
    spec = importlib.util.spec_from_file_location("analyse_q3", os.path.join(repo, "validation/lf_chi2_pilot/analyse_q3.py"))
    AQ = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(AQ)
    print(f"analyse_q3.py md5 {md5(os.path.join(repo, 'validation/lf_chi2_pilot/analyse_q3.py'))}, "
          f"selftest_analyse_q3.py md5 {md5(os.path.abspath(__file__))}")
    res = {}
    doc, ex = run_case(AQ, repo, root, "baseline")
    for k, v in baseline_checks(doc, ex, repo).items():
        res[f"baseline: {k}"] = v
    print(json.dumps(AQ.summary(doc), indent=1))
    for case, (gate, sub) in CASES.items():
        d, _ = run_case(AQ, repo, root, case)
        G = d["gates_pass"]
        others = {k: v for k, v in G.items() if k != gate}
        good = G[gate] is False and all(v is True for v in others.values()) and d["verdict"].startswith("FAIL: " + gate)
        if sub:
            g4 = d["gates"]["G4p_dfpt_tensor"]
            good = good and g4[sub] is False and all(g4[x] is True for x in ("a", "c", "d") if x != sub)
        if case == "sign_flip":
            good = good and "R1_R2_R8" in d["reported"] and "R8_section_6_5_test" not in d["reported"]
        if case == "ecut_big":
            good = good and "new design" in d["verdict"]
        res[f"{case}: only {gate}{'(' + sub + ')' if sub else ''} fails"] = good
        if not good:
            print(case, d["verdict"], json.dumps(G))
    d, _ = run_case(AQ, repo, root, "pending")
    G = d["gates_pass"]
    res["pending (no ec48, no 693/462 optic, no A1): INCOMPLETE with G3, G6, G9 pending, nothing False"] = (
        d["verdict"].startswith("INCOMPLETE") and G["G9_ecut"] is None and G["G3_convergence"] is None
        and G["G6_A1_star_spread"] is None and not any(v is False for v in G.values()))
    d, _ = run_case(AQ, repo, root, "main_running")
    G = d["gates_pass"]
    res["main_running (main .abo cut before DS8): INCOMPLETE, G4', G5, G8, G11 pending, parse error noted, nothing False"] = (
        d["verdict"].startswith("INCOMPLETE") and all(G[g] is None for g in ("G4p_dfpt_tensor", "G5_same_density",
                                                                              "G8_k_convergence", "G11_sign"))
        and not any(v is False for v in G.values()) and "q3_k554" in json.dumps(d["notes"]))
    d, _ = run_case(AQ, repo, root, "T_near_1")
    r8 = d["reported"]["R8_section_6_5_test"]
    res["T_near_1: |T-1| <= 0.2, statement not made, verdict PASS"] = (abs(r8["T_KP"] - 1) <= 0.2 and "not made" in r8["statement"]
                                                                       and d["verdict"].startswith("PASS"))
    d, _ = run_case(AQ, repo, root, "g10_out")
    res["g10_out: G10 outside 5 % is reported, verdict still PASS"] = (
        d["verdict"].startswith("PASS") and not d["gates"]["G10_ipa_bands_reported"]["within_limit"])
    d, _ = run_case(AQ, repo, root, "mtime_scrambled")
    res["mtime_scrambled: final NSCF segment still from the queue log, PASS"] = (
        d["verdict"].startswith("PASS") and d["ipa"]["steps"]["nscf"]["final"] == "nscf_ibz_restart.abo"
        and d["ipa"]["steps"]["nscf"]["information_newest_by_mtime"] == "nscf_ibz.abo")
    d, _ = run_case(AQ, repo, root, "ipa_forbidden")
    res["ipa_forbidden: IPA m-forbidden part reported (R3b ~1e-3/1.1), PASS"] = (
        d["verdict"].startswith("PASS") and abs(d["reported"]["R3b_IPA_forbidden_max_rel"]["max_abs_over_largest_allowed"]
                                                - 1e-3 / 1.10) < 1e-6)
    # verifier 29 Nov: NaN must FAIL loudly (before: PASS with T = nan and "statement not made"); missing anaddb
    d, _ = run_case(AQ, repo, root, "nan_ipa")
    G = d["gates_pass"]
    res["nan_ipa (NaN in ChiTotRe 924 123): FAIL G3 only, 924 d not used, no R8"] = (
        d["verdict"].startswith("FAIL: G3_convergence") and G["G3_convergence"] is False
        and all(v is not False for k, v in G.items() if k != "G3_convergence")
        and "d_static" not in d["ipa"]["optic"]["924"] and "R8_section_6_5_test" not in d["reported"])
    d, _ = run_case(AQ, repo, root, "nan_dfpt")
    G = d["gates_pass"]
    res["nan_dfpt (NaN in main DS7 222): FAIL G3 and G4', no crash, no R8"] = (
        d["verdict"].startswith("FAIL") and G["G3_convergence"] is False and G["G4p_dfpt_tensor"] is False
        and "R8_section_6_5_test" not in d["reported"])
    d, _ = run_case(AQ, repo, root, "no_anaddb")
    G = d["gates_pass"]
    res["no_anaddb (main anaddb full .abo not pulled): INCOMPLETE, G4' pending, nothing False"] = (
        d["verdict"].startswith("INCOMPLETE") and G["G4p_dfpt_tensor"] is None
        and not any(v is False for v in G.values()))
    for k, v in res.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    print(f"SELFTEST_SYNTHETIC {'PASS' if all(res.values()) else 'FAIL'} ({sum(res.values())}/{len(res)})")
    sys.exit(0 if all(res.values()) else 1)


if __name__ == "__main__":
    main()
