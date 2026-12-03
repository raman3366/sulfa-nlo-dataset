#!/usr/bin/env python3
"""SA_ClO4 route D2-A2 (Anantha 24 Nov 2026, D1 yes; reports/plan_a_2026-11-17/G1_DRAFT.md §G1.3-G1.6): the one
wfk_ddk input that replaces the three DFPT DDKs of stage A5-A7, on the existing A4 full-BZ WFK of slot s4.

Method of T2 route A2 (validation/optic_wfk_route/T2_KDP_a/make_t2_inputs.py, md5 04e8733e): the make_inputs.py
header block is replaced; only the NSCF control lines (outdata_prefix, getden_filepath, getwfk_filepath, iscf, tolwfr,
nstep, chkexit) are dropped and the optdriver 8 lines are added in their place:
    outdata_prefix "a2o" / getwfk_filepath "nscf_fullbzo_WFK" / optdriver 8 / wfk_task "wfk_ddk" / prtevk 1
Every other line (kptopt 3, ngkpt 7 3 4, nshiftk/shiftk, nband 2228, nbdbuf 204, ecut 42, structure, pseudos, ixc)
is the A4 input stage_a/nb22/SA_ClO4/03_abinit_optics/nscf_fullbz.abi, unchanged and in its order. No ngfft line:
the production grid 60 x 120 x 120 is commensurate with P2_1 (G1.2, g1_star_check.txt), as in A2/A4.

Checks before writing (each stops the script):
  * nscf_fullbz.abi md5 = c9475a39 (stage_a/SUBMIT_ORDER A4; = the A4 archive copy on the Pi);
  * the archived A4 output: nscf_fullbz.abo md5 de205094 (stage_a/make_a5_jobs.py), 'Calculation completed',
    dimensions natom 50 / nkpt 84 / mband 2228 / mpw 44451, ngfft 60 120 120, residm <= 1e-20; eig_check_fullbz.json
    PASS; nscf_fullbzo_GSR.nc md5 1e7e90a7 (A4 MD5SUMS; the optic wfkfile of A8);
  * T2's a2.abi is reproduced byte for byte from T2's nscf_fullbz.abi by the same transform (proof of method);
  * the variables of a2.abi other than the five optdriver 8 lines equal nscf_fullbz.abi's, line for line.
Output (stage_d2/inputs/): a2.abi, INPUTS_MD5.txt (a2.abi + the A4 references), INPUTS_DIFF.txt (unified diff from
nscf_fullbz.abi) and sizes.json (array and wfd sizes of the D2 step from these dimensions; G1.4).
usage (repo root, the Pi): python3 -I stage_d2/make_d2_inputs.py      (standard library only; writes stage_d2/ only)
"""
import difflib
import hashlib
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
SRC = os.path.join(REPO, "stage_a", "nb22", "SA_ClO4", "03_abinit_optics", "nscf_fullbz.abi")
SRC_MD5 = "c9475a390274fec1606a7957c2e9708f"
A4 = "/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/03_abinit_optics_A4"
A4_ABO, A4_ABO_MD5 = f"{A4}/03_abinit_optics/nscf_fullbz.abo", "de205094b003deec2fc50991baa09cb1"
A4_GSR, A4_GSR_MD5 = f"{A4}/03_abinit_optics/nscf_fullbzo_GSR.nc", "1e7e90a71d29fb03af0906fa007ba8f8"
A4_EIG = f"{A4}/_a/eig_check_fullbz.json"
T2 = os.path.join(REPO, "validation", "optic_wfk_route", "T2_KDP_a", "inputs")
OUT = os.path.join(HERE, "inputs")
DROP = re.compile(r"^(outdata_prefix|getden_filepath|getwfk_filepath|iscf|tolwfr|nstep|chkexit)\b.*\n", re.M)
NB, NK, MPW, NATOM = 2228, 84, 44451, 50


def md5b(b):
    return hashlib.md5(b).hexdigest()


def md5f(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def die(m):
    sys.exit(f"[make_d2_inputs] STOP: {m}")


def a2_from(body, title_lines, wfk="nscf_fullbzo_WFK"):
    """T2's wfk_input(): header block replaced, NSCF control lines dropped, optdriver 8 lines first"""
    _, rest = body.split("\n\n", 1)
    rest = DROP.sub("", rest)
    for v in ("kptopt", "ngkpt", "nband", "ecut", "pseudos", "xred"):
        if not re.search(rf"^{v}\b", rest, re.M):
            die(f"{v} missing from the source variables")
    return (title_lines + "\n" f'outdata_prefix "a2o"\ngetwfk_filepath "{wfk}"\noptdriver 8\nwfk_task "wfk_ddk"\n'
            "prtevk 1               # required in 10.0.3 for the EVK files\n" + rest)


def main():
    src = open(SRC).read()
    if md5b(src.encode()) != SRC_MD5:
        die(f"{SRC}: md5 {md5b(src.encode())} != {SRC_MD5} (A4's input)")
    # ---- proof of method: T2's a2.abi from T2's nscf_fullbz.abi
    t2_src = open(os.path.join(T2, "nscf_fullbz.abi")).read()
    t2_title = ("# KDP_a_Fdd2 (production size, T2): route A2, wfk_ddk on the full-BZ NSCF WFK\n"
                "# made by validation/optic_wfk_route/T2_KDP_a/make_t2_inputs.py from nscf_fullbz.abi (make_inputs.py "
                "output);\n# only the optdriver 8 lines replace the NSCF control lines (outdata/getden/getwfk/iscf/"
                "tolwfr/nstep/chkexit)\n")
    if a2_from(t2_src, t2_title) != open(os.path.join(T2, "a2.abi")).read():
        die("the transform does not reproduce T2's a2.abi from T2's nscf_fullbz.abi")
    # ---- A4 references (archived on the Pi)
    if md5f(A4_ABO) != A4_ABO_MD5:
        die(f"{A4_ABO}: md5 != {A4_ABO_MD5}")
    abo = open(A4_ABO).read()
    dims = re.search(r"^dimensions: \{natom: (\d+), nkpt: (\d+), mband: (\d+), .*mpw: (\d+), \}", abo, re.M)
    if not dims or tuple(int(x) for x in dims.groups()) != (NATOM, NK, NB, MPW):
        die(f"A4 dimensions {dims and dims.groups()}")
    if "Calculation completed" not in abo or not re.search(r"ngfft\s+60\s+120\s+120", abo):
        die("A4 abo: not completed or ngfft not 60 120 120")
    resid = [float(x.replace("E", "e")) for x in re.findall(r"residm:\s+([0-9.E+-]+)", abo)]
    if not resid or resid[-1] > 1e-20:
        die(f"A4 residm {resid[-1:]} > 1e-20")
    eig = json.load(open(A4_EIG))
    if eig.get("verdict") != "PASS":
        die(f"A4 eig_check verdict {eig.get('verdict')}")
    if md5f(A4_GSR) != A4_GSR_MD5:
        die(f"{A4_GSR}: md5 != {A4_GSR_MD5}")
    if md5f(os.path.join(A4, "03_abinit_optics", "nscf_fullbz.abi")) != SRC_MD5:
        die("the A4 archive's nscf_fullbz.abi differs from stage_a's")
    # ---- a2.abi
    title = ("# SA_ClO4 (nb22, 2228 bands = 2024 + nbdbuf 204): route D2-A2, wfk_ddk on the A4 full-BZ NSCF WFK\n"
             "# made by stage_d2/make_d2_inputs.py from stage_a/nb22/SA_ClO4/03_abinit_optics/nscf_fullbz.abi (md5 "
             f"{SRC_MD5[:8]}),\n# T2's route-A2 method: only the optdriver 8 lines replace the NSCF control lines "
             "(outdata/getden/getwfk/iscf/tolwfr/nstep/chkexit)\n")
    a2 = a2_from(src, title)
    # every non-optdriver variable line of a2.abi = the source's, in order
    keep = [l for l in src.split("\n\n", 1)[1].splitlines() if not DROP.match(l + "\n")]
    body = a2.split("prtevk 1               # required in 10.0.3 for the EVK files\n", 1)[1].splitlines()
    if body != keep:
        die("a2.abi body differs from the kept source lines")
    for want in ("kptopt 3", "ngkpt 7 3 4", "nband 2228", "nbdbuf 204", "ecut 42", "ixc 11"):
        if not re.search(rf"^{re.escape(want)}\b", a2, re.M):
            die(f"a2.abi lacks '{want}'")
    if re.search(r"^ngfft", a2, re.M):
        die("a2.abi must not set ngfft")
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "a2.abi"), "w") as f:
        f.write(a2)
    diff = "".join(difflib.unified_diff(src.splitlines(True), a2.splitlines(True),
                                        "stage_a/nb22/SA_ClO4/03_abinit_optics/nscf_fullbz.abi", "stage_d2/inputs/a2.abi"))
    with open(os.path.join(OUT, "INPUTS_DIFF.txt"), "w") as f:
        f.write(diff)
    a2md5 = md5b(a2.encode())
    with open(os.path.join(OUT, "INPUTS_MD5.txt"), "w") as f:
        f.write(f"{a2md5}  a2.abi  (source nscf_fullbz.abi {SRC_MD5})\n"
                f"{A4_GSR_MD5}  nscf_fullbzo_GSR.nc  (A4, s4 03_abinit_optics; archive {A4_GSR})\n"
                f"{A4_ABO_MD5}  nscf_fullbz.abo  (A4; archive {A4_ABO})\n")
    gib = 2 ** 30
    arr = 48 * NB * NB * NK
    wfd = 2 * 4 * MPW * NB * NK            # m_wfd u(G): 2 x gwpc (4, single precision) x mpw x (b,k) states
    sizes = {"what": "D2-A2 sizes from the A4 dimensions (G1_DRAFT §G1.4; est. per rank = coefficient x array + wfd/R)",
             "nband": NB, "nkpt": NK, "mpw": MPW,
             "dipoles_elements_6nb2nk": 6 * NB * NB * NK, "int32_max": 2 ** 31 - 1,
             "dipoles_elements_over_int32": round(6 * NB * NB * NK / (2 ** 31 - 1), 4),
             "dipoles_elements_wrapped_int32": ((6 * NB * NB * NK + 2 ** 31) % 2 ** 32) - 2 ** 31,
             "array_48Bnb2nk_GiB": round(arr / gib, 3), "wfd_total_GiB": round(wfd / gib, 3),
             "evk_file_GB_each_est": round(16 * NB * NB * NK / 1e9, 2),
             "bound_per_rank_GiB_at_coef_5.14": {str(r): round((5.14 * arr + wfd / r) / gib, 1) for r in (1, 2, 3, 4, 5)},
             # VERIFIER fix 24 Nov 2026: + 1 array at 4 ranks (rank 2 of MPICH's binomial reduce holds tmp_buf and the
             # recvbuf copy); gate limit min(520, 551 - 30 MemAvailable stop floor - 6) = 515 (stage_d2/vm/p1_gate.py)
             "bound_total_GiB_at_coef_5.14": {str(r): round(((r * 5.14 + (1 if r == 4 else 0)) * arr + wfd) / gib, 1)
                                              for r in (3, 4)},
             "kloop_phase_total_GiB_est": {str(r): round((r * (2 * arr + arr / 12) + wfd) / gib, 1) for r in (3, 4)},
             "kloop_note": "k loop: dipoles + vmat (CALLOC, touched) + distrib_mat (4 B nb^2 nk) per rank + wfd share",
             "gate_limit_GiB": 515, "a2_md5": a2md5}
    with open(os.path.join(OUT, "sizes.json"), "w") as f:
        json.dump(sizes, f, indent=1)
        f.write("\n")
    print(f"a2.abi md5 {a2md5}; A4 checks PASS (dims {NATOM}/{NK}/{NB}/{MPW}, ngfft 60 120 120, residm {resid[-1]:.3e}, "
          f"eig_check PASS, GSR {A4_GSR_MD5[:8]}); T2 a2.abi reproduced")
    print(f"dipoles elements {sizes['dipoles_elements_6nb2nk']:,} = {sizes['dipoles_elements_over_int32']} x int32 max; "
          f"array {sizes['array_48Bnb2nk_GiB']} GiB, wfd {sizes['wfd_total_GiB']} GiB; bound at 5.14: "
          f"4 ranks {sizes['bound_total_GiB_at_coef_5.14']['4']} GiB, 3 ranks {sizes['bound_total_GiB_at_coef_5.14']['3']} GiB")


if __name__ == "__main__":
    main()
