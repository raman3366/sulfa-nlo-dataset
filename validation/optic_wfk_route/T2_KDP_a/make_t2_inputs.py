#!/usr/bin/env python3
"""T2 inputs (efficiencies.md section 4, D2): production-size KDP_a, reference DFPT chain (R) and the optdriver 8 routes.

usage: python3 make_t2_inputs.py SRC_03_ABINIT_OPTICS_DIR
SRC is the production KDP_a folder systems/KDP_a_Fdd2/03_abinit_optics (make_inputs.py output, md5-identical to the
inputs of the archived v1 production run: k 6x6x6, nband 484 = 440 + 44 buffer, ecut 42). Copied unchanged into
inputs/: gs.abi, nscf_ibz.abi, nscf_fullbz.abi, ddk_{x,y,z}.abi, optic_hse.in (= reference optic_R.in).
Written here (structure, pseudopotentials, ecut, k block and nband taken line by line from those files):
  a1.abi           A1  wfk_task "wfk_optics_fullbz" on nscf_ibzo_WFK (kptopt 1) -> a1o_WFK (full BZ) + a1o_{1,2,3}_EVK.nc
  a2.abi           A2  wfk_task "wfk_ddk" on nscf_fullbzo_WFK (kptopt 3) -> a2o_{1,2,3}_EVK.nc
  a3.abi           A3  wfk_task "wfk_ddk" on nscf_ibzo_WFK (kptopt 1) -> a3o_{1,2,3}_EVK.nc (linear optics only)
  a4_fullbz.abi    A4  wfk_task "wfk_fullbz" on nscf_ibzo_WFK -> a4_fullbzo_WFK (full BZ, double precision, no DDK)
  a4_ddk_{x,y,z}.abi   A4  the reference DFPT DDK inputs reading a4_fullbzo_WFK (outdata a4_ddk_?o)
  optic_R.in       = optic_hse.in (DFPT 1WF files, as production)
  optic_R_evk.in   the same with the DFPT EVK.nc files (production reads 1WF; identical per optic_evk_rerun)
  optic_A1.in, optic_A2.in, optic_A4.in   the same with only the four file names changed
  optic_R_lin.in, optic_A3_lin.in          linear only (num_nonlin_comp 0), DFPT EVK on the full BZ vs A3 on the IBZ
prtevk 1 is required in 10.0.3 (m_ddk.F90: the EVK files are written only then).
"""
import os
import re
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.join(HERE, "inputs")
SRC = sys.argv[1]
os.makedirs(INP, exist_ok=True)
for f in ("gs.abi", "nscf_ibz.abi", "nscf_fullbz.abi", "ddk_x.abi", "ddk_y.abi", "ddk_z.abi", "optic_hse.in"):
    shutil.copyfile(os.path.join(SRC, f), os.path.join(INP, f))


def read(name):
    return open(os.path.join(INP, name)).read()


DROP = re.compile(r"^(outdata_prefix|getden_filepath|getwfk_filepath|iscf|tolwfr|nstep|chkexit)\b.*\n", re.M)


def wfk_input(stem, src, title, task, wfk):
    body = read(src)
    head, rest = body.split("\n\n", 1)                       # make_inputs header comment block, then variables
    rest = DROP.sub("", rest)
    for v in ("kptopt", "ngkpt", "nband", "ecut", "pseudos", "xred"):
        assert re.search(rf"^{v}\b", rest, re.M), (src, v)
    txt = (f"# KDP_a_Fdd2 (production size, T2): route {title}\n"
           f"# made by validation/optic_wfk_route/T2_KDP_a/make_t2_inputs.py from {src} (make_inputs.py output);\n"
           f"# only the optdriver 8 lines replace the NSCF control lines (outdata/getden/getwfk/iscf/tolwfr/nstep/chkexit)\n\n"
           f'outdata_prefix "{stem}o"\ngetwfk_filepath "{wfk}"\noptdriver 8\nwfk_task "{task}"\n'
           "prtevk 1               # required in 10.0.3 for the EVK files\n" + rest)
    open(os.path.join(INP, f"{stem}.abi"), "w").write(txt)


wfk_input("a1", "nscf_ibz.abi", "A1, wfk_optics_fullbz on the IBZ WFK", "wfk_optics_fullbz", "nscf_ibzo_WFK")
wfk_input("a2", "nscf_fullbz.abi", "A2, wfk_ddk on the full-BZ NSCF WFK", "wfk_ddk", "nscf_fullbzo_WFK")
wfk_input("a3", "nscf_ibz.abi", "A3, wfk_ddk on the IBZ WFK (linear optics only)", "wfk_ddk", "nscf_ibzo_WFK")
wfk_input("a4_fullbz", "nscf_ibz.abi", "A4 step 1, wfk_fullbz unfold of the IBZ WFK", "wfk_fullbz", "nscf_ibzo_WFK")

for c in "xyz":
    t = read(f"ddk_{c}.abi")
    assert f'outdata_prefix "ddk_{c}o"' in t and 'getwfk_filepath "nscf_fullbzo_WFK"' in t
    t = t.replace(f'outdata_prefix "ddk_{c}o"', f'outdata_prefix "a4_ddk_{c}o"')
    t = t.replace('getwfk_filepath "nscf_fullbzo_WFK"', 'getwfk_filepath "a4_fullbzo_WFK"')
    t = ("# T2 route A4 step 2: the reference DDK input reading the unfolded a4_fullbzo_WFK instead of nscf_fullbzo_WFK\n"
         "# (made by validation/optic_wfk_route/T2_KDP_a/make_t2_inputs.py; only outdata_prefix and getwfk_filepath changed)\n"
         + t)
    open(os.path.join(INP, f"a4_ddk_{c}.abi"), "w").write(t)

opt = read("optic_hse.in")
ref_files = ("'ddk_xo_1WF49'", "'ddk_yo_1WF50'", "'ddk_zo_1WF51'", "'nscf_fullbzo_WFK'")
for r in ref_files:
    assert r in opt, r


def optic(name, files, linear_only=False):
    t = opt
    for a, b in zip(ref_files, files):
        t = t.replace(a, f"'{b}'")
    if linear_only:
        t2 = re.sub(r" num_nonlin_comp = 18,\n nonlin_comp = [0-9,]+\n", " num_nonlin_comp = 0,\n", t)
        assert t2 != t
        t = t2
    open(os.path.join(INP, name), "w").write(t)


shutil.copyfile(os.path.join(INP, "optic_hse.in"), os.path.join(INP, "optic_R.in"))
EVK = [f"ddk_{c}o_EVK.nc" for c in "xyz"]
optic("optic_R_evk.in", EVK + ["nscf_fullbzo_WFK"])
optic("optic_A1.in", [f"a1o_{i}_EVK.nc" for i in (1, 2, 3)] + ["a1o_WFK"])
optic("optic_A2.in", [f"a2o_{i}_EVK.nc" for i in (1, 2, 3)] + ["nscf_fullbzo_WFK"])
optic("optic_A4.in", [f"a4_ddk_{c}o_1WF{49 + i}" for i, c in enumerate("xyz")] + ["a4_fullbzo_WFK"])
optic("optic_R_lin.in", EVK + ["nscf_fullbzo_WFK"], linear_only=True)
optic("optic_A3_lin.in", [f"a3o_{i}_EVK.nc" for i in (1, 2, 3)] + ["nscf_ibzo_WFK"], linear_only=True)
print("written:", sorted(os.listdir(INP)))
