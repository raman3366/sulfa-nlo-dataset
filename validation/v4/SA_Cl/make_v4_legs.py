#!/usr/bin/env python3
"""V4 SA_Cl: inputs of the production A3 step and of the V4-C acceptance legs (reports/V4_PLAN_DRAFT_2026-11-17.md
§3 and §5; lead's decisions of 17 Nov 19:45 IST: route A3, SA_Cl first on s3 as c2d-highmem-8).

usage (Pi, repository root):  python3 validation/v4/SA_Cl/make_v4_legs.py [--force]

SRC = stage_v4/nb6/SA_Cl/03_abinit_optics (make_inputs.py output of stage_v4/make_v4_inputs.sh: nband 1796 = 1632 +
164 buffer, k 5x4x1, ecut 42, default ngfft 90 90 360). Nothing is typed by hand: the structure, pseudopotentials, ecut
and k block are the make_inputs.py lines, copied; only the lines named below are replaced (each replacement is asserted).
Written to validation/v4/SA_Cl/inputs/ (+ INPUTS_MD5.txt):

  production (6 x nocc), read by nothing in V4-C except A3_prod:
    a3.abi            A3: wfk_task "wfk_ddk" on nscf_ibzo_WFK (kptopt 1, 1796 bands) -> a3o_{1,2,3}_EVK.nc
                      (T2's make_t2_inputs.py recipe: the optdriver 8 lines replace the NSCF control lines)
  V4-C reference band count nb_ref = round_up4(1.5 x nocc) + round_up4(max(8, 0.1 x that)) = 408 + 44 = 452,
  nbs_ref = 408 (the make_inputs.py band rule at f = 1.5; draft §5):
    c1.abi            C1: kptopt-1 NSCF at 452 bands, seeded from the production nscf_ibzo_WFK (same k list; ABINIT
                      reads the first 452 bands), getden gso_DEN, tolwfr 1e-20, nstep 200 (one-shot) -> c1o_WFK
    r_nscf.abi        R: kptopt-2 NSCF at 452 bands from c1o_WFK (= nscf_fullbz.abi of make_inputs.py with the band
                      lines, getwfk and nstep 200) -> rnscfo_WFK
    r_ddk_{x,y,z}.abi R: the make_inputs.py DFPT DDK inputs (nstep 1, nline 0, prtwf 3) on rnscfo_WFK, 452 bands
                      -> r_ddk_?o_1WF50{5,6,7} + r_ddk_?o_EVK.nc
    a3ref.abi         A3_ref: wfk_ddk on c1o_WFK (452 bands) -> a3refo_{1,2,3}_EVK.nc
    a1ref.abi         A1_ref: wfk_optics_fullbz on c1o_WFK -> a1refo_WFK (full BZ) + a1refo_{1,2,3}_EVK.nc
  optic (linear only; template optic_pbe.in of make_inputs.py: scissor 0, broadening 0.002, 6 components;
  only the four file names and nband_sum 1632 -> 408 change):
    optic_R.in        R 1WF files + rnscfo_WFK (the protocol of record, as production reads 1WF)
    optic_A3ref.in    a3refo EVK + c1o_WFK
    optic_A1ref.in    a1refo EVK + a1refo_WFK
    optic_A3prod_gsr.in  production a3o EVK (1796 bands) at nband_sum 408 + nscf_ibzo_GSR.nc
    optic_A3prod_wfk.in  the same with nscf_ibzo_WFK (V4-C item 6: GSR and WFK give identical output)
"""
import hashlib
import json
import math
import os
import re
import shutil
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
SRC = os.path.join(REPO, "stage_v4", "nb6", "SA_Cl", "03_abinit_optics")
INFO = os.path.join(REPO, "stage_v4", "nb6", "SA_Cl", "system_info.json")
OUT = os.path.join(HERE, "inputs")
TAG = "# V4 SA_Cl (validation/v4/SA_Cl/make_v4_legs.py, from stage_v4/nb6/SA_Cl/03_abinit_optics/{src})"


def round_up4(x):
    """as scripts/make_inputs.py"""
    return int(math.ceil(Fraction(x).limit_denominator(10**6) / 4) * 4)


def read(name):
    return open(os.path.join(SRC, name)).read()


def sub1(text, old, new, what):
    """replace exactly one occurrence (asserted)"""
    n = text.count(old)
    assert n == 1, f"{what}: {old!r} found {n} times"
    return text.replace(old, new)


def body(text):
    """the make_inputs.py header comment block (up to the first blank line) and the rest"""
    head, rest = text.split("\n\n", 1)
    assert head.startswith("# "), head[:60]
    return rest


DROP = re.compile(r"^(outdata_prefix|getden_filepath|getwfk_filepath|iscf|tolwfr|nstep|chkexit)\b.*\n", re.M)


def wfk_input(stem, rest, title, task, wfk, src):
    """T2 recipe (make_t2_inputs.py): only the optdriver 8 lines replace the NSCF control lines"""
    r = DROP.sub("", rest)
    for v in ("kptopt", "ngkpt", "nband", "nbdbuf", "ecut", "pseudos", "xred"):
        assert re.search(rf"^{v}\b", r, re.M), (stem, v)
    return (f"{TAG.format(src=src)}: {title}\n# only the optdriver 8 lines replace the NSCF control lines "
            f"(outdata/getden/getwfk/iscf/tolwfr/nstep/chkexit), as T2\n\n"
            f'outdata_prefix "{stem}o"\ngetwfk_filepath "{wfk}"\noptdriver 8\nwfk_task "{task}"\n'
            "prtevk 1               # required in 10.0.3 for the EVK files\n" + r)


def main():
    force = "--force" in sys.argv[1:]
    if os.path.exists(OUT) and not force:
        sys.exit(f"STOP: {OUT} exists (--force rewrites it; only while no V4-SA_Cl job is queued or running)")
    info = json.load(open(INFO))
    nocc = info["electrons"]["abinit"]["nocc"]
    nb, nbuf = info["nband"]["abinit_optics"], info["nband"]["abinit_nbdbuf"]
    nbc = info["nband"]["abinit_optics_converged"]
    assert (nocc, nb, nbuf, nbc) == (272, 1796, 164, 1632), (nocc, nb, nbuf, nbc)
    nbs_ref = round_up4(Fraction("1.5") * nocc)                       # 408
    nbuf_ref = round_up4(max(8, Fraction(nbs_ref, 10)))            # 44 (make_inputs.py: round_up4(max(8, nb_conv/10)))
    nb_ref = nbs_ref + nbuf_ref                           # 452
    assert (nbs_ref, nbuf_ref, nb_ref) == (408, 44, 452)
    if os.path.exists(OUT):
        shutil.rmtree(OUT)                                # only our own generated folder (--force)
    os.makedirs(OUT)
    files = {}
    band_old, band_ref = f"nband {nb}\nnbdbuf {nbuf}\n", f"nband {nb_ref}\nnbdbuf {nbuf_ref}\n"

    ibz = body(read("nscf_ibz.abi"))
    assert 'getwfk_filepath "gso_WFK"' in ibz and "nstep 3\n" in ibz and "kptopt 1\n" in ibz
    # production A3 (1796 bands)
    files["a3.abi"] = wfk_input("a3", ibz, "A3 production, wfk_ddk on the IBZ WFK (linear optics only), 1796 bands",
                                "wfk_ddk", "nscf_ibzo_WFK", "nscf_ibz.abi")
    # C1
    c1 = sub1(ibz, 'outdata_prefix "nscf_ibzo"', 'outdata_prefix "c1o"', "c1")
    c1 = sub1(c1, 'getwfk_filepath "gso_WFK"', 'getwfk_filepath "nscf_ibzo_WFK"', "c1")
    c1 = sub1(c1, band_old, band_ref, "c1")
    c1 = sub1(c1, "nstep 3\n", "nstep 200\n", "c1")
    files["c1.abi"] = (f"{TAG.format(src='nscf_ibz.abi')}: V4-C leg C1, kptopt-1 NSCF at nb_ref {nb_ref} "
                       f"({nbuf_ref} buffer)\n# seeded from the production IBZ WFK (1796 bands; the first {nb_ref} are "
                       "read); changed: outdata_prefix, getwfk_filepath, nband/nbdbuf, nstep 3 -> 200 (one-shot)\n\n"
                       + c1)
    # A3_ref, A1_ref on C1
    files["a3ref.abi"] = wfk_input("a3ref", c1, f"V4-C leg A3_ref, wfk_ddk on c1o_WFK ({nb_ref} bands)", "wfk_ddk",
                                   "c1o_WFK", "nscf_ibz.abi via c1.abi")
    files["a1ref.abi"] = wfk_input("a1ref", c1, f"V4-C leg A1_ref, wfk_optics_fullbz on c1o_WFK ({nb_ref} bands)",
                                   "wfk_optics_fullbz", "c1o_WFK", "nscf_ibz.abi via c1.abi")
    # R: kptopt-2 NSCF + DFPT DDK
    fb = body(read("nscf_fullbz.abi"))
    assert "kptopt 2\n" in fb
    r = sub1(fb, 'outdata_prefix "nscf_fullbzo"', 'outdata_prefix "rnscfo"', "r_nscf")
    r = sub1(r, 'getwfk_filepath "nscf_ibzo_WFK"', 'getwfk_filepath "c1o_WFK"', "r_nscf")
    r = sub1(r, band_old, band_ref, "r_nscf")
    r = sub1(r, "nstep 3\n", "nstep 200\n", "r_nscf")
    files["r_nscf.abi"] = (f"{TAG.format(src='nscf_fullbz.abi')}: V4-C leg R, kptopt-2 NSCF at nb_ref {nb_ref}\n"
                           "# changed: outdata_prefix, getwfk_filepath (c1o_WFK), nband/nbdbuf, nstep 3 -> 200\n\n" + r)
    for i, c in enumerate("xyz"):
        d = body(read(f"ddk_{c}.abi"))
        d = sub1(d, f'outdata_prefix "ddk_{c}o"', f'outdata_prefix "r_ddk_{c}o"', f"r_ddk_{c}")
        d = sub1(d, 'getwfk_filepath "nscf_fullbzo_WFK"', 'getwfk_filepath "rnscfo_WFK"', f"r_ddk_{c}")
        d = sub1(d, band_old, band_ref, f"r_ddk_{c}")
        assert "nstep 1\nnline 0\nprtwf 3" in d
        files[f"r_ddk_{c}.abi"] = (f"{TAG.format(src=f'ddk_{c}.abi')}: V4-C leg R, DFPT DDK {c} at nb_ref {nb_ref}\n"
                                   "# changed: outdata_prefix, getwfk_filepath (rnscfo_WFK), nband/nbdbuf\n\n" + d)
    # optic
    opt = read("optic_pbe.in")
    ref_files = ("'ddk_xo_1WF505'", "'ddk_yo_1WF506'", "'ddk_zo_1WF507'", "'nscf_fullbzo_WFK'")
    for x in ref_files:
        assert opt.count(x) == 1, x
    assert opt.count(f"nband_sum  = {nbc}\n") == 1 and "num_nonlin_comp = 0," in opt and "scissor    = 0.0000000000" in opt

    def optic(names):
        t = opt
        for a, b in zip(ref_files, names):
            t = t.replace(a, f"'{b}'")
        return t.replace(f"nband_sum  = {nbc}\n", f"nband_sum  = {nbs_ref}\n")
    files["optic_R.in"] = optic([f"r_ddk_{c}o_1WF{505 + i}" for i, c in enumerate("xyz")] + ["rnscfo_WFK"])
    files["optic_A3ref.in"] = optic([f"a3refo_{i}_EVK.nc" for i in (1, 2, 3)] + ["c1o_WFK"])
    files["optic_A1ref.in"] = optic([f"a1refo_{i}_EVK.nc" for i in (1, 2, 3)] + ["a1refo_WFK"])
    files["optic_A3prod_gsr.in"] = optic([f"a3o_{i}_EVK.nc" for i in (1, 2, 3)] + ["nscf_ibzo_GSR.nc"])
    files["optic_A3prod_wfk.in"] = optic([f"a3o_{i}_EVK.nc" for i in (1, 2, 3)] + ["nscf_ibzo_WFK"])
    md5 = []
    for name in sorted(files):
        with open(os.path.join(OUT, name), "w") as f:
            f.write(files[name])
        md5.append(f"{hashlib.md5(files[name].encode()).hexdigest()}  {name}")
    src_md5 = [f"{hashlib.md5(open(os.path.join(SRC, n), 'rb').read()).hexdigest()}  {n}" for n in
               ("nscf_ibz.abi", "nscf_fullbz.abi", "ddk_x.abi", "ddk_y.abi", "ddk_z.abi", "optic_pbe.in", "gs.abi")]
    with open(os.path.join(HERE, "INPUTS_MD5.txt"), "w") as f:
        f.write("# validation/v4/SA_Cl/inputs (make_v4_legs.py)\n" + "\n".join(md5) + "\n"
                "# sources: stage_v4/nb6/SA_Cl/03_abinit_optics\n" + "\n".join(src_md5) + "\n")
    print(f"nb_ref {nb_ref} (nbs_ref {nbs_ref} + {nbuf_ref}); written: {sorted(files)}")


if __name__ == "__main__":
    main()
