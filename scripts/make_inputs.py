#!/usr/bin/env python3
"""Generate the QE / ABINIT(+optic) / DFPT / phonon (/ CP2K) inputs for one crystal of the sulfanilamide-salt NLO
study, one restartable step per input file (PLAN.md rev. 3.1 sections 4.4, 6; HANDOVER Stage 0.7).

usage (PS = --pseudo-dir $ESPRESSO_PSEUDO --nc-dir $ABI_PSPDIR; both folders are required unless --no-pseudo-check):
  python3 scripts/make_inputs.py CIF --name SA_H2PO4 [--root systems] PS [--extras]
  python3 scripts/make_inputs.py structures/ordered/KDP_c_midH.cif --name KDP_c_midH --csv-id KDP --no-h-normalise PS
  python3 scripts/make_inputs.py systems/SA_H2PO4/01_qe_relax/relax_fixedcell.out --name SA_H2PO4 --from-relaxed PS \
          [--scissor-ha X]
  python3 scripts/make_inputs.py systems/SA_H2PO4/01_qe_relax/relax_fixedcell.out --name SA_H2PO4 --vc-start PS
  python3 scripts/make_inputs.py CIF --name SA_H2PO4 --list-qmeshes          (commensurate HSE q-meshes; writes nothing)
  PLAN 6.2/6.3 check inputs: --hse-q-test Q1 Q2 Q3, --hse-ecutfock 560, --hse-nc-dir DIR, --kptopt3-check,
          --optic-broadening 0.001 --optic-broadening 0.004, --optic-nband-sum N, --optic-nband-sum-scan N1,N2,...
          (all recorded in system_info.json; Stage 3 convergence variants: --root conv/<tag>, see conv/README.md
          and scripts/make_conv_series.py)

Structure and cell
  * A CIF (COD download or a P1 model CIF from structures/ordered) or any ASE-readable file. Partial occupancy stops.
  * X-H bonds are set to neutron-normalised lengths (C 1.083, N 1.009, O 0.983 A) unless --no-h-normalise
    (use it for neutron structures such as the KDP models; an H with two nearly equidistant partners stops).
  * Centred cells (C, A, B, I, F) are reduced to the primitive cell for BOTH codes (ABINIT stops on non-primitive
    cells, chkprim = 1). The primitive vectors are written in the SAME Cartesian frame as the conventional cell
    (x || a, y in the a-b plane, z = x cross y), so tensors from either cell are in the conventional frame.
    system_info.json records the frame, the conventional <-> primitive transformation and, for the KDP Fdd2 model,
    the rotation to the tetragonal frame (read from structures/ordered/kdp_models.json).
  * k-meshes are computed on the cell actually used, from the spacing of its lattice planes:
    n_i = ceil(L |b_i|), b_i = reciprocal vectors without 2 pi (|b_i| = 1/d_i), so the k spacing |b_i|/n_i is at most
    1/L in every direction, also for the slanted primitive cells. L = 20 A (scf), 40 A (dos), --kdens-optics (30 A).
    A mesh that is not invariant under the crystal's point group is made invariant by raising (never lowering) the
    coupled divisions; both values, the spacing reached and N_k x V are recorded.

Steps written (one input per step; order and dependencies are in system_info.json "steps")
  00_structure/       reference structure (calculation cell, same atom order as every input) + conventional cell
  01_qe_relax/        relax_fixedcell.in; vc_relax.in only in --vc-start mode (from the accepted fixed-cell geometry);
                      relax_optb88.in only with --relax-optb88 (PLAN.md Stage 1 fallback, optional step qe_relax_optb88)
  02_qe_electronic/   scf.in, nscf_dos.in, projwfc.in, bands.in, bands_pp.in, nscf_kopt.in, hse_gap.in
                      [hse_gap_q*.in, hse_gap_ecutfock*.in, scf_nc_pbe.in + hse_gap_nc.in: PLAN 6.2 checks]
  03_abinit_optics/   gs.abi, nscf_ibz.abi, nscf_fullbz.abi, ddk_{x,y,z}.abi, optic_*.in, *_restart.abi
                      [chunks/cNN/ with --kchunks N > 1; kptopt3_check/ with --kptopt3-check]
  04_phonons/         scf_ph.in, d3hess.in, ph_gamma.in, ph_eps_lrpa.in, ph_eps_lnoloc.in, dynmat.in, ph_*_recover.in
  (every SCF-type pw.x input <stem>.in - relax, vc-relax, scf, HSE - also gets <stem>.restart.in, the same input
   with restart_mode='restart'; nscf/bands inputs have no max_seconds and no restart twin: system_info qe.restart)
  05_abinit_dfpt_eps/ nscf_half.abi, ddk_{x,y,z}.abi, link_ddk.sh, efield_{x,y,z}_{sciss0,hse}.abi, *_restart.abi,
                      mrgddb_{sciss0,hse}.in, anaddb_eps_{sciss0,hse}.abi
  06_cp2k_aimd/       only with --extras (AIMD, reviewers' request only)
  abinit_restart.py   decides how an ABINIT step resumes (DONE / START / RESTART / RERUN; system_info abinit.restart)
  Inputs recorded by an earlier run that this run does not write again are moved to stale_<date>/ (never deleted).

Modes
  (default)       from a CIF/model: writes everything (02-05 from the input geometry: for set-up and calibration only)
  --from-relaxed  regenerate 02-05 from a relaxed geometry (pw.x output or any ASE file); never touches 00/01
  --vc-start      write only 01_qe_relax/vc_relax.in, starting from the given (accepted fixed-cell) geometry
  --relax-optb88  (with a CIF/model run) also write 01_qe_relax/relax_optb88.in: the fixed-cell relaxation of
                  relax_fixedcell.in with optB88-vdW (input_dft='vdw-df-obk8', no D3), prefix <NAME>_optb88, the
                  PLAN.md Stage 1 / HANDOVER Stage 1 fallback functional (system_info qe.relax_optb88)
  --from-relaxed --ph-nosym --only-ph-scf   on the system's recorded --from-relaxed command: write ONLY
                  04_phonons/scf_ph.in (+ twin) with nosym = .true. (ph.x 'FFT grid incompatible with symmetry' on the
                  KDP_a/KDP_c primitive cells, 18 Nov 2026) and record files md5, phonons.nosym and history; stops
                  unless the command without --ph-nosym reproduces the recorded scf_ph.in and twin exactly
  --relax-optb88 --only-optb88   on the system's recorded initial CIF command: write ONLY relax_optb88.in (+ twin)
                  into the existing system and add it to system_info.json (files, steps, history, geometry_per_stage,
                  qe.relax_optb88); every other file stays as it is. Stops unless the command reproduces the
                  recorded relax_fixedcell.in, its twin and the pseudopotential md5s exactly

Pseudopotentials (HANDOVER section 8, pitfall 7: names and valences are read from the files)
  --pseudo-dir    SSSP UPF folder: file names are matched per element and z_valence is read from each file
  --nc-dir        PseudoDojo psp8 folder: file names matched per element (K-sp.psp8 is accepted), zion read
                  Both folders are required, e.g. --pseudo-dir $ESPRESSO_PSEUDO --nc-dir $ABI_PSPDIR (set by the VM runner's job_env, vm/setup.sh).
  --no-pseudo-check   explicit opt-out when no folders exist: the expected file names (SSSP 1.3.0 efficiency PBE;
                  PseudoDojo NC-SR v0.4 PBE standard), valences and published md5s are recorded, unchecked
Run with -h for all options.
"""
import argparse, csv, hashlib, json, math, os, re, subprocess, sys, warnings
from datetime import date, datetime, timezone
from fractions import Fraction
import numpy as np
import ase
from ase.io import read, write
from ase.data import atomic_masses, atomic_numbers
from ase.neighborlist import neighbor_list
import spglib

warnings.filterwarnings("ignore", message="crystal system .* is not interpreted")  # ASE CIF note; expansion checked
warnings.filterwarnings("ignore", message=".*OLD_ERROR_HANDLING.*")               # spglib 2.x deprecation note

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HA_EV = 27.211386245988          # eV per Hartree, CODATA 2018 (NIST); used only to convert eV inputs/variants to Ha

# ---------------------------------------------------------------- element data
Z = {"H": 1, "C": 6, "N": 7, "O": 8, "P": 15, "S": 16, "Cl": 17, "K": 19}
# Expected pseudopotentials (used for --no-pseudo-check and to compare md5s of the files found):
# SSSP 1.3.0 efficiency PBE (doi:10.24435/materialscloud:f3-ym): file names and md5 from SSSP_1.3.0_PBE_efficiency.json
#   (md5 3153c4b20fc90a44fba0236627525644); z_valence read from the UPF files of the md5-checked tarball on 28 Oct 2026.
SSSP_EXPECTED = {
    "H": ("H.pbe-rrkjus_psl.1.0.0.UPF", 1, "f52b6d4d1c606e5624b1dc7b2218f220"),
    "C": ("C.pbe-n-kjpaw_psl.1.0.0.UPF", 4, "5d2aebdfa2cae82b50a7e79e9516da0f"),
    "N": ("N.pbe-n-radius_5.UPF", 5, "16739722b17309cd8fe442a2ace49922"),
    "O": ("O.pbe-n-kjpaw_psl.0.1.UPF", 6, "0234752ac141de4415c5fc33072bef88"),
    "P": ("P.pbe-n-rrkjus_psl.1.0.0.UPF", 5, "8b930f418f0a4573dca56cd030ffe088"),
    "S": ("s_pbe_v1.4.uspp.F.UPF", 6, "88d86576ff6df21479756cfb9bdac1df"),
    "Cl": ("cl_pbe_v1.4.uspp.F.UPF", 7, "fc6f6913ecf08c9257cb748ef0700058"),
    "K": ("K.pbe-spn-kjpaw_psl.1.0.0.UPF", 9, "7d58810084cac21f60fbe77ea2b688fd")}
# PseudoDojo NC-SR v0.4 PBE standard, github.com/PseudoDojo/ONCVPSP-PBE-PDv0.4 commit 134d757: md5 from standard.djson
#   (reference/plan_research_2026-10-28/plan_software_result.json); zion from line 2 of each psp8 file.
DOJO_EXPECTED = {
    "H": ("H.psp8", 1, "20698c48a21fe3532638b4d685fd1c8b"), "C": ("C.psp8", 4, "8af239e6261c16367070328997070877"),
    "N": ("N.psp8", 5, "01bdf84d59ae6bc236a02b05a98ec0f5"), "O": ("O.psp8", 6, "abbcf0645b4a6d69360cd16bcad3e730"),
    "P": ("P.psp8", 5, "35592df3bc13b6b759c1537803003316"), "S": ("S.psp8", 6, "bfa270bf1631b0df1a1d98e9ab044d60"),
    "Cl": ("Cl.psp8", 7, "a99ff832005f996c014846e25d8c3f0d"), "K": ("K-sp.psp8", 9, "9b4846a554d2721f6419834272679039")}
CP2K_Q = {"H": 1, "C": 4, "N": 5, "O": 6, "P": 5, "S": 6, "Cl": 7, "K": 9}
XH = {"C": 1.083, "N": 1.009, "O": 0.983}                                       # neutron-normalised X-H (A)
CENTRING_P = {  # rows = primitive vectors in the conventional basis (a_p = P[0] . (a, b, c)); all det > 0
    "C": [[0.5, -0.5, 0], [0.5, 0.5, 0], [0, 0, 1]],
    "A": [[1, 0, 0], [0, 0.5, -0.5], [0, 0.5, 0.5]],
    "B": [[0.5, 0, -0.5], [0, 1, 0], [0.5, 0, 0.5]],
    "I": [[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]],
    "F": [[0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]]}
CENTRING_T = {"C": [(.5, .5, 0)], "A": [(0, .5, .5)], "B": [(.5, 0, .5)], "I": [(.5, .5, .5)],
              "F": [(0, .5, .5), (.5, 0, .5), (.5, .5, 0)]}
DIRS = (("x", 1), ("y", 2), ("z", 3))
# pw.x calculations that may continue with restart_mode='restart' after a clean max_seconds / EXIT stop (QE 7.5
# INPUT_PW restart_mode: "Do not use ... to perform a non-scf calculations"); only these get max_seconds
QE_RESTARTABLE = ("scf", "relax", "vc-relax")
# PLAN.md Stage 1 fallback functional, optB88-vdW (--relax-optb88; HANDOVER Stage 1: "try optB88-vdW
# (input_dft='vdw-df-obk8') and report both"). Keyword and kernel checked in the QE 7.5 sources, cited below.
OPTB88_DFT = "vdw-df-obk8"
OPTB88_IN, OPTB88_TWIN = "01_qe_relax/relax_optb88.in", "01_qe_relax/relax_optb88.restart.in"
PH_SCF_FILES = ("04_phonons/scf_ph.in", "04_phonons/scf_ph.restart.in")
PH_NOSYM_REASON = ("ph.x (QE 7.5 phq_setup) stops with 'FFT grid incompatible with symmetry' when a point-group "
                   "operation mixes calculation-cell axes whose default FFT sizes differ (centred-cell primitive "
                   "vectors: KDP_a_Fdd2 96x96x108, KDP_c_midH 96x96x90; msi 18 Nov 2026, "
                   "validation/msi_ph_lane/README.md). nosym = .true. in scf_ph.in removes the symmetry operations "
                   "from pw.x and ph.x: Gamma frequencies, eps_inf and Z* are unchanged, ph.x treats all 3N modes "
                   "and the time-reversal k set. Same route as the KDP_a HSE inputs (qe.hse.nosym, 29 Oct 2026)")
OPTB88_KEYWORD_SOURCE = (
    "QE 7.5 (github.com/QEF/q-e tag qe-7.5, commit 770a0b2d12928a67048e2f3da8d10d057e52179e) Modules/funct.f90 line 88: "
    "'\"vdw-df-obk8\"  =\"sla+pw+obk8+vdw1\"      = vdW-DF-obk8 (optB88-vdW)'; lines 437-439: CASE( 'VDW-DF-OBK8' ) "
    "-> xclib_set_dft_IDs(1,4,23,0,0,0), inlc = 1 (the name is upper-cased first, lines 369-376); line 267: "
    "'vdW-DF-obk8  Klimes et al, J. Phys. Cond. Matter, 22, 022201 (2010)'. QE 7.5 INPUT_PW.def (md5 "
    "88e1b2b24ee035dd7e0ead38fce032a5) input_dft, lines 1235-1240: 'See Modules/funct.f90 for allowed values. "
    "Overrides the value read from pseudopotential files.'; vdw_corr, line 1828: 'Note that non-local functionals "
    "(eg vdw-DF) are NOT specified here but in input_dft'")
OPTB88_KERNEL = (
    "no vdW kernel table file is needed or read: QE 7.5 Modules/xc_vdW_DF.f90 computes the kernel in memory on the "
    "first call (lines 410-415: IF ( first_iteration ) ... CALL generate_kernel; SUBROUTINE generate_kernel at line "
    "2538); the old read of 'vdW_kernel_table' (lines 2822-2839) is commented out. No generate_vdW_kernel_table.x "
    "step and no extra file next to the inputs")
OPTB88_STEPS_NOTE = (" Step qe_relax_optb88 (optional: the PLAN.md Stage 1 optB88-vdW fallback relaxation, "
                     "qe.relax_optb88) is submitted only when named in --steps; --with-scan does not add it.")


def optb88_step(name):
    """steps[] entry of the optional optB88-vdW relaxation (the same in a full run and in --only-optb88)"""
    return dict(id="qe_relax_optb88", input=OPTB88_IN, code="pw.x", after=[], prefix=f"{name}_optb88",
                restart=OPTB88_TWIN, optional=True,
                note=("PLAN.md Stage 1 fallback functional optB88-vdW (qe.relax_optb88): run it when the PBE+D3(BJ) "
                      "relax misses the HANDOVER Stage 1 acceptance criteria, then compare_to_xrd.py on "
                      "relax_optb88.out and report both. Independent of qe_relax (own prefix and outputs)"))


def die(msg):
    sys.exit(f"[make_inputs] STOP: {msg}")


def warn(msg):
    print(f"[make_inputs] WARNING: {msg}", file=sys.stderr)


def md5_file(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def scan_list(s):
    """'96,160,240' -> [96, 160, 240] (argparse type of --optic-nband-sum-scan)"""
    try:
        out = [int(x) for x in s.split(",") if x.strip()]
    except ValueError:
        raise argparse.ArgumentTypeError(f"expected comma-separated integers, got {s!r}")
    if not out:
        raise argparse.ArgumentTypeError("empty list")
    if len(set(out)) != len(out):
        raise argparse.ArgumentTypeError(f"repeated value in {s!r}")
    return out


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("structure", help="CIF / model CIF / extxyz / pw.x output")
    ap.add_argument("--name", required=True, help="system label: directory name and QE/ABINIT prefix")
    ap.add_argument("--root", default="systems")
    g = ap.add_argument_group("mode")
    g.add_argument("--from-relaxed", action="store_true", help="regenerate 02-05 from a relaxed geometry")
    g.add_argument("--vc-start", action="store_true", help="write only 01_qe_relax/vc_relax.in from this geometry")
    g.add_argument("--allow-cell-change", action="store_true",
                   help="with --from-relaxed: accept a cell different from the recorded one (vc-relaxed-cell optics); "
                        "with --vc-start: continue a vc-relax from an intermediate geometry of an earlier vc-relax")
    g.add_argument("--relax-optb88", action="store_true",
                   help="CIF/model run: also write 01_qe_relax/relax_optb88.in (+ restart twin), the fixed-cell relax "
                        "with optB88-vdW (input_dft='vdw-df-obk8', no D3; PLAN.md Stage 1 fallback); optional step "
                        "qe_relax_optb88")
    g.add_argument("--only-optb88", action="store_true",
                   help="with --relax-optb88 on the system's recorded initial command: write only relax_optb88.in "
                        "(+ twin) into the existing system and update system_info.json; nothing else is touched")
    g.add_argument("--ph-nosym", action="store_true",
                   help="stage 4: nosym = .true. in 04_phonons/scf_ph.in (+ twin), so pw.x and ph.x run without "
                        "symmetry (ph.x stops with 'FFT grid incompatible with symmetry' on the KDP_a/KDP_c "
                        "primitive cells, 18 Nov 2026); recorded in phonons.nosym")
    g.add_argument("--only-ph-scf", action="store_true",
                   help="with --from-relaxed --ph-nosym on the system's recorded --from-relaxed command: write only "
                        "04_phonons/scf_ph.in (+ twin) into the existing system and update system_info.json "
                        "(files md5, phonons.nosym, history); stops unless the same command without --ph-nosym "
                        "reproduces the recorded scf_ph.in and twin exactly; nothing else is written")
    g.add_argument("--list-qmeshes", action="store_true", help="print commensurate HSE q-meshes and exit")
    g.add_argument("--extras", action="store_true", help="also write the CP2K AIMD input (06_cp2k_aimd)")
    g = ap.add_argument_group("structure and records")
    g.add_argument("--csv", default=os.path.join(REPO, "structures", "expected_cells.csv"))
    g.add_argument("--csv-id", help="row of the CSV this structure belongs to (default: --name; KDP models: KDP)")
    g.add_argument("--model-json", help="model metadata (default: kdp_models.json next to the structure, if it "
                                        "has an entry for --name)")
    g.add_argument("--no-h-normalise", action="store_true", help="keep H positions as given (neutron structures)")
    g.add_argument("--symprec", type=float, default=1e-3, help="spglib tolerance in A (default 1e-3)")
    g = ap.add_argument_group("pseudopotentials")
    g.add_argument("--pseudo-dir", help="SSSP UPF folder")
    g.add_argument("--nc-dir", help="PseudoDojo psp8 folder")
    g.add_argument("--no-pseudo-check", action="store_true", help="use the expected names/valences (see docstring)")
    g = ap.add_argument_group("QE")
    g.add_argument("--max-seconds", type=int, default=28000,
                   help="max_seconds of the SCF-type pw.x steps (scf, relax, vc-relax, HSE) and of the ph.x steps "
                        "(28000); the nscf/bands inputs have none (they cannot be restarted, INPUT_PW restart_mode)")
    g.add_argument("--nstep", type=int, default=150, help="ionic steps, fixed-cell relax (150)")
    g.add_argument("--nstep-vc", type=int, default=200, help="ionic steps, vc-relax (200)")
    g.add_argument("--hse-q", type=int, nargs=3, default=[1, 1, 1], metavar=("NQ1", "NQ2", "NQ3"),
                   help="production HSE q-mesh of hse_gap.in (default 1 1 1); must divide k_scf")
    g.add_argument("--hse-kmesh", type=int, nargs=3, default=None, metavar=("K1", "K2", "K3"),
                   help="k-mesh of the HSE inputs (default: k_scf). '1 1 1' = the D5 route for the salts (29 Oct 2026, "
                        "Anantha): Delta_HSE at Gamma, its PBE partner being the PBE SCF that the HSE run itself prints "
                        "first on the same mesh (scripts/scissor.py --pbe-from-hse)")
    g.add_argument("--hse-max-seconds", type=int, default=None,
                   help="max_seconds of the HSE inputs only (default: --max-seconds). QE cannot stop inside an ACE "
                        "build, so a value below one build makes every segment end right after a build (one build "
                        "per segment, checkpointed; the restart reads ACE from file, PROGRESS 29 Oct KDP_b)")
    g.add_argument("--hse-gamma", action="store_true",
                   help="write 'K_POINTS gamma' (QE Gamma-point algorithms, real wavefunctions) in the HSE inputs "
                        "instead of 'automatic 1 1 1'; needs --hse-kmesh 1 1 1 and q-meshes 1 1 1. Same physics: "
                        "validated on SA_H2PO4 13 Nov 2026 (validation/hse_gamma_tricks/SA_H2PO4: identical "
                        "eigenvalues to 0.1 meV, total energy within 1e-8 Ry, ACE build 2.3x faster)")
    g.add_argument("--hse-q-test", type=int, nargs=3, action="append", default=[], metavar=("NQ1", "NQ2", "NQ3"),
                   help="also write hse_gap_q<NQ1><NQ2><NQ3>.in (own prefix) for the q-mesh test (repeatable)")
    g.add_argument("--hse-ecutfock", type=float, action="append", default=[], metavar="RY",
                   help="also write hse_gap_ecutfock<RY>.in with this explicit ecutfock (PLAN 6.2: 560 vs the code "
                        "default 280 Ry; repeatable)")
    g.add_argument("--hse-nc-dir", help="norm-conserving UPF folder (PseudoDojo NC v0.4 PBE standard as UPF): also "
                                        "write scf_nc_pbe.in + hse_gap_nc.in (PLAN 6.2 NC cross-check)")
    g.add_argument("--bands-nbnd-factor", type=float, default=1.25, help="nbnd of bands.in = ceil(f*nocc) (1.25)")
    g.add_argument("--bands-npoints", type=int, default=120, help="k-points along the band path (120)")
    g = ap.add_argument_group("ABINIT / optic / DFPT")
    g.add_argument("--ecut", type=float, default=42.0, help="ABINIT ecut in Ha (42)")
    g.add_argument("--kdens-optics", type=float, default=30.0, help="k density length L in A for ABINIT (30)")
    g.add_argument("--nband-factor", type=float, default=2.4,
                   help="optics: f*nocc bands (rounded up to a multiple of 4) converged to tolwfr; the NSCF has "
                        "nbdbuf more on top (ABINIT nbdbuf doc) (2.4)")
    g.add_argument("--optic-nband-sum", type=int,
                   help="optic nband_sum (default: the f*nocc converged bands; at most nband - nbdbuf; for the "
                        "nband_sum scan of PLAN 6.3)")
    g.add_argument("--optic-broadening", type=float, action="append", default=[], metavar="HA",
                   help="also write optic_<variant>_b<HA>.in with this broadening (PLAN 6.3: 0.001 and 0.004; "
                        "the default inputs use 0.002) (repeatable)")
    g.add_argument("--optic-nband-sum-scan", type=scan_list, metavar="N1,N2,...",
                   help="also write optic_<variant>_nbs<N>.in next to every optic variant, identical except "
                        "nband_sum = N (PLAN 6.3 nband_sum scan on one large-band NSCF). Each N must lie above nocc, "
                        "at most the converged bands and differ from the variant's own nband_sum. Recorded as "
                        "optional steps: vm/submit_system.py runs them only when named or with --with-scan")
    g.add_argument("--scissor-ha", type=float,
                   help="optic scissor in Ha = Delta_HSE + (E_g^QE - E_g^ABINIT at the same k). Delta_HSE = "
                        "[e_c - e_v]^HSE - [e_c - e_v]^PBE from hse_gap.out and scf.out (same k_scf, same nbnd); "
                        "the QE-ABINIT PBE term is taken at a common k (Gamma, or nscf_kopt.out vs the ABINIT "
                        "k_opt run). See system_info.json qe.hse.gap_recipe")
    g.add_argument("--scissor-exp-ha", type=float, help="scissor in Ha that puts the gap at the experimental edge")
    g.add_argument("--dfpt-sciss-ha", type=float, help="dfpt_sciss in Ha for the HSE E-field runs "
                                                       "(default: --scissor-ha, same recipe)")
    g.add_argument("--dfpt-tolwfr", type=float, default=1e-22,
                   help="tolwfr of the DFPT NSCF and full-Sternheimer DDK (1e-22, as ABINIT trf1_5/tnlo_6)")
    g.add_argument("--dfpt-tolvrs", type=float, default=1e-12, help="tolvrs of the E-field runs (1e-12, as tnlo_6)")
    g.add_argument("--nscf-nstep", type=int, default=200,
                   help="nstep of the ABINIT NSCF runs (200). With a small value each run stops after that many "
                        "iterations per k-point and writes its WFK, and abinit_restart.py resumes from it: ABINIT 10's "
                        "k-by-k NSCF checks abinit.exit only at its end, so this is the NSCF checkpoint")
    g.add_argument("--kchunks", type=int, default=1, help="split the full-BZ NSCF + DDK + optic into N k-chunks "
                                                          "(UNVALIDATED until the toptic chunk test passes)")
    g.add_argument("--kptopt3-check", action="store_true",
                   help="centrosymmetric cells: also write kptopt3_check/ (full-BZ NSCF, DDK and linear optic with "
                        "kptopt 3) to check the kptopt 2 shortcut once (PLAN 6.2)")
    return ap.parse_args(argv)


# ---------------------------------------------------------------- small helpers
def fmt_qe(v):
    if isinstance(v, bool):
        return ".true." if v else ".false."
    if isinstance(v, str):
        return f"'{v}'"
    if isinstance(v, int):
        return str(v)
    return f"{v:.10g}".replace("e", "d") if (abs(v) < 1e-3 or abs(v) >= 1e6) and v != 0 else f"{v:.10g}"


def qe_namelists(nl):
    out = []
    for name, d in nl.items():
        out.append(f"&{name}")
        out += [f"  {k} = {fmt_qe(v)}" for k, v in d.items()]
        out.append("/")
    return "\n".join(out) + "\n"


def fmt_e(x):
    return f"{x:.1e}".replace("e-0", "e-").replace("e+0", "e+")


def lcm(*a):
    r = 1
    for x in a:
        r = r * x // math.gcd(r, x)
    return r


def round_up4(x):
    return int(math.ceil(Fraction(x).limit_denominator(10**6) / 4) * 4)


def git_info():
    def run(*a):
        try:
            return subprocess.run(["git", "-C", REPO, *a], capture_output=True, text=True, timeout=20).stdout.strip()
        except Exception:
            return ""
    head = run("rev-parse", "HEAD")
    st = run("status", "--porcelain", "--", "scripts/make_inputs.py")
    return dict(git_head=head or None, script_modified_vs_head=bool(st), script_md5=md5_file(os.path.abspath(__file__)))


# ---------------------------------------------------------------- structure handling
def read_structure(path, from_file_check=True):
    if path.lower().endswith(".cif") and from_file_check:
        import gemmi
        ss = gemmi.read_small_structure(path)
        partial = [s.label for s in ss.sites if s.occ < 0.99]
        if partial:
            die(f"partial occupancy / disorder at {partial}. Build an ordered model first (see HANDOVER: KDP).")
    at = read(path, index=-1)
    unknown = sorted(set(at.get_chemical_symbols()) - set(Z))
    if unknown:
        die(f"no data for elements {unknown}; extend the tables at the top of this script")
    D = at.get_all_distances(mic=True)
    np.fill_diagonal(D, 9)
    if D.min() < 0.70:
        die(f"atoms closer than 0.70 A ({D.min():.2f}); duplicate or disordered sites?")
    return at


def h_normalise(at):
    """move each H along its shortest bond to C/N/O so that X-H = XH[X]; returns (atoms, record)"""
    sym = at.get_chemical_symbols()
    i, j, Dv, d = neighbor_list("ijDd", at, 1.3)
    pos = at.get_positions()
    shifts = []
    for h in [k for k, s in enumerate(sym) if s == "H"]:
        cand = sorted([(dd, jj, DD) for ii, jj, DD, dd in zip(i, j, Dv, d) if ii == h and sym[jj] in XH],
                      key=lambda t: t[0])
        if not cand:
            die(f"H{h} has no C/N/O partner within 1.3 A")
        if len(cand) > 1 and cand[1][0] - cand[0][0] < 0.10:
            die(f"H{h} has two partners at {cand[0][0]:.3f} and {cand[1][0]:.3f} A: normalisation is ambiguous "
                f"(symmetric bridge?). Use --no-h-normalise if the H positions are from neutron data.")
        dd, p, DD = cand[0]
        new = pos[h] + DD - DD / np.linalg.norm(DD) * XH[sym[p]]
        shifts.append(float(np.linalg.norm(new - pos[h])))
        pos[h] = new
    out = at.copy()
    out.set_positions(pos)
    return out, dict(applied=True, lengths_A=XH, n_H=len(shifts),
                     max_shift_A=round(max(shifts), 4) if shifts else 0.0,
                     mean_shift_A=round(float(np.mean(shifts)), 4) if shifts else 0.0)


def spg(at, symprec):
    return spglib.get_symmetry_dataset((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=symprec)


def symmetry_record(ds):
    centro = any(np.array_equal(R, -np.eye(3, dtype=int)) for R in ds.rotations)
    return dict(spacegroup=ds.international, sg_number=int(ds.number), pointgroup=ds.pointgroup, hall=ds.hall,
                n_operations=len(ds.rotations), centrosymmetric=bool(centro),
                setting=dict(
                    note=("'spacegroup' and 'hall' are spglib's symbols for the ITA standard setting of the group, "
                          "not the setting of this cell (e.g. the published Pbnb of SA_Cl is Pccn in the standard "
                          "setting). Tensor components refer to the Cartesian frame of this cell (system_info "
                          "'frame'), never to the standard-setting axes."),
                    spglib_transformation_matrix=np.round(ds.transformation_matrix, 10).tolist(),
                    spglib_origin_shift=np.round(ds.origin_shift, 10).tolist(),
                    relation="spglib: (a_s b_s c_s) = (a b c) P^-1, with P = spglib_transformation_matrix"))


def find_centring(ds, symprec_frac=1e-4):
    tr = [np.mod(np.round(t, 6), 1.0) for R, t in zip(ds.rotations, ds.translations)
          if np.array_equal(R, np.eye(3, dtype=int))]
    tr = [t for t in tr if np.linalg.norm(np.minimum(t, 1 - t)) > symprec_frac]
    if not tr:
        return "P"
    got = sorted(tuple(round(float(x), 4) for x in t) for t in tr)
    for c, ref in CENTRING_T.items():
        if sorted(tuple(float(x) for x in r) for r in ref) == got:
            return c
    die(f"unsupported centring translations {got} (only C, A, B, I, F are handled)")


def to_primitive(at, centring):
    """same Cartesian frame; returns (prim_atoms, record). Atom order: first occurrence in the conventional list."""
    P = np.array(CENTRING_P[centring], float)
    ncen = int(round(1 / abs(np.linalg.det(P))))
    Ap = P @ at.cell[:]
    Pinv = np.linalg.inv(P)
    fc = at.get_scaled_positions(wrap=False)
    fp = fc @ Pinv
    sym = at.get_chemical_symbols()
    groups, rep_of = [], {}
    for k in range(len(at)):
        for gi, g in enumerate(groups):
            df = fp[k] - fp[g[0]]
            df -= np.round(df)
            if np.linalg.norm(df @ Ap) < 1e-3:
                if sym[k] != sym[g[0]]:
                    die(f"centring maps {sym[k]}{k} onto {sym[g[0]]}{g[0]}")
                g.append(k)
                break
        else:
            groups.append([k])
    if any(len(g) != ncen for g in groups) or len(groups) * ncen != len(at):
        die(f"primitive reduction failed: group sizes {sorted(set(len(g) for g in groups))}, expected {ncen}")
    newf, maxdev = [], 0.0
    for g in groups:
        base = fp[g[0]]
        members = []
        for k in g:
            df = fp[k] - base
            members.append(base + df - np.round(df))
        m = np.mean(members, axis=0)
        maxdev = max(maxdev, max(float(np.linalg.norm((x - m) @ Ap)) for x in members))
        newf.append(np.mod(m, 1.0))
    prim = ase.Atoms([sym[g[0]] for g in groups], scaled_positions=np.array(newf), cell=Ap, pbc=True)
    rec = dict(centring=centring, n_centring=ncen, P_rows_in_conventional_basis=P.tolist(),
               P_inverse=np.round(Pinv, 12).tolist(),
               relations="calc_lattice_rows = P . conventional_lattice_rows (same Cartesian frame); "
                         "fractional coordinates: f_conventional = f_calc . P",
               conventional_index_of_each_calc_atom=[g[0] for g in groups],
               max_translational_deviation_A=round(maxdev, 6))
    return prim, rec


def hse_nosym(cell, rotations, tol=1e-3):
    """True if a symmetry operation mixes calculation-cell axes of unequal length. QE's EXX set-up (scale_sym_ops)
    needs every operation to map the FFT grid onto itself; the default grid sizes then differ on the mixed axes and
    pw.x stops with 'incompatible FFT grid' (KDP_a, F-centred primitive cell, 29 Oct 2026; forcing equal sizes then
    failed in sym_rho_init_shell). Such cells run HSE with nosym = .true. (full time-reversal k set)."""
    L = np.linalg.norm(np.asarray(cell, float), axis=1)
    return any(W[a][b] != 0 and abs(L[a] - L[b]) > tol * max(L[a], L[b])
               for W in rotations for a in range(3) for b in range(3) if a != b)


def mesh_ok(mesh, rotations):
    n = mesh
    for W in rotations:
        M = np.rint(np.linalg.inv(W).T).astype(int)
        for jj in range(3):
            for ii in range(3):
                if (M[ii, jj] * n[ii]) % n[jj] != 0:
                    return False, (ii, jj)
    return True, None


def sym_mesh(mesh, rotations):
    """raise coupled divisions until the Gamma-centred mesh is invariant under every rotation"""
    m = list(mesh)
    for _ in range(10):
        ok, bad = mesh_ok(m, rotations)
        if ok:
            return tuple(m)
        ii, jj = bad
        m[ii] = m[jj] = max(m[ii], m[jj])
    die(f"could not make k-mesh {mesh} symmetric")


def recip_noshift(cell):
    """rows b_i with a_i . b_j = delta_ij (no 2 pi); |b_i| = 1/d_i, d_i = spacing of the lattice planes normal to b_i"""
    return np.linalg.inv(np.asarray(cell[:], float)).T


def kmesh_rule(cell, L):
    """n_i = ceil(L |b_i|): k spacing |b_i|/n_i <= 1/L along every reciprocal vector, also for slanted cells
    (ceil(L/|a_i|) is coarser there, because |a_i| > d_i)"""
    return tuple(max(1, math.ceil(L * float(np.linalg.norm(b)) - 1e-9)) for b in recip_noshift(cell))


def kmesh_metrics(cell, mesh):
    B = recip_noshift(cell)
    dk = [float(np.linalg.norm(B[i])) / mesh[i] for i in range(3)]
    vol = abs(float(np.linalg.det(np.asarray(cell[:], float))))
    return dict(dk_per_A=[round(x, 5) for x in dk], dk_max_per_A=round(max(dk), 5),
                Nk_times_volume_A3=int(round(int(np.prod(mesh)) * vol)))


def on_grid(k, mesh, tol=1e-6):
    return all(abs(k[i] * mesh[i] - round(k[i] * mesh[i])) < tol for i in range(3))


def k_label(kc):
    """crystal-frame label of a k-point given in units of the conventional a*, b*, c* (e.g. 'c*/2', '-a*/2 + c*/2')"""
    if all(abs(x) < 1e-9 for x in kc):
        return "Gamma"
    out = ""
    for x, ax in zip(kc, ("a*", "b*", "c*")):
        if abs(x) < 1e-9:
            continue
        fr = Fraction(float(x)).limit_denominator(12)
        if abs(float(fr) - x) < 1e-7:
            mag = abs(fr)
            s = (ax if mag == 1 else f"{ax}/{mag.denominator}" if mag.numerator == 1 else
                 f"{mag.numerator}{ax}/{mag.denominator}")
        else:
            s = f"{abs(x):.4f}{ax}"
        out += (("-" if x < 0 else "") if not out else (" - " if x < 0 else " + ")) + s
    return out


def kgrid_full(n):
    """Gamma-centred grid, integer numerators (i, j, l) over denominators n, folded into (-1/2, 1/2]"""
    f = lambda i, m: i if 2 * i <= m else i - m
    return [(f(i, n[0]), f(j, n[1]), f(l, n[2])) for i in range(n[0]) for j in range(n[1]) for l in range(n[2])]


def neg(k, n):
    f = lambda i, m: (lambda r: r if 2 * r <= m else r - m)((-i) % m)
    return tuple(f(k[d], n[d]) for d in range(3))


def kgrid_tr(n):
    """time-reversal-reduced list with multiplicities (as ABINIT kptopt 2: k and -k merged)"""
    seen, out = set(), []
    for k in kgrid_full(n):
        if k in seen:
            continue
        mk = neg(k, n)
        seen.add(k)
        seen.add(mk)
        out.append((k, 1 if mk == k else 2))
    return out


def ibz_count(cell_atoms, mesh, symprec):
    m = spglib.get_ir_reciprocal_mesh(list(mesh), (cell_atoms.cell[:], cell_atoms.get_scaled_positions(),
                                                   cell_atoms.numbers), is_shift=[0, 0, 0],
                                      is_time_reversal=True, symprec=symprec)
    return int(len(np.unique(m[0])))


def commensurate_qmeshes(k):
    divs = [[d for d in range(1, n + 1) if n % d == 0] for n in k]
    out = [(a, b, c) for a in divs[0] for b in divs[1] for c in divs[2]]
    return sorted(out, key=lambda q: (q[0] * q[1] * q[2], q))


# ---------------------------------------------------------------- pseudopotentials
def find_pseudos(els, d, kind, expected=None, need_nc=False):
    """kind 'upf' or 'psp8'; expected: table of published names/md5s (None: none on record); need_nc: stop on a
    UPF that is not norm-conserving. Returns {el: dict(file, md5, zval, ...)}"""
    files = sorted(os.listdir(d))
    out = {}
    for e in els:
        if kind == "upf":
            hits = [f for f in files if re.match(rf"^{e}[._-]", f, re.I) and f.lower().endswith(".upf")]
        else:
            hits = [f for f in files if re.match(rf"^{e}([._-].*)?\.psp8$", f)]
        real = {}
        for f in hits:                                 # a symlink and its target count once; keep the real name
            rp = os.path.realpath(os.path.join(d, f))
            if rp not in real or os.path.islink(os.path.join(d, real[rp])):
                real[rp] = f
        if len(real) != 1:
            die(f"expected exactly one {kind} file for {e} in {d}, found {hits}")
        (rp, f), = real.items()
        rec = dict(file=f, md5=md5_file(rp))
        if kind == "upf":
            txt = open(rp, errors="ignore").read(40000)
            m = re.search(r'z_valence\s*=\s*"?\s*([0-9.Ee+-]+)', txt) or re.search(r"([0-9.]+)\s+Z valence", txt)
            if not m:
                die(f"could not read z_valence from {f}")
            rec["zval"] = int(round(float(m.group(1))))
            pt = re.search(r'pseudo_type\s*=\s*"\s*([A-Za-z0-9-]+)', txt)
            rec["pseudo_type"] = pt.group(1) if pt else None
            if need_nc and (rec["pseudo_type"] or "").upper() not in ("NC", "SL"):
                die(f"{f}: pseudo_type {rec['pseudo_type']}, but a norm-conserving UPF is needed here")
            exp = expected.get(e) if expected else None
        else:
            lines = open(rp, errors="ignore").read(2000).splitlines()
            try:
                zatom, zion = (float(x) for x in lines[1].split()[:2])
                pspcod, pspxc = (int(x) for x in lines[2].split()[:2])
            except Exception:
                die(f"could not read the psp8 header of {f}")
            if int(round(zatom)) != Z[e]:
                die(f"{f}: zatom {zatom} is not {e}")
            rec.update(zval=int(round(zion)), pspcod=pspcod, pspxc=pspxc)
            if pspxc != 11:
                die(f"{f}: pspxc {pspxc}, but the inputs use ixc 11 (PBE)")
            exp = expected.get(e) if expected else None
        if expected is None:
            rec["published_md5"], rec["md5_matches_published"] = None, None
            warn(f"{f}: no published md5 on record in make_inputs.py; md5 {rec['md5']} recorded for later checking")
        else:
            rec["published_md5"] = exp[2] if exp else None
            rec["md5_matches_published"] = bool(exp and exp[2] == rec["md5"])
            if not rec["md5_matches_published"]:
                warn(f"{f}: md5 {rec['md5']} differs from the published {exp[2] if exp else '(none)'}")
        out[e] = rec
    return out


def expected_pseudos(els, table):
    return {e: dict(file=table[e][0], zval=table[e][1], md5=None, published_md5=table[e][2],
                    md5_matches_published=None) for e in els}


# ---------------------------------------------------------------- QE writers
def qe_cards(at, els, pseudo, kpts=None, kblock=None):
    out = ["ATOMIC_SPECIES"]
    out += [f"  {e:2s} {atomic_masses[atomic_numbers[e]]:.5f} {pseudo[e]['file']}" for e in els]
    out.append("CELL_PARAMETERS angstrom")
    out += ["  " + " ".join(f"{x:16.10f}" for x in r) for r in at.cell[:]]
    out.append("ATOMIC_POSITIONS crystal")
    out += [f"  {s:2s} " + " ".join(f"{x:14.10f}" for x in p)
            for s, p in zip(at.get_chemical_symbols(), at.get_scaled_positions(wrap=True))]
    if kblock is not None:
        out += kblock
    else:
        out += ["K_POINTS automatic", "  " + " ".join(map(str, kpts)) + " 0 0 0"]
    return "\n".join(out) + "\n"


def band_path(at, ds_calc, centring, npoints, P):
    """P: rows = calculation-cell vectors in the conventional basis (k_conventional = k_calc . P^-T)"""
    from ase.dft.kpoints import parse_path_string
    ang = at.cell.cellpar()[3:]
    PinvT = np.linalg.inv(np.asarray(P, float)).T
    if 16 <= ds_calc.number <= 74 and centring == "P" and np.allclose(ang, 90, atol=1e-6):
        sp = {"G": (0, 0, 0), "X": (.5, 0, 0), "Y": (0, .5, 0), "Z": (0, 0, .5), "S": (.5, .5, 0),
              "U": (.5, 0, .5), "T": (0, .5, .5), "R": (.5, .5, .5)}
        path, src = "GXSYGZURTZ,YT,UX,SR", ("orthorhombic P path of Setyawan & Curtarolo, Comput. Mater. Sci. 49, "
                                            "299 (2010), doi:10.1016/j.commatsci.2010.05.010, taken from the crystal "
                                            "symmetry (not the lattice metric)")
    else:
        try:
            bp = at.cell.bandpath(npoints=0)
            sp = {k: tuple(float(x) for x in v) for k, v in bp.special_points.items()}
            path, src = bp.path, f"ASE {ase.__version__} bandpath for the {at.cell.get_bravais_lattice().name} lattice"
        except Exception as ex:
            sp = {"G": (0, 0, 0), "X": (.5, 0, 0), "Y": (0, .5, 0), "Z": (0, 0, .5)}
            path, src = "XGY,GZ", f"fallback (ASE bandpath failed: {ex})"
    segs = parse_path_string(path)
    B = at.cell.reciprocal()[:] * 2 * np.pi
    lens = [[float(np.linalg.norm((np.array(sp[s[i + 1]]) - np.array(sp[s[i]])) @ B)) for i in range(len(s) - 1)]
            for s in segs]
    total = sum(sum(x) for x in lens)
    lines, labels = [], []
    for s, ls in zip(segs, lens):
        for i, lab in enumerate(s):
            n = max(2, int(round(npoints * ls[i] / total))) if i < len(ls) else 1
            k = sp[lab]
            kc = np.asarray(k, float) @ PinvT
            lines.append(f"  {k[0]:.10f} {k[1]:.10f} {k[2]:.10f} {n}")
            labels.append(dict(label=lab, k_crystal=[round(float(x), 10) for x in k],
                               k_conventional=[round(float(x), 10) for x in kc], label_crystal_frame=k_label(kc),
                               n_to_next=n))
    special = {lab: dict(k_crystal=[round(float(x), 10) for x in sp[lab]],
                         label_crystal_frame=k_label(np.asarray(sp[lab], float) @ PinvT))
               for lab in dict.fromkeys(l for s in segs for l in s)}
    axis = {"X": "a*/2", "Y": "b*/2", "Z": "c*/2"}
    mism = [f"'{l}' = {special[l]['label_crystal_frame']}" for l in axis
            if l in special and special[l]["label_crystal_frame"].lstrip("-") != axis[l]]
    note = ("'label' is the name in the source convention; ASE names each lattice in its own standard cell, so a "
            "name need not match the crystal axes. " +
            (f"Here: {', '.join(mism)} (not X = a*/2, Y = b*/2, Z = c*/2). " if mism else
             "Here the X/Y/Z names do match a*/2, b*/2, c*/2. ") +
            "Label figures with label_crystal_frame (units of the conventional a*, b*, c* of the frame in "
            "system_info) or k_conventional. k_crystal is in units of the calculation-cell reciprocal vectors "
            "(the QE input).")
    return (["K_POINTS crystal_b", f"  {len(lines)}"] + lines,
            dict(path=path, source=src, labels_note=note, points=labels, special_points=special))


# ---------------------------------------------------------------- ABINIT writers
def abi_structure(at, els, abi_pseudo):
    typat = [els.index(s) + 1 for s in at.get_chemical_symbols()]
    tl = [" ".join(map(str, typat[i:i + 30])) for i in range(0, len(typat), 30)]
    return "\n".join([
        "# structure (calculation cell; rprim rows are the lattice vectors in the conventional Cartesian frame)",
        "acell 3*1.0 angstrom",
        "rprim",
        *["   " + " ".join(f"{x:16.10f}" for x in r) for r in at.cell[:]],
        f"natom {len(at)}",
        f"ntypat {len(els)}",
        f"znucl {' '.join(str(Z[e]) for e in els)}",
        "typat",
        *["   " + t for t in tl],
        "xred",
        *["   " + " ".join(f"{x:14.10f}" for x in p) for p in at.get_scaled_positions(wrap=True)],
        'pp_dirpath "$ABI_PSPDIR"',
        f'pseudos "{", ".join(abi_pseudo[e]["file"] for e in els)}"',
        "ixc 11                 # PBE, as the psp8 files (pspxc 11)",
    ]) + "\n"


def abi_kgrid(k):
    return f"ngkpt {' '.join(map(str, k))}\nnshiftk 1\nshiftk 0 0 0\n"


def abi_file(title, notes, body, struct, common):
    head = [f"# {title}"] + [f"# {n}" for n in notes]
    return "\n".join(head) + "\n\n" + body.strip() + "\n\n" + common + "\n" + struct


# Written to systems/<ID>/abinit_restart.py (standard library only).
ABINIT_RESTART_PY = r'''#!/usr/bin/env python3
"""How to resume one ABINIT step of this system. Written by scripts/make_inputs.py; the contract is in
system_info.json abinit.restart and the step table in abinit.restart.steps. Standard library only.

usage: python3 abinit_restart.py STEP_ID [--apply | --clean-stop]
Prints one line "ACTION INPUT DIR" (INPUT relative to DIR, DIR relative to this folder) and the reason on stderr:
  DONE     the newest .abo of the step is complete and converged (or complete, for the optic DDK shortcut)
  START    no output of the step yet, or only outputs older than the input (regenerated inputs): run INPUT
  RESTART  run the *_restart input. With --apply the interrupted output has been renamed to the _prev name (and
           the links for first-order WFs made); without --apply nothing is changed (dry run)
  RERUN    the last segment ended without a clean stop and no usable _prev file exists: run INPUT from scratch
An interrupted output is renamed to _prev only when (1) the newest .abo ends with "Calculation completed." (written
after all files are closed, also after a chkexit stop) while the step is not converged, (2) the file has an intact
Fortran record structure and (3) for a WFK, the number of k-blocks equals nkpt in that .abo. After a hard kill the
last good _prev file, if any, is kept and reused; a _prev file older than INPUT was written for earlier inputs and
is never reused. Nothing is ever deleted. The job (not the runner) calls --apply before every ABINIT run.
--clean-stop changes nothing (reason on stderr only): exit 0 if the newest .abo (not older than INPUT) ends with
"Calculation completed." while the step is not done (a chkexit stop at abinit.exit, or nstep reached), else 1.
"""
import glob
import json
import os
import re
import struct
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def nscf_converged(text):
    """Non-SCF runs (iscf < 0, DDK) print no '=>converged.'; they end with the YAML line
    'convergence: {..., residm: X, ...}'. Converged when the last residm <= tolwfr echoed in the .abo."""
    r = re.findall(r"^convergence: \{[^}]*residm:\s*([-+0-9.Ee]+)", text, re.M)
    t = re.findall(r"^\s+tolwfr\s+([-+0-9.Ee]+)\s*$", text, re.M)
    if not r or not t or float(t[-1]) <= 0:
        return False
    return float(r[-1]) <= float(t[-1]) * (1 + 1e-9)


def records(path):
    """[(length, payload of 12-byte records or None)] of a Fortran sequential file; None if the markers break"""
    out, size, pos = [], os.path.getsize(path), 0
    with open(path, "rb") as f:
        while pos < size:
            h = f.read(4)
            if len(h) < 4:
                return None
            n = abs(struct.unpack("<i", h)[0])
            if pos + 8 + n > size:
                return None
            if n == 12:
                payload = f.read(12)
            else:
                payload = None
                f.seek(n, 1)
            t = f.read(4)
            if len(t) < 4 or abs(struct.unpack("<i", t)[0]) != n:
                return None
            out.append((n, payload))
            pos += 8 + n
    return out


def kblocks(recs, formeig):
    """number of k-blocks that run exactly to the end of the file, or None. Block: (npw, nspinor, nband), kg(3, npw),
    then formeig 0 (WFK): eigenvalues+occupations and nband wavefunction records; formeig 1 (1WF): nband pairs of
    (first-order eigenvalue row, wavefunction)"""
    for start in range(len(recs)):
        i, nk = start, 0
        while i < len(recs):
            n, p = recs[i]
            if n != 12 or p is None:
                break
            npw, nspinor, nband = struct.unpack("<3i", p)
            if npw <= 0 or nband <= 0 or nspinor not in (1, 2):
                break
            end = i + 3 + nband if formeig == 0 else i + 2 + 2 * nband
            if end > len(recs) or recs[i + 1][0] != 12 * npw:
                break
            cg = 16 * npw * nspinor
            if formeig == 0:
                ok = all(recs[j][0] == cg for j in range(i + 3, end))
            else:
                ok = all(recs[i + 2 + 2 * b][0] == 16 * nband and recs[i + 3 + 2 * b][0] == cg for b in range(nband))
            if not ok:
                break
            i, nk = end, nk + 1
        if nk and i == len(recs):
            return nk
    return None


def usable(path, kind, abo_text):
    if not os.path.isfile(path):
        return False, "missing"
    recs = records(path)
    if recs is None:
        return False, "Fortran record markers broken (truncated?)"
    nk = kblocks(recs, 0 if kind == "WFK" else 1)
    if nk is None:
        return False, "k-block structure not recognised"
    m = re.search(r"^\s+nkpt\s+(\d+)\s*$", abo_text or "", re.M)
    if kind == "WFK" and m and int(m.group(1)) != nk:
        return False, "%d k-blocks but nkpt %s in the .abo" % (nk, m.group(1))
    return True, "%d k-blocks%s" % (nk, ", = nkpt" if (kind == "WFK" and m) else "")


def make_links(d, links):
    for name, target in sorted(links.items()):
        p = os.path.join(d, name)
        if os.path.islink(p):
            os.remove(p)
        elif os.path.exists(p):
            sys.exit("[abinit_restart] %s exists and is not a link; not touching it" % p)
        os.symlink(target, p)


def main():
    argv = sys.argv[1:]
    apply_ = "--apply" in argv
    clean_q = "--clean-stop" in argv
    ids = [a for a in argv if not a.startswith("--")]
    if len(ids) != 1 or (apply_ and clean_q) or any(a not in ("--apply", "--clean-stop") for a in argv
                                                    if a.startswith("--")):
        sys.exit(__doc__)
    table = json.load(open(os.path.join(HERE, "system_info.json")))["abinit"]["restart"]["steps"]
    sid = ids[0]
    if sid not in table:
        sys.exit("[abinit_restart] unknown step %s; known: %s" % (sid, " ".join(sorted(table))))
    s = table[sid]
    d = os.path.join(HERE, s["dir"])
    inp, rin = s["input"], s.get("restart_input")

    def say(action, f, why):
        print("%s %s %s" % (action, f or "-", s["dir"]))
        sys.stderr.write("[abinit_restart] %s: %s %s (%s)\n" % (sid, action, f or "", why))
        sys.exit(0)

    stems = [inp.rsplit(".", 1)[0]] + ([rin.rsplit(".", 1)[0]] if rin else [])
    abos = [p for st in stems for p in glob.glob(os.path.join(d, st + ".abo*"))]
    abo = max(abos, key=os.path.getmtime) if abos else None
    t_inp = os.path.getmtime(os.path.join(d, inp))
    fresh = abo is not None and os.path.getmtime(abo) >= t_inp
    text = open(abo, errors="ignore").read() if fresh else ""
    completed = "Calculation completed." in text
    converged = "=>converged." in text or nscf_converged(text)
    done = completed and (converged or s.get("done_if") == "completed")
    if clean_q:
        ok = completed and not done
        sys.stderr.write("[abinit_restart] %s: %s (%s)\n" % (
            sid, "clean stop before convergence" if ok else "no clean stop",
            "no current .abo" if not fresh else "%s: completed %s, done %s" % (os.path.basename(abo), completed, done)))
        sys.exit(0 if ok else 1)
    if abo is None:
        say("START", inp, "no .abo yet")
    if not fresh:
        say("START", inp, "%s is older than %s (inputs regenerated)" % (os.path.basename(abo), inp))
    if done:
        say("DONE", None, "%s complete%s" % (os.path.basename(abo), ", converged" if converged else ""))
    if not rin:
        say("RERUN", inp, "%s not finished and the step has no restart input" % os.path.basename(abo))
    outp, prevp = os.path.join(d, s["output"]), os.path.join(d, s["prev"])
    if completed:
        ok, why = usable(outp, s["kind"], text)
        if ok:
            if apply_:
                os.replace(outp, prevp)
                make_links(d, s.get("links") or {})
            say("RESTART", rin, "clean stop before convergence in %s; %s: %s -> %s%s" % (
                os.path.basename(abo), why, s["output"], s["prev"], "" if apply_ else " (dry run: not renamed)"))
        reason = "clean stop, but %s is not usable: %s" % (s["output"], why)
    else:
        reason = "%s has no 'Calculation completed.' (hard kill or crash): %s is not used" % (
            os.path.basename(abo), s["output"])
    if os.path.exists(prevp) and os.path.getmtime(prevp) < t_inp:
        reason += "; %s is older than %s (written for earlier inputs), not used" % (s["prev"], inp)
    elif os.path.exists(prevp):
        ok, why = usable(prevp, s["kind"], None)
        if ok:
            if apply_:
                make_links(d, s.get("links") or {})
            say("RESTART", rin, "%s; reusing the last good %s (%s)" % (reason, s["prev"], why))
        reason += "; %s not usable either (%s)" % (s["prev"], why)
    say("RERUN", inp, reason)


if __name__ == "__main__":
    main()
'''


OPTIC_BROADENING = 0.002   # Ha (PLAN 6.3 tests 0.001 / 0.004 with --optic-broadening)


def optic_text(ddk, wfk, scissor, nband_sum, nonlin, broadening=OPTIC_BROADENING):
    sc = scissor if isinstance(scissor, str) else f"{scissor:.10f}"
    lines = ["&FILES"] + [f" ddkfile_{i + 1} = '{ddk[i]}'," for i in range(3)] + [f" wfkfile   = '{wfk}'", "/",
             "&PARAMETERS", f" broadening = {broadening:g},", " domega     = 0.0003,", " maxomega   = 0.40,",
             f" scissor    = {sc},", " tolerance  = 0.002,", f" nband_sum  = {nband_sum}", "/",
             "&COMPUTATIONS", " num_lin_comp = 6,", " lin_comp = 11,22,33,23,13,12,",
             f" num_nonlin_comp = {len(nonlin)},"]
    if nonlin:
        lines.append(f" nonlin_comp = {','.join(nonlin)},")
    lines += [" num_linel_comp = 0,", " num_nonlin2_comp = 0,", "/"]
    return "\n".join(lines) + "\n"


# ================================================================ main
def main(argv=None):
    A = parse_args(argv)
    mode = "vc_start" if A.vc_start else ("from_relaxed" if A.from_relaxed else "initial")
    if A.vc_start and A.from_relaxed:
        die("--vc-start and --from-relaxed are separate steps; run them one after the other")
    if A.relax_optb88 and mode != "initial":
        die("--relax-optb88 relaxes the X-ray/model geometry of 00_structure: pass it with the CIF/model (initial) "
            "command, not with --from-relaxed or --vc-start")
    if A.only_optb88 and not A.relax_optb88:
        die("--only-optb88 needs --relax-optb88 (it writes only 01_qe_relax/relax_optb88.in)")
    if A.only_ph_scf and not (A.ph_nosym and mode == "from_relaxed"):
        die("--only-ph-scf needs --from-relaxed and --ph-nosym (it rewrites only 04_phonons/scf_ph.in and its twin)")
    if A.kchunks < 1:
        die("--kchunks must be >= 1")
    base_dir = os.path.join(A.root, A.name)
    info_path = os.path.join(base_dir, "system_info.json")
    # SOURCE_DATE_EPOCH (reproducible-builds convention) pins the date written into inputs and records, so a
    # regeneration that changes only a helper leaves every input byte-identical
    sde = os.environ.get("SOURCE_DATE_EPOCH")
    today = (datetime.fromtimestamp(int(sde), timezone.utc).date() if sde else date.today()).isoformat()
    old_info = {}
    if os.path.exists(info_path):
        try:
            old_info = json.load(open(info_path))
        except Exception as ex:
            warn(f"could not read the old {info_path} ({ex}); earlier inputs will not be retired")
    cmd = "python3 scripts/make_inputs.py " + " ".join(sys.argv[1:] if argv is None else argv)
    gen = dict(script="scripts/make_inputs.py", **git_info(), date=today, command=cmd,
               versions=dict(python=sys.version.split()[0], ase=ase.__version__, spglib=spglib.__version__,
                             numpy=np.__version__))
    gen["note"] = ("the inputs were written by the script with md5 script_md5" +
                   (": it differs from git_head (uncommitted changes), so git_head alone does not reproduce them; "
                    "regenerate after the commit for a commit-traceable record" if gen["script_modified_vs_head"] else
                    ", identical to scripts/make_inputs.py at git_head"))

    # ------------------------------------------------ structure, records
    at_in = read_structure(A.structure, from_file_check=(mode == "initial"))
    src_rec = dict(path=os.path.relpath(os.path.abspath(A.structure), REPO), md5=md5_file(A.structure),
                   kind=("cif" if A.structure.lower().endswith(".cif") else "other (ASE-readable)"))
    if mode == "initial":
        csv_id = A.csv_id or A.name
        rows = {r["id"]: r for r in csv.DictReader(open(A.csv))} if os.path.exists(A.csv) else {}
        if csv_id not in rows:
            die(f"'{csv_id}' is not a row of {A.csv}; pass --csv-id (KDP models: --csv-id KDP)")
        row = rows[csv_id]
        is_model = (csv_id != A.name)
        model = None
        mj = A.model_json or os.path.join(os.path.dirname(os.path.abspath(A.structure)), "kdp_models.json")
        if os.path.exists(mj):
            mjd = json.load(open(mj))
            model = mjd.get("models", {}).get(A.name)
            if A.model_json and model is None:
                die(f"{mj} has no model '{A.name}'")
        if is_model and model is None:
            die(f"'{A.name}' is a model of CSV row '{csv_id}' but has no entry in a model json (--model-json)")

        if A.no_h_normalise:
            at_conv, hrec = at_in.copy(), dict(applied=False, reason="--no-h-normalise (H positions kept as given)")
        else:
            at_conv, hrec = h_normalise(at_in)
        ds_conv = spg(at_conv, A.symprec)
        conv_sym = symmetry_record(ds_conv)
        csv_src = f"{os.path.relpath(os.path.abspath(A.csv), REPO)} row {csv_id}"
        if is_model:
            conv_sym["setting"]["published_symbol"] = None
            conv_sym["setting"]["published_symbol_source"] = (
                f"ordered-H model of {csv_src} ({row.get('space_group')}); the model's own group is the spglib one "
                "(structures/ordered/README.md)")
        else:
            conv_sym["setting"]["published_symbol"] = row.get("space_group")
            conv_sym["setting"]["published_symbol_source"] = csv_src
        centring = find_centring(ds_conv)
        if centring == "P":
            at, prec = at_conv.copy(), dict(centring="P", n_centring=1, P_rows_in_conventional_basis=np.eye(3).tolist(),
                                            P_inverse=np.eye(3).tolist(), relations="calculation cell = conventional cell",
                                            conventional_index_of_each_calc_atom=list(range(len(at_conv))),
                                            max_translational_deviation_A=0.0)
        else:
            at, prec = to_primitive(at_conv, centring)
        ds = spg(at, A.symprec)
        if ds.number != ds_conv.number:
            die(f"primitive cell has space group {ds.number}, conventional {ds_conv.number}")
        # ---- CSV checks
        csv_centro = row["centrosymmetric"].strip().lower() == "yes"
        chk = dict(csv_row=csv_id, csv_centrosymmetric=row["centrosymmetric"],
                   centrosymmetric_spglib=conv_sym["centrosymmetric"],
                   centrosymmetry_ok=(csv_centro == conv_sym["centrosymmetric"]))
        if not chk["centrosymmetry_ok"]:
            die(f"centrosymmetry from spglib ({conv_sym['centrosymmetric']}) differs from the CSV ({row['centrosymmetric']})")
        try:
            import gemmi
            nm = row["space_group"].replace("(1)", "1").replace("P21", "P 21")
            g = gemmi.find_spacegroup_by_name(nm) or gemmi.find_spacegroup_by_name(nm.replace("2(1)", " 21"))
            csv_num = g.number if g else None
        except Exception:
            csv_num = None
        chk.update(csv_space_group=row["space_group"], csv_sg_number=csv_num, spglib_sg_number=conv_sym["sg_number"])
        if is_model:
            chk["model_note"] = (f"ordered-H model of the CSV row {csv_id}; its space group ({conv_sym['spacegroup']}) "
                                 "and cell may differ from the row by design (structures/ordered/README.md)")
        else:
            chk["space_group_ok"] = (csv_num == conv_sym["sg_number"])
            if not chk["space_group_ok"]:
                die(f"space group {conv_sym['sg_number']} differs from the CSV {row['space_group']} ({csv_num})")
            chk["atoms_ok"] = (int(row["atoms_per_cell"]) == len(at_conv))
            if not chk["atoms_ok"]:
                die(f"{len(at_conv)} atoms, CSV says {row['atoms_per_cell']}")
            cp = at_conv.cell.cellpar()
            dev = {k: round(abs(cp[i] - float(row[c])) / float(row[c]) * 100, 4)
                   for k, i, c in (("a", 0, "a_A"), ("b", 1, "b_A"), ("c", 2, "c_A"), ("beta", 4, "beta_deg"))}
            chk["cell_dev_pct"] = dev
            chk["cell_ok"] = all(v <= 0.5 for v in dev.values())
            if not chk["cell_ok"]:
                die(f"cell differs from the CSV by more than 0.5 %: {dev}")
        # ---- frame
        frame = dict(definition=("Cartesian frame of the conventional cell as read from the input: x || a, y in the a-b "
                                 "plane (y || b for orthorhombic and b-unique monoclinic cells), z = x cross y. Every QE "
                                 "CELL_PARAMETERS and ABINIT rprim (calculation cell) is written in this frame, so "
                                 "tensors from optic/DFPT/ph.x are in this frame."),
                     conventional_lattice_A=np.round(at_conv.cell[:], 10).tolist(),
                     calc_lattice_A=np.round(at.cell[:], 10).tolist(), **{k: prec[k] for k in (
                         "centring", "n_centring", "P_rows_in_conventional_basis", "P_inverse", "relations")})
        if model:
            frame["model_frame"] = model.get("frame")
            ml = np.array(model["conventional"]["lattice_vectors_A"])
            frame["model_lattice_matches"] = bool(np.allclose(ml, at_conv.cell[:], atol=1e-6))
            if not frame["model_lattice_matches"]:
                die("conventional lattice differs from the model json: the recorded frame/rotation would not apply")
            mp = model.get("primitive", {}).get("transformation_rows_in_conventional_basis")
            if mp is not None:
                frame["model_primitive_transformation_matches"] = bool(np.allclose(mp, prec["P_rows_in_conventional_basis"]))
            rot = model.get("rotation_to_tetragonal_frame")
            if rot and abs(rot.get("theta_deg", 0)) > 1e-9:
                frame["rotation_to_reference_frame"] = dict(
                    R=rot["R"], theta_deg=rot["theta_deg"], reference="tetragonal KDP frame (x_t || a_t, z || c)",
                    note=rot.get("note"), source=os.path.relpath(os.path.abspath(mj), REPO))
        info = dict(name=A.name, csv_id=csv_id, role=row.get("role"), cod_id=row.get("cod_id"),
                    structure_reference=row.get("structure_reference"),
                    model_source=(dict(json=os.path.relpath(os.path.abspath(mj), REPO), entry=A.name) if model else None),
                    generator=gen, source_structure=src_rec, h_normalisation=hrec,
                    conventional_cell=dict(natoms=len(at_conv), formula=at_conv.get_chemical_formula(),
                                           cellpar=[round(float(x), 6) for x in at_conv.cell.cellpar()],
                                           volume_A3=round(float(at_conv.get_volume()), 4), **conv_sym),
                    csv_check=chk, frame=frame, history=[])
        info["calculation_cell"] = dict(
            kind=("primitive" if centring != "P" else "conventional (lattice not centred)"), natoms=len(at),
            formula=at.get_chemical_formula(), cellpar=[round(float(x), 6) for x in at.cell.cellpar()],
            volume_A3=round(float(at.get_volume()), 4), **symmetry_record(ds),
            conventional_index_of_each_calc_atom=prec["conventional_index_of_each_calc_atom"],
            max_translational_deviation_A=prec["max_translational_deviation_A"])
    else:
        if not os.path.exists(info_path):
            die(f"{info_path} not found: run the initial generation first")
        info = json.load(open(info_path))
        at = at_in
        old = np.array(info["frame"]["calc_lattice_A"])
        ref = read(os.path.join(base_dir, "00_structure", f"{A.name}_Hnorm_cell.xyz"))
        if len(at) != len(ref) or at.get_chemical_symbols() != ref.get_chemical_symbols():
            die("atom count/order differs from 00_structure: inputs would not match the records")
        cell_same = bool(np.allclose(at.cell[:], old, atol=1e-4))
        if not cell_same and not (A.allow_cell_change and mode in ("from_relaxed", "vc_start")):
            die(f"cell differs from the recorded calculation cell (max {np.abs(at.cell[:] - old).max():.2e} A); "
                "use --allow-cell-change for vc-relaxed-cell optics")
        dfr = at.get_scaled_positions() - ref.get_scaled_positions()
        dfr -= np.round(dfr)
        moved = float(np.linalg.norm(dfr @ at.cell[:], axis=1).max())
        if moved > 1.0:
            die(f"an atom is {moved:.2f} A from its position in 00_structure: atom order differs or the structure is "
                "not a relaxation of the recorded one")
        src_rec["max_displacement_from_00_structure_A"] = round(moved, 4)
        ds = spg(at, A.symprec)
        centring = "P"
        csv_centro = info["conventional_cell"]["centrosymmetric"]
        if symmetry_record(ds)["centrosymmetric"] != csv_centro:
            die("centrosymmetry of the relaxed structure differs from the input structure")
        if ds.number != info["calculation_cell"]["sg_number"]:
            warn(f"relaxed structure has space group {ds.number} (input {info['calculation_cell']['sg_number']}) "
                 f"at symprec {A.symprec}")
        info["generator"] = gen
    sym = at.get_chemical_symbols()
    els = sorted(set(sym), key=lambda e: Z[e])
    centro = bool(info["conventional_cell"]["centrosymmetric"])

    # ------------------------------------------------ pseudopotentials, electrons
    if A.no_pseudo_check and (A.pseudo_dir or A.nc_dir or A.hse_nc_dir):
        die("--no-pseudo-check cannot be combined with --pseudo-dir/--nc-dir/--hse-nc-dir")
    if not A.no_pseudo_check and not A.list_qmeshes and not (A.pseudo_dir and A.nc_dir):
        die("pass both --pseudo-dir (SSSP UPF) and --nc-dir (PseudoDojo psp8), e.g. --pseudo-dir $ESPRESSO_PSEUDO "
            "--nc-dir $ABI_PSPDIR, so names and valences are read from the files (HANDOVER section 8, pitfall 7); "
            "--no-pseudo-check is the explicit opt-out")
    expected_note = ("expected values (SSSP 1.3.0 efficiency PBE / PseudoDojo NC-SR v0.4 PBE standard names, valences "
                     "and published md5s), not checked against files")
    pcheck = {}
    if A.pseudo_dir:
        qe_ps = find_pseudos(els, A.pseudo_dir, "upf", SSSP_EXPECTED)
        pcheck["qe"] = "names, z_valence and md5 read from the files in --pseudo-dir"
    else:
        qe_ps = expected_pseudos(els, SSSP_EXPECTED)
        pcheck["qe"] = expected_note
    if A.nc_dir:
        ab_ps = find_pseudos(els, A.nc_dir, "psp8", DOJO_EXPECTED)
        pcheck["abinit"] = "names, zion, pspxc and md5 read from the files in --nc-dir"
    else:
        ab_ps = expected_pseudos(els, DOJO_EXPECTED)
        pcheck["abinit"] = expected_note
    if A.no_pseudo_check:
        pcheck["note"] = ("--no-pseudo-check: re-run with --pseudo-dir and --nc-dir where the files are, to record md5s "
                          "and confirm the valences")
    pcheck["dir_note"] = ("the files are identified by their md5 (and the published md5 where one is on record); "
                          "qe_dir_given/abinit_dir_given are only the folders this run read them from, which may be "
                          "temporary copies. pw.x reads $ESPRESSO_PSEUDO and ABINIT $ABI_PSPDIR at run time; check the "
                          "md5s there against these records (vm/README.md 2.3)")
    nel_qe = sum(qe_ps[s]["zval"] for s in sym)
    nel_ab = sum(ab_ps[s]["zval"] for s in sym)
    if nel_qe % 2 or nel_ab % 2:
        die(f"odd electron count (QE {nel_qe}, ABINIT {nel_ab}): check the structure (charge balance, missing H)")
    if nel_qe != nel_ab:
        warn(f"QE and ABINIT valence electron counts differ ({nel_qe} vs {nel_ab})")
    nocc_qe, nocc = nel_qe // 2, nel_ab // 2
    # --optic-nband-sum-scan: checked here, before any file is written (same band counts as in 03 below)
    scan = sorted(A.optic_nband_sum_scan or [])
    if scan:
        nbc_ = round_up4(Fraction(str(A.nband_factor)) * nocc)
        nbuf_ = round_up4(max(8, Fraction(nbc_, 10)))
        nsum_ = A.optic_nband_sum if A.optic_nband_sum is not None else nbc_
        for n_ in scan:
            if not nocc < n_ <= nbc_:
                die(f"--optic-nband-sum-scan {n_}: each N must be above nocc ({nocc}) and at most the {nbc_} converged "
                    f"bands (nband {nbc_ + nbuf_} - nbdbuf {nbuf_}); raise --nband-factor for a longer scan")
            if n_ == nsum_:
                die(f"--optic-nband-sum-scan {n_}: equals the nband_sum of the optic variants themselves "
                    f"(optic_<variant>.in is that point of the scan); leave it out")

    # ------------------------------------------------ k-meshes
    rots = ds.rotations
    kinfo = {}
    for key, L in (("scf", 20.0), ("dos", 40.0), ("optics", A.kdens_optics)):
        rule = kmesh_rule(at.cell, L)
        m = sym_mesh(rule, rots)
        met = kmesh_metrics(at.cell, m)
        if met["dk_max_per_A"] > 1.0 / L + 1e-5:
            die(f"{key} mesh {m}: k spacing {met['dk_max_per_A']} 1/A is above the target 1/L = {1.0 / L:.5f}")
        kinfo[key] = dict(L_A=L, target_dk_per_A=round(1.0 / L, 5), rule_mesh=list(rule), mesh=list(m),
                          raised_for_symmetry=(tuple(m) != rule), **met,
                          n_full=int(np.prod(m)), n_time_reversal=len(kgrid_tr(m)), n_ibz_spglib=ibz_count(at, m, A.symprec))
    k_scf, k_dos, k_opt = (tuple(kinfo[k]["mesh"]) for k in ("scf", "dos", "optics"))
    qlist = commensurate_qmeshes(k_scf)
    if A.list_qmeshes:
        print(f"{A.name}: k_scf = {k_scf}; commensurate HSE q-meshes (q_i divides k_i), coarsest first:")
        for q in qlist:
            print(f"  {q[0]} {q[1]} {q[2]}   nq = {q[0] * q[1] * q[2]}")
        return
    k_hse = tuple(A.hse_kmesh) if A.hse_kmesh else tuple(k_scf)
    for q in [A.hse_q] + A.hse_q_test:
        if any(k % qq for k, qq in zip(k_hse, q)):
            die(f"HSE q-mesh {q} does not divide the HSE k-mesh {k_hse}; QE would silently fall back. "
                f"Choose from {commensurate_qmeshes(k_hse)}")
    if A.hse_gamma and (k_hse != (1, 1, 1) or any(tuple(q) != (1, 1, 1) for q in [A.hse_q] + A.hse_q_test)):
        die(f"--hse-gamma needs the HSE k-mesh 1 1 1 (--hse-kmesh 1 1 1) and q-meshes 1 1 1; got k {k_hse}, "
            f"q {[A.hse_q] + A.hse_q_test}")
    for ef in A.hse_ecutfock:
        if not 70.0 < ef <= 560.0:
            die(f"--hse-ecutfock {ef:g}: QE needs ecutwfc (70) < ecutfock <= ecutrho (560) Ry")
    for b in A.optic_broadening:
        if not 0 < b < 0.05:
            die(f"--optic-broadening {b:g} Ha is outside (0, 0.05)")

    if A.only_optb88:                # update the existing system in place; everything is checked before any write
        if not old_info or old_info.get("name") != A.name:
            die(f"--only-optb88: no readable {info_path} for {A.name}; run the full initial generation instead")
        old_src = old_info.get("source_structure") or {}
        if (old_src.get("path"), old_src.get("md5")) != (src_rec["path"], src_rec["md5"]):
            die(f"--only-optb88: {src_rec['path']} (md5 {src_rec['md5']}) is not the recorded source structure "
                f"{old_src.get('path')} (md5 {old_src.get('md5')}); use the system's recorded initial command")
        old_ps = (old_info.get("pseudopotentials") or {}).get("qe") or {}
        bad_ps = [e for e in els if [(old_ps.get(e) or {}).get(k) for k in ("file", "md5")] !=
                  [qe_ps[e][k] for k in ("file", "md5")]]
        if bad_ps:
            die(f"--only-optb88: the QE pseudopotentials of {bad_ps} differ from the recorded ones (file or md5)")
        info = old_info
    old_recorded = dict(old_info.get("files", {}))       # inputs recorded by the previous run of this system
    old_kchunks = dict((old_info.get("abinit") or {}).get("kchunks") or {})
    files = info.setdefault("files", {})
    written = set()

    def mk(d):
        p = os.path.join(base_dir, d)
        os.makedirs(p, exist_ok=True)
        return p

    def put(rel, text, mode_=0o644):
        if A.only_ph_scf and rel not in PH_SCF_FILES:
            return                   # --only-ph-scf: every other input stays as it is (not written, not recorded)
        p = os.path.join(base_dir, rel)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, "w") as f:
            f.write(text)
        os.chmod(p, mode_)
        files[rel] = hashlib.md5(text.encode()).hexdigest()
        written.add(rel)

    def free_name(path):
        if not os.path.exists(path):
            return path
        n = 2
        while os.path.exists(f"{path}_{n}"):
            n += 1
        return f"{path}_{n}"

    retired = []

    def retire(rel_paths, why):
        """move earlier generated inputs that this run does not write again to stale_<date>/ (never deleted)"""
        dest_root = None
        for rel in sorted(rel_paths):
            src = os.path.abspath(os.path.join(base_dir, rel))
            if not os.path.isfile(src):
                continue
            if dest_root is None:
                dest_root = free_name(os.path.join(base_dir, f"stale_{today}"))
            dst = os.path.join(dest_root, rel)
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            os.replace(src, dst)
            retired.append(dict(file=rel, moved_to=os.path.relpath(dst, base_dir), why=why))
            parent = os.path.dirname(src)
            while parent != os.path.abspath(base_dir) and os.path.isdir(parent) and not os.listdir(parent):
                os.rmdir(parent)
                parent = os.path.dirname(parent)

    nat = len(at)
    geo_src = (f"{src_rec['path']} (md5 {src_rec['md5']})" +
               ("" if mode != "initial" else (", H-normalised" if hrec.get("applied") else ", H as given")))
    stage = info.setdefault("geometry_per_stage", {})

    # ------------------------------------------------ QE common pieces
    def qe_control(calc, prefix, extra=None):
        c = dict(calculation=calc, prefix=prefix, outdir="./tmp", restart_mode="from_scratch")
        if calc in QE_RESTARTABLE:
            c["max_seconds"] = A.max_seconds
        c.update(extra or {})
        return c

    qe_twin = {}                                       # pw.x input -> its restart_mode='restart' twin

    def pw_texts(rel, nl, cards):
        """{path: text} of a pw.x input and, for an SCF-type one (QE_RESTARTABLE), of its twin <stem>.restart.in,
        identical except restart_mode='restart'"""
        out = {rel: qe_namelists(nl) + cards}
        if nl["CONTROL"]["calculation"] in QE_RESTARTABLE:
            twin = {k: dict(v) for k, v in nl.items()}
            twin["CONTROL"]["restart_mode"] = "restart"
            out[rel[:-len(".in")] + ".restart.in"] = qe_namelists(twin) + cards
        return out

    def put_pw(rel, nl, cards):
        """write a pw.x input; an SCF-type one (QE_RESTARTABLE) also gets <stem>.restart.in, identical except
        restart_mode='restart', for the segment after a clean max_seconds / EXIT stop (made here, never by a job)"""
        for r, text in pw_texts(rel, nl, cards).items():
            if r != rel:
                qe_twin[rel] = r
            put(r, text)

    def qe_system(ecut, ecutrho, d3=True, extra=None):
        s = dict(ibrav=0, nat=nat, ntyp=len(els), ecutwfc=ecut, ecutrho=ecutrho, occupations="fixed")
        if d3:
            s.update(vdw_corr="dft-d3", dftd3_version=4, dftd3_threebody=False)
        s.update(extra or {})
        return s

    conv = 1e-10 * nat
    etot = 1e-5 * nat / 10
    qe_rec = info.setdefault("qe", {})
    qe_common = dict(version="pw.x 7.5 (conda-forge qe 7.5 h19104ac_2, envs/locks/qe.lock.txt)",
                     pseudo_dir="not set in the inputs: pw.x reads $ESPRESSO_PSEUDO (VM runner job_env, vm/setup.sh)",
                     version_note="planned build; the version that ran is read from each output header",
                     restart=("SCF-type pw.x inputs (scf, relax, vc-relax, the HSE scf) have restart_mode='from_scratch' "
                              "and max_seconds, and a twin <stem>.restart.in written here, identical except "
                              "restart_mode='restart' (steps[].restart). After a clean stop (max_seconds or <prefix>.EXIT; "
                              "the output says 'Maximum CPU time exceeded' or 'Program stopped by user request') the next "
                              "segment runs the twin with the same ranks, threads and -nk (INPUT_PW restart_mode). No job "
                              "edits inputs. After an unclean stop (hard kill, power loss) the VM runner restores its "
                              "last snapshot of the prefix's files in outdir before the twin, or reruns <stem>.in from "
                              "scratch if it has none (vm/README.md 3.3, vm/submit_system.py). nscf and bands inputs have no max_seconds and no twin: INPUT_PW forbids "
                              "restart_mode='restart' for non-scf runs, so an interrupted one reruns from scratch "
                              "(steps[].restart = 'rerun')"),
                     max_seconds=A.max_seconds, max_seconds_in="SCF-type pw.x inputs (scf, relax, vc-relax, HSE) only",
                     **({} if A.hse_max_seconds is None else dict(
                         hse_max_seconds=A.hse_max_seconds,
                         hse_max_seconds_note="HSE inputs only (--hse-max-seconds): below one ACE build, so each "
                                              "segment ends with a checkpoint right after a build")),
                     conv_thr_Ry=conv, etot_conv_thr_Ry=etot, forc_conv_thr_Ry_bohr=1e-4)
    if not A.only_optb88:            # --only-optb88 leaves the existing qe records as they are
        qe_rec.update(qe_common)

    if mode in ("initial", "vc_start"):
        d = "01_qe_relax"
        if mode == "initial":
            nl = dict(CONTROL=qe_control("relax", A.name, dict(nstep=A.nstep, tprnfor=True, tstress=False,
                                                                 etot_conv_thr=etot, forc_conv_thr=1e-4)),
                      SYSTEM=qe_system(70, 560), ELECTRONS=dict(conv_thr=conv, mixing_beta=0.4, electron_maxstep=200),
                      IONS=dict(ion_dynamics="bfgs", pot_extrapolation="second_order", wfc_extrapolation="second_order"))
            cards = qe_cards(at, els, qe_ps, k_scf)
            if A.only_optb88:        # the command must reproduce the recorded PBE+D3 relax input and its twin exactly
                for rel, text in pw_texts(f"{d}/relax_fixedcell.in", nl, cards).items():
                    m_new, m_rec = hashlib.md5(text.encode()).hexdigest(), files.get(rel)
                    if m_new != m_rec:
                        die(f"--only-optb88: this command does not reproduce the recorded {rel} (md5 {m_new}, "
                            f"recorded {m_rec}); pass the system's recorded initial command (system_info history) "
                            "plus --relax-optb88 --only-optb88")
                    if not os.path.isfile(os.path.join(base_dir, rel)) or md5_file(os.path.join(base_dir, rel)) != m_rec:
                        die(f"--only-optb88: {os.path.join(base_dir, rel)} is missing or differs from its recorded md5")
            else:
                put_pw(f"{d}/relax_fixedcell.in", nl, cards)
                stage[f"{d}/relax_fixedcell.in"] = geo_src
            if A.relax_optb88:       # PLAN.md Stage 1 fallback: same CONTROL/ELECTRONS/IONS, cell, positions, k
                ob = {k: dict(v) for k, v in nl.items()}
                ob["CONTROL"]["prefix"] = f"{A.name}_optb88"        # never shares outdir files with the D3 relax
                ob["SYSTEM"] = qe_system(70, 560, d3=False, extra=dict(input_dft=OPTB88_DFT))
                put_pw(OPTB88_IN, ob, cards)
                stage[OPTB88_IN] = geo_src
                ob_rec = dict(
                    input=OPTB88_IN, restart_twin=OPTB88_TWIN, step="qe_relax_optb88", prefix=f"{A.name}_optb88",
                    functional=("optB88-vdW (vdW-DF with optB88 exchange; Klimes, Bowler, Michaelides, J. Phys.: "
                                "Condens. Matter 22, 022201 (2010)): Slater + PW LDA correlation + optB88 gradient "
                                "exchange + vdW-DF1 non-local correlation"),
                    input_dft=OPTB88_DFT,
                    vdw_corr="none: no vdw_corr/dftd3 keys (the dispersion is the non-local vdW-DF correlation)",
                    reason="PLAN.md Stage 1 fallback when PBE+D3(BJ) misses the acceptance criteria",
                    plan=("PLAN.md section 5, step 2 (Stage 1): 'Fallback optB88-vdW'; HANDOVER.md Stage 1: 'If a "
                          "structure fails: try optB88-vdW (input_dft='vdw-df-obk8') and report both'"),
                    same_as_relax_fixedcell=("geometry and cell (00_structure: the X-ray/model structure), ecutwfc 70 "
                                             "/ ecutrho 560 Ry, k_scf, conv_thr, etot_conv_thr, forc_conv_thr 1e-4 "
                                             "Ry/bohr, nstep, max_seconds, BFGS with second_order pot/wfc "
                                             "extrapolation: CONTROL, ELECTRONS and IONS are copied from "
                                             "relax_fixedcell.in; only prefix and the SYSTEM functional keys differ"),
                    ecutwfc=70, ecutrho=560, k_mesh=list(k_scf), nstep=A.nstep,
                    prefix_note=(f"own prefix {A.name}_optb88: never shares outdir files (wavefunctions, BFGS history, "
                                 f"EXIT file) with the PBE+D3(BJ) relax (prefix {A.name}) in 01_qe_relax/tmp"),
                    pseudopotentials=("the SSSP files of pseudopotentials.qe, which are PBE-generated, as is standard "
                                      "for vdW-DF runs; input_dft overrides the functional read from the UPF files "
                                      "(pw.x prints 'IMPORTANT: XC functional enforced from input :', QE 7.5 "
                                      "Modules/funct.f90 line 644)"),
                    keyword_source=OPTB88_KEYWORD_SOURCE, kernel=OPTB88_KERNEL,
                    analysis=(f"compare_to_xrd.py 00_structure/{A.name}_Hnorm.cif 01_qe_relax/relax_optb88.out (same "
                              "acceptance criteria as relax_fixedcell); report both functionals (HANDOVER Stage 1)"),
                    written=dict(date=today, by=("--relax-optb88 --only-optb88" if A.only_optb88 else
                                                 "--relax-optb88 (full initial run)"), geometry=geo_src))
            elif OPTB88_IN in old_recorded:
                warn("relax_optb88.in of an earlier run is not written again (no --relax-optb88): it is moved to "
                     "stale_<date>/ with the other unwritten inputs; add --relax-optb88 to keep it")
        if mode == "vc_start":       # PLAN.md 6.2: vc-relax starts from the accepted fixed-cell geometry only
            nl = dict(CONTROL=qe_control("vc-relax", f"{A.name}_vc", dict(nstep=A.nstep_vc, tprnfor=True, tstress=True,
                                                                            etot_conv_thr=etot, forc_conv_thr=1e-4)),
                      SYSTEM=qe_system(80, 640), ELECTRONS=dict(conv_thr=conv, mixing_beta=0.4, electron_maxstep=200),
                      IONS=dict(ion_dynamics="bfgs"),
                      CELL=dict(cell_dynamics="bfgs", cell_dofree="all", press=0.0, press_conv_thr=0.5))
            put_pw(f"{d}/vc_relax.in", nl, qe_cards(at, els, qe_ps, k_scf))
            stage[f"{d}/vc_relax.in"] = geo_src
        if not A.only_optb88:
            qe_rec.update(relax=dict(ecutwfc=70, ecutrho=560, nstep=A.nstep, d3="two-body D3(BJ): dftd3_version=4, "
                                     "dftd3_threebody=.false.", extrapolation="second_order (pot and wfc)",
                                     tstress=False),
                          vc_relax=dict(ecutwfc=80, ecutrho=640, nstep=A.nstep_vc, press_conv_thr_kbar=0.5,
                                        cell_dofree="all", k_mesh=list(k_scf),
                                        written=("01_qe_relax/vc_relax.in, from " + geo_src if mode == "vc_start"
                                                 else "not yet: written only by --vc-start from the accepted "
                                                      "fixed-cell geometry (PLAN.md 6.2), so an X-ray-geometry "
                                                      "vc-relax cannot be run by mistake")))
        if A.relax_optb88:
            qe_rec["relax_optb88"] = ob_rec

    if A.only_optb88:               # finish: only relax_optb88.in (+ twin) were written; record them and stop
        steps = info.setdefault("steps", [])
        ids = [s_.get("id") for s_ in steps]
        if "qe_relax_optb88" in ids:
            steps[ids.index("qe_relax_optb88")] = optb88_step(A.name)
        else:
            steps.insert(next((ids.index(x) + 1 for x in ("qe_vc_relax", "qe_relax") if x in ids), 0),
                         optb88_step(A.name))
        if OPTB88_STEPS_NOTE not in info.get("steps_note", ""):
            info["steps_note"] = info.get("steps_note", "") + OPTB88_STEPS_NOTE
        info["history"].append(dict(date=today, mode="only_optb88", command=cmd, source=src_rec,
                                    written=[OPTB88_IN, OPTB88_TWIN],
                                    generator={k: gen[k] for k in ("git_head", "script_modified_vs_head", "script_md5")}))
        json.dump(info, open(info_path, "w"), indent=1)
        print(json.dumps(dict(name=A.name, mode="only_optb88", written=[os.path.join(base_dir, OPTB88_IN),
                                                                        os.path.join(base_dir, OPTB88_TWIN)])))
        return

    if mode == "initial":
        d0 = mk("00_structure")
        write(os.path.join(d0, f"{A.name}_Hnorm.cif"), at)
        write(os.path.join(d0, f"{A.name}_Hnorm_cell.xyz"), at, format="extxyz")
        write(os.path.join(d0, f"{A.name}_conventional.cif"), at_conv)
        write(os.path.join(d0, f"{A.name}_conventional.extxyz"), at_conv, format="extxyz")
        for f in (f"{A.name}_Hnorm.cif", f"{A.name}_Hnorm_cell.xyz", f"{A.name}_conventional.cif",
                  f"{A.name}_conventional.extxyz"):
            files[f"00_structure/{f}"] = md5_file(os.path.join(d0, f))
            written.add(f"00_structure/{f}")
        info["structure_files"] = {
            f"00_structure/{A.name}_Hnorm_cell.xyz": "calculation cell, extxyz, frame preserved, same atom order as every input",
            f"00_structure/{A.name}_Hnorm.cif": ("calculation cell as CIF (compare_to_xrd.py reference); a CIF keeps only "
                                                  "cell parameters, so a reader may reorient a non-orthogonal primitive cell"),
            f"00_structure/{A.name}_conventional.extxyz": "conventional cell after H normalisation, frame preserved",
            f"00_structure/{A.name}_conventional.cif": "conventional cell after H normalisation"}

    if mode == "vc_start":
        info["history"].append(dict(date=today, mode=mode, command=cmd, source=src_rec))
        for st_ in info.get("steps", []):
            if st_.get("id") == "qe_vc_relax":
                st_["status"] = f"ready ({today}, from {src_rec['path']})"
        json.dump(info, open(info_path, "w"), indent=1)
        print(json.dumps(dict(name=A.name, mode=mode, written=f"{base_dir}/01_qe_relax/vc_relax.in")))
        return

    # ------------------------------------------------ 02 QE electronic
    d = "02_qe_electronic"
    nb_scf = nocc_qe + 16
    nb_dos = int(nocc_qe * 1.5)
    nb_bands = int(math.ceil(nocc_qe * A.bands_nbnd_factor))
    nb_hse = nocc_qe + 16
    nb_kopt = nocc_qe + 8
    nl = dict(CONTROL=qe_control("scf", A.name, dict(tprnfor=True, tstress=True, verbosity="high")),
              SYSTEM=qe_system(70, 560, extra=dict(nbnd=nb_scf)),
              ELECTRONS=dict(conv_thr=conv, mixing_beta=0.4, electron_maxstep=200))
    put_pw(f"{d}/scf.in", nl, qe_cards(at, els, qe_ps, k_scf))
    nl = dict(CONTROL=qe_control("nscf", A.name, dict(verbosity="high")),
              SYSTEM=qe_system(70, 560, extra=dict(occupations="tetrahedra", nbnd=nb_dos)),
              ELECTRONS=dict(conv_thr=conv, diago_full_acc=True))
    put_pw(f"{d}/nscf_dos.in", nl, qe_cards(at, els, qe_ps, k_dos))
    put(f"{d}/projwfc.in", f"&projwfc\n  prefix = '{A.name}'\n  outdir = './tmp'\n  DeltaE = 0.02\n"
                           f"  degauss = 0.005\n  filpdos = '{A.name}.pdos'\n/\n")
    kb, path_rec = band_path(at, ds, centring if mode == "initial" else "P", A.bands_npoints,
                             info["frame"]["P_rows_in_conventional_basis"])
    nl = dict(CONTROL=qe_control("bands", A.name, dict(verbosity="high")),
              SYSTEM=qe_system(70, 560, extra=dict(nbnd=nb_bands)),
              ELECTRONS=dict(conv_thr=conv, diago_full_acc=True))
    put_pw(f"{d}/bands.in", nl, qe_cards(at, els, qe_ps, kblock=kb))
    put(f"{d}/bands_pp.in", f"&bands\n  prefix = '{A.name}'\n  outdir = './tmp'\n  filband = '{A.name}.bands.dat'\n"
                            f"  lsym = .false.\n/\n")
    # QE PBE on the ABINIT k_opt grid: the ABINIT-vs-QE PBE gap check on identical k-points (PLAN 6.3)
    nl = dict(CONTROL=qe_control("nscf", A.name, dict(verbosity="high")),
              SYSTEM=qe_system(70, 560, extra=dict(nbnd=nb_kopt)),
              ELECTRONS=dict(conv_thr=conv, diago_full_acc=True))
    put_pw(f"{d}/nscf_kopt.in", nl, qe_cards(at, els, qe_ps, k_opt))

    hse_nosym_needed = hse_nosym(at.cell[:], ds.rotations)
    if hse_nosym_needed:
        warnings.warn(f"{A.name}: a symmetry operation mixes cell axes of unequal length; the HSE inputs get "
                      f"nosym = .true. (QE EXX FFT-grid constraint)")

    def hse_input(prefix, q, ecutfock=None, nc=None, nc_ecut=None):
        """(namelists, cards) of an HSE scf input, for put_pw"""
        sx = dict(nbnd=nb_hse, input_dft="hse", exxdiv_treatment="gygi-baldereschi", nqx1=q[0], nqx2=q[1], nqx3=q[2])
        if hse_nosym_needed:
            sx["nosym"] = True
        if ecutfock is not None:
            sx["ecutfock"] = float(ecutfock)
        ctl = dict(tprnfor=False, tstress=False, verbosity="high")
        if A.hse_max_seconds is not None:
            ctl["max_seconds"] = A.hse_max_seconds
        if nc is not None:
            ctl["pseudo_dir"] = "./pseudo_nc"
        nl_ = dict(CONTROL=qe_control("scf", prefix, ctl),
                   SYSTEM=(qe_system(70, 560, d3=False, extra=sx) if nc is None else
                           qe_system(nc_ecut, 4 * nc_ecut, d3=False, extra=sx)),
                   ELECTRONS=dict(conv_thr=conv, mixing_beta=0.4, electron_maxstep=200))
        return nl_, qe_cards(at, els, qe_ps if nc is None else nc, k_hse,
                             kblock=(["K_POINTS gamma"] if A.hse_gamma else None))

    put_pw(f"{d}/hse_gap.in", *hse_input(f"{A.name}_hse", A.hse_q))
    hse_files = {"hse_gap.in": dict(prefix=f"{A.name}_hse", q_mesh=list(A.hse_q), pbe_partner="scf.in",
                                    ecutfock_Ry="not set: code default min(ecutrho, 4 ecutwfc) = 280 Ry",
                                    purpose="production HSE06 gap")}
    for q in A.hse_q_test:
        qt = "".join(map(str, q))
        put_pw(f"{d}/hse_gap_q{qt}.in", *hse_input(f"{A.name}_hse_q{qt}", q))
        hse_files[f"hse_gap_q{qt}.in"] = dict(prefix=f"{A.name}_hse_q{qt}", q_mesh=list(q), pbe_partner="scf.in",
                                              purpose="PLAN 6.2 q-mesh test against hse_gap.in (<= 0.05 eV)")
    for ef in A.hse_ecutfock:
        et = f"{ef:g}".replace(".", "p")
        put_pw(f"{d}/hse_gap_ecutfock{et}.in", *hse_input(f"{A.name}_hse_ef{et}", A.hse_q, ecutfock=ef))
        hse_files[f"hse_gap_ecutfock{et}.in"] = dict(
            prefix=f"{A.name}_hse_ef{et}", q_mesh=list(A.hse_q), ecutfock_Ry=ef, pbe_partner="scf.in",
            purpose="PLAN 6.2 ecutfock test against hse_gap.in (<= 0.02 eV); INPUT_PW: ecutfock is 'not implemented "
                    "for US-PP and PAW', so check in the output that the value was applied")
    nc_rec = None
    if A.hse_nc_dir:
        nc_ps = find_pseudos(els, A.hse_nc_dir, "upf", None, need_nc=True)
        nel_nc = sum(nc_ps[s]["zval"] for s in sym)
        if nel_nc != nel_ab:
            die(f"NC UPF valence electrons {nel_nc} differ from the psp8 count {nel_ab}: not the same generation?")
        nc_ecut = 2.0 * A.ecut                                   # Ry: the ABINIT optics cutoff (A.ecut Ha)
        nl = dict(CONTROL=qe_control("scf", f"{A.name}_nc", dict(tprnfor=False, tstress=False, verbosity="high",
                                                                  pseudo_dir="./pseudo_nc")),
                  SYSTEM=qe_system(nc_ecut, 4 * nc_ecut, d3=False, extra=dict(nbnd=nb_hse)),
                  ELECTRONS=dict(conv_thr=conv, mixing_beta=0.4, electron_maxstep=200))
        put_pw(f"{d}/scf_nc_pbe.in", nl, qe_cards(at, els, nc_ps, k_scf))
        put_pw(f"{d}/hse_gap_nc.in", *hse_input(f"{A.name}_hse_nc", A.hse_q, nc=nc_ps, nc_ecut=nc_ecut))
        nc_rec = dict(dir_given=A.hse_nc_dir, pseudopotentials=nc_ps, ecutwfc_Ry=nc_ecut, ecutrho_Ry=4 * nc_ecut,
                      pseudo_dir="./pseudo_nc (link the NC UPF folder there before running: ln -sfn DIR pseudo_nc)")
        hse_files["hse_gap_nc.in"] = dict(prefix=f"{A.name}_hse_nc", q_mesh=list(A.hse_q), pbe_partner="scf_nc_pbe.in",
                                          ecutwfc_Ry=nc_ecut, ecutrho_Ry=4 * nc_ecut,
                                          purpose="PLAN 6.2 NC cross-check (<= 0.05 eV); also a Delta_HSE with the "
                                                  "optics' norm-conserving potentials")
    grids = dict(scf=k_scf, dos=k_dos, optics=k_opt)
    sp_on = {g: [f"{lab} = {v['label_crystal_frame']}" for lab, v in path_rec["special_points"].items()
                 if on_grid(v["k_crystal"], m)] for g, m in grids.items()}
    qe_rec.update(electronic=dict(ecutwfc=70, ecutrho=560, k_scf=list(k_scf), k_dos=list(k_dos), k_opt=list(k_opt),
                                  nbnd_scf=nb_scf, nbnd_nscf_dos=nb_dos, nbnd_bands=nb_bands, nbnd_nscf_kopt=nb_kopt,
                                  nscf_dos="occupations='tetrahedra', nbnd = int(1.5 nocc), diago_full_acc",
                                  nscf_kopt="PBE on the ABINIT k_opt grid (nbnd = nocc + 8) for the ABINIT-vs-QE gap",
                                  band_path=path_rec, special_points_on_grids=sp_on,
                                  order="scf -> nscf_dos -> projwfc -> bands -> bands_pp -> nscf_kopt (each nscf/bands "
                                        "run overwrites the wavefunctions of the prefix, so each reader runs right "
                                        "after its writer); the HSE inputs have their own prefixes and are "
                                        "independent of this chain"),
                  hse=dict(input_dft="hse", nbnd=nb_hse, q_mesh=list(A.hse_q), k_mesh=list(k_hse),
                           k_mesh_note=("k_scf" if tuple(k_hse) == tuple(k_scf) else
                                        "D5 route (Anantha, 29 Oct 2026): Delta_HSE at this reduced mesh; the PBE "
                                        "partner is the PBE SCF printed first by the same HSE run (same k, same nbnd): "
                                        "scripts/scissor.py --pbe-from-hse. KDP test of the reduced mesh: Delta_HSE "
                                        "1.8948 (1x1x1), 1.9299 (2x2x2), 1.8499 eV (4x4x4), PROGRESS.md 29 Oct"),
                           k_points_card=("gamma: QE Gamma-point algorithms (real wavefunctions); same result as "
                                          "automatic 1 1 1, validated on SA_H2PO4 13 Nov 2026 "
                                          "(validation/hse_gamma_tricks/SA_H2PO4)" if A.hse_gamma else "automatic"),
                           ecutfock="not set: QE default min(ecutrho, 4 ecutwfc) = 280 Ry at 70/560",
                           exxdiv_treatment="gygi-baldereschi", vdw="none (D3 does not change eigenvalues)",
                           nosym=bool(hse_nosym_needed),
                           nosym_reason=("a symmetry operation mixes calculation-cell axes of unequal length: QE's EXX "
                                         "set-up would stop with 'incompatible FFT grid' (scale_sym_ops)"
                                         if hse_nosym_needed else None),
                           tstress=False, tprnfor=False, conv_thr_Ry=conv,
                           commensurate_q_meshes=[list(q) for q in qlist], inputs=hse_files, nc_check=nc_rec,
                           gap_recipe=dict(
                               delta_hse=("Delta_HSE = [e_c - e_v]^HSE - [e_c - e_v]^PBE from hse_gap.out and scf.out: "
                                          "same k_scf points and same nbnd, so only the functional differs. Take "
                                          "e_v and e_c at the k_scf points nearest the PBE VBM and CBM found below"),
                               reported_gap=("E_g(HSE) = E_g^PBE at the true band extrema (bands.out path and the "
                                             "k_dos grid of nscf_dos.out) + Delta_HSE. The gap read off k_scf alone "
                                             "overestimates E_g when an extremum is off the grid, and k_scf cannot "
                                             "decide direct vs indirect; decide that from the PBE bands"),
                               abinit_vs_qe=("PLAN 6.3 check (<= 0.03-0.05 eV) at identical k: nscf_kopt.out (QE on "
                                             "k_opt) against the ABINIT gs/nscf_ibz run on the same k_opt; at least "
                                             "at Gamma, which lies on every Gamma-centred grid"),
                               optic_scissor=("optic scissor = dfpt_sciss = Delta_HSE + (E_g^QE - E_g^ABINIT at the "
                                              "same k), converted to Ha (--scissor-ha)"),
                               rule="never subtract gaps taken on different k-point sets: the k-sampling difference "
                                    "alone can exceed the 0.03 eV tolerance",
                               special_points_on_grids=sp_on),
                           note=("conv_thr is 1e-10 x nat, as for the PBE SCF; QE silently falls back to 1x1x1 for a "
                                 "non-commensurate q-mesh, so the generator refuses one")),
                  nocc=nocc_qe, nelec=nel_qe)
    stage["02_qe_electronic"] = geo_src

    # ------------------------------------------------ 03 ABINIT optics
    d = "03_abinit_optics"
    struct = abi_structure(at, els, ab_ps)
    kopt_s = abi_kgrid(k_opt)
    nb_gs = nocc + 8
    nb_conv = round_up4(Fraction(str(A.nband_factor)) * nocc)   # bands converged to tolwfr (PLAN: 2.4 x nocc)
    nbdbuf = round_up4(max(8, Fraction(nb_conv, 10)))            # buffer ON TOP (ABINIT nbdbuf doc: ~10 % of nband)
    nb = nb_conv + nbdbuf
    nsum = A.optic_nband_sum if A.optic_nband_sum is not None else nb_conv
    if not nocc < nsum <= nb - nbdbuf:
        die(f"optic nband_sum {nsum} must be above nocc ({nocc}) and at most nband - nbdbuf ({nb - nbdbuf})")
    kpt_fbz = 2 if centro else 3
    common = (f"ecut {A.ecut:g}\nchkexit 2              # stop cleanly when the runner creates abinit.exit\n"
              "# chkprim keeps its default (1): the calculation cell is primitive\n")
    gen_note = f"generated by scripts/make_inputs.py ({today}); see system_info.json of this system"
    p0 = 3 * nat
    ddk_files = [f"ddk_{c}o_1WF{p0 + i}" for c, i in DIRS]
    rtable = {}                                                  # abinit_restart.py table

    def rt(step_id, dir_, inp, out, kind, restart_input=None, prev=None, done_if="converged", links=None):
        rtable[step_id] = dict(dir=dir_, input=inp, restart_input=restart_input, output=out, prev=prev, kind=kind,
                               done_if=done_if, links=links or {})

    def gs_text(restart=False):
        body = (f'outdata_prefix "gso"\n{"getwfk_filepath " + chr(34) + "gs_prev_WFK" + chr(34) if restart else ""}\n'
                f"kptopt 1\n{kopt_s}nband {nb_gs}\ntolvrs 1.0d-18\nnstep 100\nprtden 1\ndiemac 3.0\n")
        return abi_file(f"{A.name}: ground state (SCF), IBZ" + (" - RESTART from gs_prev_WFK" if restart else ""),
                        [gen_note, "diemac only preconditions the SCF; the converged density is unchanged"],
                        body, struct, common)

    def write_nscf(dir_, step, title, notes, kpt, prev, step_id, den="gso_DEN", kblock=None):
        for rs in (False, True):
            wf = f"{step}_prev_WFK" if rs else prev
            body = (f'outdata_prefix "{step}o"\ngetden_filepath "{den}"\ngetwfk_filepath "{wf}"\niscf -2\n'
                    + (f"kptopt {kpt}\n{kopt_s}" if kblock is None else kblock)
                    + f"nband {nb}\nnbdbuf {nbdbuf}\ntolwfr 1.0d-20\nnstep {A.nscf_nstep}\n")
            put(f"{dir_}/{step}{'_restart' if rs else ''}.abi",
                abi_file(title + (f" - RESTART from {wf}" if rs else ""), [gen_note] + notes, body, struct, common))
        rt(step_id, dir_, f"{step}.abi", f"{step}o_WFK", "WFK", f"{step}_restart.abi", f"{step}_prev_WFK")

    def write_ddk_optic(dir_, wfk, kblock, id_prefix):
        for c, i in DIRS:
            rfdir = " ".join("1" if j == i else "0" for j in (1, 2, 3))
            body = (f'outdata_prefix "ddk_{c}o"\ngetwfk_filepath "{wfk}"\niscf -3\nrfelfd 2\nrfdir {rfdir}\n'
                    f"nqpt 1\nqpt 0 0 0\n{kblock}nband {nb}\nnbdbuf {nbdbuf}\n"
                    "nstep 1\nnline 0\nprtwf 3          # matrix elements only (ABINIT optic tutorial, toptic_1)\n"
                    "tolwfr 1.0d-20\n")
            put(f"{dir_}/ddk_{c}.abi", abi_file(f"{A.name}: DDK along {c} for optic (writes {ddk_files[i - 1]})",
                                                [gen_note, "runs after the previous DDK: steps sharing a directory "
                                                           "share abinit.exit"], body, struct, common))
            rt(f"{id_prefix}ddk_{c}", dir_, f"ddk_{c}.abi", ddk_files[i - 1], "1WF-prtwf3", done_if="completed")

    put(f"{d}/gs.abi", gs_text())
    put(f"{d}/gs_restart.abi", gs_text(True))
    rt("ab_gs", d, "gs.abi", "gso_WFK", "WFK", "gs_restart.abi", "gs_prev_WFK")
    write_nscf(d, "nscf_ibz", f"{A.name}: NSCF in the IBZ (kptopt 1), {nb} bands ({nbdbuf} buffer)", [], 1, "gso_WFK",
               "ab_nscf_ibz")
    write_nscf(d, "nscf_fullbz", f"{A.name}: NSCF on the {'half (time reversal, linear optics only)' if centro else 'full'}"
                                 f" BZ (kptopt {kpt_fbz}), {nb} bands ({nbdbuf} buffer)",
               [("centrosymmetric: no chi(2), so time reversal is used (ABINIT optic tutorial)" if centro else
                 "non-centrosymmetric: optic needs the full BZ for chi(2)")], kpt_fbz, "nscf_ibzo_WFK", "ab_nscf_fullbz")
    write_ddk_optic(d, "nscf_fullbzo_WFK", f"kptopt {kpt_fbz}\n{kopt_s}", "ab_")
    nonlin = [] if centro else [f"{i}{jk}" for i in (1, 2, 3) for jk in ("11", "22", "33", "23", "13", "12")]
    d03 = 0.3 / HA_EV
    variants = {"optic_pbe": (0.0, "PBE, no scissor")}
    if A.scissor_ha is not None:
        variants.update(optic_hse=(A.scissor_ha, "HSE scissor"),
                        optic_hse_plus300meV=(A.scissor_ha + d03, "HSE scissor + 0.3 eV"),
                        optic_hse_minus300meV=(A.scissor_ha - d03, "HSE scissor - 0.3 eV"))
    else:
        variants.update(optic_hse=("__SCISSOR_HSE_HA__", "HSE scissor (pending Stage 2)"),
                        optic_hse_plus300meV=("__SCISSOR_HSE_PLUS_0.3EV_HA__", "HSE scissor + 0.3 eV (pending)"),
                        optic_hse_minus300meV=("__SCISSOR_HSE_MINUS_0.3EV_HA__", "HSE scissor - 0.3 eV (pending)"))
    variants["optic_expedge"] = ((A.scissor_exp_ha, "scissor to the experimental edge")
                                 if A.scissor_exp_ha is not None else
                                 ("__SCISSOR_EXP_EDGE_HA__", "scissor to the experimental edge (pending; only where a "
                                                             "measured edge exists)"))
    vfiles = {}                                                  # optic input stem -> (scissor, what, broadening)
    for v, (sc, w) in variants.items():
        vfiles[v] = (sc, w, OPTIC_BROADENING)
        for b in A.optic_broadening:
            vfiles[f"{v}_b{b:g}".replace(".", "p")] = (sc, f"{w}; broadening {b:g} Ha (PLAN 6.3 test)", b)
    for v, (sc, _, b) in vfiles.items():
        put(f"{d}/{v}.in", optic_text(ddk_files, "nscf_fullbzo_WFK", sc, nsum, nonlin, b))
    # ---- optional nband_sum scan (PLAN 6.3): same WFK/DDK, same optic input except nband_sum; optional steps
    sfiles = {f"{v}_nbs{n_}": (v, n_) for v in vfiles for n_ in scan}   # input stem -> (base variant, nband_sum)
    for s_, (v, n_) in sfiles.items():
        put(f"{d}/{s_}.in", optic_text(ddk_files, "nscf_fullbzo_WFK", vfiles[v][0], n_, nonlin, vfiles[v][2]))

    # ---- optional kptopt 3 check for the linear-only (centrosymmetric) cells: own directory, own abinit.exit
    kpt3_rec = None
    if A.kptopt3_check:
        if not centro:
            die("--kptopt3-check is for the centrosymmetric cells; the others already use kptopt 3")
        dk3 = f"{d}/kptopt3_check"
        write_nscf(dk3, "nscf_fullbz", f"{A.name}: kptopt-3 check, NSCF on the full BZ, {nb} bands",
                   ["compare optic_pbe linear output with ../optic_pbe (kptopt 2); PLAN 6.2"], 3, "../nscf_ibzo_WFK",
                   "ab_kpt3_nscf_fullbz", den="../gso_DEN")
        write_ddk_optic(dk3, "nscf_fullbzo_WFK", f"kptopt 3\n{kopt_s}", "ab_kpt3_")
        put(f"{dk3}/optic_pbe.in", optic_text(ddk_files, "nscf_fullbzo_WFK", 0.0, nsum, [], OPTIC_BROADENING))
        kpt3_rec = dict(dir=dk3, compare="kptopt3_check/optic_pbe linear output vs optic_pbe (kptopt 2)",
                        n_kpt_full=kinfo["optics"]["n_full"], n_kpt_time_reversal=kinfo["optics"]["n_time_reversal"])

    ab_rec = info.setdefault("abinit", {})
    ab_rec.update(version="ABINIT 10.0.3 + optic (conda-forge h56c00c8_2, envs/locks/abinit.lock.txt)",
                  version_note="planned build; the version that ran is read from each .abo header",
                  ecut_Ha=A.ecut, ixc=11, k_optics=list(k_opt), kdens_optics_A=A.kdens_optics,
                  nocc=nocc, nelec=nel_ab, nband_gs=nb_gs, nband_optics=nb, nband_converged=nb_conv,
                  nband_factor=A.nband_factor, nbdbuf_optics=nbdbuf, optic_nband_sum=nsum,
                  nband_rule=(f"nband = round_up4({A.nband_factor:g} x nocc) + nbdbuf = {nb_conv} + {nbdbuf}: the "
                              f"{nb_conv} bands the plan specifies are all converged to tolwfr; the nbdbuf buffer "
                              "bands on top are not (ABINIT nbdbuf doc: raise nband by the buffer). The NSCF/DDK carry "
                              f"{nbdbuf} more bands than before ({nbdbuf / nb_conv * 100:.0f} %), at a cost that "
                              "grows at least linearly with nband"),
                  optic_nband_sum_rule=("nband_sum = the converged bands (default)" if A.optic_nband_sum is None else
                                        f"--optic-nband-sum {A.optic_nband_sum} (nband_sum scan)"),
                  kptopt_fullbz=kpt_fbz, optic_lin_components=["11", "22", "33", "23", "13", "12"],
                  optic_nonlin_components=nonlin, optic_parameters=dict(broadening_Ha=OPTIC_BROADENING, domega_Ha=0.0003,
                                                                       maxomega_Ha=0.40, tolerance=0.002),
                  optic_variants={v: dict(file=f"{d}/{v}.in", scissor_Ha=(sc if not isinstance(sc, str) else None),
                                          broadening_Ha=b,
                                          status=("ready" if not isinstance(sc, str) else f"template ({sc})"), what=w)
                                  for v, (sc, w, b) in vfiles.items()},
                  optic_files=dict(wfk="nscf_fullbzo_WFK", ddk=ddk_files),
                  ddk_for_optic="nstep 1, nline 0, prtwf 3 (validated on toptic_1/2, validation/abinit_toptic/RESULT.md)",
                  nscf_nstep=A.nscf_nstep,
                  kptopt3_check=kpt3_rec, ha_eV=HA_EV)
    if scan:
        ab_rec["optic_nband_sum_scan"] = dict(
            values=scan, base_nband_sum=nsum, nband_converged=nb_conv,
            rule=("optic_<variant>_nbs<N>.in = optic_<variant>.in with nband_sum = N (same WFK, DDK, scissor and "
                  "broadening): the PLAN 6.3 nband_sum scan on this NSCF. Optional steps (steps[].optional): "
                  "vm/submit_system.py submits them only when named in --steps or with --with-scan"),
            inputs={s_: dict(file=f"{d}/{s_}.in", base_variant=v, nband_sum=n_,
                             status=ab_rec["optic_variants"][v]["status"]) for s_, (v, n_) in sfiles.items()})
    else:
        ab_rec.pop("optic_nband_sum_scan", None)        # an earlier run's scan record no longer applies

    # ---- optional k-chunks for the full-BZ step: one subdirectory per chunk (own abinit.exit, can run anywhere)
    chunk_root = os.path.join(base_dir, d, "chunks")
    layout = (A.kchunks, list(k_opt), kpt_fbz, "per-chunk subdirectories")
    old_layout = (old_kchunks.get("n_chunks"), old_kchunks.get("k_mesh"), old_kchunks.get("kptopt_equivalent"),
                  old_kchunks.get("layout"))
    if not A.only_ph_scf and os.path.isdir(chunk_root) and (A.kchunks == 1 or layout != old_layout):
        dst = free_name(os.path.join(base_dir, d, f"chunks_stale_{today}"))
        os.replace(chunk_root, dst)
        retired.append(dict(file=f"{d}/chunks/", moved_to=os.path.relpath(dst, base_dir),
                            why=f"k-chunk layout {old_layout[:2]} replaced by {layout[:2]}"))
        for rel in [r for r in old_recorded if r.startswith(f"{d}/chunks/")]:
            old_recorded.pop(rel)
    if A.kchunks > 1:
        if kpt_fbz == 3:
            full = kgrid_full(k_opt)
            pairs, done = [], set()
            for k in full:
                if k in done:
                    continue
                mk_ = neg(k, k_opt)
                done |= {k, mk_}
                pairs.append((k, mk_))
            chunks = [[] for _ in range(A.kchunks)]
            for pi, (k, mk_) in enumerate(pairs):
                chunks[pi % A.kchunks].append((k, 1))
                if mk_ != k:
                    chunks[(pi + 1) % A.kchunks].append((mk_, 1))
        else:
            tr = kgrid_tr(k_opt)
            chunks = [tr[c::A.kchunks] for c in range(A.kchunks)]
        if any(not c for c in chunks):
            die(f"--kchunks {A.kchunks} leaves an empty chunk ({kinfo['optics']['n_full']} k-points)")
        Lk = lcm(*k_opt)
        wtot = sum(w for c in chunks for _, w in c)
        crec = []
        for ci, ch in enumerate(chunks, 1):
            tag = f"c{ci:02d}"
            cd = f"{d}/chunks/{tag}"
            kl = "\n".join(f"   {k[0] * (Lk // k_opt[0])} {k[1] * (Lk // k_opt[1])} {k[2] * (Lk // k_opt[2])}"
                           for k, _ in ch)
            wl = " ".join(str(w) for _, w in ch)
            kblock = (f"kptopt 0\nnkpt {len(ch)}\nkptnrm {Lk}\nkpt\n{kl}\nwtk {wl}\nistwfk *1\n")
            write_nscf(cd, "nscf_fullbz", f"{A.name}: full-BZ NSCF, k-chunk {ci}/{A.kchunks} ({len(ch)} k-points)",
                       ["explicit k list (kptopt 0); combine optic outputs with the weights in ../kchunks.json",
                        "UNVALIDATED: test chunked vs unchunked on toptic_1 before production use"],
                       0, "../../nscf_ibzo_WFK", f"ab_{tag}_nscf_fullbz", den="../../gso_DEN", kblock=kblock)
            write_ddk_optic(cd, "nscf_fullbzo_WFK", kblock, f"ab_{tag}_")
            for v, (sc, _, b) in vfiles.items():
                put(f"{cd}/{v}.in", optic_text(ddk_files, "nscf_fullbzo_WFK", sc, nsum, nonlin, b))
            for s_, (v, n_) in sfiles.items():
                put(f"{cd}/{s_}.in", optic_text(ddk_files, "nscf_fullbzo_WFK", vfiles[v][0], n_, nonlin, vfiles[v][2]))
            w = sum(x for _, x in ch)
            crec.append(dict(chunk=tag, dir=cd, nkpt=len(ch), weight=f"{w}/{wtot}", weight_float=w / wtot,
                             kpt_numerators=[[k[q] * (Lk // k_opt[q]) for q in range(3)] for k, _ in ch], kptnrm=Lk,
                             multiplicities=[x for _, x in ch]))
        kc = dict(n_chunks=A.kchunks, k_mesh=list(k_opt), kptopt_equivalent=kpt_fbz, layout=layout[3],
                  total_multiplicity=wtot,
                  rule=("optic sums wtk(k) x k-local terms (m_optic_tools.F90), so for every component: "
                        "chi2_total = sum_c W_c chi2_c and eps_total - 1 = sum_c W_c (eps_c - 1), W_c = weight; derived "
                        "quantities (n, Delta n, |d|) only after combining"),
                  pairing=("kptopt-3 list: k and -k are put in different chunks, so no chunk can be folded by time "
                           "reversal" if kpt_fbz == 3 else "time-reversal-reduced list with multiplicities 1 or 2"),
                  status="UNVALIDATED: run toptic_1 chunked vs unchunked before production use",
                  wall_time_per_chunk="not measured yet: set N from the calibration timing so that each chunk "
                                      "NSCF stays within 8-12 h (PLAN.md 4.4)", chunks=crec)
        put(f"{d}/chunks/kchunks.json", json.dumps(kc, indent=1))
        ab_rec["kchunks"] = {k: v for k, v in kc.items() if k != "chunks"}
    else:
        ab_rec["kchunks"] = dict(n_chunks=1, plan=(
            "PLAN.md 4.4 wants the long full-BZ NSCF steps cut into 8-12 h segments. Until the toptic chunk test "
            "passes, the full-BZ NSCF is cut by time instead (abinit.exit + nscf_fullbz_restart.abi); once it passes, "
            "regenerate SA_Cl and SA_SO4 with --kchunks N chosen from the calibration timing"))

    # ------------------------------------------------ 04 phonons (QE ph.x at Gamma)
    d = "04_phonons"
    pre = f"{A.name}_ph"
    nl = dict(CONTROL=qe_control("scf", pre, dict(tprnfor=True, tstress=False)), SYSTEM=qe_system(70, 560),
              ELECTRONS=dict(conv_thr=1e-12 * max(1.0, nat / 50), mixing_beta=0.4, electron_maxstep=200))
    cards_ph = qe_cards(at, els, qe_ps, k_scf)
    if A.only_ph_scf:                # without nosym, the command must reproduce the recorded scf_ph.in and twin exactly
        for rel, text in pw_texts(f"{d}/scf_ph.in", nl, cards_ph).items():
            m_new, m_rec = hashlib.md5(text.encode()).hexdigest(), (old_info.get("files") or {}).get(rel)
            if m_new != m_rec:
                die(f"--only-ph-scf: this command does not reproduce the recorded {rel} (md5 {m_new}, recorded "
                    f"{m_rec}); pass the system's recorded --from-relaxed command (system_info history) plus "
                    "--ph-nosym --only-ph-scf")
            if not os.path.isfile(os.path.join(base_dir, rel)) or md5_file(os.path.join(base_dir, rel)) != m_rec:
                die(f"--only-ph-scf: {os.path.join(base_dir, rel)} is missing or differs from its recorded md5")
    if A.ph_nosym:
        nl["SYSTEM"] = qe_system(70, 560, extra=dict(nosym=True))
    put_pw(f"{d}/scf_ph.in", nl, cards_ph)
    put(f"{d}/d3hess.in", f"&input\n  prefix = '{pre}'\n  outdir = './tmp'\n  filhess = '{pre}.hess'\n/\n")

    def ph(title, extra, fildyn, recover):
        return (f"{title}\n&inputph\n  prefix = '{pre}'\n  outdir = './tmp'\n  fildyn = '{fildyn}'\n"
                f"  tr2_ph = 1.0d-16\n  epsil = .true.\n{extra}  dftd3_hess = '{pre}.hess'\n"
                f"  max_seconds = {A.max_seconds}\n" + ("  recover = .true.\n" if recover else "") + "/\n0.0 0.0 0.0\n")

    ph_runs = (("ph_gamma", f"{A.name} phonons + eps_inf + Z* at Gamma", "  trans = .true.\n", f"{pre}.dynG"),
               ("ph_eps_lrpa", f"{A.name} eps_inf at RPA (DV_xc = 0)", "  trans = .false.\n  lrpa = .true.\n",
                f"{pre}_lrpa.dynG"),
               ("ph_eps_lnoloc", f"{A.name} eps_inf without local fields", "  trans = .false.\n  lnoloc = .true.\n",
                f"{pre}_lnoloc.dynG"))
    for name, title, extra, fd in ph_runs:
        put(f"{d}/{name}.in", ph(title, extra, fd, False))
        put(f"{d}/{name}_recover.in", ph(title + " - RECOVER after a max_seconds stop or an interruption", extra, fd,
                                         True))
    put(f"{d}/dynmat.in", f"&input\n  fildyn = '{pre}.dynG'\n  asr = 'crystal'\n  filout = '{A.name}_ir.out'\n/\n")
    info["phonons"] = dict(code="QE ph.x 7.5 at q = 0; D3(BJ) two-body through d3hess.x (vm/validate/qe_ph_d3hess.sh)",
                           scf_conv_thr_Ry=1e-12 * max(1.0, nat / 50), tr2_ph=1e-16, max_seconds=A.max_seconds,
                           order=("scf_ph -> d3hess -> ph_gamma -> dynmat -> ph_eps_lrpa -> ph_eps_lnoloc: the ph.x "
                                  "runs share prefix and outdir (./tmp/_ph0/<prefix>.phsave), so they run one after "
                                  "another"),
                           restart=("every ph.x input has max_seconds. After a clean stop (max_seconds or "
                                    "<prefix>.EXIT: 'Maximum CPU time exceeded' / 'Program stopped by user request' "
                                    "in the output) the next segment runs <name>_recover.in (recover = .true.) in the "
                                    "same directory with the same ranks, threads and -nk. After an unclean stop the VM "
                                    "runner reruns <name>.in from scratch (no snapshot of tmp/_ph0; vm/submit_system.py)"
                                    ". UNVALIDATED: test once in calibration"),
                           note="lrpa/lnoloc need trans=.false. (phq_readin.f90); planned for KDP and the polar salts")
    if A.ph_nosym:
        info["phonons"].update(nosym=True, nosym_reason=PH_NOSYM_REASON)
    if A.only_ph_scf:                # finish: only scf_ph.in (+ twin) were written; record them in the unchanged record
        rec = json.loads(json.dumps(old_info))
        changed = {}
        for rel in PH_SCF_FILES:
            changed[rel] = [rec["files"][rel], files[rel]]
            rec["files"][rel] = files[rel]
        rec.setdefault("phonons", {}).update(nosym=True, nosym_reason=PH_NOSYM_REASON)
        rec["history"].append(dict(date=today, mode="only_ph_scf", command=cmd, source=src_rec, written=list(PH_SCF_FILES),
                                   changed=changed, reason=PH_NOSYM_REASON,
                                   generator={k: gen[k] for k in ("git_head", "script_modified_vs_head", "script_md5")}))
        json.dump(rec, open(info_path, "w"), indent=1)
        print(json.dumps(dict(name=A.name, mode="only_ph_scf", written=[os.path.join(base_dir, r) for r in PH_SCF_FILES],
                              changed=changed)))
        return
    stage["04_phonons"] = geo_src

    # ------------------------------------------------ 05 ABINIT DFPT eps_inf
    d = "05_abinit_dfpt_eps"
    tolwfr, tolvrs = A.dfpt_tolwfr, A.dfpt_tolvrs
    for rs in (False, True):
        wf = "nscf_half_prev_WFK" if rs else "../03_abinit_optics/gso_WFK"
        body = (f'outdata_prefix "nscf_halfo"\ngetden_filepath "../03_abinit_optics/gso_DEN"\n'
                f'getwfk_filepath "{wf}"\niscf -2\nkptopt 2\n{kopt_s}nband {nocc}\nnbdbuf 0\n'
                f"tolwfr {fmt_e(tolwfr)}\nnstep 200\n")
        put(f"{d}/nscf_half{'_restart' if rs else ''}.abi", abi_file(
            f"{A.name}: NSCF, occupied bands only, half BZ (kptopt 2) for DFPT" + (f" - RESTART from {wf}" if rs else ""),
            [gen_note, "pattern of ABINIT tests/tutorespfn/Input/tnlo_6.abi"], body, struct, common))
    rt("dfpt_nscf_half", d, "nscf_half.abi", "nscf_halfo_WFK", "WFK", "nscf_half_restart.abi", "nscf_half_prev_WFK")
    links = ["#!/bin/bash", "# E-field runs read the three full-Sternheimer DDK files as ddki_1WF<pert> (irdddk 1).",
             "set -euo pipefail", 'cd "$(dirname "$0")"']
    for c, i in DIRS:
        p = p0 + i
        rfdir = " ".join("1" if j == i else "0" for j in (1, 2, 3))
        for rs in (False, True):
            body = (f'outdata_prefix "ddk_{c}o"\ngetwfk_filepath "nscf_halfo_WFK"\n'
                    + (f'ird1wf 1\nindata_prefix "ddk_{c}_rs"   # reads ddk_{c}_rs_1WF{p} -> ddk_{c}_prev_1WF{p} '
                       "(link made by ../abinit_restart.py)\n" if rs else "")
                    + f"iscf -3\nrfelfd 2\nrfdir {rfdir}\nnqpt 1\nqpt 0 0 0\nkptopt 2\n{kopt_s}nband {nocc}\nnbdbuf 0\n"
                      f"tolwfr {fmt_e(tolwfr)}\nnstep 100\n")
            put(f"{d}/ddk_{c}{'_restart' if rs else ''}.abi", abi_file(
                f"{A.name}: DDK along {c}, full Sternheimer (for the E-field response)" +
                (" - RESTART from the interrupted first-order WF" if rs else ""),
                [gen_note, "not the optic shortcut: rfelfd 3 needs converged ddk wavefunctions"], body, struct, common))
        rt(f"dfpt_ddk_{c}", d, f"ddk_{c}.abi", f"ddk_{c}o_1WF{p}", "1WF", f"ddk_{c}_restart.abi", f"ddk_{c}_prev_1WF{p}",
           links={f"ddk_{c}_rs_1WF{p}": f"ddk_{c}_prev_1WF{p}"})
        links.append(f"ln -sfn ddk_{c}o_1WF{p} ddki_1WF{p}")
    put(f"{d}/link_ddk.sh", "\n".join(links) + "\n", 0o755)
    dsc = A.dfpt_sciss_ha if A.dfpt_sciss_ha is not None else A.scissor_ha
    tags = {"sciss0": 0.0, "hse": (dsc if dsc is not None else "__DFPT_SCISS_HSE_HA__")}
    for tag, sc in tags.items():
        scs = sc if isinstance(sc, str) else f"{sc:.10f}"
        for c, i in DIRS:
            pe = p0 + 3 + i                                      # E-field perturbation: 3 natom + 3 + idir
            rfdir = " ".join("1" if j == i else "0" for j in (1, 2, 3))
            for rs in (False, True):
                pref = f"efield_{c}_{tag}_rs" if rs else "ddki"
                body = (f'outdata_prefix "efield_{c}_{tag}o"\ngetwfk_filepath "nscf_halfo_WFK"\nirdddk 1\n'
                        + ("ird1wf 1\n" if rs else "")
                        + f'indata_prefix "{pref}"   # reads {pref}_1WF{p0 + 1}..{p0 + 3}'
                        + (f" and {pref}_1WF{pe} (links made by ../abinit_restart.py)\n" if rs else
                           " (run link_ddk.sh first)\n")
                        + f"rfelfd 3\nrfdir {rfdir}\nnqpt 1\nqpt 0 0 0\nkptopt 2\n{kopt_s}nband {nocc}\nnbdbuf 0\n"
                          f"dfpt_sciss {scs}   # Ha\ntolvrs {fmt_e(tolvrs)}\nnstep 100\ndiemac 3.0\n")
                put(f"{d}/efield_{c}_{tag}{'_restart' if rs else ''}.abi", abi_file(
                    f"{A.name}: E-field response along {c}, dfpt_sciss = {scs} Ha" +
                    (" - RESTART from the interrupted first-order WF" if rs else ""),
                    [gen_note, "all three DDK files are read, so the run gives the row eps_{%s,j} for j = x, y, z" % c],
                    body, struct, common))
            lk = {f"efield_{c}_{tag}_rs_1WF{p0 + j}": f"ddk_{cc}o_1WF{p0 + j}" for cc, j in DIRS}
            lk[f"efield_{c}_{tag}_rs_1WF{pe}"] = f"efield_{c}_{tag}_prev_1WF{pe}"
            rt(f"dfpt_efield_{c}_{tag}", d, f"efield_{c}_{tag}.abi", f"efield_{c}_{tag}o_1WF{pe}", "1WF",
               f"efield_{c}_{tag}_restart.abi", f"efield_{c}_{tag}_prev_1WF{pe}", links=lk)
        put(f"{d}/mrgddb_{tag}.in", f"eps_{tag}_DDB\n{A.name} DFPT eps_inf, dfpt_sciss {scs} Ha\n3\n" +
            "".join(f"efield_{c}_{tag}o_DDB\n" for c, _ in DIRS))
        put(f"{d}/anaddb_eps_{tag}.abi", f'ddb_filepath "eps_{tag}_DDB"\noutput_file "anaddb_eps_{tag}.abo"\n'
                                         "ifcflag 0\ndieflag 2\n")
    info["dfpt_eps"] = dict(nband=nocc, nbdbuf=0, kptopt=2, k_mesh=list(k_opt), tolwfr=tolwfr, tolvrs=tolvrs,
                            dfpt_sciss_Ha={t: (s if not isinstance(s, str) else None) for t, s in tags.items()},
                            status={t: ("ready" if not isinstance(s, str) else f"template ({s})") for t, s in tags.items()},
                            order=("(03 gs) -> nscf_half -> ddk_x -> ddk_y -> ddk_z -> link_ddk.sh -> efield_{x,y,z}"
                                   "_sciss0 -> efield_{x,y,z}_hse, one after another (one directory, one abinit.exit) "
                                   "-> mrgddb < mrgddb_<tag>.in -> anaddb anaddb_eps_<tag>.abi (dieflag 2)"),
                            restart=("nscf_half_restart.abi reads nscf_half_prev_WFK; ddk_<c>_restart.abi and "
                                     "efield_<c>_<tag>_restart.abi read the interrupted first-order WF with ird1wf 1 "
                                     "under their own indata_prefix (<step>_rs), linked by abinit_restart.py; "
                                     "UNVALIDATED: test once in calibration"),
                            scissor_recipe="dfpt_sciss for the 'hse' runs = the optic scissor (qe.hse.gap_recipe)",
                            note=("PLAN.md 6.4: dfpt_sciss = HSE scissor for all six, 0 for the small cells; dfpt_sciss "
                                  "does not act on the ddk (ABINIT doc), so the DDK runs are shared"))
    stage["03_abinit_optics"] = stage["05_abinit_dfpt_eps"] = geo_src
    ab_rec["restart"] = dict(
        helper="abinit_restart.py STEP_ID [--apply | --clean-stop] (in the system directory; standard library only)",
        contract=("A step that shares its directory with other ABINIT steps runs after them ('after' edges in "
                  "'steps'), because abinit.exit is per directory and would stop every ABINIT run there. An "
                  "interrupted step resumes as follows. The interrupted output (<step>o_WFK, or the first-order "
                  "<step>o_1WF<p>) is renamed to the _prev name only when (1) the newest .abo of the step ends with "
                  "'Calculation completed.' (ABINIT writes it after closing its files; a chkexit stop still ends this "
                  "way) while the step is not converged, (2) the file has an intact Fortran record structure and (3) "
                  "for a WFK, its number of k-blocks equals nkpt in that .abo. Then the *_restart input runs. After a "
                  "hard kill (no completion line) the output is never used: the last good _prev file is kept and "
                  "the restart input reuses it, or, if there is none (or it is older than the step's input, i.e. "
                  "written for earlier inputs), the original input reruns from scratch. The rename is done by "
                  "'abinit_restart.py STEP --apply', which the job calls before every ABINIT run (the command "
                  "that vm/submit_system.py writes for each step); the runner never "
                  "renames files. On the VM a segment counts as a clean stop when ABINIT exited 0 and "
                  "'abinit_restart.py STEP --clean-stop' passes. A full-BZ WFK of tens of GB cannot be written "
                  "inside the 75 s preemption grace, so the planned checkpoint is a timed stop, not the preemption: "
                  "the VM command creates abinit.exit after --abinit-segment-h hours (default 8, PLAN.md 4.4) and "
                  "ABINIT (chkexit 2) stops cleanly at the end of its current SCF/NSCF iteration."),
        status="UNVALIDATED: test once in calibration (abinit.exit stop and kill -9, on gs, a NSCF and a DFPT step)",
        steps=rtable)
    put("abinit_restart.py", ABINIT_RESTART_PY, 0o755)

    # ------------------------------------------------ 06 CP2K (optional)
    if A.extras:
        d = "06_cp2k_aimd"
        rep = tuple(max(1, math.ceil(9.0 / n)) for n in at.cell.lengths())
        sc = at.repeat(rep)
        v = lambda r: " ".join(f"{q:.6f}" for q in r)
        coords = "\n".join(f"      {s} {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}" for s, p in zip(sc.get_chemical_symbols(),
                                                                                       sc.get_positions()))
        kinds = "".join(f"    &KIND {e}\n      BASIS_SET DZVP-MOLOPT-SR-GTH\n      POTENTIAL GTH-PBE-q{CP2K_Q[e]}\n"
                        f"    &END KIND\n" for e in els)
        Av, Bv, Cv = sc.cell[:]
        put(f"{d}/aimd_nvt_300K.inp", f"""&GLOBAL
  PROJECT {A.name}_AIMD_300K
  RUN_TYPE MD
  PRINT_LEVEL LOW
&END GLOBAL
&FORCE_EVAL
  METHOD QS
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT
    POTENTIAL_FILE_NAME GTH_POTENTIALS
    &MGRID
      CUTOFF 400
      REL_CUTOFF 50
    &END MGRID
    &SCF
      EPS_SCF 1.0E-6
      MAX_SCF 30
      &OT
        MINIMIZER DIIS
        PRECONDITIONER FULL_SINGLE_INVERSE
      &END OT
      &OUTER_SCF
        MAX_SCF 10
        EPS_SCF 1.0E-6
      &END OUTER_SCF
    &END SCF
    &XC
      &XC_FUNCTIONAL PBE
      &END XC_FUNCTIONAL
      &VDW_POTENTIAL
        POTENTIAL_TYPE PAIR_POTENTIAL
        &PAIR_POTENTIAL
          TYPE DFTD3(BJ)
          PARAMETER_FILE_NAME dftd3.dat
          REFERENCE_FUNCTIONAL PBE
        &END PAIR_POTENTIAL
      &END VDW_POTENTIAL
    &END XC
  &END DFT
  &SUBSYS
    &CELL
      A {v(Av)}
      B {v(Bv)}
      C {v(Cv)}
      PERIODIC XYZ
    &END CELL
    &COORD
{coords}
    &END COORD
{kinds}  &END SUBSYS
&END FORCE_EVAL
&MOTION
  &MD
    ENSEMBLE NVT
    STEPS 40000
    TIMESTEP 0.5
    TEMPERATURE 300
    &THERMOSTAT
      TYPE CSVR
      &CSVR
        TIMECON 100
      &END CSVR
    &END THERMOSTAT
  &END MD
&END MOTION
""")
        info["aimd_supercell"] = list(rep)

    # ------------------------------------------------ records
    info.update(
        atoms=dict(natoms_calc=nat, natoms_conventional=info["conventional_cell"]["natoms"],
                   formula_calc=at.get_chemical_formula(), species_order=els,
                   counts={e: sym.count(e) for e in els}),
        electrons=dict(qe=dict(zval={e: qe_ps[e]["zval"] for e in els}, nelec=nel_qe, nocc=nocc_qe),
                       abinit=dict(zval={e: ab_ps[e]["zval"] for e in els}, nelec=nel_ab, nocc=nocc),
                       even=True, spin="unpolarised (closed shell)"),
        centrosymmetric=centro,
        kmesh=dict(rule=("n_i = ceil(L |b_i|) on the calculation cell, b_i = reciprocal vectors without 2 pi "
                         "(|b_i| = 1/d_i, d_i = spacing of the lattice planes normal to b_i); Gamma-centred. The k "
                         "spacing |b_i|/n_i (dk_per_A) is then at most 1/L in every direction for every cell shape, "
                         "so all systems, including the slanted primitive cells, are sampled at the same minimum "
                         "density per 1/A. Raised, never lowered, where the point group needs it"),
                   **kinfo),
        pseudopotentials=dict(check=pcheck, qe=qe_ps, abinit=ab_ps,
                              qe_dir_given=A.pseudo_dir, abinit_dir_given=A.nc_dir,
                              hse_nc=(nc_rec["pseudopotentials"] if nc_rec else None)),
        nband=dict(qe_scf=nb_scf, qe_nscf_dos=nb_dos, qe_bands=nb_bands, qe_nscf_kopt=nb_kopt, qe_hse=nb_hse,
                   abinit_gs=nb_gs, abinit_optics=nb, abinit_optics_converged=nb_conv, abinit_nbdbuf=nbdbuf,
                   abinit_optic_nband_sum=nsum, abinit_dfpt=nocc),
        # flat keys kept from the earlier system_info.json layout
        formula=at.get_chemical_formula(), natoms=nat, spacegroup=info["conventional_cell"]["spacegroup"],
        pointgroup=info["conventional_cell"]["pointgroup"], nelec_qe=nel_qe, nelec_abinit=nel_ab,
        kmesh_scf=list(k_scf), kmesh_dos=list(k_dos), kmesh_optics=list(k_opt),
        abinit_nband_gs=nb_gs, abinit_nband_optics=nb, optic_nonlin_components=nonlin)

    # ---- steps: one input each; 'after' = dependencies. Steps sharing a directory and scratch files are chained.
    old_vc = next((s_ for s_ in old_info.get("steps", []) if s_.get("id") == "qe_vc_relax"), {})
    S = []

    def step(id_, input_, code, after, **kw):
        S.append(dict(id=id_, input=input_, code=code, after=after, **{k: v for k, v in kw.items() if v is not None}))

    def abr(sid):
        return f"abinit_restart.py {sid}" if rtable[sid].get("restart_input") else "rerun (abinit_restart.py says)"

    def pwr(rel):
        """pw.x restart policy: the restart_mode='restart' twin (SCF-type), else 'rerun' (nscf, bands)"""
        return qe_twin.get(rel, "rerun")

    # 01_qe_relax is written only in the initial / --vc-start runs (kept by --from-relaxed): name its twins directly
    step("qe_relax", "01_qe_relax/relax_fixedcell.in", "pw.x", [], prefix=A.name,
         restart="01_qe_relax/relax_fixedcell.restart.in")
    step("qe_vc_relax", "01_qe_relax/vc_relax.in", "pw.x", ["qe_relax accepted", "make_inputs.py --vc-start"],
         prefix=f"{A.name}_vc", restart="01_qe_relax/vc_relax.restart.in",
         status=(old_vc.get("status") if mode == "from_relaxed" and str(old_vc.get("status", "")).startswith("ready")
                 else "not written yet: make_inputs.py --vc-start from the accepted fixed-cell geometry (PLAN 6.2)"))
    optb88 = OPTB88_IN in files        # written by this run (--relax-optb88), or kept from an earlier one (--from-relaxed)
    if optb88:
        S.append(optb88_step(A.name))
    q2 = "02_qe_electronic"
    step("qe_scf", f"{q2}/scf.in", "pw.x", ["--from-relaxed"], prefix=A.name, restart=pwr(f"{q2}/scf.in"))
    step("qe_nscf_dos", f"{q2}/nscf_dos.in", "pw.x", ["qe_scf"], prefix=A.name, restart=pwr(f"{q2}/nscf_dos.in"))
    step("qe_projwfc", f"{q2}/projwfc.in", "projwfc.x", ["qe_nscf_dos"])
    step("qe_bands", f"{q2}/bands.in", "pw.x", ["qe_projwfc"], prefix=A.name, restart=pwr(f"{q2}/bands.in"))
    step("qe_bands_pp", f"{q2}/bands_pp.in", "bands.x", ["qe_bands"])
    step("qe_nscf_kopt", f"{q2}/nscf_kopt.in", "pw.x", ["qe_bands_pp"], prefix=A.name, restart=pwr(f"{q2}/nscf_kopt.in"))
    for f, r in hse_files.items():
        sid = "qe_hse" if f == "hse_gap.in" else "qe_" + f[:-3].replace("hse_gap_", "hse_")
        step(sid, f"{q2}/{f}", "pw.x", ["--from-relaxed"] + (["qe_scf_nc"] if f == "hse_gap_nc.in" else []),
             prefix=r["prefix"], restart=pwr(f"{q2}/{f}"), pbe_partner=f"{q2}/{r['pbe_partner']}")
        if f == "hse_gap_nc.in":
            S.insert(len(S) - 1, dict(id="qe_scf_nc", input=f"{q2}/scf_nc_pbe.in", code="pw.x", after=["--from-relaxed"],
                                      prefix=f"{A.name}_nc", restart=pwr(f"{q2}/scf_nc_pbe.in")))
    a3 = "03_abinit_optics"
    chunk_note = ("alternative: chunks/cNN (run one of the two; chunks UNVALIDATED)" if A.kchunks > 1 else None)
    step("ab_gs", f"{a3}/gs.abi", "abinit", ["--from-relaxed"], restart=abr("ab_gs"))
    step("ab_nscf_ibz", f"{a3}/nscf_ibz.abi", "abinit", ["ab_gs"], restart=abr("ab_nscf_ibz"))
    step("ab_nscf_fullbz", f"{a3}/nscf_fullbz.abi", "abinit", ["ab_nscf_ibz"], restart=abr("ab_nscf_fullbz"),
         note=chunk_note)

    def ddk_chain(id_prefix, dir_, first_after):
        prev = first_after
        for c, _ in DIRS:
            sid = f"{id_prefix}ddk_{c}"
            step(sid, f"{dir_}/ddk_{c}.abi", "abinit", [prev], restart=abr(sid))
            prev = sid
        return prev

    last = ddk_chain("ab_", a3, "ab_nscf_fullbz")
    for v in vfiles:
        step(f"ab_{v}", f"{a3}/{v}.in", "optic", [last], status=ab_rec["optic_variants"][v]["status"])
    scan_note = "nband_sum scan (PLAN 6.3): submitted only when named in --steps or with --with-scan"
    for s_, (v, _) in sfiles.items():
        step(f"ab_{s_}", f"{a3}/{s_}.in", "optic", [last], status=ab_rec["optic_variants"][v]["status"],
             optional=scan_note)
    if kpt3_rec:
        k3 = f"{a3}/kptopt3_check"
        step("ab_kpt3_nscf_fullbz", f"{k3}/nscf_fullbz.abi", "abinit", ["ab_nscf_ibz"], restart=abr("ab_kpt3_nscf_fullbz"))
        last3 = ddk_chain("ab_kpt3_", k3, "ab_kpt3_nscf_fullbz")
        step("ab_kpt3_optic_pbe", f"{k3}/optic_pbe.in", "optic", [last3, "ab_optic_pbe"])
    if A.kchunks > 1:
        for cr in crec:
            tag, cd = cr["chunk"], cr["dir"]
            step(f"ab_{tag}_nscf_fullbz", f"{cd}/nscf_fullbz.abi", "abinit", ["ab_nscf_ibz"],
                 restart=abr(f"ab_{tag}_nscf_fullbz"), note="alternative to ab_nscf_fullbz (UNVALIDATED)")
            lastc = ddk_chain(f"ab_{tag}_", cd, f"ab_{tag}_nscf_fullbz")
            for v in vfiles:
                step(f"ab_{tag}_{v}", f"{cd}/{v}.in", "optic", [lastc], status=ab_rec["optic_variants"][v]["status"])
            for s_, (v, _) in sfiles.items():
                step(f"ab_{tag}_{s_}", f"{cd}/{s_}.in", "optic", [lastc],
                     status=ab_rec["optic_variants"][v]["status"], optional=scan_note)
    p4 = "04_phonons"
    step("ph_scf", f"{p4}/scf_ph.in", "pw.x", ["--from-relaxed"], prefix=f"{A.name}_ph", restart=pwr(f"{p4}/scf_ph.in"))
    step("ph_d3hess", f"{p4}/d3hess.in", "d3hess.x", ["ph_scf"])
    step("ph_gamma", f"{p4}/ph_gamma.in", "ph.x", ["ph_d3hess"], restart=f"{p4}/ph_gamma_recover.in")
    step("ph_dynmat", f"{p4}/dynmat.in", "dynmat.x", ["ph_gamma"])
    step("ph_eps_lrpa", f"{p4}/ph_eps_lrpa.in", "ph.x", ["ph_dynmat"], restart=f"{p4}/ph_eps_lrpa_recover.in")
    step("ph_eps_lnoloc", f"{p4}/ph_eps_lnoloc.in", "ph.x", ["ph_eps_lrpa"], restart=f"{p4}/ph_eps_lnoloc_recover.in")
    d5 = "05_abinit_dfpt_eps"
    step("dfpt_nscf_half", f"{d5}/nscf_half.abi", "abinit", ["ab_gs"], restart=abr("dfpt_nscf_half"))
    lastd = ddk_chain("dfpt_", d5, "dfpt_nscf_half")
    step("dfpt_link_ddk", f"{d5}/link_ddk.sh", "bash", [lastd])
    prev = "dfpt_link_ddk"
    for t in tags:
        for c, _ in DIRS:
            sid = f"dfpt_efield_{c}_{t}"
            step(sid, f"{d5}/efield_{c}_{t}.abi", "abinit", [prev], restart=abr(sid), status=info["dfpt_eps"]["status"][t])
            prev = sid
    for t in tags:
        step(f"dfpt_mrgddb_{t}", f"{d5}/mrgddb_{t}.in", "mrgddb (stdin)", [f"dfpt_efield_{c}_{t}" for c, _ in DIRS])
        step(f"dfpt_anaddb_{t}", f"{d5}/anaddb_eps_{t}.abi", "anaddb", [f"dfpt_mrgddb_{t}"])
    info["steps"] = S
    info["steps_note"] = ("'after' lists the steps (or actions) that must be done first. ABINIT steps that share a "
                          "directory are chained because abinit.exit is per directory; ph.x runs are chained because "
                          "they share ./tmp/_ph0. 'restart' = what may continue an interrupted step: a "
                          "<stem>.restart.in = the pw.x restart_mode='restart' twin, only after a clean max_seconds/EXIT "
                          "stop and with the same ranks, threads and -nk (qe.restart); 'rerun' = not restartable (pw.x "
                          "nscf/bands): run the input again from scratch; a *_recover.in = ph.x recover input, only "
                          "after a clean stop (phonons.restart); 'abinit_restart.py STEP' or 'rerun (abinit_restart.py "
                          "says)' = the job asks the helper before every run (abinit.restart). Steps without 'restart' "
                          "are short post-processing runs that are simply run again. vm/submit_system.py turns these "
                          "steps into runner jobs (vm/README.md 3.5).")
    if scan:
        info["steps_note"] += (" Steps with 'optional' (the optic nband_sum scan) are submitted only when named in "
                               "--steps or with --with-scan.")
    if optb88:
        info["steps_note"] += OPTB88_STEPS_NOTE

    # ---- inputs of an earlier run that this run did not write again: move aside, then record only current files
    keep = ("00_structure/", "01_qe_relax/") if mode == "from_relaxed" else ()
    retire([r for r in old_recorded if r not in written and not (keep and r.startswith(keep))],
           "recorded by an earlier run of make_inputs.py but not written by this one")
    info["files"] = {k: v for k, v in files.items() if k in written or (keep and k.startswith(keep))}
    hist = dict(date=today, mode=mode, command=cmd, source=src_rec)
    if retired:
        hist["retired_inputs"] = retired
        warn(f"{len(retired)} earlier input(s) moved aside: " + ", ".join(sorted({r['moved_to'].split('/')[0] for r in retired})))
    if mode == "from_relaxed":
        hist["cell_changed"] = not cell_same
        info["history"].append(hist)
        info["calculation_cell_current"] = dict(cellpar=[round(float(x), 6) for x in at.cell.cellpar()],
                                                lattice_A=np.round(at.cell[:], 10).tolist(),
                                                volume_A3=round(float(at.get_volume()), 4))
    else:
        info["history"] = [hist]
    os.makedirs(base_dir, exist_ok=True)
    json.dump(info, open(info_path, "w"), indent=1)
    print(json.dumps(dict(name=A.name, mode=mode, natoms=nat, calc_cell=info["calculation_cell"]["kind"],
                          spacegroup=info["conventional_cell"]["spacegroup"], centrosymmetric=centro,
                          nelec=nel_ab, nocc=nocc, k_scf=list(k_scf), k_dos=list(k_dos), k_opt=list(k_opt),
                          nband_optics=nb, nband_converged=nb_conv)))


if __name__ == "__main__":
    main()
