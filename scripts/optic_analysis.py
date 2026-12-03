#!/usr/bin/env python3
"""Read ABINIT optic outputs (linear eps and SHG chi(2)) and report d_ij, Kleinman ratios, refractive indices and
birefringence with the Cartesian frame stated; compare convergence variants against PLAN.md 6.3.

usage (the sulfa venv python: numpy, and spglib for the symmetry check; h5py or netCDF4 optional, for OPTIC.nc):
  python3 scripts/optic_analysis.py PATH [--root STEM] [--optic-input FILE] [--optic-log LOG ...]
          [--system-info FILE | --frame TEXT] [--structure-abi FILE] [--json OUT]
  python3 scripts/optic_analysis.py --compare PATH PATH ... [--series auto|ecut|k|bands|broadening] [--json OUT]

SHG normalisation route (PLAN_2026-11-16_decisions.md §3; validation/optic1083/RESULT.md), recorded in the JSON as
"shg_normalisation" (route, chi_scale, version, evidence) and as chi2.route / chi2.chi_scale:
  * route "R" (chi_scale 1): do_antiresonant .TRUE. or absent (the ABINIT default). nlinopt writes the resonant part
    only; this is the 10.0.3 production route, and every earlier analysis is unchanged.
  * route "(R+AR)/2" (chi_scale 0.5, on Re and Im): do_antiresonant .FALSE. in the optic input AND an optic log
    (<stem>.log, <stem>.seg*.log, <stem>.abo next to the input, or --optic-log) printing ".Version X.Y.Z of OPTIC"
    with X.Y >= 10.4 and the line "Will not use the antiresonant approximation (... nlinopt ...)". From ABINIT 10.4
    (MR1143) nlinopt then adds the anti-resonant terms, so ChiTotRe/Im hold R + AR = 2 x chi(2) in the static limit;
    true chi(2) = (R + AR)/2.
  * STOP (never a guess): .FALSE. with no optic version, or with a version < 10.4 (nlinopt ignores the flag there and
    only nonlin2 adds AR, so the files are R while the input says otherwise); .FALSE. without the nlinopt line; logs,
    input and OPTIC.nc disagreeing on do_antiresonant; more than one optic version among the sources; --compare across
    routes. When OPTIC.nc (<stem>_OPTIC.nc) can be read, the ChiTotRe/Im files must also equal its shg_chi2tot (route R)
    or shg_chi2full (route (R+AR)/2) within 1e-5 of the largest value.
  * --raw-chi: no route logic, chi_scale 1, recorded as route "raw (caller-stated)": only for files whose content the
    caller states, e.g. the 10.0.3 nonlin2 R+AR files linked under nlinopt names by
    validation/optic_antiresonant/analyse_run.sh.

PATH is an optic input (<dir>/<stem>.in or .abi: the outputs <stem>_000i_000j_000k-ChiTotRe.out / -ChiTotIm.out and
<stem>_000i_000j-linopt.out lie next to it, as in a work copy <workroot>/[conv/<TAG>/]<ID>/03_abinit_optics/) or a
directory of outputs with --root STEM (and --optic-input when the input lives elsewhere). Pull a work copy back
without wavefunctions (rsync --exclude '*_WFK' --exclude '*_1WF*' --exclude '*_DEN' --exclude tmp/) and the
system_info.json one or two levels up gives the frame, cell and k/ecut/band settings.

Units (checked, not assumed; record in results/summary.csv with the value):
  * ChiTotRe/ChiTotIm: column 1 = hbar*omega of the FUNDAMENTAL in eV, column 3 = Re/Im chi(2)(-2w;w,w) in pm/V.
    Header line ' # eV          *10^-7 esu        *10^-12 m/V SI units ' (checked in every file) and ABINIT 10.0.3
    (abinit/abinit f77dbb1) src/67_common/m_optic_tools.F90, nlinopt:
      totre=dble(inter2w(iw)+inter1w(iw)+intra2w(iw)+intra1w(iw)+intra1wS(iw))/1.d-7
      write(fout2,'(f15.6,2es15.6)') ene,totre,totre*4._dp*pi*(1._dp/30000._dp)*(1._dp/1.d-5)
    i.e. column 2 = chi_esu / 1e-7 and column 3 = chi_esu * 4 pi / 3e4 / 1e-12 = chi_SI in 1e-12 m/V;
    ene = (iw-1)*de*ha2ev with ha2ev = 2*13.60569172, and the 2w resonance enters as (wmn - 2w), so the energy is
    the fundamental. Every file is also checked numerically: column3/column2 = 4 pi/0.3.
  * d_ijk = chi_ijk / 2 (pm/V); Voigt d_il with l = 1 xx, 2 yy, 3 zz, 4 yz, 5 xz, 6 xy (d14 = d_xyz).
  * linopt: blocks ' # Energy(eV) Im(eps(w))', ' # Energy(eV) Re(eps(w))', ... (linopt in the same source).
Wavelengths: hbar*omega = 1239.84198 eV nm / lambda (SHG fundamentals 1064 and 1550 nm; n at 1064 and 532 nm),
linear interpolation on the omega grid.
NaN gate (26 Nov 2026; Anantha: "Use 1e-10 guard. Yes.", rule 3: every optic analysis checks for NaN/Inf and stops on
it, never skips silently; validation/v4/SA_Cl/diag_sc1e-10/NAN_GATE.md): before anything is read, every optic output of
the root (<stem>_000i_000j[_000k]-linopt.out / -Chi*.out and <stem>_OPTIC.nc) goes through tools/optic_nan_check.py
(stage it next to this script: <repo>/tools/optic_nan_check.py); NaN, Inf or a '*****' field in any of them is a STOP
naming the file. OPTIC.nc is checked when h5py/netCDF4 is importable (else 'NOT CHECKED' on stderr; the text files
hold the same numbers). The JSON records it as "nan_gate". The 31 Oct 2026 rule (a NaN linopt set skipped with a
warning, KDP_c nb16) is withdrawn: it is a STOP too.

Reported, with the frame stated: chi(2) and d_il at 1064 (and 1550) nm and at the lowest omega of the grid
(chi2.static, the near-static limit); max |d| (modulus of the complex d =
(Re + i Im chi)/2); every chi(2) and d is after the chi_scale of its route; Kleinman ratios (Re chi) at the lowest
omega for every permutation set; Re eps (all 6 components, symmetric 3x3 diagonalised) and principal n,
Delta n = n_max - n_min at 1064 and 532 nm, eps at the lowest omega; for the KDP models d36 and d14 in the
tetragonal frame (KDP_a: d_t = R R R d_o with R from system_info frame.rotation_to_reference_frame, checked against
structures/ordered/kdp_models.json; KDP_b/KDP_c: R = 1). Point-group check (spglib on the calculation cell of
gs.abi): components forbidden by symmetry must vanish; missing components are filled from symmetry only when the
computed ones determine them uniquely, and are marked so.

--compare: one row per PATH, sorted by the varied parameter (ecut, number of k-points, nband_sum or broadening,
read from system_info.json and the optic inputs), relative changes and the PLAN 6.3 verdicts:
  ecut 42/48/52 Ha: Delta n changes < 0.002, n < 0.003, max|d| < 3 % (PBE gap < 0.01 eV: from the .abo files,
                    not evaluated here)
  bands:            max|d| at 1064 nm changes < 5 % over the last doubling of nband_sum; Kleinman pairs at
                    omega -> 0 agree within 5 % (largest nband_sum)
  k-mesh:           |d| < 5 %, Delta n < 0.002 (0.001 reported as the strict mark), eps_inf < 0.5 %
  broadening:       0.001/0.004 vs 0.002 Ha: max|d|, n and Delta n change < 1 %
"""
import argparse
import glob
import json
import math
import os
import re
import sys

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NAN_GATE = os.path.join(REPO, "tools", "optic_nan_check.py")         # NaN/Inf gate (26 Nov 2026), see the docstring
_GATE = None
HC_EV_NM = 1239.84198                          # eV nm (task definition; CODATA 2018 hc = 1239.841984 eV nm)
UNIT_LINE = re.compile(r"^\s*#\s*eV\s+\*10\^-7 esu\s+\*10\^-12 m/V SI units\s*$")
ESU_TO_PM_FACTOR = 4 * math.pi / 0.3           # column3 / column2 (m_optic_tools nlinopt)
UNIT_SOURCE = ("column 3 of ChiTotRe/ChiTotIm = chi(2)(-2w;w,w) in 1e-12 m/V = pm/V: file header '# eV *10^-7 esu "
               "*10^-12 m/V SI units' and ABINIT 10.0.3 (f77dbb1) src/67_common/m_optic_tools.F90 nlinopt: "
               "write(fout2,'(f15.6,2es15.6)') ene,totre,totre*4._dp*pi*(1._dp/30000._dp)*(1._dp/1.d-5) with "
               "totre = Re chi_esu/1.d-7 (chi_SI = 4 pi/3e4 chi_esu); column 1 = hbar omega (fundamental) in eV; "
               "column3/column2 = 4 pi/0.3 checked in every file")
LAMBDA_SHG = (1064.0, 1550.0)
LAMBDA_N = (1064.0, 532.0, 546.0)      # 546 nm: the SAN (SA_NO3) Delta n of Zhang et al., Chem. Sci. 2026
AX = "xyz"
VOIGT = {(0, 0): 1, (1, 1): 2, (2, 2): 3, (1, 2): 4, (2, 1): 4, (0, 2): 5, (2, 0): 5, (0, 1): 6, (1, 0): 6}
JK = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]               # Voigt order 1..6
COMP3 = [(i, j, k) for i in range(3) for (j, k) in JK]              # the 18 independent chi(2)_ijk (j <= k)
COMP2 = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]            # eps 11 22 33 23 13 12
KLEINMAN_SETS = [("xxy", "yxx"), ("xxz", "zxx"), ("xyy", "yxy"), ("yyz", "zyy"), ("xzz", "zxz"), ("yzz", "zyz"),
                 ("xyz", "yxz", "zxy")]
KDP_D36_REF = 0.39                                                  # pm/V (PLAN 6.6)
AR_MIN_VERSION = (10, 4)                                            # nlinopt adds AR terms from 10.4 (MR1143)
VERSION_LINE = re.compile(r"^\.Version\s+(\d+)\.(\d+)\.(\d+)\s+of\s+OPTIC", re.M)
AR_ON_LINE = re.compile(r"^\s*Will use the antiresonant approximation", re.M)
AR_OFF_LINE = re.compile(r"^\s*Will not use the antiresonant approximation\s*\(([^)\n]*)\)", re.M)
ROUTE_R, ROUTE_RAR2, ROUTE_RAW = "R", "(R+AR)/2", "raw (caller-stated)"
NC_MATCH_TOL = 1e-5                                                 # ChiTot files vs OPTIC.nc, of the largest value
PLAN63 = dict(ecut=dict(dn=0.002, n=0.003, d=0.03), k=dict(d=0.05, dn=0.002, dn_strict=0.001, eps=0.005),
              bands=dict(d=0.05, kleinman=0.05), broadening=dict(rel=0.01, ref=0.002))


def die(msg):
    sys.exit(f"[optic_analysis] STOP: {msg}")


def nan_gate():
    """tools/optic_nan_check.py, loaded from its path (no sys.path change); a missing gate is a STOP"""
    global _GATE
    if _GATE is None:
        if not os.path.isfile(NAN_GATE):
            die(f"NaN gate {NAN_GATE} not found: stage tools/optic_nan_check.py with scripts/optic_analysis.py "
                f"(rule of 26 Nov 2026: no optic analysis without the NaN/Inf check)")
        import importlib.util
        spec = importlib.util.spec_from_file_location("optic_nan_check", NAN_GATE)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _GATE = mod
    return _GATE


def gate_root(d, root):
    """every optic output of one root through the NaN gate; STOP on NaN/Inf/overflow; returns the JSON record"""
    g = nan_gate()
    pats = [f"{glob.escape(root)}_[0-9][0-9][0-9][0-9]_[0-9][0-9][0-9][0-9]_[0-9][0-9][0-9][0-9]-*.out",
            f"{glob.escape(root)}_[0-9][0-9][0-9][0-9]_[0-9][0-9][0-9][0-9]-*.out"]
    files = sorted({f for p in pats for f in glob.glob(os.path.join(d, p)) if g.is_optic_text(os.path.basename(f))})
    nc = os.path.join(d, root + "_OPTIC.nc")
    if os.path.isfile(nc):
        files.append(nc)
    if not files:
        return None                                       # analyse() stops later: no optic outputs
    try:
        r = g.require_clean(files, what=f"NaN gate {os.path.join(d, root)}")
    except g.OpticNaNError as e:
        die(f"{e}\n(the 1e-10 Ha scissor guard, validation/v4/SA_Cl/diag_sc1e-10/NAN_GUARD.md; never skipped)")
    if r["n_unchecked"]:
        print(f"[optic_analysis] NaN gate {root}: {r['n_checked']} file(s) clean; OPTIC.nc NOT CHECKED "
              f"({r['unchecked'][0]['reason']}; the text files hold the same numbers)", file=sys.stderr)
    return dict(tool="tools/optic_nan_check.py", tool_md5=r["tool_md5"], status=r["status"], n_checked=r["n_checked"],
                n_text=r["n_text"], n_nc=r["n_nc"], nc_not_checked=[os.path.basename(u["path"]) for u in r["unchecked"]])


def cname(c):
    """(i, j, k) -> 'xzz'; (i, j) -> 'xz'"""
    return "".join(AX[x] for x in c)


def canon3(i, j, k):
    return (i, min(j, k), max(j, k))


def voigt(c):
    return f"d{c[0] + 1}{VOIGT[(c[1], c[2])]}"


def ev(lam_nm):
    return HC_EV_NM / lam_nm


# ------------------------------------------------------------------------------------------------ file readers
def read_text(path):
    with open(path) as f:
        return f.read()


def read_optic_input(path):
    """optic namelist input -> dict (numbers, component lists, file names)"""
    out = {}
    text = re.sub(r"[!#].*", "", read_text(path))
    for m in re.finditer(r"(\w+)\s*=\s*([^=/&]*?)(?=,?\s*(?:\w+\s*=|/|&|$))", text, re.S):
        k, v = m.group(1).lower(), m.group(2).strip().rstrip(",").strip()
        out[k] = v.strip("'\"")
    rec = dict(path=path)
    for k in ("broadening", "domega", "maxomega", "scissor", "tolerance"):
        if k in out:
            try:
                rec[k] = float(out[k].replace("d", "e").replace("D", "e"))
            except ValueError:
                rec[k] = out[k]                         # e.g. a __PLACEHOLDER__ of a template
    if "nband_sum" in out:
        rec["nband_sum"] = int(out["nband_sum"])
    for k in ("num_lin_comp", "num_nonlin_comp", "num_nonlin2_comp"):
        if k in out:
            try:
                rec[k] = int(out[k])
            except ValueError:
                rec[k] = out[k]
    for k in ("lin_comp", "nonlin_comp", "nonlin2_comp"):
        if k in out:
            rec[k] = [x.strip() for x in out[k].split(",") if x.strip()]
    # None = absent (ABINIT default .TRUE.); a template placeholder is kept as text and refused by optic_route
    rec["do_antiresonant"] = fortran_logical(out["do_antiresonant"], path) if "do_antiresonant" in out else None
    rec["wfkfile"] = out.get("wfkfile")
    return rec


def fortran_logical(v, path):
    """namelist logical (.TRUE., .true., T, .T., true, .FALSE., F, ...) -> bool; anything else stops"""
    s = v.strip().strip(",").strip()
    if s.startswith("__") and s.endswith("__"):
        return s                                         # placeholder of a template
    m = re.fullmatch(r"\.?([tTfF])[a-zA-Z]*\.?", s)
    if not m:
        die(f"{path}: do_antiresonant = {v!r} is not a Fortran logical")
    return m.group(1).lower() == "t"


def read_optic_nc(path):
    """<stem>_OPTIC.nc -> dict(version, do_antiresonant, shg {comp int: {var: complex array (nomega)}}, wmesh) or
    dict(note=...) when no HDF5/netCDF reader is installed (the file is then not used as evidence)"""
    try:
        import h5py
    except ImportError:
        h5py = None
    if h5py is not None:
        with h5py.File(path, "r") as f:
            ver = f.attrs.get("abinit_version")
            ver = ver.decode() if isinstance(ver, bytes) else (None if ver is None else str(ver))
            get = {k: f[k][()] for k in ("do_antiresonant", "shg_components", "wmesh") if k in f}
            arrs = {k: f[k][()] for k in ("shg_chi2tot", "shg_chi2full") if k in f}
    else:
        try:
            import netCDF4
        except ImportError:
            return dict(path=path, note="not read: no h5py or netCDF4 in this Python")
        with netCDF4.Dataset(path) as f:
            f.set_auto_mask(False)
            ver = getattr(f, "abinit_version", None)
            get = {k: f.variables[k][...] for k in ("do_antiresonant", "shg_components", "wmesh") if k in f.variables}
            arrs = {k: f.variables[k][...] for k in ("shg_chi2tot", "shg_chi2full") if k in f.variables}
    out = dict(path=path, version=ver, do_antiresonant=(int(np.asarray(get["do_antiresonant"]))
                                                         if "do_antiresonant" in get else None),
               wmesh=np.asarray(get["wmesh"], float) if "wmesh" in get else None, shg={})
    comps = [int(c) for c in np.atleast_1d(get.get("shg_components", []))]
    for name, a in arrs.items():
        a = np.asarray(a, float)                         # (ntemp, ncomp, nomega, 2), esu
        if a.ndim != 4 or a.shape[1] != len(comps) or np.abs(a).max() > 1e30:   # 9.97e36 = netCDF fill (not written)
            continue
        for i, c in enumerate(comps):
            out["shg"].setdefault(c, {})[name] = a[0, i, :, 0] + 1j * a[0, i, :, 1]
    return out


def parse_version(s):
    m = re.match(r"\s*(\d+)\.(\d+)\.(\d+)", s or "")
    return tuple(int(x) for x in m.groups()) if m else None


def optic_route(d, root, inp, optic_logs=None, raw=False):
    """SHG normalisation of one optic run (see the module docstring): dict(route, chi_scale, ...); stops when the route
    is ambiguous"""
    vs = lambda v: ".".join(map(str, v))  # noqa: E731
    if raw:
        return dict(route=ROUTE_RAW, chi_scale=1.0, evidence=["--raw-chi: files analysed as written (caller-stated)"])
    if optic_logs:
        logs = list(optic_logs)
        for lg in logs:
            if not os.path.isfile(lg):
                die(f"--optic-log {lg}: no such file")
    else:
        logs = sorted({p for p in [os.path.join(d, root + ".log"), os.path.join(d, root + ".abo")] +
                       glob.glob(os.path.join(d, glob.escape(root) + ".seg*.log")) if os.path.isfile(p)})
    ar_in = None if inp is None else inp.get("do_antiresonant")
    if isinstance(ar_in, str):
        die(f"{inp['path']}: do_antiresonant = {ar_in} (template placeholder): route unknown")
    eff = True if ar_in is None else ar_in
    versions, ar_log, ev = {}, {}, []
    for lg in logs:
        t = read_text(lg)
        found = {tuple(int(x) for x in m) for m in VERSION_LINE.findall(t)}
        if len(found) > 1:
            die(f"{lg}: several optic versions in one log ({sorted(vs(v) for v in found)})")
        if found:
            versions[lg] = found.pop()
        on, off = AR_ON_LINE.search(t), AR_OFF_LINE.search(t)
        if on and off:
            die(f"{lg}: prints both 'Will use' and 'Will not use the antiresonant approximation'")
        if on or off:
            ar_log[lg] = (bool(on), off.group(1).strip() if off else None)
    ncp = os.path.join(d, root + "_OPTIC.nc")
    nc = read_optic_nc(ncp) if os.path.isfile(ncp) else None
    if nc and nc.get("version"):
        v = parse_version(nc["version"])
        if v is None:
            die(f"{ncp}: abinit_version {nc['version']!r} not understood")
        versions[ncp] = v
    if len(set(versions.values())) > 1:
        die("mixed optic versions: " + "; ".join(f"{os.path.basename(k)} {vs(v)}" for k, v in versions.items()))
    version = next(iter(versions.values())) if versions else None
    src_in = ("absent (ABINIT default .TRUE.)" if ar_in is None else (".TRUE." if ar_in else ".FALSE.")) + \
        (f" in {inp['path']}" if inp else " (no optic input found)")
    ev.append(f"do_antiresonant {src_in}")
    for lg, (on, txt) in ar_log.items():
        if on != eff:
            die(f"do_antiresonant disagrees: {src_in}, but {lg} says "
                f"'{'Will use' if on else 'Will not use'} the antiresonant approximation'")
        ev.append(f"{os.path.basename(lg)}: " + ("'Will use the antiresonant approximation'" if on else
                                                 f"'Will not use the antiresonant approximation ({txt})'"))
    if nc and nc.get("do_antiresonant") is not None:
        if bool(nc["do_antiresonant"]) != eff:
            die(f"do_antiresonant disagrees: {src_in}, but {ncp} has do_antiresonant = {nc['do_antiresonant']}")
        ev.append(f"{os.path.basename(ncp)}: do_antiresonant {nc['do_antiresonant']}, abinit_version {nc.get('version')}")
    elif nc:
        ev.append(f"{os.path.basename(ncp)}: {nc.get('note', 'no do_antiresonant variable')}")
    for k, v in versions.items():
        if k != ncp:
            ev.append(f"{os.path.basename(k)}: .Version {vs(v)} of OPTIC")
    rec = dict(do_antiresonant_input=src_in, optic_version=vs(version) if version else None,
               logs=logs, optic_nc=(ncp if nc else None), evidence=ev)
    if eff:
        rec.update(route=ROUTE_R, chi_scale=1.0,
                   note="resonant-only nlinopt (do_antiresonant .TRUE./absent): chi(2) as written (10.0.3 production route)")
    else:
        if version is None:
            die(f"do_antiresonant .FALSE. ({src_in}) but no optic version found (no '.Version X.Y.Z of OPTIC' in "
                f"{logs or 'any log next to the input'}, no readable OPTIC.nc): pass --optic-log")
        if version[:2] < AR_MIN_VERSION:
            die(f"do_antiresonant .FALSE. with optic {vs(version)} < {vs(AR_MIN_VERSION)}: nlinopt ignores the flag there "
                f"(ChiTotRe/Im are the resonant part; only nonlin2 adds AR), so the route is ambiguous")
        named = [txt for on, txt in ar_log.values() if not on]
        if not named or not all(re.search(r"\bnlinopt\b", t) for t in named):
            die(f"do_antiresonant .FALSE. with optic {vs(version)}, but no log line 'Will not use the antiresonant "
                f"approximation (... nlinopt ...)' ({logs or 'no log'}): pass --optic-log")
        rec.update(route=ROUTE_RAR2, chi_scale=0.5,
                   note=f"nlinopt with anti-resonant terms (optic {vs(version)} >= 10.4, do_antiresonant .FALSE.): "
                        f"ChiTotRe/Im = R + AR, true chi(2) = (R + AR)/2")
    rec["_nc"] = nc
    return rec


def check_against_nc(raw_curves, nc, route):
    """ChiTot files (esu/1e-7, column 2) against OPTIC.nc (esu): shg_chi2tot for route R, shg_chi2full for (R+AR)/2"""
    var = "shg_chi2full" if route == ROUTE_RAR2 else "shg_chi2tot"
    out = {}
    for comp, (E, esu7) in raw_curves.items():
        key = 100 * (comp[0] + 1) + 10 * (comp[1] + 1) + comp[2] + 1
        a = (nc.get("shg") or {}).get(key, {}).get(var)
        if a is None or nc.get("wmesh") is None:
            out[cname(comp)] = f"{var} not in OPTIC.nc"
            continue
        w = nc["wmesh"]
        idx = np.searchsorted(w, E - 1e-5)
        if idx.max() >= len(w) or np.abs(w[idx] - E).max() > 2e-5:
            die(f"{nc['path']}: wmesh does not contain the energies of the ChiTot files of {cname(comp)}")
        ref = a[idx] / 1e-7
        scale = max(np.abs(esu7).max(), 1e-300)
        dev = float(np.abs(esu7 - ref).max() / scale)
        if dev > NC_MATCH_TOL:
            die(f"{cname(comp)}: the ChiTot files differ from OPTIC.nc {var} by {dev:.1e} of max (> {NC_MATCH_TOL:g}): "
                f"they are not the {route} route")
        out[cname(comp)] = dev
    return dict(variable=var, max_rel_dev=out)


def _header_float(lines, key):
    for l in lines:
        if key in l:
            nums = re.findall(r"[-+]?\d+\.\d+E[-+]\d+", l)
            return [float(x) for x in nums]
    return None


def read_chi(path):
    """an optic -ChiTotRe.out / -ChiTotIm.out file -> dict(comp, E_eV, pm_V, esu, header)"""
    head, rows = [], []
    for l in read_text(path).splitlines():
        if l.lstrip().startswith("#"):
            head.append(l.rstrip("\n"))
        elif l.strip():
            rows.append([float(x) for x in l.split()])
    if not any(UNIT_LINE.match(h) for h in head):
        die(f"{path}: no unit header line '# eV *10^-7 esu *10^-12 m/V SI units': unknown format, units not verified")
    m = next((re.search(r"component:\s*(\d)\s+(\d)\s+(\d)", h) for h in head if "component" in h), None)
    if not m:
        die(f"{path}: no '#calculated the component' line")
    comp = tuple(int(x) - 1 for x in m.groups())
    a = np.array(rows, float)
    if a.ndim != 2 or a.shape[1] != 3:
        die(f"{path}: expected 3 columns")
    if not np.isfinite(a).all():       # rule of 26 Nov 2026: every reader stops on NaN/Inf (NAN_GUARD.md)
        die(f"{path}: {int((~np.isfinite(a)).sum())} NaN/Inf values: STOP (never skipped; 1e-10 Ha scissor guard, "
            f"validation/v4/SA_Cl/diag_sc1e-10/NAN_GUARD.md)")
    big = np.abs(a[:, 1]) > 1e-3 * max(np.abs(a[:, 1]).max(), 1e-300)
    if big.any():
        r = a[big, 2] / a[big, 1]
        dev = float(np.abs(r / ESU_TO_PM_FACTOR - 1).max())
        if dev > 1e-4:
            die(f"{path}: column3/column2 deviates from 4 pi/0.3 by {dev:.1e}: not the m_optic_tools 10.0.3 format")
    return dict(path=path, comp=comp, E=a[:, 0], esu7=a[:, 1], pm=a[:, 2], header=head,
                broadening=(_header_float(head, "broadening") or [None])[0],
                scissor=(_header_float(head, "scissors") or [None])[0])


def read_linopt(path):
    head, blocks, cur = [], {}, None
    for l in read_text(path).splitlines():
        s = l.strip()
        if s.startswith("#"):
            mm = re.match(r"#\s*Energy\(eV\)\s+(.*)$", s)
            if mm:
                cur = mm.group(1).split("  ")[0].strip()
                blocks[cur] = []
            else:
                head.append(s)
            continue
        if s and cur is not None:
            blocks[cur].append([float(x) for x in s.split()[:2]])
    m = next((re.search(r"component:\s*(\d)\s+(\d)", h) for h in head if "component" in h), None)
    if not m or "Re(eps(w))" not in blocks or "Im(eps(w))" not in blocks:
        die(f"{path}: not an optic linopt file (component line, Re(eps(w)) and Im(eps(w)) blocks expected)")
    re_, im_ = np.array(blocks["Re(eps(w))"]), np.array(blocks["Im(eps(w))"])
    bad = int((~np.isfinite(re_)).sum() + (~np.isfinite(im_)).sum())
    if bad:                            # rule of 26 Nov 2026: every reader stops on NaN/Inf (NAN_GUARD.md)
        die(f"{path}: {bad} NaN/Inf values: STOP (never skipped; 1e-10 Ha scissor guard, "
            f"validation/v4/SA_Cl/diag_sc1e-10/NAN_GUARD.md)")
    return dict(path=path, comp=tuple(int(x) - 1 for x in m.groups()), E=re_[:, 0], re=re_[:, 1], im=im_[:, 1],
                broadening=(_header_float(head, "broadening") or [None, None])[-1],
                scissor=(_header_float(head, "scissors") or [None])[0])


def read_abinit_structure(path):
    """acell/rprim/xred/typat/znucl of an ABINIT input (single dataset values) -> (lattice rows, xred, numbers, unit)"""
    text = re.sub(r"[#!].*", "", read_text(path))
    toks = text.replace('"', " ").split()

    def num(t):
        return float(t.lower().replace("d", "e"))

    def vals(key, n):
        try:
            i = toks.index(key)
        except ValueError:
            die(f"{path}: no '{key}'")
        out = []
        for t in toks[i + 1:]:
            if len(out) >= n:
                break
            mm = re.fullmatch(r"(\d+)\*(.+)", t)
            try:
                out += [num(mm.group(2))] * int(mm.group(1)) if mm else [num(t)]
            except ValueError:
                break
        if len(out) < n:
            die(f"{path}: '{key}' has {len(out)} values, {n} expected")
        return out[:n], toks[i + 1:]
    natom = int(vals("natom", 1)[0][0])
    ntypat = int(vals("ntypat", 1)[0][0])
    acell, rest = vals("acell", 3)
    k = 0
    for t in rest:
        if re.fullmatch(r"(\d+\*)?[-+.\deEdD]+", t):
            k += 1
            continue
        unit = t.lower() if t.lower() in ("angstrom", "angstroms", "bohr", "bohrs") else "bohr"
        break
    else:
        unit = "bohr"
    rprim = np.array(vals("rprim", 9)[0]).reshape(3, 3)
    lat = rprim * np.array(acell)[:, None]
    xred = np.array(vals("xred", 3 * natom)[0]).reshape(natom, 3)
    typat = [int(x) for x in vals("typat", natom)[0]]
    znucl = [int(round(x)) for x in vals("znucl", ntypat)[0]]
    return lat, xred, [znucl[t - 1] for t in typat], unit


# ------------------------------------------------------------------------------------------------ symmetry
def point_group(lat, xred, numbers, symprec):
    import spglib
    spglib.error.OLD_ERROR_HANDLING = False   # spglib >= 2.5: raise on failure instead of the deprecated None
    ds = spglib.get_symmetry_dataset((lat, xred, numbers), symprec=symprec)
    if ds is None:
        die("spglib found no symmetry dataset")
    Lt = np.asarray(lat, float).T
    rots, seen = [], set()
    for W in ds.rotations:
        R = Lt @ W @ np.linalg.inv(Lt)
        key = tuple(np.round(R, 6).ravel())
        if key not in seen:
            seen.add(key)
            rots.append(R)
    return ds.pointgroup, ds.international, rots


def projector(rots, rank):
    """matrix M (n x n) of the group average on the independent components (rank 3: COMP3, rank 2: COMP2)"""
    comps = COMP3 if rank == 3 else COMP2
    n = len(comps)
    M = np.zeros((n, n))
    for c_i, c in enumerate(comps):
        T = np.zeros((3,) * rank)
        if rank == 3:
            T[c[0], c[1], c[2]] = T[c[0], c[2], c[1]] = 1.0
        else:
            T[c[0], c[1]] = T[c[1], c[0]] = 1.0
        P = np.zeros_like(T)
        for R in rots:
            P += (np.einsum("il,jm,kn,lmn->ijk", R, R, R, T) if rank == 3 else R @ T @ R.T)
        P /= len(rots)
        M[:, c_i] = [P[d] for d in comps]
    return M


def symmetry_fill(values, rots, rank):
    """values: {comp: complex}; returns (full {comp: value}, info). Forbidden comps -> 0 (checked); missing allowed
    comps -> inferred only if the computed ones fix the allowed-subspace coefficients uniquely"""
    comps = COMP3 if rank == 3 else COMP2
    M = projector(rots, rank)
    U, S, _ = np.linalg.svd(M)
    r = int((S > 1e-8).sum())
    B = U[:, :r]                                                    # basis of the symmetry-allowed tensors
    forbidden = [c for c_i, c in enumerate(comps) if np.abs(M[c_i]).max() < 1e-8]
    known = [c for c in comps if c in values]
    scale = max([abs(values[c]) for c in known] + [1e-300])
    forb_max = max([abs(values[c]) for c in known if c in forbidden] + [0.0]) / scale
    idx = [comps.index(c) for c in known]
    Bk = B[idx, :]
    rank_k = np.linalg.matrix_rank(Bk, tol=1e-8) if r else 0
    full, inferred = dict(values), []
    resid = None
    if r and rank_k == r:
        y = np.array([values[c] for c in known], complex)
        coef, *_ = np.linalg.lstsq(Bk.astype(complex), y, rcond=None)
        fit = B @ coef
        resid = float(np.abs(Bk @ coef - y).max() / scale)
        for c_i, c in enumerate(comps):
            if c not in values:
                v = complex(fit[c_i])
                full[c] = v if abs(v) > 1e-10 * scale else 0j          # no -0.0000 from round-off
                inferred.append(c)
    else:
        for c in forbidden:
            if c not in full:
                full[c] = 0j
                inferred.append(c)
    missing = [c for c in comps if c not in full]
    return full, dict(n_allowed=r, forbidden=[cname(c) for c in forbidden],
                      computed=[cname(c) for c in known], inferred_from_symmetry=[cname(c) for c in inferred],
                      missing=[cname(c) for c in missing], forbidden_computed_max_rel=forb_max,
                      symmetric_fit_residual_rel=resid)


# ------------------------------------------------------------------------------------------------ analysis
def find_up(start, name, levels=2):
    d = os.path.abspath(start)
    for _ in range(levels + 1):
        p = os.path.join(d, name)
        if os.path.isfile(p):
            return p
        d = os.path.dirname(d)
    return None


def resolve(path, root=None, optic_input=None):
    if os.path.isfile(path):
        d, stem = os.path.dirname(os.path.abspath(path)), os.path.splitext(os.path.basename(path))[0]
        return d, stem, path
    if not os.path.isdir(path):
        die(f"{path}: neither an optic input nor a directory")
    d = os.path.abspath(path)
    if root is None:
        roots = sorted({re.sub(r"_\d{4}_\d{4}(_\d{4})?-[A-Za-z]+\.out$", "", os.path.basename(f))
                        for f in glob.glob(os.path.join(d, "*_[0-9][0-9][0-9][0-9]_[0-9][0-9][0-9][0-9]*.out"))})
        if len(roots) != 1:
            die(f"{path}: pass --root (output roots found: {roots or 'none'})")
        root = roots[0]
    if optic_input is None:
        for ext in (".in", ".abi"):
            if os.path.isfile(os.path.join(d, root + ext)):
                optic_input = os.path.join(d, root + ext)
    return d, root, optic_input


def interp(E, y, e0):
    if not (E[0] <= e0 <= E[-1]):
        return None
    return complex(np.interp(e0, E, np.real(y)) + 1j * np.interp(e0, E, np.imag(y)))


def analyse(path, root=None, optic_input=None, system_info=None, frame=None, structure_abi=None, symprec=1e-3,
            optic_logs=None, raw_chi=False):
    d, root, optic_input = resolve(path, root, optic_input)
    res = dict(dir=d, root=root, optic_input=optic_input, units=UNIT_SOURCE)
    res["nan_gate"] = gate_root(d, root)                 # STOP on NaN/Inf before anything is read (26 Nov 2026)
    inp = read_optic_input(optic_input) if optic_input else None
    res["optic_parameters"] = ({k: inp.get(k) for k in ("broadening", "scissor", "nband_sum", "domega", "maxomega",
                                                        "tolerance", "do_antiresonant", "num_nonlin_comp",
                                                        "num_nonlin2_comp")} if inp else None)
    route = optic_route(d, root, inp, optic_logs, raw_chi)
    nc = route.pop("_nc", None)
    res["shg_normalisation"] = route
    chi_scale = route["chi_scale"]
    si = system_info or find_up(d, "system_info.json")
    info = json.loads(read_text(si)) if si else None
    res["system_info"] = si
    if info:
        fr = info["frame"]
        res["frame"] = dict(definition=fr["definition"], model_frame=fr.get("model_frame"),
                            conventional_lattice_A=fr.get("conventional_lattice_A"),
                            source=os.path.relpath(si, REPO) if si.startswith(REPO) else si)
        ab = info.get("abinit", {})
        res["system"] = dict(name=info.get("name"), centrosymmetric=info.get("centrosymmetric"),
                             ecut_Ha=ab.get("ecut_Ha"), k_optics=ab.get("k_optics"), nocc=ab.get("nocc"),
                             nband_optics=ab.get("nband_optics"), nband_converged=ab.get("nband_converged"))
    elif frame:
        res["frame"] = dict(definition=frame, source="--frame")
        res["system"] = dict(name=None)
    else:
        die(f"no system_info.json at or above {d} and no --frame: a tensor is never reported without its frame")
    if frame and info:
        res["frame"]["note"] = frame
    # ---- symmetry (calculation cell, same frame as the tensors)
    sab = structure_abi or next((p for p in (os.path.join(d, "gs.abi"),
                                             os.path.join(os.path.dirname(si), "03_abinit_optics", "gs.abi") if si
                                             else "") if p and os.path.isfile(p)), None)
    rots = None
    if sab:
        lat, xred, numbers, unit = read_abinit_structure(sab)
        sp = symprec * (1.8897259886 if unit.startswith("bohr") else 1.0)
        pg, sg, rots = point_group(lat, xred, numbers, sp)
        res["symmetry"] = dict(structure=sab, pointgroup=pg, spacegroup=sg, n_rotations=len(rots), symprec_A=symprec)
    else:
        res["symmetry"] = dict(structure=None, note="no gs.abi / --structure-abi: no point-group check")

    # ---- chi(2)
    re_files = sorted(glob.glob(os.path.join(d, f"{glob.escape(root)}_[0-9][0-9][0-9][0-9]_[0-9][0-9][0-9][0-9]_"
                                                f"[0-9][0-9][0-9][0-9]-ChiTotRe.out")))
    chi_curves, raw_esu7 = {}, {}
    for f in re_files:
        cr = read_chi(f)
        fi = f[:-len("ChiTotRe.out")] + "ChiTotIm.out"
        ci = read_chi(fi) if os.path.isfile(fi) else None
        idx = tuple(int(x) - 1 for x in re.findall(r"_(\d{4})", os.path.basename(f))[-3:])
        if idx != cr["comp"]:
            die(f"{f}: header component {cr['comp']} differs from the file name {idx}")
        if ci is not None and not np.allclose(ci["E"], cr["E"]):
            die(f"{fi}: energy grid differs from {f}")
        raw_esu7[cr["comp"]] = (cr["E"], cr["esu7"] + 1j * (ci["esu7"] if ci is not None else 0))
        y = chi_scale * (cr["pm"] + 1j * (ci["pm"] if ci is not None else 0))   # route normalisation (docstring)
        c = canon3(*cr["comp"])
        if c in chi_curves:
            die(f"{f}: component {cname(c)} given twice (j <-> k)")
        chi_curves[c] = dict(E=cr["E"], chi=y, im=ci is not None, broadening=cr["broadening"], scissor=cr["scissor"])
        if inp and isinstance(inp.get("broadening"), float) and cr["broadening"] is not None and \
                abs(cr["broadening"] - inp["broadening"]) > 1e-9:
            die(f"{f}: broadening {cr['broadening']} in the header, {inp['broadening']} in {optic_input}")
        if inp and isinstance(inp.get("scissor"), float) and cr["scissor"] is not None and \
                abs(cr["scissor"] - inp["scissor"]) > 5e-7:
            die(f"{f}: scissor {cr['scissor']} in the header, {inp['scissor']} in {optic_input}")
    badc = sorted(cname(c) for c, v in chi_curves.items() if not np.all(np.isfinite(v["chi"])))
    if badc:
        die(f"{root}: NaN/inf in ChiTot component(s) {', '.join(badc)} (never skipped: NAN_GATE.md)")
    if raw_esu7 and nc and nc.get("shg") and route["route"] != ROUTE_RAW:
        route["optic_nc_check"] = check_against_nc(raw_esu7, nc, route["route"])
    if chi_curves:
        res["chi2"] = shg_summary(chi_curves, rots, info)
        res["chi2"].update(route=route["route"], chi_scale=chi_scale)
    else:
        res["chi2"] = None
    # ---- linear
    lin = {}
    for f in sorted(glob.glob(os.path.join(d, f"{glob.escape(root)}_[0-9][0-9][0-9][0-9]_[0-9][0-9][0-9][0-9]"
                                              f"-linopt.out"))):
        L = read_linopt(f)
        c = tuple(sorted(L["comp"]))
        lin[c] = L
    bad = sorted(cname(c) for c, L in lin.items()
                 if any(isinstance(v, np.ndarray) and not np.all(np.isfinite(v)) for v in L.values()))
    if bad:
        # 31 Oct 2026: KDP_c nb16 linopt NaN was skipped here (linear part not reported). Since 26 Nov 2026 (Anantha,
        # rule 3 of the 1e-10 Ha guard decision) it is a STOP; the gate in gate_root() normally stops first.
        die(f"{root}: NaN/inf in linopt component(s) {', '.join(bad)} (never skipped: NAN_GATE.md)")
    res["linear"] = linear_summary(lin, rots) if lin else None
    if not chi_curves and not lin:
        die(f"no optic outputs {root}_*-ChiTotRe.out / {root}_*-linopt.out in {d}")
    return res


def shg_summary(curves, rots, info):
    E0 = min(float(c["E"][0]) for c in curves.values())
    out = dict(computed=[cname(c) for c in COMP3 if c in curves], im_read=all(c["im"] for c in curves.values()),
               lowest_omega_eV=E0, at={}, frame="calculation frame (see 'frame')")
    low = {c: complex(v["chi"][0]) for c, v in curves.items()}
    if any(abs(float(v["E"][0]) - E0) > 1e-9 for v in curves.values()):
        die("the ChiTot files start at different energies: no common lowest omega")

    def d_block(vals, e0):
        full, sym = symmetry_fill(vals, rots, 3) if rots else (dict(vals), None)
        d = {voigt(c): full[c] / 2 for c in COMP3 if c in full}
        mx = (None, None)
        for c in sorted(full, key=lambda c: (c not in vals, COMP3.index(c))):   # computed first, Voigt order
            if mx[0] is None or abs(full[c]) / 2 > mx[0] * (1 + 1e-9):
                mx = (abs(full[c]) / 2, voigt(c))
        at = dict(E_eV=e0, in_range=True, chi_pm_V={cname(c): full[c] for c in COMP3 if c in full},
                  d_pm_V=d, max_abs_d_pm_V=mx[0], max_abs_d_component=mx[1], symmetry=sym)
        if info and str(info.get("name", "")).startswith("KDP_"):
            at["kdp"] = kdp_tetragonal(full, info)
        return at

    for lam in LAMBDA_SHG:
        e0 = ev(lam)
        vals = {c: interp(v["E"], v["chi"], e0) for c, v in curves.items()}
        if any(x is None for x in vals.values()):
            out["at"][f"{lam:g}"] = dict(E_eV=e0, in_range=False)
            continue
        out["at"][f"{lam:g}"] = d_block(vals, e0)
    out["static"] = d_block(dict(low), E0)          # lowest omega of the grid (near-static limit)
    # Kleinman ratios at the lowest omega (Re part); a set with members only fixed by symmetry is marked so
    mx0 = max(abs(v.real) for v in low.values()) or 1e-300
    lowfull = symmetry_fill(low, rots, 3)[0] if rots else low
    kl = []
    for s in KLEINMAN_SETS:
        cs = [canon3(*(AX.index(ch) for ch in n)) for n in s]
        if not all(c in low for c in cs):
            if all(c in lowfull for c in cs):
                v = [lowfull[c].real for c in cs]
                big = max(abs(x) for x in v)
                kl.append(dict(set="/".join(s), status=(
                    "zero by point-group symmetry" if big < 1e-6 * mx0 else
                    f"not all computed ({' '.join(cname(c) for c in cs if c in low) or 'none'}); the others follow "
                    f"from point-group symmetry, spread {(max(v) - min(v)) / big * 100:.2g} % (no Kleinman test)")))
            else:
                kl.append(dict(set="/".join(s), status="not all computed"))
            continue
        v = [low[c].real for c in cs]
        big = max(abs(x) for x in v)
        if big < 1e-6 * mx0:
            kl.append(dict(set="/".join(s), status="zero (forbidden)", values=v))
            continue
        kl.append(dict(set="/".join(s), status="ok", voigt="/".join(voigt(c) for c in cs), re_chi_pm_V=v,
                       ratios_to_first=[x / v[0] if v[0] else None for x in v], spread=(max(v) - min(v)) / big,
                       relative_size=big / mx0))
    out["kleinman_lowest_omega"] = kl
    return out


def kdp_tetragonal(full, info):
    """d36, d14 (d25) in the tetragonal frame: d_t = R R R d_o (KDP_a), R = 1 for KDP_b/KDP_c"""
    name = info["name"]
    rot = (info["frame"].get("rotation_to_reference_frame") or {}).get("R")
    R = np.array(rot, float) if rot else np.eye(3)
    chk = None
    mj = os.path.join(REPO, "structures", "ordered", "kdp_models.json")
    if os.path.isfile(mj):
        m = json.loads(read_text(mj)).get("models", {}).get(name)
        if m:
            Rm = np.array(m["rotation_to_tetragonal_frame"]["R"], float)
            chk = bool(np.allclose(Rm, R, atol=1e-12))
            if not chk:
                die(f"{name}: R in system_info.json differs from structures/ordered/kdp_models.json")
    if any(c not in full for c in COMP3):
        return dict(note="tensor incomplete: tetragonal-frame d not computed", R=R.tolist())
    T = np.zeros((3, 3, 3), complex)
    for (i, j, k) in COMP3:
        T[i, j, k] = T[i, k, j] = full[(i, j, k)] / 2
    Tt = rotate3(T, R)
    out = dict(R=R.tolist(), R_matches_kdp_models_json=chk,
               frame=("tetragonal frame x_t || a_t, y_t || b_t, z || c" +
                      (" = R x calculation frame (R rows: x_t, y_t, z_t in the calculation frame)" if rot else
                       " (identical to the calculation frame)")),
               d36_t=Tt[2, 0, 1], d14_t=Tt[0, 1, 2], d25_t=Tt[1, 0, 2],
               d36_over_0p39=abs(Tt[2, 0, 1]) / KDP_D36_REF)
    if rot:                                       # README relations for the mm2 tensor of KDP_a
        v = {voigt(c): full[c] / 2 for c in COMP3}
        out["readme_relations"] = dict(d36_t=(v["d31"] - v["d32"]) / 2, d14_t=(v["d15"] - v["d24"]) / 2,
                                       d31_t=(v["d31"] + v["d32"]) / 2, d15_t=(v["d15"] + v["d24"]) / 2,
                                       d33_t=v["d33"], note="structures/ordered/README.md (exact for an mm2 tensor)")
    return out


def rotate3(T, R):
    return np.einsum("il,jm,kn,lmn->ijk", R, R, R, T)


def linear_summary(lin, rots):
    E0 = min(float(L["E"][0]) for L in lin.values())
    out = dict(computed=[cname(c) for c in COMP2 if c in lin], at={})

    def tensor_at(e0, part):
        vals = {}
        for c, L in lin.items():
            if not (L["E"][0] <= e0 <= L["E"][-1]):
                return None, None
            vals[c] = complex(np.interp(e0, L["E"], L[part]))
        full, sym = symmetry_fill(vals, rots, 2) if rots else (dict(vals), None)
        return full, sym

    for key, e0 in [(f"{lam:g}", ev(lam)) for lam in LAMBDA_N] + [("lowest_omega", E0)]:
        full, sym = tensor_at(e0, "re")
        if full is None:
            out["at"][key] = dict(E_eV=e0, in_range=False)
            continue
        imf, _ = tensor_at(e0, "im")
        rec = dict(E_eV=e0, in_range=True, re_eps={cname(c): full[c].real for c in COMP2 if c in full},
                   im_eps_diag_max=max([abs(imf[c].real) for c in COMP2[:3] if c in imf] or [float("nan")]),
                   symmetry=sym)
        if all(c in full for c in COMP2):
            M = np.zeros((3, 3))
            for (i, j) in COMP2:
                M[i, j] = M[j, i] = full[(i, j)].real
            w, V = np.linalg.eigh(M)
            rec["principal_eps"] = w.tolist()
            if (w > 0).all():
                n = np.sqrt(w)
                rec.update(n_principal=n.tolist(), delta_n=float(n[-1] - n[0]), principal_axes_columns=V.tolist())
            else:
                rec["note"] = "non-positive principal eps: not a transparent-region wavelength"
        else:
            rec["n_diagonal_only"] = {cname(c): math.sqrt(full[c].real) for c in COMP2[:3] if c in full and
                                      full[c].real > 0}
            rec["note"] = "eps tensor incomplete (components missing and not fixed by symmetry): no principal n"
        out["at"][key] = rec
    return out


# ------------------------------------------------------------------------------------------------ reporting
def fmtc(z, w=10):
    if z is None:
        return " " * (w - 1) + "-"
    z = complex(z)
    return f"{z.real:{w}.4f}" + (f" {z.imag:+.1e}i" if abs(z.imag) > 5e-5 else "")


def report(res, out=None):
    out = out or sys.stdout
    p = lambda *a: print(*a, file=out)  # noqa: E731
    sysn = (res.get("system") or {}).get("name") or "-"
    p(f"== {sysn}  {res['root']}  ({res['dir']})")
    fr = res["frame"]
    p(f"Frame: {fr['definition']}")
    if fr.get("model_frame"):
        p(f"  model frame: {fr['model_frame']}")
    if fr.get("conventional_lattice_A"):
        p("  conventional lattice vectors in this frame (A): " +
          "; ".join(" ".join(f"{x:.4f}" for x in r) for r in fr["conventional_lattice_A"]))
    if fr.get("note"):
        p(f"  note: {fr['note']}")
    p(f"  (frame source: {fr['source']})")
    op = res.get("optic_parameters") or {}
    s = res.get("system") or {}
    p(f"Settings: ecut {s.get('ecut_Ha')} Ha, k {s.get('k_optics')}, nband {s.get('nband_optics')} "
      f"(converged {s.get('nband_converged')}), nband_sum {op.get('nband_sum')}, broadening {op.get('broadening')} Ha, "
      f"scissor {op.get('scissor')} Ha")
    sym = res.get("symmetry") or {}
    p(f"Symmetry: point group {sym.get('pointgroup', 'not checked')} ({sym.get('spacegroup', '')}) from "
      f"{sym.get('structure')}")
    p(f"Units: {res['units']}")
    sn = res.get("shg_normalisation") or {}
    p(f"SHG route: {sn.get('route')} (chi_scale {sn.get('chi_scale')}; optic {sn.get('optic_version') or 'version not read'}; "
      f"do_antiresonant {sn.get('do_antiresonant_input', '-')})")
    if sn.get("optic_nc_check"):
        oc = sn["optic_nc_check"]
        p(f"  ChiTot files vs OPTIC.nc {oc['variable']}: " + ", ".join(
            f"{k} {v:.1e}" if isinstance(v, float) else f"{k} {v}" for k, v in oc["max_rel_dev"].items()))
    c2 = res.get("chi2")
    if c2:
        p(f"chi(2): computed {len(c2['computed'])} components ({' '.join(c2['computed'])}); Im read: {c2['im_read']}")
        blocks = list(c2["at"].items()) + ([("static", c2["static"])] if c2.get("static") else [])
        for lam, at in blocks:
            if not at.get("in_range"):
                p(f"  {lam} nm (hbar w = {at['E_eV']:.5f} eV): outside the omega grid")
                continue
            lab = "lowest omega (near-static)" if lam == "static" else f"{lam} nm"
            p(f"  {lab} (hbar w = {at['E_eV']:.5f} eV), d_il = chi_ijk/2 in pm/V, calculation frame:")
            inf = {voigt(canon3(*(AX.index(ch) for ch in n))) for n in (at.get("symmetry") or {}).get(
                "inferred_from_symmetry", [])}
            row = []
            for i in range(3):
                row.append("    " + "  ".join(f"d{i + 1}{l}={fmtc(at['d_pm_V'].get(f'd{i + 1}{l}'), 8)}" +
                                              ("*" if f"d{i + 1}{l}" in inf else " ") for l in range(1, 7)))
            p("\n".join(row))
            if inf:
                p("    (* = not computed: fixed by the point group from the computed components)")
            p(f"    max |d| = {at['max_abs_d_pm_V']:.4f} pm/V ({at['max_abs_d_component']}; modulus of the complex d)")
            sy = at.get("symmetry")
            if sy:
                p(f"    symmetry: {sy['n_allowed']} independent; forbidden components computed: max "
                  f"{sy['forbidden_computed_max_rel']:.1e} of max |chi|; inferred from symmetry: "
                  f"{' '.join(sy['inferred_from_symmetry']) or 'none'}; missing: {' '.join(sy['missing']) or 'none'}")
            k = at.get("kdp")
            if k:
                if "d36_t" in k:
                    p(f"    KDP {k['frame']}: d36 = {fmtc(k['d36_t'])} pm/V, d14 = {fmtc(k['d14_t'])} pm/V, "
                      f"d25 = {fmtc(k['d25_t'])} pm/V; |d36|/0.39 pm/V = {k['d36_over_0p39']:.3f}; R = "
                      f"{np.round(np.array(k['R']), 6).tolist()} (kdp_models.json match: {k['R_matches_kdp_models_json']})")
                    if k.get("readme_relations"):
                        rr = k["readme_relations"]
                        p(f"    README relations: (d31-d32)/2 = {fmtc(rr['d36_t'])}, (d15-d24)/2 = {fmtc(rr['d14_t'])}")
                else:
                    p(f"    KDP: {k['note']}")
        p(f"  Kleinman sets at the lowest omega ({c2['lowest_omega_eV']:.6f} eV, Re chi):")
        for k in c2["kleinman_lowest_omega"]:
            if k["status"] == "ok":
                p(f"    {k['set']:12s} ({k['voigt']}): Re chi = " + ", ".join(f"{x:.4e}" for x in k["re_chi_pm_V"]) +
                  f" pm/V; ratios " + ", ".join(f"{x:.3f}" for x in k["ratios_to_first"]) +
                  f"; spread {k['spread'] * 100:.1f} % (size {k['relative_size']:.2f} of max)")
            else:
                p(f"    {k['set']:12s} {k['status']}")
    lin = res.get("linear")
    if lin:
        p(f"Linear eps: computed {' '.join(lin['computed'])} (calculation frame)")
        for key, at in lin["at"].items():
            lab = f"{key} nm" if key != "lowest_omega" else "lowest omega (eps_inf)"
            if not at.get("in_range"):
                p(f"  {lab}: outside the grid")
                continue
            e = at["re_eps"]
            p(f"  {lab} ({at['E_eV']:.5f} eV): Re eps " + " ".join(f"{k}={v:.5f}" for k, v in e.items()) +
              f"; max Im eps_ii {at['im_eps_diag_max']:.1e}")
            if "n_principal" in at:
                p(f"    principal n = {' '.join(f'{x:.5f}' for x in at['n_principal'])}; Delta n = {at['delta_n']:.5f}")
            elif "principal_eps" in at:
                p(f"    principal eps = {at['principal_eps']}; {at.get('note', '')}")
            else:
                p(f"    n (diagonal only) = {at.get('n_diagonal_only')}; {at.get('note', '')}")


# ------------------------------------------------------------------------------------------------ compare
def params_of(res):
    s, op = res.get("system") or {}, res.get("optic_parameters") or {}
    k = s.get("k_optics")
    return dict(ecut=s.get("ecut_Ha"), k=(int(np.prod(k)) if k else None), kmesh=k, bands=op.get("nband_sum"),
                broadening=op.get("broadening"))


def metrics(res):
    m = {}
    c2 = res.get("chi2")
    if c2 and c2["at"].get("1064", {}).get("in_range"):
        a = c2["at"]["1064"]
        m["maxd"], m["maxd_comp"], m["d"] = a["max_abs_d_pm_V"], a["max_abs_d_component"], a["d_pm_V"]
        ok = [k for k in c2["kleinman_lowest_omega"] if k["status"] == "ok"]
        m["kleinman"] = {k["set"]: k["spread"] for k in ok}
    lin = res.get("linear")
    if lin:
        for key in ("1064", "532", "lowest_omega"):
            at = lin["at"].get(key, {})
            if "n_principal" in at:
                m[f"n_{key}"] = at["n_principal"]
                m[f"dn_{key}"] = at["delta_n"]
            if "principal_eps" in at:
                m[f"eps_{key}"] = at["principal_eps"]
    return m


def rel(a, b):
    return abs(a - b) / abs(b) if b else float("inf")


def compare(results, series):
    routes = {((r.get("shg_normalisation") or {}).get("route", ROUTE_R),
               (r.get("shg_normalisation") or {}).get("chi_scale", 1.0)) for r in results if r.get("chi2")}
    if len(routes) > 1:
        die(f"--compare across SHG routes {sorted(routes)}: compare runs of one route only")
    P = [params_of(r) for r in results]
    varied = [k for k in ("ecut", "k", "bands", "broadening") if len({p[k] for p in P}) > 1]
    if series == "auto":
        if len(varied) != 1:
            die(f"--series auto: parameters varied across the entries: {varied or 'none'}; pass --series")
        series = varied[0]
    if any(P[i][series] is None for i in range(len(P))):
        die(f"--series {series}: the parameter is unknown for some entries (system_info.json / optic input missing)")
    others = [k for k in varied if k != series]
    order = sorted(range(len(results)), key=lambda i: P[i][series])
    R = [results[i] for i in order]
    P = [P[i] for i in order]
    M = [metrics(r) for r in R]
    rows = []
    for i, (r, p, m) in enumerate(zip(R, P, M)):
        row = dict(entry=f"{r['dir']}/{r['root']}", value=p[series], kmesh=p["kmesh"], metrics=m)
        if i:
            pm = M[i - 1]
            row["vs_previous"] = changes(m, pm)
        rows.append(row)
    verdict = verdicts(series, P, M)
    return dict(series=series, other_varied=others, rows=rows, verdicts=verdict,
                shg_route=(sorted(routes)[0] if routes else None))


def changes(m, pm):
    ch = {}
    if "maxd" in m and "maxd" in pm:
        ch["maxd_rel"] = rel(m["maxd"], pm["maxd"])
        common = [k for k in m["d"] if k in pm["d"] and abs(pm["d"][k]) > 0.1 * pm["maxd"]]
        ch["d_rel_max"] = max((rel(abs(m["d"][k]), abs(pm["d"][k])) for k in common), default=None)
    for key in ("1064", "532"):
        if f"n_{key}" in m and f"n_{key}" in pm:
            ch[f"n_{key}_abs"] = float(np.abs(np.array(m[f"n_{key}"]) - np.array(pm[f"n_{key}"])).max())
            ch[f"n_{key}_rel"] = float((np.abs(np.array(m[f"n_{key}"]) - np.array(pm[f"n_{key}"])) /
                                        np.array(pm[f"n_{key}"])).max())
            ch[f"dn_{key}_abs"] = abs(m[f"dn_{key}"] - pm[f"dn_{key}"])
            ch[f"dn_{key}_rel"] = rel(m[f"dn_{key}"], pm[f"dn_{key}"]) if pm[f"dn_{key}"] > 1e-6 else None
    if "eps_lowest_omega" in m and "eps_lowest_omega" in pm:
        ch["eps_inf_rel"] = float((np.abs(np.array(m["eps_lowest_omega"]) - np.array(pm["eps_lowest_omega"])) /
                                   np.abs(np.array(pm["eps_lowest_omega"]))).max())
    return ch


def verdicts(series, P, M):
    out = []

    def add(name, value, limit, extra=""):
        if value is None:
            out.append(dict(criterion=name, value=None, limit=limit, verdict="n/a" + extra))
        else:
            out.append(dict(criterion=name, value=value, limit=limit, verdict=("PASS" if value < limit else "FAIL")
                            + extra))
    if len(M) < 2:
        return [dict(criterion="series", verdict="n/a: one entry")]
    last, prev = M[-1], M[-2]
    ch = changes(last, prev)
    t = PLAN63
    if series == "ecut":
        add("max|d| at 1064 nm, last ecut step (rel)", ch.get("maxd_rel"), t["ecut"]["d"])
        for key in ("1064", "532"):
            add(f"principal n at {key} nm, last step (abs)", ch.get(f"n_{key}_abs"), t["ecut"]["n"])
            add(f"Delta n at {key} nm, last step (abs)", ch.get(f"dn_{key}_abs"), t["ecut"]["dn"])
        out.append(dict(criterion="PBE gap < 0.01 eV", verdict="not evaluated here (ABINIT .abo files)"))
    elif series == "k":
        add("max|d| at 1064 nm, last k step (rel)", ch.get("maxd_rel"), t["k"]["d"])
        add("each |d_il| > 10 % of max at 1064 nm, last k step (rel)", ch.get("d_rel_max"), t["k"]["d"])
        for key in ("1064", "532"):
            v = ch.get(f"dn_{key}_abs")
            add(f"Delta n at {key} nm, last step (abs)", v, t["k"]["dn"],
                "" if v is None else f" (strict 0.001: {'PASS' if v < t['k']['dn_strict'] else 'FAIL'})")
        add("principal eps_inf (lowest omega), last step (rel)", ch.get("eps_inf_rel"), t["k"]["eps"])
    elif series == "bands":
        nmax = P[-1]["bands"]
        half = [i for i, p in enumerate(P) if p["bands"] <= nmax / 2]
        if half:
            j = half[-1]
            c = changes(M[-1], M[j])
            add(f"max|d| at 1064 nm, nband_sum {P[j]['bands']} -> {nmax} (last doubling, rel)", c.get("maxd_rel"),
                t["bands"]["d"])
        else:
            out.append(dict(criterion="max|d| over the last doubling", verdict="n/a: no entry at <= half the largest "
                                                                                "nband_sum"))
        kl = last.get("kleinman")
        if kl is None:
            out.append(dict(criterion="Kleinman", verdict="n/a (no chi(2))"))
        else:
            for k, v in kl.items():
                add(f"Kleinman spread {k} at omega -> 0 (nband_sum {nmax})", v, t["bands"]["kleinman"])
    elif series == "broadening":
        ref = [i for i, p in enumerate(P) if abs(p["broadening"] - t["broadening"]["ref"]) < 1e-12]
        if not ref:
            return [dict(criterion="broadening", verdict="n/a: no entry at the production 0.002 Ha")]
        r = ref[0]
        for i, p in enumerate(P):
            if i == r:
                continue
            c = changes(M[i], M[r])
            tag = f"{p['broadening']:g} vs 0.002 Ha"
            add(f"max|d| at 1064 nm, {tag} (rel)", c.get("maxd_rel"), t["broadening"]["rel"])
            for key in ("1064", "532"):
                add(f"principal n at {key} nm, {tag} (rel)", c.get(f"n_{key}_rel"), t["broadening"]["rel"])
                add(f"Delta n at {key} nm, {tag} (rel)", c.get(f"dn_{key}_rel"), t["broadening"]["rel"])
    return out


def report_compare(cmp_, out=None):
    out = out or sys.stdout
    p = lambda *a: print(*a, file=out)  # noqa: E731
    p(f"== convergence series: {cmp_['series']}" + (f" (also varied: {cmp_['other_varied']})"
                                                    if cmp_["other_varied"] else "") +
      (f"; SHG route {cmp_['shg_route'][0]} (chi_scale {cmp_['shg_route'][1]})" if cmp_.get("shg_route") else ""))
    p(f"{'value':>10} {'max|d|1064':>11} {'comp':>5} {'rel.chg':>8} {'n(1064) principal':>26} {'dn1064':>8} "
      f"{'dn532':>8} {'eps_inf principal':>26} {'max Kleinman spread':>20}  entry")
    for r in cmp_["rows"]:
        m, ch = r["metrics"], r.get("vs_previous", {})
        kl = m.get("kleinman")
        p(f"{str(r['value']):>10} {m.get('maxd', float('nan')):11.4f} {str(m.get('maxd_comp', '-')):>5} "
          f"{(ch.get('maxd_rel') or 0) * 100 if 'maxd_rel' in ch else float('nan'):7.2f}% "
          f"{' '.join(f'{x:.4f}' for x in m.get('n_1064', [])):>26} {m.get('dn_1064', float('nan')):8.5f} "
          f"{m.get('dn_532', float('nan')):8.5f} {' '.join(f'{x:.4f}' for x in m.get('eps_lowest_omega', [])):>26} "
          f"{(max(kl.values()) * 100 if kl else float('nan')):19.1f}%  {r['entry']}")
    p("PLAN 6.3 verdicts:")
    for v in cmp_["verdicts"]:
        val = v.get("value")
        p(f"  {v['verdict']:6s} {v['criterion']}" + (f": {val:.4g} (limit {v['limit']:g})" if val is not None else
                                                      ""))


def jsonable(x):
    if isinstance(x, complex):
        return [x.real, x.imag]
    if isinstance(x, dict):
        return {str(k): jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jsonable(v) for v in x]
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    return x


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog=__doc__)
    ap.add_argument("paths", nargs="+", help="optic input(s) next to their outputs, or output directories (--root)")
    ap.add_argument("--root", help="output root (stem of the optic input) when PATH is a directory")
    ap.add_argument("--optic-input", help="optic input when it is not next to the outputs")
    ap.add_argument("--system-info", help="system_info.json (default: found one or two levels above the outputs)")
    ap.add_argument("--frame", help="frame statement when there is no system_info.json (e.g. ABINIT test data)")
    ap.add_argument("--structure-abi", help="ABINIT input holding the calculation cell (default: gs.abi)")
    ap.add_argument("--symprec", type=float, default=1e-3, help="spglib tolerance in A (1e-3, as make_inputs.py)")
    ap.add_argument("--compare", action="store_true", help="convergence table over the PATHs")
    ap.add_argument("--series", default="auto", choices=["auto", "ecut", "k", "bands", "broadening"])
    ap.add_argument("--json", help="write the full result as JSON")
    ap.add_argument("--optic-log", nargs="+", help="optic log(s) of the run (default: <stem>.log, <stem>.seg*.log, "
                                                   "<stem>.abo next to the input); one PATH only")
    ap.add_argument("--raw-chi", action="store_true", help="no SHG route logic: chi_scale 1, route 'raw (caller-stated)'")
    A = ap.parse_args(argv)
    if len(A.paths) > 1 and not A.compare:
        die("several PATHs need --compare")
    if A.optic_log and len(A.paths) > 1:
        die("--optic-log needs a single PATH")
    if A.optic_log and A.raw_chi:
        die("--optic-log and --raw-chi exclude each other")
    kw = dict(root=A.root, optic_input=A.optic_input, system_info=A.system_info, frame=A.frame,
              structure_abi=A.structure_abi, symprec=A.symprec, optic_logs=A.optic_log, raw_chi=A.raw_chi)
    results = [analyse(p, **kw) for p in A.paths]
    for r in results:
        report(r)
    out = dict(results=results)
    if A.compare:
        c = compare(results, A.series)
        report_compare(c)
        out["compare"] = c
    if A.json:
        with open(A.json, "w") as f:
            json.dump(jsonable(out), f, indent=1)
    return out


if __name__ == "__main__":
    main()
