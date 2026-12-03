#!/usr/bin/env python3
"""NaN/Inf gate for ABINIT optic outputs (sulfa-nlo, 26 Nov 2026).

Why: ABINIT optic linopt (10.0.3-10.8.3, src/67_common/m_optic_tools.F90) prints NaN at every frequency when two bands
are bitwise equal and scissor = 0 (0 x Inf); SA_Cl V4-C, validation/v4/SA_Cl/diag_sc1e-10/NAN_GUARD.md. Anantha,
26 Nov 2026 ~06:55 IST, "Use 1e-10 guard. Yes.": rule 3, every optic analysis checks for NaN/Inf and stops on it
(never skips silently). Record: validation/v4/SA_Cl/diag_sc1e-10/NAN_GATE.md.

What it checks (PATH = a file, or a directory searched recursively):
  * text outputs: *-linopt.out and every *Chi*.out (ChiTotRe/ChiTotIm/ChiRe/ChiIm/ChiAbs/ChiReDec/ChiImDec, the
    10.8.3 ChiSHG* files, ChiEO* electro-optic files). Lines that are blank or start with '#' are headers and are not
    parsed (so header words never give a false positive); every whitespace token of every other line must be a finite
    number. Bad tokens: NaN (any case, any sign), Inf/Infinity (any case, any sign), a Fortran overflow field
    (any token with '*', e.g. '**********'), a number that overflows to Inf (e.g. 1.0E+999), and any other token that
    is not a number ("unparsed"). A file with no numeric row at all is bad ("empty").
  * *OPTIC.nc: every float or complex variable (linopt_epsilon, shg_*, wmesh, ...) for NaN/Inf, when a reader is
    importable: h5py or netCDF4 for the netCDF-4/HDF5 files ABINIT writes; netCDF4 or scipy.io.netcdf_file for
    netCDF-3 classic files. Without a reader the file is reported 'OPTIC.nc NOT CHECKED' (never passed silently);
    netCDF dimension-only datasets (no data of their own) are skipped. A file that is not netCDF/HDF5 is bad.
  An explicit PATH that does not exist is bad ("missing"). Explicit file PATHs are checked whatever their name.

usage: python3 -I tools/optic_nan_check.py PATH [PATH ...] [--json OUT] [--require-nc] [-v]
  last line and exit code:
    OPTIC_NAN_CHECK PASS <n checked>            exit 0  (an 'OPTIC.nc NOT CHECKED' line precedes it when some
                                                         OPTIC.nc could not be read; --require-nc makes that exit 4)
    OPTIC_NAN_CHECK FAIL <n bad> of <n>         exit 3  (one 'BAD' line per bad file before it, with the counts)
    OPTIC_NAN_CHECK NOFILES                     exit 2  (no optic output found under the PATHs)
    OPTIC_NAN_CHECK UNCHECKED <n> of <n>        exit 4  (only unreadable OPTIC.nc files, or --require-nc)
    usage error                                 exit 1
  -v prints one line per file; --json writes the check_paths() dict.

Python API (for analysis scripts):
  check_paths(paths, require_nc=False) -> dict(status, exit_code, summary, n_files, n_checked, n_bad, n_unchecked,
                                              bad, unchecked, missing, files, nc_reader, tool, tool_md5)
  require_clean(paths, what="", require_nc=False) -> the same dict when status is PASS; otherwise raises
                                              OpticNaNError naming each bad file and its counts.
stdlib; numpy for OPTIC.nc and the fast text path (pure Python text fallback without numpy).
"""
import argparse
import hashlib
import json
import math
import os
import re
import sys

try:
    import numpy as np
except ImportError:                                        # text files are still checked (pure Python path)
    np = None

TOOL = os.path.abspath(__file__)
TEXT_NAME = re.compile(r"(?:[-_]linopt|Chi[A-Za-z0-9]*)\.out$")       # optic text outputs
NC_NAME = re.compile(r"OPTIC\.nc$")
HDF5_SIG = b"\x89HDF\r\n\x1a\n"
NC_DIM_ONLY = b"This is a netCDF dimension but not a netCDF variable"
FAST_OK = re.compile(r"[^0-9eE+\-.\s]")                   # anything else in a data line -> token-by-token path
FORTRAN_NOE = re.compile(r"^([+-]?(?:\d+\.?\d*|\.\d+))([+-]\d{1,4})$")  # 1.234567-100 (3-digit exponent, no E)
KINDS = ("nan", "inf", "overflow", "unparsed")


class OpticNaNError(RuntimeError):
    """an optic output holds NaN/Inf/overflow (or no optic output was found / none could be checked)"""


def _md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def is_optic_text(name):
    return bool(TEXT_NAME.search(name))


def is_optic_nc(name):
    return bool(NC_NAME.search(name))


# ------------------------------------------------------------------------------------------------ text outputs
def classify(tok):
    """None for a finite number, else 'nan' | 'inf' | 'overflow' | 'unparsed'"""
    if "*" in tok:
        return "overflow"
    t = tok.replace("D", "E").replace("d", "e")
    try:
        v = float(t)
    except ValueError:
        m = FORTRAN_NOE.match(t)
        if m:
            try:
                v = float(f"{m.group(1)}e{m.group(2)}")
            except ValueError:
                return "unparsed"
        else:
            low = tok.lower()
            return "nan" if "nan" in low else "inf" if "inf" in low else "unparsed"
    if math.isnan(v):
        return "nan"
    if math.isinf(v):
        return "inf"
    return None


def check_text(path):
    r = dict(path=path, kind="text", rows=0, values=0, nan=0, inf=0, overflow=0, unparsed=0, first_bad=None)
    with open(path, "r", errors="replace") as f:
        lines = f.read().splitlines()
    data, where = [], []
    for ln, line in enumerate(lines, 1):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        data.append(s)
        where.append(ln)
    r["rows"] = len(data)
    if not data:
        r.update(status="bad", reason="empty: no numeric row")
        return r
    a = None
    if np is not None:
        blob = "\n".join(data)
        if not FAST_OK.search(blob):                          # digits, E/e, signs, dots only: numpy parses it all
            try:
                a = np.array(blob.split(), dtype=float)
            except ValueError:                                # e.g. a Fortran 1.234-100 field: token path
                a = None
    if a is not None:
        r["values"] = int(a.size)
        r["nan"], r["inf"] = int(np.isnan(a).sum()), int(np.isinf(a).sum())   # Inf here = overflow like 1E+999
    else:                                                     # token by token (letters, '*', or a parse failure)
        for s in data:
            for tok in s.split():
                r["values"] += 1
                k = classify(tok)
                if k:
                    r[k] += 1
    if any(r[k] for k in KINDS):
        r["first_bad"] = next((f"line {ln}: {tok!r}" for s, ln in zip(data, where) for tok in s.split()
                               if classify(tok)), None)
    nbad = sum(r[k] for k in KINDS)
    r["status"] = "bad" if nbad else "ok"
    if nbad:
        r["reason"] = ", ".join(f"{k}={r[k]}" for k in KINDS if r[k])
    return r


# ------------------------------------------------------------------------------------------------ OPTIC.nc
_READERS = None


def readers():
    """importable netCDF readers: {'h5py': module, 'netCDF4': module, 'scipy': netcdf_file} (numpy needed for all)"""
    global _READERS
    if _READERS is None:
        _READERS = {}
        if np is not None:
            try:
                import h5py
                _READERS["h5py"] = h5py
            except Exception:
                pass
            try:
                import netCDF4
                _READERS["netCDF4"] = netCDF4
            except Exception:
                pass
            try:
                from scipy.io import netcdf_file
                _READERS["scipy"] = netcdf_file
            except Exception:
                pass
    return _READERS


def reader_text():
    rd = readers()
    if np is None:
        return "none (numpy not importable): OPTIC.nc NOT CHECKED"
    parts = []
    for k in ("h5py", "netCDF4"):
        if k in rd:
            parts.append(f"{k} {getattr(rd[k], '__version__', '?')}")
    if "scipy" in rd:
        import scipy
        parts.append(f"scipy {scipy.__version__} netcdf_file (netCDF-3 only)")
    if not ("h5py" in rd or "netCDF4" in rd):
        parts.append("no h5py/netCDF4: netCDF-4/HDF5 OPTIC.nc NOT CHECKED")
    return "; ".join(parts) if parts else "none: OPTIC.nc NOT CHECKED"


def nc_format(path):
    with open(path, "rb") as f:
        head = f.read(8)
        if head[:3] == b"CDF" and len(head) >= 4 and head[3] in (1, 2, 5):
            return "netcdf3"
        if head == HDF5_SIG:
            return "hdf5"
        size, off = os.path.getsize(path), 512                  # HDF5 user block: signature at 512, 1024, 2048, ...
        while off + 8 <= size and off <= (1 << 24):
            f.seek(off)
            if f.read(8) == HDF5_SIG:
                return "hdf5"
            off *= 2
    return None


def _count(a):
    a = np.asarray(a)
    return int(a.size), int(np.isnan(a).sum()), int(np.isinf(a).sum())


def _scan_h5py(path, h5py):
    out = {}
    with h5py.File(path, "r") as f:
        def visit(name, obj):
            if not isinstance(obj, h5py.Dataset) or obj.dtype.kind not in "fc" or obj.size == 0:
                return
            nm = obj.attrs.get("NAME")
            if isinstance(nm, (bytes, np.bytes_)) and bytes(nm).startswith(NC_DIM_ONLY):
                return
            out[name] = _count(obj[()])
        f.visititems(visit)
    return out


def _scan_netcdf4(path, netCDF4):
    out = {}
    ds = netCDF4.Dataset(path, "r")
    try:
        ds.set_auto_mask(False)

        def walk(g, prefix):
            for name, v in g.variables.items():
                if getattr(v.dtype, "kind", "") in "fc" and v.size:
                    out[prefix + name] = _count(v[...])
            for gname, sub in g.groups.items():
                walk(sub, prefix + gname + "/")
        walk(ds, "")
    finally:
        ds.close()
    return out


def _scan_scipy(path, netcdf_file):
    out = {}
    f = netcdf_file(path, "r", mmap=False)
    try:
        for name, v in f.variables.items():
            a = np.asarray(v.data)
            if a.dtype.kind in "fc" and a.size:
                out[name] = _count(a.copy())
    finally:
        f.close()
    return out


def check_nc(path):
    r = dict(path=path, kind="nc", variables=0, values=0, nan=0, inf=0, bad_variables={}, reader=None)
    if os.path.getsize(path) == 0:
        r.update(status="bad", reason="empty: 0 bytes")
        return r
    fmt = nc_format(path)
    if fmt is None:
        r.update(status="bad", reason="not a netCDF-3 or netCDF-4/HDF5 file (no CDF/HDF5 signature)")
        return r
    rd = readers()
    order = ("h5py", "netCDF4") if fmt == "hdf5" else ("netCDF4", "scipy")
    use = next((k for k in order if k in rd), None)
    if use is None:
        r.update(status="unchecked", format=fmt,
                 reason=("netCDF-4/HDF5 file; h5py and netCDF4 not importable" if fmt == "hdf5" else
                         "netCDF-3 file; netCDF4 and scipy not importable") +
                        ("" if np is not None else " (numpy not importable)"))
        return r
    r.update(format=fmt, reader=use)
    try:
        arrs = {"h5py": _scan_h5py, "netCDF4": _scan_netcdf4, "scipy": _scan_scipy}[use](path, rd[use])
    except Exception as e:                                    # a file the reader cannot open is not a clean file
        r.update(status="bad", reason=f"read error ({use}): {type(e).__name__}: {e}")
        return r
    for name, (size, nnan, ninf) in sorted(arrs.items()):
        r["variables"] += 1
        r["values"] += size
        r["nan"] += nnan
        r["inf"] += ninf
        if nnan or ninf:
            r["bad_variables"][name] = dict(size=size, nan=nnan, inf=ninf)
    if r["variables"] == 0:
        r.update(status="bad", reason="no float variable in the file")
    elif r["nan"] or r["inf"]:
        r.update(status="bad", reason=f"nan={r['nan']}, inf={r['inf']} in " + ", ".join(
            f"{k}({v['nan'] + v['inf']}/{v['size']})" for k, v in r["bad_variables"].items()))
    else:
        r["status"] = "ok"
    return r


# ------------------------------------------------------------------------------------------------ driver
def collect(paths):
    """(files, missing): optic files under each PATH (recursive, sorted, no duplicates); explicit files always"""
    files, seen, missing = [], set(), []
    for p in paths:
        p = os.fspath(p)
        if os.path.isdir(p):
            for d, dirs, names in os.walk(p):
                dirs.sort()
                for n in sorted(names):
                    if is_optic_text(n) or is_optic_nc(n):
                        f = os.path.join(d, n)
                        if os.path.isfile(f) and os.path.realpath(f) not in seen:
                            seen.add(os.path.realpath(f))
                            files.append(f)
        elif os.path.isfile(p):
            if os.path.realpath(p) not in seen:
                seen.add(os.path.realpath(p))
                files.append(p)
        else:
            missing.append(p)
    return files, missing


def check_file(path):
    try:
        return check_nc(path) if path.endswith(".nc") else check_text(path)
    except OSError as e:
        return dict(path=path, kind="nc" if path.endswith(".nc") else "text", status="bad",
                    reason=f"read error: {type(e).__name__}: {e}")


def check_paths(paths, require_nc=False):
    if isinstance(paths, (str, os.PathLike)):
        paths = [paths]
    files, missing = collect(paths)
    res = [check_file(f) for f in files]
    res += [dict(path=m, kind="missing", status="bad", reason="missing: no such file or directory") for m in missing]
    bad = [r for r in res if r["status"] == "bad"]
    unchecked = [r for r in res if r["status"] == "unchecked"]
    checked = [r for r in res if r["status"] == "ok"]
    n = len(res)
    if not files and not missing:
        status, code, line = "NOFILES", 2, "OPTIC_NAN_CHECK NOFILES"
    elif bad:
        status, code, line = "FAIL", 3, f"OPTIC_NAN_CHECK FAIL {len(bad)} of {n}"
    elif unchecked and (require_nc or not checked):
        status, code, line = "UNCHECKED", 4, f"OPTIC_NAN_CHECK UNCHECKED {len(unchecked)} of {n}"
    else:
        status, code, line = "PASS", 0, f"OPTIC_NAN_CHECK PASS {len(checked)}"
    return dict(status=status, exit_code=code, summary=line, paths=[os.fspath(p) for p in paths], n_files=n,
                n_checked=len(checked), n_bad=len(bad), n_unchecked=len(unchecked),
                n_text=sum(r["kind"] == "text" for r in res), n_nc=sum(r["kind"] == "nc" for r in res),
                bad=[dict(path=r["path"], reason=r.get("reason"), first_bad=r.get("first_bad")) for r in bad],
                unchecked=[dict(path=r["path"], reason=r.get("reason")) for r in unchecked],
                missing=missing, files=res, nc_reader=reader_text(), tool=TOOL, tool_md5=_md5(TOOL))


def bad_line(r):
    s = f"BAD  {r['path']}  {r.get('reason', '')}"
    if r.get("kind") == "text" and r.get("rows"):
        s += f"  (rows {r['rows']}, values {r['values']}"
        s += f"; first bad {r['first_bad']})" if r.get("first_bad") else ")"
    return s


def report_lines(res, verbose=False):
    out = [f"optic_nan_check: {res['n_text']} text + {res['n_nc']} OPTIC.nc file(s) found; "
           f"OPTIC.nc reader: {res['nc_reader']}"]
    for r in res["files"]:
        if r["status"] == "bad":
            out.append(bad_line(r))
        elif r["status"] == "unchecked":
            out.append(f"OPTIC.nc NOT CHECKED  {r['path']}  ({r['reason']})")
        elif verbose:
            what = (f"{r['variables']} float variables, {r['values']} values ({r['reader']})" if r["kind"] == "nc"
                    else f"rows {r['rows']}, values {r['values']}")
            out.append(f"ok   {r['path']}  {what}")
    if res["n_unchecked"]:
        out.append(f"OPTIC.nc NOT CHECKED: {res['n_unchecked']} file(s) (no reader for their format); "
                   f"the text outputs above were checked")
    out.append(res["summary"])
    return out


def require_clean(paths, what="", require_nc=False):
    """check_paths(); raise OpticNaNError unless PASS (the message names each bad file and its counts)"""
    res = check_paths(paths, require_nc=require_nc)
    if res["status"] != "PASS":
        head = f"{what + ': ' if what else ''}{res['summary']}"
        det = [bad_line(r) for r in res["files"] if r["status"] == "bad"]
        det += [f"OPTIC.nc NOT CHECKED  {u['path']}  ({u['reason']})" for u in res["unchecked"]]
        if res["status"] == "NOFILES":
            det.append("no optic output (*-linopt.out, *Chi*.out, *OPTIC.nc) under: " + ", ".join(res["paths"]))
        raise OpticNaNError("\n".join([head] + det))
    return res


class _Parser(argparse.ArgumentParser):
    def error(self, message):                                 # exit 1, so that exit 2 always means NOFILES
        self.print_usage(sys.stderr)
        sys.stderr.write(f"optic_nan_check: error: {message}\n")
        sys.exit(1)


def main(argv=None):
    ap = _Parser(description="NaN/Inf gate for ABINIT optic outputs (exit 0 PASS, 3 FAIL, 2 NOFILES, 4 UNCHECKED)")
    ap.add_argument("paths", nargs="+", metavar="PATH", help="optic output file or directory (recursive)")
    ap.add_argument("--json", metavar="OUT", help="write the check_paths() result as JSON")
    ap.add_argument("--require-nc", action="store_true", help="an OPTIC.nc that cannot be read gives exit 4")
    ap.add_argument("-v", "--verbose", action="store_true", help="one line per file, clean ones too")
    a = ap.parse_args(argv)
    res = check_paths(a.paths, require_nc=a.require_nc)
    if a.json:
        with open(a.json, "w") as f:
            json.dump(res, f, indent=1)
            f.write("\n")
    print("\n".join(report_lines(res, a.verbose)), flush=True)
    return res["exit_code"]


if __name__ == "__main__":
    sys.exit(main())
