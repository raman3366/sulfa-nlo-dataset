#!/usr/bin/env python3
"""Tests of tools/optic_nan_check.py (26 Nov 2026; validation/v4/SA_Cl/diag_sc1e-10/NAN_GATE.md), synthetic files only:
clean linopt / ChiTot / ChiEO / ChiSHG files pass; NaN, Inf, Fortran '*****' overflow, an overflow to Inf, an unparsed
token, a header-only file and a missing path fail; header lines (starting with '#') with nan/inf-like words are not
false positives; non-optic files are ignored in a directory walk; an empty directory gives NOFILES (exit 2);
OPTIC.nc: netCDF-3 written with scipy (when importable), netCDF-4/HDF5 written with h5py (when importable), an HDF5 file
with no reader -> 'OPTIC.nc NOT CHECKED' (PASS only with text files beside it; exit 4 alone or with --require-nc), a
file with no netCDF/HDF5 signature -> FAIL; the CLI's exit codes and last lines in a subprocess (python -I).
run:  python3 -m pytest -q tools/tests/test_optic_nan_check.py
"""
import json
import os
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.normpath(os.path.join(HERE, ".."))
sys.path.insert(0, TOOLS)
import optic_nan_check as onc  # noqa: E402

TOOL = os.path.join(TOOLS, "optic_nan_check.py")
HDR = (" #calculated the component:  1  1  of dielectric function\n"
       " #broadening:    0.000000E+00    2.000000E-03\n"
       " #scissors shift:    0.000000E+00\n"
       " #energy window:    3.256176E+01eV    1.196623E+00Ha\n\n")
BLOCKS = ("Im(eps(w))", "Re(eps(w))", "abs(eps(w))")
CHI_HDR = (" #calculated the component:  1  2  3\n #tolerance:    2.000000E-03\n #broadening:    2.000000E-03Ha\n"
           " #scissors shift:    0.000000E+00Ha\n #energy window:    5.065054E+01eV    1.861373E+00Ha\n"
           " # Energy      Tot-Re Chi(-2w,w,w)  Tot-Re Chi(-2w,w,w)\n # eV          *10^-7 esu        *10^-12 m/V SI units \n"
           " # \n")


def linopt(path, value=lambda b, i: f"{1.0 + 0.01 * i:15.6E}", n=5, header=HDR):
    with open(path, "w") as f:
        f.write(header)
        for b in BLOCKS:
            f.write(f" # Energy(eV)         {b}\n")
            for i in range(n):
                f.write(f"   {8.163415e-03 * (i + 1):13.6E} {value(b, i)}\n")
            f.write("\n")
    return str(path)


def chitot(path, cells=None, n=4):
    with open(path, "w") as f:
        f.write(CHI_HDR)
        for i in range(n):
            c = (cells or {}).get(i)
            f.write(f"       {0.008163 * (i + 1):8.6f}   {3.548013E-02:13.6E}   {1.486188E+00:13.6E}\n" if c is None
                    else f"       {0.008163 * (i + 1):8.6f}   {c}\n")
    return str(path)


def run_cli(*args):
    p = subprocess.run([sys.executable, "-I", "-B", TOOL, *map(str, args)], capture_output=True, text=True)
    return p.returncode, p.stdout.strip().splitlines()


# ------------------------------------------------------------------------------------------------ tokens
@pytest.mark.parametrize("tok,kind", [
    ("1.000000E+00", None), ("-8.163415E-03", None), ("0.008163", None), ("1.0D+00", None), ("1.234567-100", None),
    ("NaN", "nan"), ("nan", "nan"), ("-NaN", "nan"), ("+nan", "nan"), ("Infinity", "inf"), ("-Infinity", "inf"),
    ("INF", "inf"), ("+Inf", "inf"), ("1.0E+999", "inf"), ("***************", "overflow"), ("1.2*", "overflow"),
    ("abc", "unparsed"), ("-", "unparsed")])
def test_classify(tok, kind):
    assert onc.classify(tok) == kind


# ------------------------------------------------------------------------------------------------ text files
def test_clean_linopt_pass(tmp_path):
    f = linopt(tmp_path / "optic_R_0001_0001-linopt.out")
    res = onc.check_paths([f])
    assert (res["status"], res["exit_code"], res["summary"]) == ("PASS", 0, "OPTIC_NAN_CHECK PASS 1")
    assert res["files"][0]["rows"] == 15 and res["files"][0]["values"] == 30


def test_nan_linopt_fail(tmp_path):
    f = linopt(tmp_path / "optic_R_0001_0001-linopt.out",
               value=lambda b, i: "            NaN" if b != "abs(eps(w))" else f"{1.0:15.6E}")
    res = onc.check_paths([str(tmp_path)])
    assert (res["status"], res["exit_code"], res["summary"]) == ("FAIL", 3, "OPTIC_NAN_CHECK FAIL 1 of 1")
    r = res["files"][0]
    assert (r["nan"], r["inf"], r["overflow"], r["unparsed"]) == (10, 0, 0, 0)
    assert r["first_bad"] == "line 7: 'NaN'" and res["bad"][0]["path"] == f
    lines = onc.report_lines(res)
    assert lines[-1] == "OPTIC_NAN_CHECK FAIL 1 of 1" and any(l.startswith("BAD  " + f) and "nan=10" in l for l in lines)


def test_inf_fail(tmp_path):
    linopt(tmp_path / "x_0001_0001-linopt.out", value=lambda b, i: "Infinity" if i == 2 else "-Inf" if i == 3 else "1.0")
    res = onc.check_paths([str(tmp_path)])
    assert res["status"] == "FAIL" and res["files"][0]["inf"] == 6 and res["files"][0]["nan"] == 0


def test_overflow_to_inf_fail(tmp_path):
    linopt(tmp_path / "x_0001_0001-linopt.out", value=lambda b, i: "1.0E+999" if i == 0 else "1.0E+00")
    res = onc.check_paths([str(tmp_path)])
    assert res["status"] == "FAIL" and res["files"][0]["inf"] == 3          # fast (numpy) path


def test_fortran_overflow_stars_fail(tmp_path):
    chitot(tmp_path / "optic_pbe_0001_0002_0003-ChiTotRe.out", cells={1: "***************   1.486188E+00"})
    res = onc.check_paths([str(tmp_path)])
    assert res["status"] == "FAIL" and res["files"][0]["overflow"] == 1
    assert res["files"][0]["first_bad"] == "line 10: '***************'"


def test_unparsed_and_empty_fail(tmp_path):
    chitot(tmp_path / "a_0001_0002_0003-ChiTotIm.out", cells={0: "3.5E-02   garbage"})
    with open(tmp_path / "b_0001_0001-linopt.out", "w") as f:
        f.write(HDR + " # Energy(eV)         Im(eps(w))\n")                        # header only (a killed run)
    res = onc.check_paths([str(tmp_path)])
    assert res["summary"] == "OPTIC_NAN_CHECK FAIL 2 of 2"
    by = {os.path.basename(r["path"]): r for r in res["files"]}
    assert by["a_0001_0002_0003-ChiTotIm.out"]["unparsed"] == 1
    assert by["b_0001_0001-linopt.out"]["reason"].startswith("empty")


def test_fortran_exponent_without_e_passes(tmp_path):
    linopt(tmp_path / "x_0001_0001-linopt.out", value=lambda b, i: "1.234567-100")      # token path, finite
    assert onc.check_paths([str(tmp_path)])["status"] == "PASS"


def test_header_words_not_false_positive(tmp_path):
    hdr = (" #calculated the component:  1  1  of dielectric function (NaN-free; Infinity; information; nan)\n"
           "# broadening: inf ***** NaN\n   #   indented comment with NaN and *****\n" + HDR)
    linopt(tmp_path / "x_0001_0001-linopt.out", header=hdr)
    chitot(tmp_path / "x_0001_0002_0003-ChiRe.out")                                   # '# in esu' style headers
    res = onc.check_paths([str(tmp_path)])
    assert (res["status"], res["n_checked"]) == ("PASS", 2)


def test_all_optic_text_names_found_others_ignored(tmp_path):
    d = tmp_path / "a" / "b"
    d.mkdir(parents=True)
    names = ["s_0001_0002_0003-ChiTotRe.out", "s_0001_0002_0003-ChiTotIm.out", "s_0001_0002_0003-ChiRe.out",
             "s_0001_0002_0003-ChiIm.out", "s_0001_0002_0003-ChiAbs.out", "s_0001_0002_0003-ChiReDec.out",
             "s_0001_0002_0003-ChiImDec.out", "s_0001_0002_0003-ChiEOTotRe.out", "s_0001_0002_0003-ChiSHGTotIm.out"]
    for n in names:
        chitot(d / n)
    linopt(tmp_path / "s_0001_0001-linopt.out")
    for junk in ("optic.log", "s.abo", "notes.txt", "s_0001_0002_0003-ChiTotRe.out.json"):  # not optic outputs
        (tmp_path / junk).write_text("NaN Infinity *****\n")
    res = onc.check_paths([str(tmp_path)])
    assert (res["status"], res["n_files"], res["n_text"]) == ("PASS", 10, 10)


def test_explicit_file_checked_whatever_its_name(tmp_path):
    p = tmp_path / "renamed.dat"
    p.write_text("# header\n 1.0 NaN\n")
    assert onc.check_paths([str(p)])["status"] == "FAIL"


def test_duplicates_counted_once(tmp_path):
    f = linopt(tmp_path / "x_0001_0001-linopt.out")
    assert onc.check_paths([str(tmp_path), f])["n_files"] == 1


def test_missing_path_fails(tmp_path):
    linopt(tmp_path / "x_0001_0001-linopt.out")
    res = onc.check_paths([str(tmp_path), str(tmp_path / "nope")])
    assert res["summary"] == "OPTIC_NAN_CHECK FAIL 1 of 2" and res["missing"] == [str(tmp_path / "nope")]


def test_empty_dir_nofiles(tmp_path):
    (tmp_path / "sub").mkdir()
    (tmp_path / "sub" / "optic.log").write_text("x\n")
    res = onc.check_paths([str(tmp_path)])
    assert (res["status"], res["exit_code"], res["summary"]) == ("NOFILES", 2, "OPTIC_NAN_CHECK NOFILES")


def test_require_clean(tmp_path):
    good = linopt(tmp_path / "g_0001_0001-linopt.out")
    assert onc.require_clean([good], what="t")["status"] == "PASS"
    bad = linopt(tmp_path / "b_0001_0001-linopt.out", value=lambda b, i: "NaN")
    with pytest.raises(onc.OpticNaNError) as e:
        onc.require_clean([good, bad], what="optic_analysis x")
    msg = str(e.value)
    assert msg.splitlines()[0] == "optic_analysis x: OPTIC_NAN_CHECK FAIL 1 of 2" and bad in msg and "nan=15" in msg
    (tmp_path / "empty").mkdir()
    with pytest.raises(onc.OpticNaNError, match="NOFILES"):
        onc.require_clean([str(tmp_path / "empty")], what="t")


# ------------------------------------------------------------------------------------------------ OPTIC.nc
def _scipy_writer():
    try:
        from scipy.io import netcdf_file
        import numpy  # noqa: F401
        return netcdf_file
    except Exception:
        return None


@pytest.mark.skipif(_scipy_writer() is None, reason="scipy.io.netcdf_file not importable: no netCDF-3 writer")
def test_netcdf3_optic_nc(tmp_path):
    import numpy as np
    W = _scipy_writer()

    def write(p, nan):
        f = W(str(p), "w")
        f.createDimension("nw", 4)
        f.createDimension("nc", 2)
        e = f.createVariable("linopt_epsilon", "d", ("nc", "nw"))
        a = np.ones((2, 4))
        if nan:
            a[1, 2] = np.nan
            a[0, 3] = np.inf
        e[:] = a
        w = f.createVariable("wmesh", "d", ("nw",))
        w[:] = np.arange(4.0)
        f.createVariable("nkpt", "i", ())
        f.close()
    write(tmp_path / "good_OPTIC.nc", False)
    res = onc.check_paths([str(tmp_path)])
    assert res["status"] == "PASS" and res["files"][0]["reader"] in ("netCDF4", "scipy")
    assert res["files"][0]["variables"] == 2
    write(tmp_path / "bad_OPTIC.nc", True)
    res = onc.check_paths([str(tmp_path)])
    r = next(x for x in res["files"] if x["path"].endswith("bad_OPTIC.nc"))
    assert res["summary"] == "OPTIC_NAN_CHECK FAIL 1 of 2"
    assert (r["nan"], r["inf"]) == (1, 1) and list(r["bad_variables"]) == ["linopt_epsilon"]


def _h5py():
    try:
        import h5py
        return h5py
    except Exception:
        return None


@pytest.mark.skipif(_h5py() is None, reason="h5py not importable: no netCDF-4/HDF5 writer")
def test_hdf5_optic_nc(tmp_path):
    import numpy as np
    h5py = _h5py()
    for name, nan in (("good_OPTIC.nc", False), ("bad_OPTIC.nc", True)):
        with h5py.File(tmp_path / name, "w") as f:
            a = np.ones((1, 3, 5, 2))
            if nan:
                a[0, :, 1:, 0] = np.nan
            f["linopt_epsilon"] = a
            g = f.create_group("sub")
            g["shg_chi2tot"] = np.zeros((2, 5, 2))
            d = f.create_dataset("nw", data=np.full(5, np.nan, dtype="f4"))        # dimension-only dataset: skipped
            d.attrs["NAME"] = np.bytes_(b"This is a netCDF dimension but not a netCDF variable         5")
    res = onc.check_paths([str(tmp_path)])
    by = {os.path.basename(r["path"]): r for r in res["files"]}
    assert res["summary"] == "OPTIC_NAN_CHECK FAIL 1 of 2"
    assert by["good_OPTIC.nc"]["status"] == "ok" and by["good_OPTIC.nc"]["variables"] == 2
    assert by["bad_OPTIC.nc"]["nan"] == 12 and list(by["bad_OPTIC.nc"]["bad_variables"]) == ["linopt_epsilon"]


def test_hdf5_without_reader_not_checked(tmp_path, monkeypatch, capsys):
    (tmp_path / "x_OPTIC.nc").write_bytes(onc.HDF5_SIG + b"\0" * 64)
    monkeypatch.setattr(onc, "_READERS", {})                                    # as on the Pi: no h5py, no netCDF4
    res = onc.check_paths([str(tmp_path)])
    assert (res["status"], res["exit_code"], res["summary"]) == ("UNCHECKED", 4, "OPTIC_NAN_CHECK UNCHECKED 1 of 1")
    linopt(tmp_path / "x_0001_0001-linopt.out")
    assert onc.main([str(tmp_path)]) == 0
    out = capsys.readouterr().out.strip().splitlines()
    assert out[-1] == "OPTIC_NAN_CHECK PASS 1"
    assert any(l.startswith("OPTIC.nc NOT CHECKED  ") and l.endswith("(netCDF-4/HDF5 file; h5py and netCDF4 not "
                                                                       "importable)") for l in out)
    assert any(l.startswith("OPTIC.nc NOT CHECKED: 1 file(s)") for l in out)
    assert onc.main([str(tmp_path), "--require-nc"]) == 4
    assert capsys.readouterr().out.strip().splitlines()[-1] == "OPTIC_NAN_CHECK UNCHECKED 1 of 2"


def test_not_a_netcdf_file_fails(tmp_path):
    (tmp_path / "x_OPTIC.nc").write_bytes(b"garbage, not netCDF")
    (tmp_path / "y_OPTIC.nc").write_bytes(b"")
    res = onc.check_paths([str(tmp_path)])
    assert res["summary"] == "OPTIC_NAN_CHECK FAIL 2 of 2"


# ------------------------------------------------------------------------------------------------ CLI (subprocess)
def test_cli_exit_codes(tmp_path):
    good, bad, empty = tmp_path / "good", tmp_path / "bad", tmp_path / "empty"
    for d in (good, bad, empty):
        d.mkdir()
    linopt(good / "x_0001_0001-linopt.out")
    chitot(good / "x_0001_0002_0003-ChiTotRe.out")
    linopt(bad / "x_0001_0001-linopt.out", value=lambda b, i: "NaN" if i else "1.0")
    rc, out = run_cli(good)
    assert (rc, out[-1]) == (0, "OPTIC_NAN_CHECK PASS 2")
    rc, out = run_cli(good, bad, "--json", tmp_path / "r.json")
    assert (rc, out[-1]) == (3, "OPTIC_NAN_CHECK FAIL 1 of 3")
    assert any(l.startswith(f"BAD  {bad / 'x_0001_0001-linopt.out'}  nan=12") for l in out)
    assert json.load(open(tmp_path / "r.json"))["n_bad"] == 1
    rc, out = run_cli(empty)
    assert (rc, out[-1]) == (2, "OPTIC_NAN_CHECK NOFILES")
    rc, _ = run_cli()
    assert rc == 1                                                               # usage error, never 2
