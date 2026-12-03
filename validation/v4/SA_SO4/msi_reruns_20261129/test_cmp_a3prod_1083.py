#!/usr/bin/env python3
"""Tests of cmp_a3prod_1083.py on the archived guarded SA_SO4 VM legs (s6, 10.0.3; needs numpy + h5py and the Pi
archive). The SA_Cl tests (validation/v4/SA_Cl/msi_reruns_20261126/test_cmp_a3prod_1083.py) adapted to SA_SO4:
SA_SO4 has no unguarded NaN leg (its V4 legs ran guarded only), so the NaN case is made by writing one NaN token into
a copy; the last-digit flip goes into the 33 file (one unit there is 8.5e-7 of the file maximum) and, as a control,
into the 11 file (1.10e-7: a flip there stays inside 1.3e-7).

  <python with numpy+h5py> -B -I -m pytest -q -p no:cacheprovider validation/v4/SA_SO4/msi_reruns_20261129/test_cmp_a3prod_1083.py
"""
import os
import shutil
import subprocess
import sys

import pytest

np = pytest.importorskip("numpy")
h5py = pytest.importorskip("h5py")

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", "..", "..", ".."))
V4 = "/root/sulfa-nlo-archive/skdt3/s6/runs/v4/SA_SO4"          # p1 pull, MD5SUMS.pull 78d3211c
if not os.path.isdir(os.path.join(V4, "run")):
    pytest.skip("Pi archive of the SA_SO4 V4 legs not present", allow_module_level=True)


@pytest.fixture()
def tools(tmp_path):
    t = tmp_path / "tools"
    t.mkdir()
    for p in (os.path.join(HERE, "cmp_a3prod_1083.py"), os.path.join(REPO, "tools", "optic_nan_check.py"),
              os.path.join(REPO, "validation", "optic1083", "reruns", "check_rerun.py")):
        shutil.copy(p, t)
    return t


def run(tools, test_dir, test_stem="optic_A3prod_gsr", test_log="optic_A3prod_gsr.in.log", version="10.0.3"):
    out = tools.parent / "out.json"
    r = subprocess.run([sys.executable, "-B", "-I", str(tools / "cmp_a3prod_1083.py"), "--ref-dir", f"{V4}/run",
                        "--ref-stem", "optic_A3prod_wfk", "--ref-log", "optic_A3prod_wfk.in.log", "--test-dir",
                        str(test_dir), "--test-stem", test_stem, "--test-log", test_log, "--vm-gsr-input",
                        f"{V4}/inputs/optic_A3prod_gsr.in", "--expect-test-version", version, "--json", str(out)],
                       capture_output=True, text=True)
    lines = r.stdout.splitlines()
    v = next((l.split()[1] for l in lines if l.startswith("VERDICT ")), None)
    n = next((l.split()[1] for l in lines if l.startswith("NC_DECISIVE ")), None)
    return r.returncode, v, n, r.stdout


def copy_leg(tmp_path, name):
    d = tmp_path / name
    d.mkdir()
    for f in os.listdir(f"{V4}/run"):
        if f.startswith("optic_A3prod_gsr"):
            shutil.copy(f"{V4}/run/{f}", d)
    return d


def flip_max(path):
    """add one unit of the last printed digit to the largest value token of a linopt file"""
    L = path.read_text().split("\n")
    i = max((k for k, l in enumerate(L) if l.strip() and not l.strip().startswith("#")),
            key=lambda k: max(abs(float(x)) for x in L[k].split()[1:]))
    toks = L[i].split()[1:]
    v = max(toks, key=lambda x: abs(float(x)))
    m, x = v.split("E")
    L[i] = L[i].replace(v, "%.6fE%s" % (float(m) + 1e-6, x), 1)
    path.write_text("\n".join(L))


def test_identical_vm_legs_pass(tools):
    rc, v, n, out = run(tools, f"{V4}/run")
    assert (rc, v, n) == (0, "PASS", "PASS"), out


def test_one_last_digit_flip_in_33_fails_as_written_only(tools, tmp_path):
    d = copy_leg(tmp_path, "flip33")
    flip_max(d / "optic_A3prod_gsr_0003_0003-linopt.out")
    rc, v, n, out = run(tools, d)
    assert (rc, v, n) == (0, "FAIL", "PASS"), out
    assert "8.51e-07" in out


def test_one_last_digit_flip_in_11_stays_within_limit(tools, tmp_path):
    d = copy_leg(tmp_path, "flip11")
    flip_max(d / "optic_A3prod_gsr_0001_0001-linopt.out")
    rc, v, n, out = run(tools, d)
    assert (rc, v, n) == (0, "PASS", "PASS"), out
    assert "1.10e-07" in out


def test_optic_nc_change_fails_both(tools, tmp_path):
    d = copy_leg(tmp_path, "nc")
    with h5py.File(d / "optic_A3prod_gsr_OPTIC.nc", "r+") as f:
        a = f["linopt_epsilon"][()]
        a[0, 2, 500, 0] *= 1 + 5e-7
        f["linopt_epsilon"][...] = a
    rc, v, n, out = run(tools, d)
    assert (rc, v, n) == (0, "FAIL", "FAIL"), out


def test_nan_token_fails_with_verdict(tools, tmp_path):
    d = copy_leg(tmp_path, "nan")
    p = d / "optic_A3prod_gsr_0002_0002-linopt.out"
    L = p.read_text().split("\n")
    i = next(k for k, l in enumerate(L) if l.strip() and not l.strip().startswith("#"))
    t = L[i].split()[1]
    L[i] = L[i].replace(t, "NaN", 1)
    p.write_text("\n".join(L))
    rc, v, n, out = run(tools, d)
    assert (rc, v, n) == (0, "FAIL", "FAIL"), out
    assert "test OPTIC_NAN_CHECK FAIL" in out


def test_missing_leg_cannot_run(tools, tmp_path):
    rc, v, n, out = run(tools, tmp_path / "nowhere")
    assert rc == 2 and v is None and "CANNOT_RUN" in out
