#!/usr/bin/env python3
"""Tests of cmp_a3prod_1083.py on the archived guarded / unguarded VM legs (needs numpy + h5py and the Pi archive).

  <python with numpy+h5py> -m pytest -q validation/v4/SA_Cl/msi_reruns_20261126/test_cmp_a3prod_1083.py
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
GUARD = "/root/sulfa-nlo-archive/skdt2/s3/runs/v4/SA_Cl_sc1e-10"
UNGUARD = "/root/sulfa-nlo-archive/skdt2/s3/runs/v4/SA_Cl"
if not os.path.isdir(os.path.join(GUARD, "run")):
    pytest.skip("Pi archive of the V4 legs not present", allow_module_level=True)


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
    r = subprocess.run([sys.executable, "-I", str(tools / "cmp_a3prod_1083.py"), "--ref-dir", f"{GUARD}/run",
                        "--ref-stem", "optic_A3prod_wfk", "--ref-log", "optic_A3prod_wfk.in.log", "--test-dir",
                        str(test_dir), "--test-stem", test_stem, "--test-log", test_log, "--vm-gsr-input",
                        f"{GUARD}/inputs/optic_A3prod_gsr.in", "--expect-test-version", version, "--json", str(out)],
                       capture_output=True, text=True)
    lines = r.stdout.splitlines()
    v = next((l.split()[1] for l in lines if l.startswith("VERDICT ")), None)
    n = next((l.split()[1] for l in lines if l.startswith("NC_DECISIVE ")), None)
    return r.returncode, v, n, r.stdout


def copy_leg(tmp_path, name):
    d = tmp_path / name
    d.mkdir()
    for f in os.listdir(f"{GUARD}/run"):
        if f.startswith("optic_A3prod_gsr"):
            shutil.copy(f"{GUARD}/run/{f}", d)
    return d


def test_identical_vm_legs_pass(tools):
    rc, v, n, out = run(tools, f"{GUARD}/run")
    assert (rc, v, n) == (0, "PASS", "PASS"), out


def test_one_last_digit_flip_fails_as_written_only(tools, tmp_path):
    d = copy_leg(tmp_path, "flip")
    p = d / "optic_A3prod_gsr_0001_0001-linopt.out"
    L = p.read_text().split("\n")
    i = max((k for k, l in enumerate(L) if l.strip() and not l.strip().startswith("#")),
            key=lambda k: abs(float(L[k].split()[1])))
    v = L[i].split()[1]
    m, x = v.split("E")
    L[i] = L[i].replace(v, "%.6fE%s" % (float(m) + 1e-6, x))
    p.write_text("\n".join(L))
    rc, v, n, out = run(tools, d)
    assert (rc, v, n) == (0, "FAIL", "PASS"), out
    assert "7.76e-07" in out


def test_optic_nc_change_fails_both(tools, tmp_path):
    d = copy_leg(tmp_path, "nc")
    with h5py.File(d / "optic_A3prod_gsr_OPTIC.nc", "r+") as f:
        a = f["linopt_epsilon"][()]
        a[0, 2, 500, 0] *= 1 + 5e-7
        f["linopt_epsilon"][...] = a
    rc, v, n, out = run(tools, d)
    assert (rc, v, n) == (0, "FAIL", "FAIL"), out


def test_nan_leg_fails_with_verdict(tools):
    rc, v, n, out = run(tools, f"{UNGUARD}/run")
    assert (rc, v, n) == (0, "FAIL", "FAIL"), out
    assert "test OPTIC_NAN_CHECK FAIL" in out


def test_missing_leg_cannot_run(tools, tmp_path):
    rc, v, n, out = run(tools, tmp_path / "nowhere")
    assert rc == 2 and v is None and "CANNOT_RUN" in out
