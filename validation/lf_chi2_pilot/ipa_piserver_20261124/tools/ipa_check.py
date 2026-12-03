#!/usr/bin/env python3
"""Last job of the LF chi(2) pilot step-1 IPA chain on piserver (LFC2-KDPa1-ipa_check): completion checks, the A1 star
spread (G6 input: starspread_nc.py on a1o_1_EVK.nc, 440 bands -> run/starspread_A1.txt, the file analyse_step1.py
reads), a small-file md5 manifest for the pull, and a run summary. The gates G1-G11 themselves are applied by
analyse_step1.py on msi after the pull (README 'Pull and analysis'); nothing here changes or deletes an output.

usage: python -I ipa_check.py RUNDIR      (in /data/runs/validation/lf_chi2_pilot/step1/ipa; RUNDIR = run)
writes RUNDIR/starspread_A1.txt, RUNDIR/IPA_SMALL_MD5SUMS (every file < 50 MB, plus the EVK files; no WFK),
RUNDIR/IPA_CHECK.json; exit 0 if every step completed and every expected output exists, else 3.
"""
import glob
import hashlib
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OPTIC = {440: 18 * 7 + 6, 330: 5 * 7 + 6, 220: 5 * 7 + 6}     # text outputs per optic run (+ OPTIC.nc)


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def tfacts(p):
    if not os.path.isfile(p):
        return None
    t = open(p, errors="replace").read()
    g = lambda rx: (re.search(rx, t).group(1) if re.search(rx, t) else None)  # noqa: E731
    return {"wall": g(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)"),
            "maxrss_kB": g(r"Maximum resident set size \(kbytes\): (\d+)"),
            "summed_rss_peak_kB": g(r"summed_rss_peak_kB=(\d+)"), "summed_swap_peak_kB": g(r"summed_swap_peak_kB=(\d+)"),
            "summed_rss_swap_peak_kB": g(r"summed_rss_swap_peak_kB=(\d+)")}


def main():
    rd = os.path.abspath(sys.argv[1])
    r = {"rundir": rd, "abo": {}, "optic": {}, "times": {}, "problems": []}
    for f in ("ipa_gs", "ipa_nscf_ibz", "ipa_a1"):
        p = os.path.join(rd, f + ".abo")
        ok = os.path.isfile(p) and "Calculation completed." in open(p, errors="replace").read()
        r["abo"][f] = ok
        if not ok:
            r["problems"].append(f"{f}.abo missing or not completed")
        r["times"][f] = tfacts(os.path.join(rd, f + ".abi.time"))
    nscf = os.path.join(rd, "ipa_nscf_ibz.abo")
    if os.path.isfile(nscf):
        rm = [float(x) for x in re.findall(r"residm:\s*([0-9.E+-]+)", open(nscf, errors="replace").read())]
        r["nscf_residm_last"] = rm[-1] if rm else None
    for nbs, n in OPTIC.items():
        stem = f"optic_ipa_nbs{nbs}"
        files = glob.glob(os.path.join(rd, stem + "_*.out"))
        nc = os.path.isfile(os.path.join(rd, stem + "_OPTIC.nc"))
        log = os.path.join(rd, stem + ".in.log")
        done = os.path.isfile(log) and "overall_wall_time" in open(log, errors="replace").read()
        r["optic"][nbs] = {"text_files": len(files), "expected": n, "OPTIC_nc": nc, "log_completed": done}
        if len(files) != n or not nc or not done:
            r["problems"].append(f"{stem}: {len(files)}/{n} text files, OPTIC.nc {nc}, log completed {done}")
        r["times"][stem] = tfacts(os.path.join(rd, stem + ".in.time"))
    mk = sorted(glob.glob(os.path.join(rd, "*.memkill")))
    if mk:
        r["problems"].append(f"memkill files: {mk}")
    evk = os.path.join(rd, "a1o_1_EVK.nc")
    if os.path.isfile(evk):
        s = subprocess.run([sys.executable, "-I", os.path.join(HERE, "starspread_nc.py"), "a1o_1_EVK.nc", "440"],
                           cwd=rd, capture_output=True, text=True)
        if s.returncode == 0:
            open(os.path.join(rd, "starspread_A1.txt"), "w").write(s.stdout)
            r["starspread_A1"] = s.stdout.strip()
        else:
            r["problems"].append(f"starspread_nc.py failed: {s.stderr.strip()[-300:]}")
    else:
        r["problems"].append("a1o_1_EVK.nc missing")
    small = []
    for p in sorted(glob.glob(os.path.join(rd, "*"))):
        b = os.path.basename(p)
        if not os.path.isfile(p) or b in ("IPA_SMALL_MD5SUMS", "IPA_CHECK.json") or "WFK" in b:
            continue
        if os.path.getsize(p) < 50e6 or b.endswith("_EVK.nc"):
            small.append(f"{md5(p)}  {b}\n")
    open(os.path.join(rd, "IPA_SMALL_MD5SUMS"), "w").write("".join(small))
    r["small_files_md5"] = len(small)
    try:
        r["vcgencmd_get_throttled"] = subprocess.run(["vcgencmd", "get_throttled"], capture_output=True, text=True,
                                                     timeout=20).stdout.strip()
    except Exception as e:  # noqa: BLE001
        r["vcgencmd_get_throttled"] = f"n/a ({e.__class__.__name__})"
    r["pass"] = not r["problems"]
    json.dump(r, open(os.path.join(rd, "IPA_CHECK.json"), "w"), indent=1)
    print(json.dumps({k: r[k] for k in ("abo", "optic", "problems", "pass")}))
    print("IPA_CHECK " + ("PASS" if r["pass"] else "FAIL"))
    sys.exit(0 if r["pass"] else 3)


if __name__ == "__main__":
    main()
