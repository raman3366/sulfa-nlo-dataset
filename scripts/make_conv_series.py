#!/usr/bin/env python3
"""Write the Stage 3 convergence variants of one system (PLAN.md 6.3) as conv/<tag>/<ID>/ with scripts/make_inputs.py.

usage (repository root, the sulfa venv python):
  python3 scripts/make_conv_series.py ID [--tags ecut48,ecut52,k45,k60,nb11,broad] [--nb-factor F]
          [--force] [--allow-unrelaxed] [--dry-run]

Each variant replays the system's own recorded make_inputs.py commands (systems/<ID>/system_info.json history: the
initial run, then the latest --from-relaxed run) with --root conv/<tag> and the variant's flags, so everything else
(structure, pseudopotentials, scissor, H handling, and the ecut / k density / band factor that the tag does not
change) is exactly the production recipe; the parsed settings are checked against systems/<ID>/system_info.json.
Dropped from the recorded commands first: the option the tag sets (--ecut, --kdens-optics or --nband-factor),
--root, --optic-nband-sum, --optic-nband-sum-scan, --optic-broadening, --kchunks, and the QE/DFPT-only checks
--hse-q-test, --hse-ecutfock, --hse-nc-dir, --kptopt3-check, --extras (conv variants are Stage 3 runs only).

Tags (conv/README.md has the PLAN 6.3 criterion of each):
  ecut<E>  ABINIT --ecut E (Ha)                          e.g. ecut48, ecut52
  k<L>     --kdens-optics L (A)                          e.g. k45, k60
  nb<F>    --nband-factor F and --optic-nband-sum-scan at round_up4(f x nocc) for f in 2.4, 4, 6, 8, 11, 14
           with f < F (the variants' own nband_sum is the F x nocc point)      e.g. nb11 (KDP), nb14 (SA_H2PO4)
  broad    --optic-broadening 0.001 --optic-broadening 0.004 (optic only; production k, bands and ecut)
  nscfstep<N>  --nscf-nstep N: production settings, NSCF stopped every N iterations per k and resumed from its WFK
           (the NSCF checkpoint test: the final WFK must match production)        e.g. nscfstep3
A decimal point is written 'p' (ecut52p5, nb12p5). Default tags: ecut48, ecut52, k45, k60, nb<F>, broad with
F = 14 for SA_H2PO4 and 11 otherwise (PLAN 6.3), or --nb-factor.

An existing conv/<tag>/<ID>/ is never regenerated without --force: new inputs carry a new date in their comment
lines, so their md5s change and a running work copy would have to restart (vm/submit_system.py --update-inputs).
"""
import argparse
import json
import os
import re
import shlex
import subprocess
import sys
from fractions import Fraction

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import make_inputs as mi  # noqa: E402

DROP = {"--root": 1, "--optic-nband-sum": 1, "--optic-nband-sum-scan": 1, "--optic-broadening": 1, "--kchunks": 1,
        "--nscf-nstep": 1,
        "--hse-q-test": 3, "--hse-ecutfock": 1, "--hse-nc-dir": 1, "--kptopt3-check": 0, "--extras": 0}
TAG_OPT = {"ecut": "--ecut", "kdens_optics": "--kdens-optics", "nband_factor": "--nband-factor"}
SCAN_FACTORS = ("2.4", "4", "6", "8", "11", "14")            # x nocc (PLAN 6.3)
BROADENINGS = ("0.001", "0.004")                              # Ha (PLAN 6.3; production 0.002)
NUM = r"(\d+(?:p\d+)?)"


def die(msg):
    sys.exit(f"[make_conv_series] STOP: {msg}")


def num(s):
    return s.replace("p", ".")


def strip_flags(argv, extra=()):
    """drop the DROP options and the one-argument options in extra (with their arguments) from a recorded argv"""
    drop = dict(DROP, **{k: 1 for k in extra})
    out, i = [], 0
    while i < len(argv):
        a = argv[i]
        key = a.split("=", 1)[0]
        if key in drop:
            i += 1 if "=" in a else 1 + drop[key]
            continue
        out.append(a)
        i += 1
    return out


def tag_flags(tag, nocc):
    """(flags, expected parsed values) of one tag"""
    m = re.fullmatch(r"ecut" + NUM, tag)
    if m:
        return ["--ecut", num(m.group(1))], dict(ecut=float(num(m.group(1))))
    m = re.fullmatch(r"k" + NUM, tag)
    if m:
        return ["--kdens-optics", num(m.group(1))], dict(kdens_optics=float(num(m.group(1))))
    m = re.fullmatch(r"nb" + NUM, tag)
    if m:
        f = num(m.group(1))
        nbc = mi.round_up4(Fraction(f) * nocc)
        scan = sorted({mi.round_up4(Fraction(x) * nocc) for x in SCAN_FACTORS if Fraction(x) < Fraction(f)})
        scan = [n for n in scan if nocc < n < nbc]
        if not scan:
            die(f"{tag}: no scan point below {f} x nocc")
        return (["--nband-factor", f, "--optic-nband-sum-scan", ",".join(map(str, scan))],
                dict(nband_factor=float(f), optic_nband_sum_scan=scan))
    if tag == "broad":
        flags = []
        for b in BROADENINGS:
            flags += ["--optic-broadening", b]
        return flags, dict(optic_broadening=[float(b) for b in BROADENINGS])
    m = re.fullmatch(r"nscfstep(\d+)", tag)
    if m and int(m.group(1)) >= 1:
        return ["--nscf-nstep", m.group(1)], dict(nscf_nstep=int(m.group(1)))
    die(f"unknown tag {tag!r}: ecut<E>, k<L>, nb<F>, broad or nscfstep<N> (conv/README.md)")


def input_lines(path, skip_generated=False):
    with open(path) as f:
        lines = f.read().splitlines()
    return [l for l in lines if not (skip_generated and l.startswith("# generated by scripts/make_inputs.py"))]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog=__doc__)
    ap.add_argument("system")
    ap.add_argument("--tags", help="comma-separated (default: ecut48,ecut52,k45,k60,nb<F>,broad)")
    ap.add_argument("--nb-factor", help="F of the default nb<F> tag (default 14 for SA_H2PO4, else 11)")
    ap.add_argument("--force", action="store_true", help="regenerate an existing conv/<tag>/<ID>/ in place")
    ap.add_argument("--allow-unrelaxed", action="store_true",
                    help="no --from-relaxed run on record: replay the initial run only (set-up/calibration, "
                         "never production)")
    ap.add_argument("--dry-run", action="store_true", help="print the make_inputs.py commands, write nothing")
    A = ap.parse_args(argv)

    sid = A.system
    info_p = os.path.join(REPO, "systems", sid, "system_info.json")
    if not os.path.isfile(info_p):
        die(f"{info_p} not found")
    info = json.load(open(info_p))
    hist = info.get("history", [])
    init = [h for h in hist if h.get("mode") == "initial"]
    rel = [h for h in hist if h.get("mode") == "from_relaxed"]
    if len(init) != 1:
        die(f"expected one initial run in the history of {sid}, found {len(init)}")
    if not rel and not A.allow_unrelaxed:
        die(f"{sid} has no --from-relaxed regeneration on record: Stage 3 convergence runs belong on the relaxed "
            "geometry (--allow-unrelaxed for set-up/calibration only)")
    replay = [init[0]] + ([rel[-1]] if rel else [])
    nocc = int(info["abinit"]["nocc"])
    prod = info["abinit"]
    nbf = A.nb_factor or ("14" if sid == "SA_H2PO4" else "11")
    tags = [t for t in (A.tags or f"ecut48,ecut52,k45,k60,nb{nbf.replace('.', 'p')},broad").split(",") if t]
    if len(set(tags)) != len(tags):
        die(f"repeated tag in {tags}")

    plans = []
    for tag in tags:
        flags, want = tag_flags(tag, nocc)
        same = {"ecut": prod["ecut_Ha"], "kdens_optics": prod["kdens_optics_A"], "nband_factor": prod["nband_factor"]}
        for k, v in want.items():
            if k in same and abs(v - float(same[k])) < 1e-9:
                die(f"{tag}: {k} {v:g} is the production setting of systems/{sid}; nothing to converge against")
        out = os.path.join("conv", tag)
        cmds = []
        for j, h in enumerate(replay):
            a = shlex.split(h["command"])
            if a[:2] != ["python3", "scripts/make_inputs.py"]:
                die(f"unexpected recorded command: {h['command']}")
            new = strip_flags(a[2:], [TAG_OPT[k] for k in want if k in TAG_OPT]) + ["--root", out] + flags
            p = mi.parse_args(new)
            got = dict(ecut=p.ecut, kdens_optics=p.kdens_optics, nband_factor=p.nband_factor,
                       optic_nband_sum=p.optic_nband_sum, optic_nband_sum_scan=p.optic_nband_sum_scan,
                       optic_broadening=p.optic_broadening, kchunks=p.kchunks, root=p.root, name=p.name,
                       nscf_nstep=p.nscf_nstep)
            exp = dict(ecut=float(prod["ecut_Ha"]), kdens_optics=float(prod["kdens_optics_A"]),
                       nband_factor=float(prod["nband_factor"]), optic_nband_sum=None, optic_nband_sum_scan=None,
                       optic_broadening=[], kchunks=1, root=out, name=sid, nscf_nstep=200)
            exp.update(want)
            if j == len(replay) - 1 and got != exp:     # the last (from-relaxed) run writes the Stage 3 inputs
                die(f"{tag}: the replayed command does not parse to the variant's settings (abbreviated options in "
                    f"the recorded command?)\n  argv {new}\n  parsed {got}\n  wanted {exp}")
            cmds.append(new)
        plans.append((tag, out, cmds))

    for tag, out, cmds in plans:
        dest = os.path.join(REPO, out, sid)
        for c in cmds:
            print("python3 scripts/make_inputs.py " + " ".join(shlex.quote(x) for x in c))
        if A.dry_run:
            continue
        if os.path.exists(dest) and not A.force:
            die(f"{os.path.relpath(dest, REPO)} exists: regenerating changes the md5 of its inputs (new dates in "
                "comment lines), which restarts any work copy of it. Pass --force only when no job of this tag runs")
        for c in cmds:
            r = subprocess.run([sys.executable, os.path.join("scripts", "make_inputs.py")] + c, cwd=REPO,
                               capture_output=True, text=True)
            sys.stderr.write(r.stderr)
            if r.returncode != 0:
                die(f"{tag}: make_inputs.py failed ({r.returncode})")
        ci = json.load(open(os.path.join(dest, "system_info.json")))
        ab = ci["abinit"]
        st3 = [s for s in ci["steps"] if s["input"].startswith("03_")]
        rec = dict(tag=tag, dir=os.path.relpath(dest, REPO), ecut_Ha=ab["ecut_Ha"], k_optics=ab["k_optics"],
                   n_kpt_full=ci["kmesh"]["optics"]["n_full"], nband_optics=ab["nband_optics"],
                   nband_converged=ab["nband_converged"], optic_nband_sum=ab["optic_nband_sum"],
                   nband_sum_scan=(ab.get("optic_nband_sum_scan") or {}).get("values"),
                   broadenings_Ha=sorted({v["broadening_Ha"] for v in ab["optic_variants"].values()}),
                   stage3_steps=len(st3), stage3_optional_steps=sum(1 for s in st3 if s.get("optional")),
                   history_modes=[h["mode"] for h in ci["history"]])
        if tag.startswith("nscfstep"):
            pd_, cd_ = (os.path.join(REPO, "systems", sid, "03_abinit_optics"), os.path.join(dest, "03_abinit_optics"))
            diff = {}
            for f in sorted(f for f in os.listdir(pd_) if f.endswith((".abi", ".in"))):
                a = input_lines(os.path.join(pd_, f), f.endswith(".abi"))
                b = input_lines(os.path.join(cd_, f), f.endswith(".abi")) if os.path.exists(os.path.join(cd_, f)) else []
                if a != b:
                    diff[f] = [ln for ln in b if ln not in a]
            rec["differs_from_production"] = diff
        if tag == "broad":
            pd_, cd_ = (os.path.join(REPO, "systems", sid, "03_abinit_optics"), os.path.join(dest, "03_abinit_optics"))
            abi = sorted(f for f in os.listdir(pd_) if f.endswith(".abi"))
            opt = sorted(f for f in os.listdir(pd_) if f.startswith("optic_") and f.endswith(".in"))
            same_abi = all(os.path.exists(os.path.join(cd_, f)) and
                           input_lines(os.path.join(pd_, f), True) == input_lines(os.path.join(cd_, f), True) for f in abi)
            same_opt = all(os.path.exists(os.path.join(cd_, f)) and
                           input_lines(os.path.join(pd_, f)) == input_lines(os.path.join(cd_, f)) for f in opt)
            rec["same_as_production"] = dict(
                abinit_inputs_except_generation_comment=same_abi, optic_inputs=same_opt,
                note=("the production WFK and DDK files can be reused for the broadening runs (conv/README.md)"
                      if same_abi and same_opt else "DIFFERENT from production: do not reuse its WFK/DDK files"))
        print(json.dumps(rec))


if __name__ == "__main__":
    main()
