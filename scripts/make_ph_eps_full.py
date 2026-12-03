#!/usr/bin/env python3
"""ph.x E-field-only input WITH local fields and xc (trans = .false., epsil = .true., no lrpa/lnoloc), the 'full' member
of the full / lrpa / lnoloc set for the independent check of the anion-dependent local-field effect
(reports/PLAN_quality_novelty_2026-11-17.md, lead's corrections: "QE ph.x E-field-only full vs lnoloc/lrpa for SA_H2PO4,
SA_ClO4 and SA_NO3"; Q1 approved 17 Nov). A scripted copy of the make_inputs.py input systems/<ID>/04_phonons/
ph_eps_lrpa.in (and its _recover twin); edits, and nothing else:
  * title line: 'eps_inf at RPA (DV_xc = 0)' -> 'eps_inf with local fields and xc, E-field only (trans = .false.)';
  * fildyn '<prefix>_lrpa.dynG' -> '<prefix>_full.dynG';
  * the line '  lrpa = .true.' is removed (ph.x default lrpa = lnoloc = .false.).
The ph_gamma.in run gives the same full eps_inf together with the phonons (3N+3 perturbations); this one needs 3.
Writes OUTDIR/<ID>/ph_eps_full.in, ph_eps_full_recover.in and OUTDIR/<ID>/INPUTS_MD5.txt (md5, file, source md5).

    python3 scripts/make_ph_eps_full.py OUTDIR ID [ID ...]
"""
import hashlib
import os
import re
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def edit(txt, src):
    lines = txt.splitlines(keepends=True)
    if not lines[0].rstrip().endswith("eps_inf at RPA (DV_xc = 0)") and "eps_inf at RPA (DV_xc = 0) - RECOVER" not in lines[0]:
        sys.exit(f"{src}: unexpected title {lines[0]!r}")
    out = [lines[0].replace("eps_inf at RPA (DV_xc = 0)",
                            "eps_inf with local fields and xc, E-field only (trans = .false.)")]
    n_lrpa = n_fd = 0
    for l in lines[1:]:
        if l.strip() == "lrpa = .true.":
            n_lrpa += 1
            continue
        if re.match(r"\s*fildyn = '.+_lrpa\.dynG'\s*$", l):
            l = l.replace("_lrpa.dynG", "_full.dynG")
            n_fd += 1
        if re.search(r"\b(lrpa|lnoloc)\b", l):
            sys.exit(f"{src}: unexpected line {l!r}")
        out.append(l)
    if n_lrpa != 1 or n_fd != 1 or not any(l.strip() == "trans = .false." for l in out) \
            or not any(l.strip() == "epsil = .true." for l in out):
        sys.exit(f"{src}: expected one lrpa line, one _lrpa fildyn, trans = .false. and epsil = .true.")
    return "".join(out)


def main(out, ids):
    for sid in ids:
        d = os.path.join(out, sid)
        os.makedirs(d, exist_ok=True)
        rec = []
        for s, t in (("ph_eps_lrpa.in", "ph_eps_full.in"), ("ph_eps_lrpa_recover.in", "ph_eps_full_recover.in")):
            src = f"systems/{sid}/04_phonons/{s}"
            txt = open(os.path.join(ROOT, src)).read()
            new = edit(txt, src)
            with open(os.path.join(d, t), "w") as f:
                f.write(new)
            rec.append(f"{hashlib.md5(new.encode()).hexdigest()}  {t}  source {src} md5 {hashlib.md5(txt.encode()).hexdigest()}\n")
        with open(os.path.join(d, "INPUTS_MD5.txt"), "w") as f:
            f.write("".join(rec))
        print("".join(rec), end="")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2:])
