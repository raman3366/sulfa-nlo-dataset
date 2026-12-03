#!/usr/bin/env python3
"""Early G5 (DESIGN_step1.md section 5: ipa_gs etotal = main's DS1 etotal within 1e-8 Ha) for the IPA chain on
piserver, applied right after ipa_gs so that a cross-build difference (aarch64 libxc 6.2.2 vs x86 libxc 4.3.4 for
ixc -1012) stops the chain before the 7-12 h NSCF. The final G5 is still analyse_step1.py's on msi; the energy parser
here is analyse_step1.last_etot (last 'ETOT' line) on the dataset-1 section.

  g5_early.py ref MAIN_ABO OUT.json     (Pi, by the lead) main's step1_k6.abo (a partial copy is fine once
                                        '== DATASET  2' is in it) -> {etot_DS1_Ha, converged line, md5 of the DS1 text}
  g5_early.py check IPA_GS_ABO REF.json (piserver, last command of LFC2-KDPa1-ipa_gs) exit 0 if |dE| <= 1e-8 Ha,
                                        3 if not; if REF.json was not staged: prints G5_EARLY PENDING and exits 0
"""
import hashlib
import json
import os
import re
import sys

LIMIT = 1e-8


def last_etot(section):
    e = re.findall(r"^ ETOT\s+\d+\s+(-?\d+\.\d+)", section, flags=re.M)
    return float(e[-1]) if e else None


def conv(section):
    return re.findall(r"At SCF step\s+\d+\s+vres2\s+=\s+[0-9.E+-]+ < tolvrs=\s*[0-9.E+-]+ =>converged\.", section)


def main():
    a = sys.argv[1:]
    if a[:1] == ["ref"] and len(a) == 3:
        t = open(a[1], errors="replace").read()
        if "== DATASET  2 " not in t:
            sys.exit("dataset 1 is not complete in this file yet ('== DATASET  2' missing): nothing written")
        s = t.split("== DATASET  1 ", 1)[1].split("== DATASET  2 ", 1)[0]
        e, c = last_etot(s), conv(s)
        if e is None or not c:
            sys.exit("no converged DS1 SCF found: nothing written")
        r = {"etot_DS1_Ha": e, "converged": c[-1].strip(), "ds1_text_md5": hashlib.md5(s.encode()).hexdigest(),
             "source": os.path.abspath(a[1]), "rule": "analyse_step1.last_etot on the DS1 section", "limit_Ha": LIMIT}
        json.dump(r, open(a[2], "w"), indent=1)
        print(json.dumps(r))
        return
    if a[:1] == ["check"] and len(a) == 3:
        if not os.path.isfile(a[2]):
            print(f"G5_EARLY PENDING: no reference {a[2]} staged; G5 is applied by analyse_step1.py on msi")
            return
        ref = json.load(open(a[2]))
        t = open(a[1], errors="replace").read()
        e = last_etot(t)
        ok = e is not None and bool(conv(t)) and abs(e - ref["etot_DS1_Ha"]) <= LIMIT
        print(json.dumps({"E_ipa_gs_Ha": e, "E_main_DS1_Ha": ref["etot_DS1_Ha"],
                          "dE_Ha": None if e is None else e - ref["etot_DS1_Ha"], "limit_Ha": LIMIT, "pass": ok}))
        print("G5_EARLY " + ("PASS" if ok else "FAIL"))
        sys.exit(0 if ok else 3)
    sys.exit(__doc__)


if __name__ == "__main__":
    main()
