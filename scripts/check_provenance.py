#!/usr/bin/env python3
"""PLAN 5 step 6: check that every results/summary.csv row resolves to files archived in this repository.

usage: python3 scripts/check_provenance.py
For each row, every repository path in source_file (tokens starting with results/, systems/, conv/ or validation/;
{a,b} braces expanded) must exist on the Pi. VM paths in parentheses ("snlo-v1:/data/...") are only reported.
Exit 1 if any row has a missing file or names no repository file. Standard library only.
"""
import csv
import os
import re
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LEAD = r"(?<![\w/.:-])(?:results|systems|conv|validation)/"     # not inside a VM or absolute path
TOKEN = re.compile(LEAD + r"[^\s,()\"']+")


def expand(tok):
    m = re.search(r"\{([^{}]*)\}", tok)
    if not m:
        return [tok]
    return [x for alt in m.group(1).split(",") for x in expand(tok[:m.start()] + alt + tok[m.end():])]


def main():
    rows = list(csv.DictReader(open(os.path.join(REPO, "results", "summary.csv"))))
    bad = 0
    for i, r in enumerate(rows, 2):
        src = r["source_file"]
        # braces may contain commas, so take brace groups whole before splitting into tokens
        brace = LEAD + r"[^\s()\"']*\{[^}]*\}[^\s,()\"']*"
        toks = re.findall(brace, src)
        rest = re.sub(brace, " ", src)
        toks += TOKEN.findall(rest)
        paths = [p.rstrip(".;:") for t in toks for p in expand(t)]
        missing = [p for p in paths if not os.path.exists(os.path.join(REPO, p))]
        if not paths or missing:
            bad += 1
            vm = ", ".join(re.findall(r"snlo-\w+:[^\s)]+", src)) or "-"
            print(f"line {i}: {r['system']} / {r['quantity']}: "
                  + ("no repository path" if not paths else "missing " + ", ".join(missing)) + f" | VM: {vm}")
    print(f"{len(rows)} rows, {bad} with a missing or unnamed repository file")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
