#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Anantha Raman Lakshmipathi
"""Download the experimental CIFs used as starting structures from the Crystallography Open Database (COD).

The CIFs are third-party data and are not redistributed in this dataset. This script fetches them by COD id into
structures/raw/ and checks each against the authors' copy.

COD serves svn keyword lines ('#$Date', '#$URL', ...) whose text depends on the server: its time zone, locale and
repository path. A fresh download, or one from a mirror, therefore differs from the authors' copy in those lines only.
The check compares the file without its lines that start with '#$' against structures/raw/md5sums_body.txt; it also
reports whether the whole file equals the authors' copy (structures/raw/md5sums.txt). A COD entry can be revised
after the authors' download (28 Oct 2026); a mismatch of the body is then reported, not hidden. Each original
structure paper is cited in structures/expected_cells.csv and README.md.

Usage (from the dataset root):  python3 tools/fetch_cod_cifs.py [--out structures/raw] [--mirror URL_PATTERN]
"""
import argparse
import hashlib
import os
import sys
import urllib.request

MIRRORS = ["https://www.crystallography.net/cod/{}.cif",   # COD itself
           "http://qiserver.ugr.es/cod/{}.cif"]             # a COD mirror (University of Granada)


def read_md5(path):
    out = {}
    with open(path) as f:
        for line in f:
            if line.strip():
                md5, name = line.split()
                out[name] = md5
    return out


def body_md5(data):
    return hashlib.md5(b"".join(x for x in data.splitlines(keepends=True) if not x.startswith(b"#$"))).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=os.path.join("structures", "raw"))
    ap.add_argument("--md5", default=os.path.join("structures", "raw", "md5sums.txt"))
    ap.add_argument("--body-md5", default=os.path.join("structures", "raw", "md5sums_body.txt"))
    ap.add_argument("--mirror", action="append", help="URL pattern with {} for the COD id; tried first")
    ap.add_argument("--timeout", type=float, default=60)
    args = ap.parse_args()
    whole, body = read_md5(args.md5), read_md5(args.body_md5)
    urls = (args.mirror or []) + MIRRORS
    os.makedirs(args.out, exist_ok=True)
    bad = 0
    for name in sorted(body):
        cod = name.split(".")[0]
        data, used, errors = None, None, []
        for u in urls:
            req = urllib.request.Request(u.format(cod), headers={"User-Agent": "dataset-cif-fetch/1.1"})
            try:
                with urllib.request.urlopen(req, timeout=args.timeout) as r:
                    data, used = r.read(), u.format(cod)
                break
            except OSError as e:
                errors.append(f"{u.format(cod)}: {e}")
        if data is None:
            print(f"{name}: download failed ({'; '.join(errors)})")
            bad += 1
            continue
        with open(os.path.join(args.out, name), "wb") as f:
            f.write(data)
        ok = body_md5(data) == body[name]
        same = hashlib.md5(data).hexdigest() == whole.get(name)
        bad += not ok
        print(f"{name} ({used}): "
              + ("content OK" if ok else f"content md5 {body_md5(data)} differs from {body[name]} (COD entry revised?)")
              + ("; whole file identical to the authors' copy" if same else
                 "; whole file differs only in the server's '#$' lines" if ok else ""))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
