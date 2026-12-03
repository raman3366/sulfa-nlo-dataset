"""Manifest of a venv's site-packages: sha256 of every file (no __pycache__/*.pyc; installer-written
RECORD/INSTALLER/REQUESTED/direct_url.json listed separately), and a check of every hashed RECORD entry against the file.
usage: python -I venv_manifest.py SITE_PACKAGES OUT.json"""
import base64
import csv
import hashlib
import json
import os
import sys

site, out = sys.argv[1], sys.argv[2]
INSTALLER_FILES = {"RECORD", "INSTALLER", "REQUESTED", "direct_url.json"}
files, installer, record_bad, record_n = {}, {}, [], 0


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h


for root, dirs, names in os.walk(site):
    dirs[:] = sorted(d for d in dirs if d != "__pycache__")
    for n in sorted(names):
        p = os.path.join(root, n)
        rel = os.path.relpath(p, site)
        if n.endswith(".pyc"):
            continue
        if os.path.islink(p):
            files[rel] = "symlink:" + os.readlink(p)
            continue
        if rel.split(os.sep)[0].endswith(".dist-info") and n in INSTALLER_FILES:
            installer[rel] = sha256(p).hexdigest()
            continue
        files[rel] = sha256(p).hexdigest()
# RECORD check: every hashed entry inside site-packages must match the installed file
for d in sorted(x for x in os.listdir(site) if x.endswith(".dist-info")):
    for row in csv.reader(open(os.path.join(site, d, "RECORD"), newline="")):
        if len(row) < 2 or not row[1]:
            continue
        path, h = row[0], row[1]
        algo, digest = h.split("=", 1)
        p = os.path.normpath(os.path.join(site, path))
        if not p.startswith(site) or p.endswith(".pyc"):
            continue                    # bin/ scripts (outside site-packages) carry the venv path in the shebang
        record_n += 1
        got = base64.urlsafe_b64encode(hashlib.new(algo, open(p, "rb").read()).digest()).rstrip(b"=").decode()
        if got != digest:
            record_bad.append(path)
json.dump(dict(site=site, n_files=len(files), files=files, installer_files=installer, record_entries_checked=record_n,
               record_mismatch=record_bad), open(out, "w"), indent=0, sort_keys=True)
print(f"{site}: {len(files)} files hashed; RECORD entries checked {record_n}, mismatches {len(record_bad)}")
