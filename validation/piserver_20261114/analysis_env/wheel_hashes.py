"""For every distribution installed in a venv, find the PyPI file it was installed from (same name, version and
wheel tag set as the installed dist-info/WHEEL) and print name==version, filename, sha256 (from the PyPI JSON API).
usage: VENV_PYTHON wheel_hashes.py SITE_PACKAGES OUT.json"""
import email.parser
import glob
import json
import os
import sys
import urllib.request

from packaging.utils import canonicalize_name, parse_wheel_filename

site, out = sys.argv[1], sys.argv[2]
rows = []
for di in sorted(glob.glob(os.path.join(site, "*.dist-info"))):
    meta = email.parser.Parser().parse(open(os.path.join(di, "METADATA"), encoding="utf-8"), headersonly=True)
    name, ver = meta["Name"], meta["Version"]
    tags = sorted(l.split(":", 1)[1].strip() for l in open(os.path.join(di, "WHEEL")) if l.startswith("Tag:"))
    url = f"https://pypi.org/pypi/{canonicalize_name(name)}/{ver}/json"
    with urllib.request.urlopen(url, timeout=60) as r:
        files = json.load(r)["urls"]
    match = []
    for f in files:
        if f["packagetype"] != "bdist_wheel":
            continue
        n, v, b, t = parse_wheel_filename(f["filename"])
        if sorted(str(x) for x in t) == tags:
            match.append(f)
    if len(match) != 1:
        raise SystemExit(f"{name} {ver}: {len(match)} PyPI wheels with tags {tags}")
    f = match[0]
    rows.append(dict(name=name, version=ver, filename=f["filename"], sha256=f["digests"]["sha256"], size=f["size"],
                     upload_time=f["upload_time_iso_8601"], url=f["url"], installed_tags=tags))
    print(f"{name}=={ver}  {f['filename']}  sha256:{f['digests']['sha256']}")
json.dump(rows, open(out, "w"), indent=1)
