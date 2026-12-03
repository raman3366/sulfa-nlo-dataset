#!/usr/bin/env python3
"""append_rows.py CANDIDATE.csv [--yes] -- append candidate rows to results/summary.csv (append-only, CRLF via
csv.writer(lineterminator='\\r\\n')). Refuses unless the candidate header equals summary.csv's header, no row has an empty
value/source/git_commit, the git commit exists, no note still carries '[PENDING', and no (system, quantity) is already in
summary.csv. Without --yes: dry run. Checks after writing that the old bytes are unchanged."""
import csv, io, subprocess, sys
S = 'results/summary.csv'
cand, yes = sys.argv[1], '--yes' in sys.argv
old = open(S, 'rb').read()
txt = old.decode()
hdr = next(csv.reader(io.StringIO(txt.splitlines()[0])))
have = set()
for r in csv.reader(io.StringIO(txt)):
    if len(r) >= 2:
        have.add((r[0], r[1]))
rows = list(csv.reader(open(cand, newline='')))
if rows[0] != hdr:
    sys.exit(f'STOP: header differs\n{rows[0]}\n{hdr}')
body = rows[1:]
for r in body:
    if len(r) != len(hdr) or not r[2] or not r[5] or not r[7]:
        sys.exit(f'STOP: incomplete row {r[:3]}')
    if '[PENDING' in r[-1]:
        sys.exit(f'STOP: pending marker in {r[1]}')
    if (r[0], r[1]) in have:
        sys.exit(f'STOP: duplicate {r[0]} {r[1]}')
    if subprocess.run(['git', 'cat-file', '-e', r[7] + '^{commit}']).returncode:
        sys.exit(f'STOP: unknown commit {r[7]}')
print(f'{len(body)} rows OK for append' + ('' if yes else ' (dry run)'))
if yes:
    buf = io.StringIO(); w = csv.writer(buf, lineterminator='\r\n')
    for r in body:
        w.writerow(r)
    with open(S, 'ab') as f:
        if not old.endswith(b'\n'):
            f.write(b'\r\n')
        f.write(buf.getvalue().encode())
    assert open(S, 'rb').read().startswith(old), 'old bytes changed'
    print(f'APPENDED {len(body)} rows to {S}')
