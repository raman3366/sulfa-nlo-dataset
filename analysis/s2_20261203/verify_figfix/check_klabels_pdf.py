"""Independent check of the round-2 k-label layout of Fig. 2 and Fig. S1 (verifier of track figfix, 3 Dec 2026).
Reads only the output files (vector PDF + 600 dpi PNG) and systems/<ID>/system_info.json; imports no figure script.

Per band panel:
  * leaders = gray 0.55 strokes whose top lies on the axis bottom; each must be vertical (all path points at one x)
    and sit on a high-symmetry gridline (gray 0.6, inside the axes) or on the axis edge (path ends);
  * number of leaders = number of labelled path positions from band_path['path'] of system_info.json
    (a 'A,B' break is one position);
  * PNG: along each leader (from 0.5 pt below the axis spine to its end) no dark (text) pixel within +-1 px of the
    leader column; the nearest dark pixel to the leader end lies within 1.5 pt below it (the leader reaches a label);
  * pdftotext -bbox word boxes in the label zone: no two boxes overlap (vertical overlap > 1 pt and horizontal
    overlap > 0.05 pt).
Usage: python3 check_klabels_pdf.py FIG.pdf FIG.png ID1 ID2 ...   (IDs in panel order)
"""
import json
import os
import re
import subprocess
import sys
import zlib

import numpy as np
from PIL import Image

REPO = '/root/workspace/R012_sulfa-nlo'


def content(pdf):
    data = open(pdf, 'rb').read()
    out = []
    for m in re.finditer(rb'stream\r?\n(.*?)\r?\nendstream', data, re.S):
        try:
            out.append(zlib.decompress(m.group(1)).decode('latin1'))
        except zlib.error:
            pass
    return max(out, key=len)


def strokes(txt):
    res, gray, pts = [], None, []
    for line in txt.splitlines():
        t = line.split()
        if not t:
            continue
        m = re.search(r'(?:^|\s)([0-9.]+) G(?:\s|$)', line)
        if m:
            gray = float(m.group(1))
        if len(t) == 3 and t[2] == 'm':
            pts = [(float(t[0]), float(t[1]))]
        elif len(t) == 3 and t[2] == 'l':
            pts.append((float(t[0]), float(t[1])))
        elif len(t) == 7 and t[6] == 'c':
            pts += [(float(t[0]), float(t[1])), (float(t[2]), float(t[3])), (float(t[4]), float(t[5]))]
        elif t[0] == 'S' and pts:
            res.append((gray, pts))
            pts = []
    return res


def n_positions(sid):
    d = json.load(open(os.path.join(REPO, 'systems', sid, 'system_info.json')))
    path = d['qe']['electronic']['band_path']['path']
    n = 0
    for seg in path.split(','):
        labs = re.findall(r'[A-Z][0-9]?', seg)
        n += len(labs)
    return n - (path.count(','))  # each break joins two labels into one position


def main(pdf, png, sids):
    info = subprocess.run(['pdfinfo', pdf], capture_output=True, text=True).stdout
    W, H = map(float, re.search(r'Page size:\s+([\d.]+) x ([\d.]+)', info).groups())
    st = strokes(content(pdf))
    grid = sorted({round(p[0][0], 4) for g, p in st if g == 0.6 and len(p) == 2 and abs(p[0][0] - p[1][0]) < 1e-6})
    lead = []
    for g, p in st:
        if g != 0.55:
            continue
        xs = {round(q[0], 4) for q in p}
        ys = [q[1] for q in p]
        lead.append({'x': p[0][0], 'vertical': len(xs) == 1, 'top': max(ys), 'bot': min(ys)})
    # band-panel rows: leaders sharing a top y; panels: split by x gaps > 40 pt
    rows = {}
    for L in lead:
        rows.setdefault(round(L['top'], 3), []).append(L)
    panels = []
    for top in sorted(rows, reverse=True):
        Ls = sorted(rows[top], key=lambda L: L['x'])
        cur = [Ls[0]]
        for L in Ls[1:]:
            if L['x'] - cur[-1]['x'] > 40:
                panels.append((top, cur))
                cur = [L]
            else:
                cur.append(L)
        panels.append((top, cur))
    if len(panels) != len(sids):
        sys.exit(f'found {len(panels)} band panels, expected {len(sids)}')
    img = np.asarray(Image.open(png).convert('L')).astype(int)
    s = img.shape[1] / W  # px per pt
    out = subprocess.run(['pdftotext', '-bbox', pdf, '-'], capture_output=True, text=True).stdout
    words = [dict(zip(('x0', 'y0', 'x1', 'y1'), map(float, m.groups()[:4])), s=m.group(5)) for m in
             re.finditer(r'<word xMin="([\d.]+)" yMin="([\d.]+)" xMax="([\d.]+)" yMax="([\d.]+)">(.*?)</word>', out)]
    fails, rep = [], []
    for (top, Ls), sid in zip(panels, sids):
        x0, x1 = Ls[0]['x'], Ls[-1]['x']
        npos = n_positions(sid)
        r = {'system': sid, 'leaders': len(Ls), 'positions_in_path': npos,
             'label_lines': len({round(L['bot'], 2) for L in Ls})}
        if len(Ls) != npos:
            fails.append(f'{sid}: {len(Ls)} leaders for {npos} path positions')
        gin = [g for g in grid if x0 - 0.01 <= g <= x1 + 0.01]
        for L in Ls:
            if not L['vertical']:
                fails.append(f"{sid}: leader at x={L['x']:.3f} not vertical")
            on_grid = any(abs(L['x'] - g) < 0.01 for g in gin) or L is Ls[0] or L is Ls[-1]
            if not on_grid:
                fails.append(f"{sid}: leader at x={L['x']:.3f} not on a gridline")
            # raster checks
            cx = int(round(L['x'] * s))
            ya = int(round((H - L['top'] + 0.5) * s))   # 0.5 pt below the spine
            yb = int(round((H - L['bot']) * s))
            col = img[ya:yb - 1, cx - 1:cx + 2]
            if col.size and col.min() < 80:
                fails.append(f"{sid}: leader at x={L['x']:.3f} crosses dark pixels (text) above its end")
            win = img[yb:yb + int(1.5 * s) + 1, cx - int(4 * s):cx + int(4 * s) + 1]
            if not (win < 80).any():
                fails.append(f"{sid}: leader at x={L['x']:.3f} ends > 1.5 pt above any text")
        zone = [w for w in words if (H - w['y1']) < top and (H - w['y0']) > top - 50 and x0 - 8 <= w['x0'] <= x1 + 8
                and not w['s'].startswith(('PDOS', '(arb', 'units'))]
        r['words'] = len(zone)
        for i in range(len(zone)):
            for j in range(i + 1, len(zone)):
                a, b = zone[i], zone[j]
                vo = min(a['y1'], b['y1']) - max(a['y0'], b['y0'])
                ho = min(a['x1'], b['x1']) - max(a['x0'], b['x0'])
                if vo > 1.0 and ho > 0.05:
                    fails.append(f"{sid}: word boxes overlap '{a['s']}' / '{b['s']}'")
        rep.append(r)
    for r in rep:
        print(r)
    print('PASS' if not fails else f'FAIL ({len(fails)})')
    for f in fails:
        print('  ', f)
    return 1 if fails else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1], sys.argv[2], sys.argv[3:]))
