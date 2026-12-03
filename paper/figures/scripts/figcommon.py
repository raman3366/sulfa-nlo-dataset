"""Shared helpers for the manuscript figures (S2 track "figures", 3 Dec 2026).

Style (J. Phys. Chem. Solids / Elsevier): single column 90 mm or double column 190 mm, Arial 7-8 pt (no text
below 7 pt anywhere: ticks, legends, k labels and annotations 7 pt, axis labels 7.5 pt, panel letters 8 pt), one fixed
colour per system in every figure (Okabe-Ito subset; KDP references in neutral black / grey with a second
encoding by line style), panel letters (a), (b), ..., axis labels with units, no titles inside panels.

Data rules (owner decision S2-3; defaults D-12..D-14):
  * every plotted curve is read from an archived source file whose md5 is checked against two records
    (the inventory value hard-coded in the figure script AND the MD5SUMS list archived next to the file);
  * every number printed on a figure (other than axis ticks and the 1064 / 532 nm condition labels) is a
    results/summary.csv row, read here with `row(L)` from the pinned first 1099 lines.
Stdlib + numpy + matplotlib only (runs on the controller Pi: python3, matplotlib 3.6.3, numpy 1.26.4).
"""
import csv
import hashlib
import io
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
ARCH = '/root/sulfa-nlo-archive'
FIGDIR = os.path.join(ROOT, 'paper', 'figures')
SUMMARY = os.path.join(ROOT, 'results', 'summary.csv')
SUMMARY_NLINES = 1099
SUMMARY_PIN = 'e9da6ff2addd8b5ff142fc9621ddac94'  # md5 of physical lines 1..1099 (3 Dec 2026)
HC_EV_NM = 1239.84198  # hc in eV nm, the convention that reproduced every row (A5 section 3.2)

# ---------------------------------------------------------------- md5
_MD5_LOG = []


def md5_file(path):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for blk in iter(lambda: f.read(1 << 20), b''):
            h.update(blk)
    return h.hexdigest()


def md5_bytes(b):
    return hashlib.md5(b).hexdigest()


def _list_md5(list_file, relname):
    """md5 recorded for relname in an archived MD5SUMS-style list ('md5  path'); relname matched on the path
    with any leading './' removed. Returns None if not listed."""
    want = relname.lstrip('./') if relname.startswith('./') else relname
    with open(list_file) as f:
        for line in f:
            parts = line.strip().split(None, 1)
            if len(parts) != 2:
                continue
            p = parts[1].lstrip('*')
            if p.startswith('./'):
                p = p[2:]
            if p == want:
                return parts[0]
    return None


def checked(path, expect, list_file=None, list_rel=None, role=''):
    """Verify md5(path) == expect (inventory value; a prefix of >= 8 hex digits allowed) and, when given, the
    entry for list_rel in list_file. Abort on any mismatch. Returns path. Every call is logged for the trace."""
    got = md5_file(path)
    if not got.startswith(expect):
        sys.exit(f'MD5 MISMATCH (inventory) {path}: got {got}, expected {expect}')
    listed = None
    if list_file is not None:
        listed = _list_md5(list_file, list_rel)
        if listed is None:
            sys.exit(f'NOT LISTED: {list_rel} in {list_file}')
        if listed != got:
            sys.exit(f'MD5 MISMATCH (archive list) {path}: got {got}, list {listed}')
    _MD5_LOG.append({'path': path, 'md5': got, 'inventory_md5': expect, 'list_file': list_file,
                     'list_md5': listed, 'role': role})
    return path


def md5_log():
    return list(_MD5_LOG)


# ---------------------------------------------------------------- summary.csv rows
_ROWS = None


def _load_rows():
    global _ROWS
    if _ROWS is not None:
        return _ROWS
    with open(SUMMARY, 'rb') as f:
        data = f.read()
    lines = data.splitlines(keepends=True)
    if len(lines) < SUMMARY_NLINES:
        sys.exit(f'summary.csv has {len(lines)} lines < {SUMMARY_NLINES}')
    pinned = b''.join(lines[:SUMMARY_NLINES])
    if md5_bytes(pinned) != SUMMARY_PIN:
        sys.exit(f'summary.csv lines 1..{SUMMARY_NLINES} md5 {md5_bytes(pinned)} != pin {SUMMARY_PIN}')
    rows = {}
    for i, ln in enumerate(lines[:SUMMARY_NLINES], 1):
        rec = list(csv.reader(io.StringIO(ln.decode('utf-8').rstrip('\r\n'))))
        if len(rec) != 1:
            sys.exit(f'L{i}: not one csv record')
        rows[i] = rec[0]
    _ROWS = rows
    return rows


def row(L, system=None, quantity=None):
    """Fields of physical line L of summary.csv; optionally assert its system and quantity."""
    r = _load_rows()[L]
    if system is not None and r[0] != system:
        sys.exit(f'L{L}: system {r[0]} != {system}')
    if quantity is not None and r[1] != quantity:
        sys.exit(f'L{L}: quantity {r[1]} != {quantity}')
    return r


def rowval(L, system=None, quantity=None, idx=None):
    """Value string of row L (or the idx-th '/'-separated part)."""
    v = row(L, system, quantity)[2]
    if idx is not None:
        v = v.split('/')[idx]
    return v


# ---------------------------------------------------------------- style
SYSTEMS = ['SA_NO3', 'SA_H2PO4', 'SA_ClO4', 'SA_Cl', 'SA_SO4', 'KDP_a_Fdd2', 'KDP_b_ice']
COLORS = {  # validated with the dataviz validator (all-pairs CVD >= 8 for the five salts); KDP neutral references
    'SA_NO3': '#D55E00',     # vermillion
    'SA_H2PO4': '#0072B2',   # blue
    'SA_ClO4': '#009E73',    # bluish green
    'SA_Cl': '#882255',      # wine
    'SA_SO4': '#E69F00',     # orange
    'KDP_a_Fdd2': '#000000',  # black, solid
    'KDP_b_ice': '#7F7F7F',   # grey, dashed
    'KDP_c_midH': '#7F7F7F',
}
LINESTYLE = {s: '-' for s in SYSTEMS}
LINESTYLE['KDP_b_ice'] = (0, (4, 1.6))
LABELS = {  # the manuscript's labels (paper/manuscript/tex/macros.tex)
    'SA_NO3': r'(SA)NO$_3$',
    'SA_H2PO4': r'(SA)H$_2$PO$_4$',
    'SA_ClO4': r'(SA)ClO$_4$',
    'SA_Cl': r'(SA)Cl',
    'SA_SO4': r'(SA)$_2$SO$_4$',
    'KDP_a_Fdd2': 'KDP-a',
    'KDP_b_ice': 'KDP-b',
    'KDP_c_midH': 'KDP-c',
}
SPACEGROUP = {  # text labels (SA_Cl in the CIF's Pbnb setting, never Pccn: inventory I-13)
    'SA_NO3': r'$\mathit{Cc}$', 'SA_H2PO4': r'$\mathit{Pc}$', 'SA_ClO4': r'$\mathit{P}2_1$',
    'SA_Cl': r'$\mathit{Pbnb}$', 'SA_SO4': r'$\mathit{Pbcn}$',
    'KDP_a_Fdd2': r'$\mathit{Fdd}2$', 'KDP_b_ice': r'$\mathit{P}2_12_12_1$',  # italic letters (ITA style)
}
MM = 1 / 25.4
W1, W2 = 90 * MM, 190 * MM


def setup_style():
    import glob
    import logging
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    logging.getLogger('matplotlib.font_manager').setLevel(logging.ERROR)
    # Arial (msttcorefonts on the Pi) registered directly, so no font cache is read or written
    for p in sorted(glob.glob('/usr/share/fonts/truetype/msttcorefonts/[Aa]rial*.ttf')):
        font_manager.fontManager.addfont(p)
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans'],
        'mathtext.fontset': 'custom',
        'mathtext.rm': 'Arial', 'mathtext.it': 'Arial:italic', 'mathtext.bf': 'Arial:bold',
        'mathtext.sf': 'Arial', 'mathtext.default': 'it',  # quantity symbols italic, as in the text (QA FIG-03)
        'font.size': 7, 'axes.labelsize': 7.5, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
        'legend.fontsize': 7, 'legend.title_fontsize': 7, 'legend.frameon': False, 'legend.handlelength': 2.2,
        'axes.linewidth': 0.6, 'lines.linewidth': 1.1,
        'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.minor.width': 0.4, 'ytick.minor.width': 0.4,
        'xtick.major.size': 2.8, 'ytick.major.size': 2.8, 'xtick.minor.size': 1.6, 'ytick.minor.size': 1.6,
        'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
        'axes.grid': False, 'savefig.dpi': 600, 'pdf.fonttype': 42, 'ps.fonttype': 42,
        'svg.fonttype': 'none', 'axes.unicode_minus': True,
    })
    return plt


FS_MIN = 7.0  # smallest font size allowed on any figure (VERIFY.md fix 6); asserted by check_fonts()


def check_fonts(fig, name):
    """Abort if any visible text artist of the figure (ticks, labels, legends, annotations) is below FS_MIN pt.
    Returns (min size, number of text artists checked)."""
    import matplotlib.text as mtext
    fig.canvas.draw()
    sizes = []
    for t in fig.findobj(mtext.Text):
        if not t.get_visible() or not t.get_text().strip():
            continue
        sizes.append((t.get_fontsize(), t.get_text()))
    small = [x for x in sizes if x[0] < FS_MIN - 1e-9]
    if small:
        sys.exit(f'{name}: text below {FS_MIN} pt: {small[:8]}')
    return min(x[0] for x in sizes), len(sizes)


def panel_letter(ax, letter, x=-0.02, y=1.03, **kw):
    """Panel letter '(a)' at the top-left outside corner of an axes (axes fraction)."""
    ax.text(x, y, f'({letter})', transform=ax.transAxes, ha='right', va='bottom', fontsize=8,
            fontweight='bold', **kw)


FONT_LOG = {}


def save(fig, stem):
    """figN_name.pdf (vector, TrueType fonts embedded) + figN_name.png (600 dpi). Returns the two paths.
    Checks first that no text is below FS_MIN pt (recorded in FONT_LOG for the check files)."""
    fmin, ntext = check_fonts(fig, stem)
    FONT_LOG[stem] = {'min_font_pt': fmin, 'n_text_artists': ntext}
    pdf = os.path.join(FIGDIR, stem + '.pdf')
    png = os.path.join(FIGDIR, stem + '.png')
    meta = {'Creator': None, 'Producer': None, 'CreationDate': None}  # no project names or paths (QA FIG-15)
    fig.savefig(pdf, metadata=meta)
    fig.savefig(png, dpi=600, metadata={'Software': None})
    return pdf, png


def ev_from_nm(lam):
    return HC_EV_NM / np.asarray(lam, dtype=float)


def interp_at_nm(e_ev, y, lam_nm):
    """Linear interpolation in omega at hbar omega = hc / lambda (the rows' convention)."""
    return np.interp(HC_EV_NM / lam_nm, e_ev, y)


def write_json(path, obj):
    with open(path, 'w') as f:
        json.dump(obj, f, indent=1, sort_keys=True)
        f.write('\n')
