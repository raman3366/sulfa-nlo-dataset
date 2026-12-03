#!/usr/bin/env python3
"""Verifier helper (S2 figures track, independent check, 3 Dec 2026).

Runs one of the builder's figure scripts unchanged (from a sandbox mirror of the repo, so nothing in paper/figures is
overwritten) with matplotlib's Figure.savefig wrapped: before the first save of each figure, every artist's data
(lines, filled polygons, bars/patches, texts, axis limits, colours, line styles) is dumped to JSON. The dump is then
compared with the verifier's own, independent recomputation from the primary files (verify_figs.py).

usage: python3 capture_run.py <script.py> <dump_dir>
"""
import json
import os
import runpy
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.figure as mfig  # noqa: E402
from matplotlib.colors import to_hex  # noqa: E402

script, dump_dir = sys.argv[1], sys.argv[2]
os.makedirs(dump_dir, exist_ok=True)
_orig = mfig.Figure.savefig
_seen = set()


def _c(c):
    try:
        return to_hex(c, keep_alpha=False)
    except Exception:
        return str(c)


def _dump(fig, stem):
    out = {'stem': stem, 'size_in': list(fig.get_size_inches()), 'axes': [], 'fig_texts': []}
    for t in fig.texts:
        out['fig_texts'].append({'s': t.get_text(), 'fs': t.get_fontsize()})
    for ax in fig.axes:
        a = {'xlim': list(ax.get_xlim()), 'ylim': list(ax.get_ylim()), 'xlabel': ax.get_xlabel(),
             'ylabel': ax.get_ylabel(), 'title': ax.get_title(), 'lines': [], 'polys': [], 'patches': [],
             'texts': [], 'xticklabels': [t.get_text() for t in ax.get_xticklabels()],
             'yticklabels': [t.get_text() for t in ax.get_yticklabels()],
             'legend': None, 'bbox': list(ax.get_position().bounds)}
        for ln in ax.get_lines():
            x, y = ln.get_xdata(), ln.get_ydata()
            try:
                x = [float(v) for v in x]
                y = [float(v) for v in y]
            except Exception:
                x, y = [], []
            a['lines'].append({'x': x, 'y': y, 'color': _c(ln.get_color()), 'ls': str(ln.get_linestyle()),
                               'dashes': str(getattr(ln, '_dash_pattern', None)), 'lw': ln.get_linewidth(),
                               'label': ln.get_label(), 'marker': str(ln.get_marker()),
                               'mfc': _c(ln.get_markerfacecolor()), 'mec': _c(ln.get_markeredgecolor())})
        for col in ax.collections:
            polys = []
            try:
                for p in col.get_paths():
                    polys.append(p.vertices.tolist())
            except Exception:
                pass
            fc = col.get_facecolor()
            ec = col.get_edgecolor()
            offs = []
            try:
                offs = col.get_offsets().tolist()
            except Exception:
                pass
            a['polys'].append({'type': type(col).__name__, 'paths': polys,
                               'fc': [_c(c) for c in fc] if len(fc) else [],
                               'ec': [_c(c) for c in ec] if len(ec) else [],
                               'offsets': offs, 'label': col.get_label()})
        for p in ax.patches:
            d = {'type': type(p).__name__, 'fc': _c(p.get_facecolor()), 'ec': _c(p.get_edgecolor()),
                 'hatch': p.get_hatch(), 'label': p.get_label()}
            if hasattr(p, 'get_x') and hasattr(p, 'get_height'):
                try:
                    d.update({'x': p.get_x(), 'y': p.get_y(), 'w': p.get_width(), 'h': p.get_height()})
                except Exception:
                    pass
            if hasattr(p, 'center'):
                try:
                    d['center'] = [float(v) for v in p.center]
                    d['radius'] = float(getattr(p, 'radius', 0.0))
                except Exception:
                    pass
            a['patches'].append(d)
        for t in ax.texts:
            a['texts'].append({'s': t.get_text(), 'xy': [float(v) for v in t.get_position()],
                               'fs': t.get_fontsize()})
        leg = ax.get_legend()
        if leg is not None:
            a['legend'] = [t.get_text() for t in leg.get_texts()]
        out['axes'].append(a)
    with open(os.path.join(dump_dir, stem + '.json'), 'w') as f:
        json.dump(out, f, default=lambda o: o.item() if hasattr(o, 'item') else str(o))


def savefig(self, fname, *args, **kw):
    stem = os.path.splitext(os.path.basename(str(fname)))[0]
    if stem not in _seen:
        _seen.add(stem)
        _dump(self, stem)
    return _orig(self, fname, *args, **kw)


mfig.Figure.savefig = savefig
sys.argv = [script]
sys.path.insert(0, os.path.dirname(os.path.abspath(script)))
runpy.run_path(script, run_name='__main__')
