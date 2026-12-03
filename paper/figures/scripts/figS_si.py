#!/usr/bin/env python3
"""SI figures from the same optic files as Fig. 4 (md5 checked, optic_sources.py).

Fig. S1: signed Re d_il(lambda) of the components of Fig. 4 (calculation frames: monoclinic x || a, y || b,
         z = x cross y; KDP-a d36 in the tetragonal frame via R of system_info.json; KDP-b d36 = d312).
         The sign of each component refers to that frame (and, for the polar salts, to the structure of record).
         Check: Re d at 1064 nm reproduces L638, L644, L650, L658, L668.
Fig. S2: (SA)ClO4 band trend (D-8): (a) |d22|(lambda) for nband_sum 1012, 1518 and 2024 (A8 runs, NC HSE06 scissor;
         2024 = of record); (b) the three max|d| rows at 1064 nm (L674, L331, L323) against nband_sum (row values
         plotted as they are; the curves reproduce them).
         The nband_sum 1012 files are optic_hse_nbs1012 (NC); optic_hseUS_nbs1012 (US-Delta scissor) is
         superseded and not read.

Run on the Pi from the repository root:  python3 paper/figures/scripts/figS_si.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figcommon as fc  # noqa: E402
import optic_sources as osrc  # noqa: E402
from fig4_shg import kdpa_d36_t  # noqa: E402

LAM_MIN, LAM_MAX = 600.0, 2000.0
A8 = f'{fc.ARCH}/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs'
NBS = {1012: ('optic_hse_nbs1012', 'MD5SUMS.w1', 674), 1518: ('optic_hse_nbs1518', 'MD5SUMS.w2', 331),
       2024: ('optic_hse_nbs2024', 'MD5SUMS.w1', 323)}
PANELS = [  # (system, [(ijk, Voigt, row L of the Re rows, index)])
    ('SA_NO3', [('111', '11', 638, 0), ('333', '33', 638, 8), ('122', '12', 638, 1)]),
    ('SA_H2PO4', [('111', '11', 644, 0), ('113', '15', 644, 3), ('311', '31', 644, 6)]),
    ('SA_ClO4', [('222', '22', 650, 3), ('211', '21', 650, 2), ('112', '16', 650, 1)]),
]
LS = ['-', (0, (4, 1.5)), (0, (1, 1.2))]


def clo4_run_d(nbs, ijk):
    sub, lst, _ = NBS[nbs]
    root = osrc.CLO4_ROOT[ijk]
    comp = '_'.join('%04d' % int(c) for c in ijk)
    out = []
    for kind in ('ChiTotRe', 'ChiTotIm'):
        fn = f'{sub}_{root}_{comp}-{kind}.out'
        rel = f'{sub}/{fn}'
        expect = fc._list_md5(os.path.join(A8, lst), rel)
        if expect is None:
            sys.exit(f'{rel} not in {lst}')
        out.append(osrc._chitot(fc.checked(os.path.join(A8, sub, fn), expect, os.path.join(A8, lst), rel,
                                           role=f'SA_ClO4 nbs{nbs} {kind} {ijk}')))
    assert np.array_equal(out[0][0], out[1][0])
    return out[0][0], 0.25 * (out[0][1] + 1j * out[1][1])


def win(e):
    return (e >= fc.HC_EV_NM / LAM_MAX - 0.02) & (e <= fc.HC_EV_NM / LAM_MIN + 0.02)


def fig_s1(plt, checks):
    e_a, d36a, _, _, _ = kdpa_d36_t()
    e_b, d36b = osrc.shg_d('KDP_b_ice', '312')
    for e, dd, L, idx, s in ((e_a, d36a, 658, 7, 'KDP_a_Fdd2'), (e_b, d36b, 668, 2, 'KDP_b_ice')):
        v = fc.interp_at_nm(e, dd.real, 1064.0)
        r = fc.rowval(L, s, idx=idx)
        checks.append({'figure': 'S1', 'system': s, 'component': 'Re d36', 'value_1064': round(float(v), 7),
                       'row': f'L{L}[{idx}] {r}', 'match_4dp': f'{v:.4f}' == r})
    fig = plt.figure(figsize=(fc.W2, 66 * fc.MM))
    gs = fig.add_gridspec(1, 3, left=0.064, right=0.985, bottom=0.165, top=0.925, wspace=0.10)
    for k, (s, comps) in enumerate(PANELS):
        ax = fig.add_subplot(gs[0, k])
        col = fc.COLORS[s]
        for (ijk, voigt, L, idx), ls in zip(comps, LS):
            e, dd = osrc.shg_d(s, ijk)
            sel = win(e)
            ax.plot(fc.HC_EV_NM / e[sel], dd.real[sel], color=col, ls=ls, lw=1.1,
                    label=r'Re $d_{%s}$' % voigt)
            v = fc.interp_at_nm(e, dd.real, 1064.0)
            r = fc.rowval(L, s, idx=idx)
            checks.append({'figure': 'S1', 'system': s, 'component': f'Re d{voigt} ({ijk})',
                           'value_1064': round(float(v), 7), 'row': f'L{L}[{idx}] {r}',
                           'match_4dp': f'{v:.4f}' == r})
        sa, sb = win(e_a), win(e_b)
        h1, = ax.plot(fc.HC_EV_NM / e_a[sa], d36a.real[sa], color=fc.COLORS['KDP_a_Fdd2'], lw=0.8,
                      ls=fc.LINESTYLE['KDP_a_Fdd2'], label=r'KDP-a Re $d_{36}$')
        h2, = ax.plot(fc.HC_EV_NM / e_b[sb], d36b.real[sb], color=fc.COLORS['KDP_b_ice'], lw=0.8,
                      ls=fc.LINESTYLE['KDP_b_ice'], label=r'KDP-b Re $d_{36}$')
        ax.axhline(0, color='0.6', lw=0.5, zorder=0)
        ax.axvline(1064, color='0.6', lw=0.5, ls=':', zorder=0)
        ax.set_xlim(LAM_MIN, LAM_MAX)
        ax.set_ylim(-1.5, 1.95)
        ax.set_yticks([-1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5])
        ax.set_xticks([800, 1200, 1600, 2000])
        ax.minorticks_on()
        ax.set_xlabel('Fundamental wavelength (nm)')
        if k == 0:
            ax.set_ylabel(r'Re $d_{il}$ (pm/V)')  # the text's unit style (R4 T10)
        else:
            ax.set_yticklabels([])
        ax.text(0.03, 0.96, fc.LABELS[s], transform=ax.transAxes, ha='left', va='top', fontsize=7)
        if s == 'SA_ClO4':  # D-8 caveat on the panel itself, as in Fig. 4 (rows L322, L323)
            ax.text(0.03, 0.865, 'not band-converged', transform=ax.transAxes, ha='left', va='top',
                    fontsize=7, style='italic', color='0.25',
                    bbox=dict(boxstyle='square,pad=0.15', facecolor='white', edgecolor='none'), zorder=3)
        hs, ls_ = ax.get_legend_handles_labels()
        leg1 = ax.legend(hs[:3], ls_[:3], loc='upper right', handlelength=2.4, labelspacing=0.25)
        if k == 0:
            ax.add_artist(leg1)
            ax.legend([h1, h2], [h1.get_label(), h2.get_label()], loc='lower right', handlelength=2.4,
                      labelspacing=0.25, bbox_to_anchor=(1.0, -0.03))  # clears the (SA)NO3 Re d11 curve (QA FIG-07)
        fc.panel_letter(ax, 'abc'[k])
    return fc.save(fig, 'figS1_signed_re_d')


def fig_s2(plt, checks):
    fig = plt.figure(figsize=(140 * fc.MM, 64 * fc.MM))  # Elsevier 1.5-column width
    gs = fig.add_gridspec(1, 2, left=0.088, right=0.98, bottom=0.165, top=0.925, wspace=0.34,
                          width_ratios=[1.6, 1.0])
    ax = fig.add_subplot(gs[0, 0])
    col = fc.COLORS['SA_ClO4']
    styles = {1012: ((0, (1, 1.2)), 0.9), 1518: ((0, (4, 1.5)), 0.9), 2024: ('-', 1.1)}
    # legend names the runs by their fraction of the production band count, in words, as the caption does (no
    # nband_sum number printed: VERIFY.md fix 7; 'band count' wording: R4 SH3)
    names = {1012: 'half band count', 1518: 'three-quarter band count', 2024: 'full band count (production)'}
    row_pts = []
    for nbs in (1012, 1518, 2024):
        if nbs == 1518:
            e, dd = osrc.clo4_nbs1518_d('222')
        else:
            e, dd = clo4_run_d(nbs, '222')
        if nbs == 2024:  # the run of record: same files as Fig. 4 (A5 inventory)
            e2, dd2 = osrc.shg_d('SA_ClO4', '222')
            assert np.array_equal(e, e2) and np.array_equal(dd, dd2)
        # max|d| at 1064 nm over all eight components (the rows' definition) and its component
        vals = {}
        for ijk in osrc.CLO4_ROOT:
            ee, d_ = (osrc.clo4_nbs1518_d(ijk) if nbs == 1518 else clo4_run_d(nbs, ijk))
            vals[ijk] = fc.interp_at_nm(ee, np.abs(d_), 1064.0)
        kmax = max(vals, key=vals.get)
        L = NBS[nbs][2]
        r = fc.row(L, 'SA_ClO4')[2]
        checks.append({'figure': 'S2', 'nband_sum': nbs, 'max_abs_d_1064_component': kmax,
                       'max_abs_d_1064': round(float(vals[kmax]), 7), 'row': f'L{L} {r}',
                       'match_4dp': f'{vals[kmax]:.4f}' == r and kmax == '222'})
        row_pts.append((nbs, float(r), L))
        sel = win(e)
        ls, lw = styles[nbs]
        ax.plot(fc.HC_EV_NM / e[sel], np.abs(dd[sel]), color=col, ls=ls, lw=lw, label=names[nbs])
    ax.axvline(1064, color='0.6', lw=0.5, ls=':', zorder=0)
    ax.set_xlim(LAM_MIN, LAM_MAX)
    ax.set_ylim(0, 0.32)
    ax.set_xticks([800, 1200, 1600, 2000])
    ax.minorticks_on()
    ax.set_xlabel('Fundamental wavelength (nm)')
    ax.set_ylabel(r'$|d_{22}|$ (pm/V)')
    ax.text(0.03, 0.96, fc.LABELS['SA_ClO4'], transform=ax.transAxes, ha='left', va='top', fontsize=7)
    ax.legend(loc='lower right', handlelength=2.4, labelspacing=0.25)
    fc.panel_letter(ax, 'a')
    ax = fig.add_subplot(gs[0, 1])
    xs = [p[0] for p in row_pts]
    ys = [p[1] for p in row_pts]
    ax.plot(xs, ys, color=col, lw=0.8, ls=(0, (3, 2)), zorder=1)
    ax.plot(xs, ys, 'o', ms=4.4, mfc=col, mec=col, zorder=2)
    ax.set_xlim(850, 2180)
    ax.set_xticks([1000, 1500, 2000])  # plain axis ticks; the points sit at the runs' nband_sum
    ax.set_ylim(0.16, 0.24)
    ax.set_yticks([0.16, 0.18, 0.20, 0.22, 0.24])
    ax.minorticks_on()
    ax.tick_params(axis='x', which='minor', bottom=False, top=False)
    ax.set_xlabel(r'Bands in the sum, $N_{\mathrm{sum}}$')  # SI notation (R4 SH3)
    ax.set_ylabel(r'max $|d|$ at 1064 nm (pm/V)')
    fc.panel_letter(ax, 'b')
    return fc.save(fig, 'figS2_clo4_band_trend')


def main():
    plt = fc.setup_style()
    checks = []
    out = list(fig_s1(plt, checks)) + list(fig_s2(plt, checks))
    bad = [c for c in checks if not c['match_4dp']]
    if bad:
        sys.exit(f'ROW CHECK FAILED: {bad}')
    rel = (fc.row(323, 'SA_ClO4')[2], fc.row(674, 'SA_ClO4')[2], fc.row(322, 'SA_ClO4')[2])
    rel_chk = 100 * (float(rel[0]) - float(rel[1])) / float(rel[0])
    fc.write_json(os.path.join(fc.FIGDIR, 'scripts', 'out', 'figS_check.json'),
                  {'row_checks': checks, 'md5_log': fc.md5_log(), 'window_nm': [LAM_MIN, LAM_MAX],
                   'L322_band_uncertainty_pct': rel[2],
                   'L322_from_L323_L674_rounded_rows': round(rel_chk, 3), 'fonts': fc.FONT_LOG,
                   'outputs': {os.path.basename(p): fc.md5_file(p) for p in out}})
    print('ok', out, len(checks), 'row checks passed; L322 check', round(rel_chk, 2), rel[2])


if __name__ == '__main__':
    main()
