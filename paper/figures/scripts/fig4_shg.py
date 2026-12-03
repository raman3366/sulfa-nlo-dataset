#!/usr/bin/env python3
"""Fig. 4: |d_il|(lambda) of the largest SHG components (complex modulus, D-14), IPA (R+AR)/2, NC HSE06 scissor.

Sources: the ChiTotRe/ChiTotIm files of record (optic_sources.py, md5 checked twice); d = 0.25 x column 3 (I-1);
|d| = |Re + i Im| (I-3). Frames: monoclinic salts x || a, y || b, z = x cross y (calculation frame); KDP-a d36 in
the tetragonal KDP frame = R (rotation_to_reference_frame of systems/KDP_a_Fdd2/system_info.json) applied to the
full Fdd2 tensor (I-4); KDP-b d36 = d312 of its calculation frame (= tetragonal frame).
(SA)ClO4 is not band-converged (L322, D-8): its d22 is drawn for nband_sum 2024 (of record, L323) and for the
band-trend run nband_sum 1518 (L331).
Window: fundamental 600-2000 nm (2 hbar omega <= 4.13 eV, below every HSE06 gap, rows L531-L540).
Check: |d| at 1064 nm reproduces the abs_d rows (written to fig4_check.json).

Run on the Pi from the repository root:  python3 paper/figures/scripts/fig4_shg.py
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figcommon as fc  # noqa: E402
import optic_sources as osrc  # noqa: E402

LAM_MIN, LAM_MAX = 600.0, 2000.0
# (system, ijk, Voigt label, row L, index in the row's '/' list, line style)
PANELS = [
    ('SA_NO3', [('111', '11', 639, 0, '-'), ('333', '33', 639, 8, (0, (4, 1.5))), ('122', '12', 639, 1, (0, (1, 1.2)))]),
    ('SA_H2PO4', [('111', '11', 645, 0, '-'), ('113', '15', 645, 3, (0, (4, 1.5))), ('311', '31', 645, 6, (0, (1, 1.2)))]),
    ('SA_ClO4', [('222', '22', 651, 3, '-'), ('211', '21', 651, 2, (0, (4, 1.5))), ('112', '16', 651, 1, (0, (1, 1.2)))]),
]
KDPA_SYSINFO = 'systems/KDP_a_Fdd2/system_info.json'


def kdpa_d36_t():
    """KDP-a d36 and d14 in the tetragonal frame from the five mm2 components of the Fdd2 calculation frame."""
    comps = {}
    for c in ('113', '223', '311', '322', '333'):
        e, comps[c] = osrc.shg_d('KDP_a_Fdd2', c)
    path = os.path.join(fc.ROOT, KDPA_SYSINFO)
    with open(path) as f:
        R = np.array(json.load(f)['frame']['rotation_to_reference_frame']['R'])
    sysinfo_md5 = fc.md5_file(path)
    n = len(e)
    d = np.zeros((n, 3, 3, 3), dtype=complex)
    for c, v in comps.items():
        i, j, k = (int(x) - 1 for x in c)
        d[:, i, j, k] = v
        d[:, i, k, j] = v
    dt = np.einsum('li,mj,nk,wijk->wlmn', R, R, R, d)
    d36 = dt[:, 2, 0, 1]
    d14 = dt[:, 0, 1, 2]
    # A5 section 3.1 shortcut as a cross-check: d36_t = (d311 - d322)/2
    assert np.allclose(d36, 0.5 * (comps['311'] - comps['322']), atol=1e-12, rtol=0)
    return e, d36, d14, sysinfo_md5, R.tolist()


def main():
    plt = fc.setup_style()
    checks = []
    e_a, d36a, d14a, sysinfo_md5, R = kdpa_d36_t()
    e_b, d36b = osrc.shg_d('KDP_b_ice', '312')
    for e, dd, L, idx, s in ((e_a, d36a, 659, 7, 'KDP_a_Fdd2'), (e_b, d36b, 669, 2, 'KDP_b_ice')):
        v = fc.interp_at_nm(e, np.abs(dd), 1064.0)
        r = fc.rowval(L, s, idx=idx)
        checks.append({'system': s, 'component': 'd36', 'abs_d_1064_from_curve': round(float(v), 7),
                       'row': f'L{L}[{idx}] {r}', 'match_4dp': f'{v:.4f}' == r})
    v14 = fc.interp_at_nm(e_a, np.abs(d14a), 1064.0)
    checks.append({'system': 'KDP_a_Fdd2', 'component': 'd14', 'abs_d_1064_from_curve': round(float(v14), 7),
                   'row': f'L659[0] {fc.rowval(659, "KDP_a_Fdd2", idx=0)}',
                   'match_4dp': f'{v14:.4f}' == fc.rowval(659, 'KDP_a_Fdd2', idx=0)})

    fig = plt.figure(figsize=(fc.W2, 66 * fc.MM))
    gs = fig.add_gridspec(1, 3, left=0.060, right=0.985, bottom=0.165, top=0.925, wspace=0.10)
    axes = [fig.add_subplot(gs[0, k]) for k in range(3)]
    for k, (s, comps) in enumerate(PANELS):
        ax = axes[k]
        col = fc.COLORS[s]
        for ijk, voigt, L, idx, ls in comps:
            e, dd = osrc.shg_d(s, ijk)
            sel = (e >= fc.HC_EV_NM / LAM_MAX - 0.02) & (e <= fc.HC_EV_NM / LAM_MIN + 0.02)
            ax.plot(fc.HC_EV_NM / e[sel], np.abs(dd[sel]), color=col, ls=ls, lw=1.1,
                    label=r'$|d_{%s}|$' % voigt)
            v = fc.interp_at_nm(e, np.abs(dd), 1064.0)
            r = fc.rowval(L, s, idx=idx)
            checks.append({'system': s, 'component': 'd' + voigt + ' (' + ijk + ')',
                           'abs_d_1064_from_curve': round(float(v), 7), 'row': f'L{L}[{idx}] {r}',
                           'match_4dp': f'{v:.4f}' == r})
        if s == 'SA_ClO4':
            e, dd = osrc.clo4_nbs1518_d('222')
            sel = (e >= fc.HC_EV_NM / LAM_MAX - 0.02) & (e <= fc.HC_EV_NM / LAM_MIN + 0.02)
            ax.plot(fc.HC_EV_NM / e[sel], np.abs(dd[sel]), color=col, ls=(0, (5, 1.2, 1, 1.2)), lw=0.7,
                    alpha=0.9, label=r'$|d_{22}|$, three-quarter band count')  # caption wording (R4 SH3)
            v = fc.interp_at_nm(e, np.abs(dd), 1064.0)
            r = fc.rowval(331, 'SA_ClO4')
            checks.append({'system': 'SA_ClO4', 'component': 'd22 nband_sum 1518',
                           'abs_d_1064_from_curve': round(float(v), 7), 'row': f'L331 {r}',
                           'match_4dp': f'{v:.4f}' == r})
        # KDP references (thin)
        sa = (e_a >= fc.HC_EV_NM / LAM_MAX - 0.02) & (e_a <= fc.HC_EV_NM / LAM_MIN + 0.02)
        sb = (e_b >= fc.HC_EV_NM / LAM_MAX - 0.02) & (e_b <= fc.HC_EV_NM / LAM_MIN + 0.02)
        h1, = ax.plot(fc.HC_EV_NM / e_a[sa], np.abs(d36a[sa]), color=fc.COLORS['KDP_a_Fdd2'], lw=0.8,
                      ls=fc.LINESTYLE['KDP_a_Fdd2'], label=r'KDP-a $|d_{36}|$')
        h2, = ax.plot(fc.HC_EV_NM / e_b[sb], np.abs(d36b[sb]), color=fc.COLORS['KDP_b_ice'], lw=0.8,
                      ls=fc.LINESTYLE['KDP_b_ice'], label=r'KDP-b $|d_{36}|$')
        ax.axvline(1064, color='0.6', lw=0.5, ls=':', zorder=0)
        ax.set_xlim(LAM_MIN, LAM_MAX)
        ax.set_ylim(0, 1.5)
        ax.set_xticks([800, 1200, 1600, 2000])
        ax.minorticks_on()
        ax.set_xlabel('Fundamental wavelength (nm)')
        if k == 0:
            ax.set_ylabel(r'$|d_{il}|$ (pm/V)')  # the text's unit style (R4 T10)
        else:
            ax.set_yticklabels([])
        ax.text(0.03, 0.96, fc.LABELS[s], transform=ax.transAxes, ha='left', va='top', fontsize=7)
        if s == 'SA_ClO4':  # D-8 caveat on the panel itself (rows L322, L323)
            ax.text(0.03, 0.865, 'not band-converged', transform=ax.transAxes, ha='left', va='top',
                    fontsize=7, style='italic', color='0.25',
                    bbox=dict(boxstyle='square,pad=0.15', facecolor='white', edgecolor='none'), zorder=3)
        handles, labels = ax.get_legend_handles_labels()
        nsalt = len(handles) - 2
        # (c): legend below the salt label and the caveat note, so that nothing overlaps
        # (c): a white legend background, so that the 1064-nm line does not cross the key (QA FIG-06)
        ax.legend(handles[:nsalt], labels[:nsalt], loc='upper right', handlelength=2.4, labelspacing=0.25,
                  bbox_to_anchor=(1.0, 0.78) if s == 'SA_ClO4' else (1.0, 1.0),
                  **(dict(frameon=True, facecolor='white', edgecolor='none', framealpha=1.0)
                     if s == 'SA_ClO4' else {}))
        if k == 0:
            leg2 = ax.legend([h1, h2], [h1.get_label(), h2.get_label()], loc='lower right',
                             handlelength=2.4, labelspacing=0.25)
            ax.add_artist(ax.legend(handles[:nsalt], labels[:nsalt], loc='upper right', handlelength=2.4,
                                    labelspacing=0.25))
            ax.add_artist(leg2)
        fc.panel_letter(ax, 'abc'[k])
    bad = [c for c in checks if not c['match_4dp']]
    if bad:
        sys.exit(f'ROW CHECK FAILED: {bad}')
    pdf, png = fc.save(fig, 'fig4_shg_dispersion')
    fc.write_json(os.path.join(fc.FIGDIR, 'scripts', 'out', 'fig4_check.json'),
                  {'row_checks': checks, 'md5_log': fc.md5_log(), 'window_nm': [LAM_MIN, LAM_MAX],
                   'kdpa_rotation_R': R, 'kdpa_system_info_md5': sysinfo_md5, 'fonts': fc.FONT_LOG,
                   'outputs': {os.path.basename(pdf): fc.md5_file(pdf), os.path.basename(png): fc.md5_file(png)}})
    print('ok', pdf, png, len(checks), 'row checks passed')


if __name__ == '__main__':
    main()
