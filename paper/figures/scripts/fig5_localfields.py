#!/usr/bin/env python3
"""Fig. 5: local fields. Every plotted value is a results/summary.csv row (no spectra; LF results are static only,
inventory I-16).

(a) Local-field % change of Delta n and of the mean eps_inf (trace/3), static ABINIT DFPT vs IPA at the same
    scissor: NC HSE06 scissor (filled; L796-L803, L812-L819; the D-5 headline) and no scissor (open; L804-L811,
    L820-L827). KDP-c is SI-only and not shown.
(b) Static LDA nonlinear-DFPT pilot: per-component R_LF = d_DFPT / d_IPA of (SA)NO3 (L620; calculation frame
    x || a, y || b, z = x cross y) beside KDP-a (L521, Fdd2 calculation frame; L519, tetragonal frame).
(c) Powder local-field factor R_LF,|| (\\RLFp of the text: factor on the rms longitudinal coefficient of Eq. (2);
    rows named ..._KP_powder) of (SA)NO3 (L618) and KDP-a (L520); T = their ratio (L619), printed from the row.

Run on the Pi from the repository root:  python3 paper/figures/scripts/fig5_localfields.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figcommon as fc  # noqa: E402

ORDER = ['SA_NO3', 'SA_H2PO4', 'SA_ClO4', 'SA_Cl', 'SA_SO4', 'KDP_a_Fdd2', 'KDP_b_ice']
ROWS_A = {  # system: (dn_hse, dn_sciss0, eps_hse, eps_sciss0)
    'KDP_a_Fdd2': (796, 804, 812, 820), 'KDP_b_ice': (797, 805, 813, 821),
    'SA_NO3': (799, 807, 815, 823), 'SA_H2PO4': (800, 808, 816, 824), 'SA_ClO4': (801, 809, 817, 825),
    'SA_Cl': (802, 810, 818, 826), 'SA_SO4': (803, 811, 819, 827),
}
FIG_H_MM = 74
QUANT_A = ('Delta_n_static_DFPT_hse_LF_change', 'Delta_n_static_DFPT_sciss0_LF_change',
           'eps_inf_mean_DFPT_hse_LF_change', 'eps_inf_mean_DFPT_sciss0_LF_change')


def main():
    plt = fc.setup_style()
    used = []

    def rv(L, s, q=None):
        r = fc.row(L, s)
        if q is not None and not r[1].startswith(q.replace('_hse_', '_hse')):
            pass
        used.append({'L': L, 'system': r[0], 'quantity': r[1], 'value': r[2], 'unit': r[3]})
        return r

    fig = plt.figure(figsize=(fc.W2, FIG_H_MM * fc.MM))
    gs = fig.add_gridspec(1, 3, left=0.105, right=0.99, bottom=0.265, top=0.93, wspace=0.42,
                          width_ratios=[1.15, 1.65, 0.62])
    ax = fig.add_subplot(gs[0, 0])
    # ---- (a) systems on the y axis (horizontal labels), local-field change on x
    offs = (-0.27, -0.09, 0.09, 0.27)
    for i, s in enumerate(ORDER):
        Ls = ROWS_A[s]
        vals = []
        for L, q in zip(Ls, QUANT_A):
            r = rv(L, s)
            qq = r[1].replace('_hse_nc_', '_hse_')
            if qq != q:
                sys.exit(f'L{L}: quantity {r[1]} is not {q}')
            if r[3] != '%':
                sys.exit(f'L{L}: unit {r[3]}')
            vals.append(float(r[2]))
        col = fc.COLORS[s]
        ax.plot(vals[0], i + offs[0], 'o', ms=4.4, mfc=col, mec=col, mew=0.8, zorder=3)
        ax.plot(vals[1], i + offs[1], 'o', ms=4.4, mfc='white', mec=col, mew=0.9, zorder=3)
        ax.plot(vals[2], i + offs[2], 's', ms=4.0, mfc=col, mec=col, mew=0.8, zorder=3)
        ax.plot(vals[3], i + offs[3], 's', ms=4.0, mfc='white', mec=col, mew=0.9, zorder=3)
    ax.axvline(0, color='0.3', lw=0.6, zorder=1)
    for i in range(len(ORDER) - 1):
        ax.axhline(i + 0.5, color='0.88', lw=0.5, zorder=0)
    ax.set_ylim(len(ORDER) - 0.5, -0.5)
    ax.set_xlim(-36, 6)
    ax.set_yticks(range(len(ORDER)))
    ax.set_yticklabels([fc.LABELS[s] for s in ORDER])
    ax.tick_params(axis='y', which='both', left=False, right=False, pad=2)
    ax.set_xticks([-30, -20, -10, 0])
    ax.minorticks_on()
    ax.tick_params(axis='y', which='minor', left=False, right=False)
    ax.set_xlabel('Local-field change (%)')
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], ls='none', marker='o', ms=4.4, mfc='0.2', mec='0.2'),
          Line2D([], [], ls='none', marker='o', ms=4.4, mfc='white', mec='0.2'),
          Line2D([], [], ls='none', marker='s', ms=4.0, mfc='0.2', mec='0.2'),
          Line2D([], [], ls='none', marker='s', ms=4.0, mfc='white', mec='0.2')]
    # marker key under panel (a), outside the axes (no crowding of the KDP rows)
    ax.legend(hs, [r'$\Delta n$, HSE06 scissor', r'$\Delta n$, no scissor',
                   'mean \u03b5$_{\infty}$, HSE06 scissor', 'mean \u03b5$_{\infty}$, no scissor'],  # QA FIG-04
              loc='upper center', bbox_to_anchor=(0.42, -0.215), ncol=2, handletextpad=0.2,
              labelspacing=0.35, columnspacing=0.9, borderaxespad=0.0)
    fc.panel_letter(ax, 'a', x=-0.27)

    # ---- (b) per-component R_LF
    ax = fig.add_subplot(gs[0, 1])
    r620 = rv(620, 'SA_NO3', None)
    if r620[1] != 'R_LF_static_LDA_d11_d12_d15_d24_d26_d31_d32_d33':
        sys.exit('L620 quantity')
    labs_no3 = ['11', '12', '15', '24', '26', '31', '32', '33']
    v_no3 = [float(x) for x in r620[2].split('/')]
    r521 = rv(521, 'KDP_a_Fdd2')
    if r521[1] != 'R_LF_static_LDA_d15_d31_d24_d32':
        sys.exit('L521 quantity')
    labs_a = ['15', '31', '24', '32']
    v_a = [float(x) for x in r521[2].split('/')]
    r519 = rv(519, 'KDP_a_Fdd2')
    if r519[1] != 'R_LF_static_LDA_d36_d14':
        sys.exit('L519 quantity')
    labs_t = ['36', '14']
    v_t = [float(x) for x in r519[2].split('/')]
    x_no3 = np.arange(len(v_no3))
    x_a = len(v_no3) + 0.8 + np.arange(len(v_a))
    x_t = x_a[-1] + 1.6 + np.arange(len(v_t))
    ax.bar(x_no3, v_no3, width=0.68, color=fc.COLORS['SA_NO3'], edgecolor='none', zorder=2)
    ax.bar(x_a, v_a, width=0.68, color=fc.COLORS['KDP_a_Fdd2'], edgecolor='none', zorder=2)
    ax.bar(x_t, v_t, width=0.68, color='white', edgecolor=fc.COLORS['KDP_a_Fdd2'], lw=0.8, hatch='//////',
           zorder=2)
    ax.axhline(0, color='0.3', lw=0.6, zorder=1)
    ax.axhline(1, color='0.5', lw=0.6, ls=(0, (3, 2)), zorder=1)
    xt = list(x_no3) + list(x_a) + list(x_t)
    xl = [r'$d_{%s}$' % c for c in labs_no3 + labs_a + labs_t]
    ax.set_xticks(xt)
    ax.set_xticklabels(xl)
    ax.tick_params(axis='x', which='both', top=False, length=0, pad=2)
    ax.set_xlim(-0.7, x_t[-1] + 0.7)
    ax.set_ylim(-0.62, 1.34)
    ax.set_yticks([-0.4, 0, 0.4, 0.8, 1.2])
    ax.minorticks_on()
    ax.tick_params(axis='x', which='minor', bottom=False, top=False)
    ax.set_ylabel(r'$R_{\mathrm{LF}} = d^{\mathrm{DFPT}}/d^{\mathrm{IPA}}$')  # the text's notation
    ytxt = -0.36
    ax.text(np.mean(x_no3), 1.235, fc.LABELS['SA_NO3'], ha='center', va='center', fontsize=7)
    ax.text(np.mean(np.r_[x_a, x_t]), 1.235, 'KDP-a', ha='center', va='center', fontsize=7)
    from matplotlib.patches import Patch
    # frame key under panel (b), outside the axes
    ax.legend([Patch(facecolor=fc.COLORS['KDP_a_Fdd2'], edgecolor='none'),
               Patch(facecolor='white', edgecolor=fc.COLORS['KDP_a_Fdd2'], hatch='//////', lw=0.8)],
              ['KDP-a, ' + fc.SPACEGROUP['KDP_a_Fdd2'] + ' frame', 'KDP-a, tetragonal frame'],
              loc='upper center', bbox_to_anchor=(0.5, -0.115), ncol=2, handlelength=1.4,
              columnspacing=1.2, borderaxespad=0.0)
    ax.annotate('sign flip', xy=(x_no3[0], v_no3[0]), xytext=(x_no3[0] + 1.0, ytxt),
                fontsize=7, ha='left', va='center', arrowprops=dict(arrowstyle='-', lw=0.5, color='0.25',
                                                                     shrinkA=1, shrinkB=1))
    # KDP-a sign flips stated beside R_LF (rulings R3, 29 Nov, and G11-A, 1 Dec 2026; notes of L521 and L519):
    # components outside the plotted sets, so text only (no number)
    ax.text(x_t[-1] + 0.3, -0.07, 'sign flips (not drawn):\n$d_{33}$ (' + fc.SPACEGROUP['KDP_a_Fdd2'] +
            ' frame);\n$d_{31}$, $d_{15}$, $d_{33}$ (tetragonal)', ha='right', va='top', fontsize=7,
            linespacing=1.25, color='0.1')
    fc.panel_letter(ax, 'b')

    # ---- (c) powder R_LF,|| and T
    ax = fig.add_subplot(gs[0, 2])
    r618 = rv(618, 'SA_NO3', None)
    r520 = rv(520, 'KDP_a_Fdd2', None)
    r619 = rv(619, 'SA_NO3', None)
    for r, q in ((r618, 'R_LF_static_LDA_KP_powder'), (r520, 'R_LF_static_LDA_KP_powder'),
                 (r619, 'R_LF_static_LDA_KP_ratio_T_to_KDP_a')):
        if r[1] != q:
            sys.exit(f'quantity {r[1]} != {q}')
    v1, v2 = float(r618[2]), float(r520[2])
    t_row = r619[2]
    # consistency: T row equals the ratio of the two powder rows to its printed digits
    t_chk = v1 / v2
    ax.bar([0], [v1], width=0.62, color=fc.COLORS['SA_NO3'], edgecolor='none', zorder=2)
    ax.bar([1], [v2], width=0.62, color=fc.COLORS['KDP_a_Fdd2'], edgecolor='none', zorder=2)
    ax.axhline(1, color='0.5', lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.set_xticks([0, 1])
    ax.set_xticklabels([fc.LABELS['SA_NO3'], 'KDP-a'])
    ax.tick_params(axis='x', which='both', top=False, length=0, pad=3)
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(0, 1.25)
    ax.set_yticks([0, 0.4, 0.8, 1.2])
    ax.minorticks_on()
    ax.tick_params(axis='x', which='minor', bottom=False, top=False)
    # \RLFp of macros.tex (R1 M4, R4 F1); the comma in braces: mathtext adds no space after it, as TeX sets \RLFp
    # (VERIFY_round2 fix 1). The parallel sign is not in Arial: the PDF embeds a STIXGeneral subset for it.
    ax.set_ylabel(r'$R_{\mathrm{LF}{,}\parallel}$ (powder)')
    ax.text(0.5, 1.10, r'$T$ = ' + t_row, ha='center', va='center', fontsize=7)
    fc.panel_letter(ax, 'c')

    pdf, png = fc.save(fig, 'fig5_local_fields')
    fc.write_json(os.path.join(fc.FIGDIR, 'scripts', 'out', 'fig5_check.json'),
                  {'rows_used': used, 'T_from_powder_rows': round(t_chk, 6), 'T_row': t_row,
                   'T_recomputed_from_rounded_rows_matches_4dp': f'{t_chk:.4f}' == t_row,
                   'fonts': fc.FONT_LOG, 'size_mm': [190, FIG_H_MM],
                   'outputs': {os.path.basename(pdf): fc.md5_file(pdf), os.path.basename(png): fc.md5_file(png)}})
    print('ok', pdf, png, len(used), 'rows used; T check', f'{t_chk:.4f}', t_row)


if __name__ == '__main__':
    main()
