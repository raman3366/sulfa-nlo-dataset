#!/usr/bin/env python3
"""Fig. 3: principal refractive indices n(lambda) and Delta n(lambda), IPA with the NC HSE06 scissor.

Sources: the production linopt files of record (ABINIT optic 10.8.3; ar1083 for KDP-a, KDP-b, (SA)NO3,
(SA)H2PO4; A8 nband_sum 2024 for (SA)ClO4; V4 msi reruns for (SA)Cl and (SA)2SO4), md5 checked against the A5
inventory and the archived MD5SUMS lists (optic_sources.py). Principal n = sqrt of the eigenvalues of the symmetric
3x3 Re eps(omega) built from the six components (trap I-5); Delta n = n_max - n_min; lambda = hc / hbar omega with
linear interpolation in omega (the rows' convention). Window 250-2000 nm (all HSE06 UV edges, rows L526-L540, lie
below 240 nm). Check: n_principal and Delta n at 1064 and 532 nm reproduce the rows (written to fig3_check.json).

Run on the Pi from the repository root:  python3 paper/figures/scripts/fig3_linear.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figcommon as fc  # noqa: E402
import optic_sources as osrc  # noqa: E402

LAM_MIN, LAM_MAX = 250.0, 2000.0
FIG_H_MM = 110
ORDER = ['SA_NO3', 'SA_H2PO4', 'SA_ClO4', 'SA_Cl', 'SA_SO4', 'KDP_a_Fdd2', 'KDP_b_ice']
# rows reproduced from the plotted data: (n_principal 1064, n_principal 532, Delta n 1064, Delta n 532)
ROWS = {
    'KDP_a_Fdd2': (702, 703, 167, 168),
    'KDP_b_ice': (711, 712, 200, 201),
    'SA_NO3': (731, 732, 183, 184),
    'SA_H2PO4': (738, 739, 172, 173),
    'SA_ClO4': (746, 747, 326, 327),
    'SA_Cl': (754, 755, 349, 350),
    'SA_SO4': (761, 762, 544, 545),
}


def main():
    plt = fc.setup_style()
    data, checks = {}, []
    for s in ORDER:
        e, n, _, im = osrc.principal_n(s)
        sel = (e >= fc.HC_EV_NM / LAM_MAX - 0.02) & (e <= fc.HC_EV_NM / LAM_MIN + 0.02)
        lam = fc.HC_EV_NM / e[sel]
        # Re eps has negative eigenvalues far above the UV edge (numpy 'invalid value in sqrt' warning there);
        # every plotted point inside the window must be finite
        if not np.all(np.isfinite(n[sel])):
            sys.exit(f'{s}: non-finite principal n inside the plotted window')
        data[s] = (lam, n[sel], n[sel, 2] - n[sel, 0], im[sel])
        # row checks at the condition wavelengths (interpolation in omega, as the rows)
        dn_full = n[:, 2] - n[:, 0]
        for lam0, Ln, Ldn in ((1064.0, ROWS[s][0], ROWS[s][2]), (532.0, ROWS[s][1], ROWS[s][3])):
            nv = [fc.interp_at_nm(e, n[:, k], lam0) for k in range(3)]
            dv = fc.interp_at_nm(e, dn_full, lam0)
            rn = fc.row(Ln, s)[2].split('/')
            rd = fc.row(Ldn, s)[2]
            ok_n = all(f'{v:.5f}' == r for v, r in zip(nv, rn))
            ok_d = f'{dv:.5f}' == rd
            checks.append({'system': s, 'lambda_nm': lam0, 'n_from_curves': [round(v, 7) for v in nv],
                           'row_n': f'L{Ln} ' + '/'.join(rn), 'n_match_5dp': ok_n,
                           'dn_from_curves': round(float(dv), 7), 'row_dn': f'L{Ldn} {rd}', 'dn_match_5dp': ok_d})
            if not (ok_n and ok_d):
                sys.exit(f'ROW CHECK FAILED {s} {lam0}: {nv} vs {rn}; {dv} vs {rd}')
        # transparency diagnostic (not printed): max |Im eps_ij| at 250 nm
        checks[-1]['max_abs_Im_eps_at_250nm'] = float(np.max(np.abs(
            [fc.interp_at_nm(e, im[:, i, j], 250.0) for i in range(3) for j in range(3)])))

    fig = plt.figure(figsize=(fc.W2, FIG_H_MM * fc.MM))
    gs = fig.add_gridspec(2, 4, left=0.064, right=0.982, bottom=0.135, top=0.958, wspace=0.38, hspace=0.32)
    axes = [fig.add_subplot(gs[i // 4, i % 4]) for i in range(8)]
    letters = 'abcdefgh'
    styles = [('-', r'$n_\alpha$'), ((0, (4, 1.5)), r'$n_\beta$'), ((0, (1, 1.2)), r'$n_\gamma$')]
    for k, s in enumerate(ORDER):
        ax = axes[k]
        lam, n, dn, _ = data[s]
        col = fc.COLORS[s]
        for j, (ls, lab) in enumerate(styles):
            ax.plot(lam, n[:, j], color=col, ls=ls, lw=1.0, label=lab)
        for lam0 in (532, 1064):
            ax.axvline(lam0, color='0.6', lw=0.5, ls=':', zorder=0)
        ax.set_xlim(LAM_MIN, LAM_MAX)
        if s.startswith('KDP'):
            ax.set_ylim(1.50, 1.62)
            ax.set_yticks([1.50, 1.54, 1.58])
        else:
            ax.set_ylim(1.54, 2.02)
            ax.set_yticks([1.6, 1.7, 1.8, 1.9, 2.0])
        ax.set_xticks([500, 1000, 1500, 2000])
        ax.minorticks_on()
        ax.text(0.96, 0.95, fc.LABELS[s], transform=ax.transAxes, ha='right', va='top', fontsize=7)
        if k % 4 == 0:
            ax.set_ylabel('Principal refractive index')
        if k >= 4:
            ax.set_xlabel('Wavelength (nm)')
        fc.panel_letter(ax, letters[k])
        if k == 0:
            ax.legend(loc='upper right', bbox_to_anchor=(1.0, 0.86), handlelength=2.4, labelspacing=0.25)
    # (h) Delta n
    ax = axes[7]
    for s in ORDER:
        lam, n, dn, _ = data[s]
        ax.plot(lam, dn, color=fc.COLORS[s], ls=fc.LINESTYLE[s], lw=1.0, label=fc.LABELS[s])
    for lam0 in (532, 1064):
        ax.axvline(lam0, color='0.6', lw=0.5, ls=':', zorder=0)
    ax.set_xlim(LAM_MIN, LAM_MAX)
    ax.set_ylim(0.0, 0.45)
    ax.set_xticks([500, 1000, 1500, 2000])
    ax.minorticks_on()
    ax.set_xlabel('Wavelength (nm)')
    ax.set_ylabel(r'Birefringence $\Delta n$')
    # colour key for all panels: one legend row under the figure (no legend box over the curves or the
    # 532/1064 nm lines of panel h)
    # solid lines of the curve width (QA FIG-12): in (a)-(g) a dashed line means n_beta, so the key carries no style
    from matplotlib.lines import Line2D
    hs, ls_ = ax.get_legend_handles_labels()
    hs = [Line2D([], [], color=h.get_color(), lw=h.get_linewidth()) for h in hs]
    fig.legend(hs, ls_, loc='lower center', bbox_to_anchor=(0.5, 0.0), ncol=len(hs), columnspacing=1.6,
               handlelength=2.2, handletextpad=0.5, borderaxespad=0.3)
    fc.panel_letter(ax, 'h')
    pdf, png = fc.save(fig, 'fig3_linear_dispersion')
    fc.write_json(os.path.join(fc.FIGDIR, 'scripts', 'out', 'fig3_check.json'),
                  {'row_checks': checks, 'md5_log': fc.md5_log(), 'window_nm': [LAM_MIN, LAM_MAX],
                   'fonts': fc.FONT_LOG,
                   'outputs': {os.path.basename(pdf): fc.md5_file(pdf), os.path.basename(png): fc.md5_file(png)}})
    print('ok', pdf, png, len(checks), 'row checks passed')


if __name__ == '__main__':
    main()
