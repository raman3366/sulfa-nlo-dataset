#!/usr/bin/env python3
"""Scale the measured norm-conserving Gamma-HSE06 run of SA_H2PO4 (QE 7.5, piserver, 2 ranks) to SA_Cl,
without running SA_Cl.

FFT grid per direction as QE builds it: n_i = 2*floor(sqrt(Ecut_rho[Ry]) * |a_i| / 2pi) + 1, rounded up to the
next 2^a 3^b 5^c that is a multiple of QE's symmetry factor fft_fact (fractional translations: SA_Cl has 6 of 8
operations with one, its printed grids are even on every axis -> fact 2; KDP_c fact 4,4,2). This reproduces every
printed grid in check_grids.
Time of one ACE build (vexx, Gamma tricks; 76 % FFTs on piserver): pairs (nbnd x nocc) x N log N of the EXX grid.
Memory at the vexx peak, per rank (model reproduces the measured SA_H2PO4 peak, see model_check):
  100 MB baseline + persistent arrays (evc and ACE xi ~ npw x nbnd, KB projectors ~ npw x n_beta, densities and
  G-vectors ~ grid; QE's own "Dynamical RAM" lines of hse_nc_e90.out, scaled) + EXX buffer (QE's "EXX" line,
  ~ grid x nbnd/2) + vexx temporaries (one complex local-grid array per band: grid/P x nbnd x 16 B; this equals the
  measured 742 MiB jump in SA_H2PO4).
Usage: estimate_nc_hse.py  (prints JSON)
"""
import json
import math

BOHR = 0.529177210903  # Angstrom


def good(n):
    while True:
        m = n
        for p in (2, 3, 5):
            while m % p == 0:
                m //= p
        if m == 1:
            return n
        n += 1


def good_fact(n, f):
    n = good(n)
    while n % f:
        n = good(n + 1)
    return n


def grid(cell_ang, ecut_rho, fact=(1, 1, 1)):
    out = []
    for v, f in zip(cell_ang, fact):
        a = math.sqrt(sum(x * x for x in v)) / BOHR
        out.append(good_fact(2 * int(math.sqrt(ecut_rho) * a / (2 * math.pi)) + 1, f))
    return out


def volume(c):
    (a1, a2, a3), (b1, b2, b3), (c1, c2, c3) = c
    return abs(a1 * (b2 * c3 - b3 * c2) - a2 * (b1 * c3 - b3 * c1) + a3 * (b1 * c2 - b2 * c1)) / BOHR ** 3


# beta functions per atom (sum over l of nproj x (2l+1)) for the PseudoDojo standard UPFs (PSEUDOS.md)
NBETA = {'H': 2 + 3, 'C': 2 + 6, 'N': 2 + 6, 'O': 2 + 6 + 5, 'P': 2 + 6 + 10, 'S': 2 + 6 + 10, 'Cl': 2 + 6 + 10,
         'K': 2 + 6 + 10}
ZVAL = {'H': 1, 'C': 4, 'N': 5, 'O': 6, 'P': 5, 'S': 6, 'Cl': 7, 'K': 9}

CELLS = {
    # validation/hse_gamma_tricks/SA_H2PO4/hse_gap_gamma.in
    'SA_H2PO4': dict(cell=[[4.8040998312, 0, 0], [0, 10.8564008805, 0], [-1.9937014299, 0, 10.1930507758]],
                     counts={'C': 12, 'H': 22, 'N': 4, 'O': 12, 'P': 2, 'S': 2}, nbnd=108, fact=(1, 1, 1)),
    # systems/SA_Cl/02_qe_electronic/hse_gap.in (md5 af321c45...)
    'SA_Cl': dict(cell=[[7.4608001384, 0, 0], [0, 7.7277997929, 0], [0, 0, 31.6940012438]],
                  counts={'C': 48, 'Cl': 8, 'H': 72, 'N': 16, 'O': 16, 'S': 8}, nbnd=288, fact=(2, 2, 2)),
    # systems/KDP_c_midH/02_qe_electronic/hse_gap.in
    'KDP_c_midH': dict(cell=[[-3.7260471276, 3.7260471276, 3.4869977793], [3.7260471276, -3.7260471276, 3.4869977793],
                             [3.7260471276, 3.7260471276, -3.4869977793]],
                       counts={'H': 4, 'K': 2, 'O': 8, 'P': 2}, nbnd=56, fact=(4, 4, 2)),
}

# measured: SA_H2PO4 NC 90 Ry on piserver, 2 ranks (SA_H2PO4/hse_nc_e90.out and *.time.r*)
REF_BUILD_S = 4754.39 / 6     # aceinit wall / calls
REF_ELECTRONS_S = 703.50      # electrons wall (all SCF parts)
REF_PEAK_MIB = 1418           # per rank (QE memory report; time -v 1,455,944 / 1,503,988 kB)
# QE "Dynamical RAM" per rank (MB) in hse_nc_e90.out, the persistent ones
REF_QE = dict(wfc=21.31, exx=400.16, strf=9.47, nlocal=91.95, qrad=9.14, rho=15.04 + 5.01 + 25.26, gvec=6.71)
BASE_MB = 100.0


def describe(name, ecutwfc):
    c = CELLS[name]
    v = volume(c['cell'])
    g = grid(c['cell'], 4 * ecutwfc, c['fact'])
    ng = g[0] * g[1] * g[2]
    nelec = sum(ZVAL[e] * n for e, n in c['counts'].items())
    nocc = nelec // 2
    npw_full = v * ecutwfc ** 1.5 / (6 * math.pi ** 2)
    nbeta = sum(NBETA[e] * n for e, n in c['counts'].items())
    return dict(volume_bohr3=round(v, 1), ecutwfc=ecutwfc, exx_grid=g, exx_points=ng, nelec=nelec, nocc=nocc,
                nbnd=c['nbnd'], pairs=c['nbnd'] * nocc, npw_full_sphere=round(npw_full), n_beta=nbeta)


def memory(t, r, P):
    """per-rank and total peak memory (MB) of target t at P ranks, scaled from reference r at 2 ranks"""
    f_wfc = t['npw_full_sphere'] * t['nbnd'] / (r['npw_full_sphere'] * r['nbnd'])
    f_vkb = t['npw_full_sphere'] * t['n_beta'] / (r['npw_full_sphere'] * r['n_beta'])
    f_grid = t['exx_points'] / r['exx_points']
    s = 2.0 / P  # reference values are per rank at 2 ranks
    persist = s * (2 * REF_QE['wfc'] * f_wfc + REF_QE['nlocal'] * f_vkb
                   + (REF_QE['rho'] + REF_QE['strf'] + REF_QE['gvec']) * f_grid) + REF_QE['qrad']
    exxbuf = s * REF_QE['exx'] * f_grid * t['nbnd'] / r['nbnd']
    temps = t['exx_points'] / P * t['nbnd'] * 16 / 1e6
    per_rank = BASE_MB + persist + exxbuf + temps
    return dict(per_rank_GB=round(per_rank / 1e3, 1), total_GB=round(P * per_rank / 1e3, 1),
                persistent_GB=round(P * (BASE_MB + persist) / 1e3, 1), exx_buffer_GB=round(P * exxbuf / 1e3, 1),
                vexx_temporaries_GB=round(P * temps / 1e3, 1))


def nlogn(n):
    return n * math.log(n)


def main():
    ref90 = describe('SA_H2PO4', 90)
    out = {}
    check = memory(ref90, ref90, 2)
    out['model_check_SA_H2PO4_90Ry_2ranks'] = dict(predicted_peak_per_rank_MiB=round(check['per_rank_GB'] * 1e9 / 2 ** 20),
                                                   measured_peak_per_rank_MiB=REF_PEAK_MIB)
    for e in (80, 90):
        tgt = describe('SA_Cl', e)
        fft = nlogn(tgt['exx_points']) / nlogn(ref90['exx_points'])
        pairs = tgt['pairs'] / ref90['pairs']
        build_h = fft * pairs * REF_BUILD_S / 3600
        out['SA_Cl_%dRy' % e] = dict(
            target=tgt, factor_fft_NlogN_vs_ref90=round(fft, 3), factor_pairs=round(pairs, 3),
            piserver_2ranks=dict(ace_build_h=round(build_h, 1), builds=6, builds_h=round(6 * build_h, 1),
                                 scf_parts_h=[round(REF_ELECTRONS_S * 9.8 / 3600, 1), round(REF_ELECTRONS_S * 24.5 / 3600, 1)]),
            memory_1_rank=memory(tgt, ref90, 1), memory_2_ranks=memory(tgt, ref90, 2))
    out['reference_SA_H2PO4_90Ry'] = ref90
    K = CELLS['KDP_c_midH']
    S = CELLS['SA_Cl']
    out['check_grids'] = {'SA_H2PO4 360 Ry (printed 60 125 120)': describe('SA_H2PO4', 90)['exx_grid'],
                          'SA_H2PO4 320 Ry (printed 54 120 120)': describe('SA_H2PO4', 80)['exx_grid'],
                          'SA_H2PO4 560 Ry (printed 72 160 150)': grid(CELLS['SA_H2PO4']['cell'], 560),
                          'KDP_c 280 Ry (printed 64 64 64)': grid(K['cell'], 280, K['fact']),
                          'KDP_c 320 Ry (printed 72 72 72)': grid(K['cell'], 320, K['fact']),
                          'KDP_c 360 Ry (printed 80 80 80)': grid(K['cell'], 360, K['fact']),
                          'KDP_c 560 Ry (printed 96 96 90)': grid(K['cell'], 560, K['fact']),
                          'SA_Cl 280 Ry (printed 80 80 320)': grid(S['cell'], 280, S['fact']),
                          'SA_Cl 560 Ry (printed 108 120 480)': grid(S['cell'], 560, S['fact'])}
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
