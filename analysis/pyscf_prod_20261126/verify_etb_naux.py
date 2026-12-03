#!/usr/bin/env python3
"""Verifier's estimate (26 Nov 2026) of the even-tempered (ETB) DF auxiliary size that PySCF 2.14.0 generates for the
cation when no JKFIT set is predefined (d-aug-cc-pVDZ from a file; aug-cc-pV(D+d)Z, which has no DEFAULT_AUXBASIS
entry). It does NOT import or run PySCF: it parses the NWChem-format basis files and re-implements
pyscf/df/addons.py _aug_etb_element (USE_VERSION_26_AUXBASIS branch, ETB_BETA 2.0; addons.py l.33, l.84-135), which
make_auxbasis falls back to (addons.py l.170-224). d-aug-cc-pVDZ is built here as aug-cc-pVDZ plus one primitive per
angular momentum with exponent alpha_min^2 / alpha_next (the Woon-Dunning even-tempered extension, DESIGN.md OD-9).
Estimates only: V0 records the real naux.

usage (Pi):  /root/.venvs/sulfa/bin/python -I analysis/pyscf_prod_20261126/verify_etb_naux.py <pyscf>/gto/basis
             (basis files md5-identical to msi's PySCF 2.14.0; md5s are printed)
"""
import hashlib, re, sys
import numpy as np

LMAP = {"S": 0, "P": 1, "D": 2, "F": 3, "G": 4, "H": 5}
CONF_ZERO = {"H": 3, "C": 2, "N": 2, "O": 2, "S": 2}     # elements.CONFIGURATION[Z].count(0) for these elements
CATION = {"C": 6, "H": 9, "N": 2, "O": 2, "S": 1}


def parse(path, symb):
    shells, cur = [], None
    for line in open(path):
        t = line.split()
        if not t or line.startswith("#") or t[0] in ("BASIS", "END"):
            if cur:
                shells.append(cur)
                cur = None
            continue
        if t[0] == symb and len(t) == 2 and t[1] in LMAP:
            if cur:
                shells.append(cur)
            cur = [LMAP[t[1]], []]
        elif re.match(r"^[A-Z][a-z]?$", t[0]):
            if cur:
                shells.append(cur)
                cur = None
        elif cur is not None:
            cur[1].append([float(x.replace("D", "E")) for x in t])
    if cur:
        shells.append(cur)
    return [(l, np.array(r)) for l, r in shells if r]


def nfun(shells):                         # spherical functions: (2l+1) x number of contracted columns
    return sum((2 * l + 1) * (r.shape[1] - 1) for l, r in shells)


def daug(shells):
    out = list(shells)
    for l in sorted({l for l, _ in shells}):
        es = sorted({e for ll, r in shells if ll == l for e in r[:, 0]})
        out.append((l, np.array([[es[0] ** 2 / es[1], 1.0]])))
    return out


def etb_naux(shells, symb, beta=2.0):
    l_max = max(l for l, _ in shells)
    emin, emax = [1e99] * (l_max + 1), [0.0] * (l_max + 1)
    for l, r in shells:
        es = r[:, 0][np.abs(r[:, 1:]).max(axis=1) > 1e-3]
        emax[l], emin[l] = max(es.max(), emax[l]), min(es.min(), emin[l])
    l_max = min(l_max, 4 - CONF_ZERO[symb])
    l_aux, l1 = 2 * l_max, l_max + 1
    emin, emax = np.array(emin[:l1]), np.array(emax[:l1])
    EX, EN = (emax[:, None] * emax) ** .5 * 2, (emin[:, None] * emin) ** .5 * 2
    s = np.arange(l1)[:, None] + np.arange(l1)
    exl = np.array([EX[s == L].max() for L in range(l_aux + 1)])
    enl = np.array([EN[s == L].min() for L in range(l_aux + 1)])
    ns = np.ceil(np.log((exl + enl) / enl) / np.log(beta)).astype(int)
    return int(sum((2 * L + 1) * n for L, n in enumerate(ns) if n > 0))


def main():
    B = sys.argv[1]
    for f in ("aug-cc-pvdz.dat", "aug-cc-pvdpdz.dat", "aug-cc-pvtz.dat"):
        print(f"{f} md5 {hashlib.md5(open(f'{B}/{f}', 'rb').read()).hexdigest()}")
    for name, f, mod in (("aug-cc-pVDZ (ETB, for comparison; production uses JKFIT naux 1276)", "aug-cc-pvdz.dat", None),
                         ("d-aug-cc-pVDZ (built, ETB)", "aug-cc-pvdz.dat", daug),
                         ("aug-cc-pV(D+d)Z (ETB)", "aug-cc-pvdpdz.dat", None)):
        nao = naux = 0
        for el, n in CATION.items():
            sh = parse(f"{B}/{f}", el)
            sh = mod(sh) if mod else sh
            nao += n * nfun(sh)
            naux += n * etb_naux(sh, el)
        gb = 8 * naux * nao * (nao + 1) / 2 / 1e9
        print(f"cation {name}: nao {nao}, ETB naux {naux}, one DF tensor {gb:.2f} GB, full + long-range {2 * gb:.2f} GB")


if __name__ == "__main__":
    main()
