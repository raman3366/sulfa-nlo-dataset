#!/usr/bin/env python3
"""Make the norm-conserving (PseudoDojo UPF) variant of a validated QE Gamma-HSE input.

The reference input (made by scripts/make_inputs.py) is copied line by line. Only these change:
  - ATOMIC_SPECIES: the pseudopotential file of each species -> <El>.upf from --nc-dir (masses kept);
  - &SYSTEM ecutwfc = E and ecutrho = 4 E (norm-conserving);
  - &SYSTEM nbnd, only if the valence electron count changes (the number of empty bands above the HOMO is kept);
  - &CONTROL prefix;
  - with --pbe: input_dft, exxdiv_treatment and nqx1-3 are dropped (plain PBE, all else the same).
Structure, K_POINTS, HSE settings, conv_thr, mixing and max_seconds are untouched. Coordinates are never edited:
the CELL_PARAMETERS / ATOMIC_POSITIONS / K_POINTS lines are copied verbatim.
The pseudopotential directory is not written into the input; jobs set ESPRESSO_PSEUDO to --nc-dir.

Usage: make_nc_input.py --ref hse_gap_gamma.in --out OUT.in --nc-dir DIR --us-dir DIR --ecutwfc 90
                        --prefix NAME [--pbe]
Prints a JSON summary (changes, electron counts) on stdout.
"""
import argparse
import json
import os
import re
import sys

SPECIES_CARD = 'ATOMIC_SPECIES'
CARDS = ('ATOMIC_SPECIES', 'CELL_PARAMETERS', 'ATOMIC_POSITIONS', 'K_POINTS', 'OCCUPATIONS', 'CONSTRAINTS',
         'ATOMIC_FORCES', 'ADDITIONAL_K_POINTS', 'SOLVENTS', 'HUBBARD')
HSE_KEYS = ('input_dft', 'exxdiv_treatment', 'nqx1', 'nqx2', 'nqx3', 'ecutfock', 'x_gamma_extrapolation',
            'ecutvcut', 'exx_fraction', 'screening_parameter')


def z_valence(path):
    txt = open(path, errors='replace').read()
    m = re.search(r'z_valence\s*=\s*"\s*([0-9.EeDd+-]+)\s*"', txt)
    if not m:  # UPF v1
        m = re.search(r'^\s*([0-9.EeDd+-]+)\s+Z valence', txt, re.M)
    if not m:
        raise SystemExit('no z_valence in %s' % path)
    return float(m.group(1).replace('D', 'E').replace('d', 'e'))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ref', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--nc-dir', required=True)
    ap.add_argument('--us-dir', required=True)
    ap.add_argument('--ecutwfc', required=True, type=float)
    ap.add_argument('--prefix', required=True)
    ap.add_argument('--pbe', action='store_true')
    a = ap.parse_args()

    lines = open(a.ref).read().splitlines()
    # pass 1: species and atom counts
    species = {}
    counts = {}
    card = None
    nat = None
    in_nml = False
    for ln in lines:
        s = ln.strip()
        head = s.split()[0].upper() if s else ''
        if s.startswith('&'):
            in_nml, card = True, None
            continue
        if s == '/':
            in_nml, card = False, None
            continue
        if not in_nml and head in CARDS:
            card = head
            continue
        m = re.match(r'\s*nat\s*=\s*(\d+)', ln)
        if m:
            nat = int(m.group(1))
        if card == 'ATOMIC_SPECIES' and s:
            el, mass, pp = s.split()[:3]
            species[el] = (mass, pp)
        if card == 'ATOMIC_POSITIONS' and s:
            el = s.split()[0]
            counts[el] = counts.get(el, 0) + 1
    assert sum(counts.values()) == nat, (counts, nat)
    nc_files = {}
    for el in species:
        f = os.path.join(a.nc_dir, '%s.upf' % el)
        if not os.path.isfile(f):
            raise SystemExit('missing NC pseudopotential %s' % f)
        nc_files[el] = '%s.upf' % el
    zus = {el: z_valence(os.path.join(a.us_dir, species[el][1])) for el in species}
    znc = {el: z_valence(os.path.join(a.nc_dir, nc_files[el])) for el in species}
    ne_us = sum(zus[el] * counts[el] for el in counts)
    ne_nc = sum(znc[el] * counts[el] for el in counts)
    dn = ne_nc - ne_us
    if abs(dn - round(dn)) > 1e-6 or int(round(dn)) % 2:
        raise SystemExit('odd or fractional electron-count change %s' % dn)
    dbands = int(round(dn)) // 2

    out = []
    changes = []
    card = None
    nml = None
    seen = set()
    for ln in lines:
        s = ln.strip()
        head = s.split()[0].upper() if s else ''
        if nml is None and head in CARDS:
            card = head
            out.append(ln)
            continue
        if s.startswith('&'):
            nml = s[1:].upper()
            card = None
            out.append(ln)
            continue
        if s == '/':
            nml = None
            out.append(ln)
            continue
        if nml is not None:
            m = re.match(r'(\s*)(\w+)\s*=\s*(.*)$', ln)
            key = m.group(2).lower() if m else None
            if key:
                seen.add(key)
            if key == 'prefix':
                new = "%sprefix = '%s'" % (m.group(1), a.prefix)
                changes.append((ln.strip(), new.strip()))
                out.append(new)
                continue
            if key == 'ecutwfc':
                new = '%secutwfc = %g' % (m.group(1), a.ecutwfc)
                changes.append((ln.strip(), new.strip()))
                out.append(new)
                continue
            if key == 'ecutrho':
                new = '%secutrho = %g' % (m.group(1), 4 * a.ecutwfc)
                changes.append((ln.strip(), new.strip()))
                out.append(new)
                continue
            if key == 'nbnd' and dbands:
                nb = int(m.group(3).split()[0].rstrip(','))
                new = '%snbnd = %d' % (m.group(1), nb + dbands)
                changes.append((ln.strip(), new.strip()))
                out.append(new)
                continue
            if a.pbe and key in HSE_KEYS:
                changes.append((ln.strip(), '(removed: PBE run)'))
                continue
            out.append(ln)
            continue
        if card == 'ATOMIC_SPECIES' and s:
            el, mass = s.split()[:2]
            lead = re.match(r'\s*', ln).group(0)
            new = '%s%s  %s %s' % (lead, el, mass, nc_files[el])
            changes.append((ln.strip(), new.strip()))
            out.append(new)
            continue
        out.append(ln)
    for k in ('prefix', 'ecutwfc', 'ecutrho', 'nbnd'):
        if k not in seen:
            raise SystemExit('reference input has no %s' % k)
    open(a.out, 'w').write('\n'.join(out) + '\n')
    summary = dict(ref=a.ref, out=a.out, mode='pbe' if a.pbe else 'as reference (hse)', ecutwfc=a.ecutwfc,
                   ecutrho=4 * a.ecutwfc, counts=counts, z_us=zus, z_nc=znc, nelec_us=ne_us, nelec_nc=ne_nc,
                   nbnd_change=dbands, changes=changes)
    json.dump(summary, sys.stdout, indent=1)
    print()


if __name__ == '__main__':
    main()
