#!/usr/bin/env python3
"""Fig. 1 step 1 (piserver, ASE): geometry of record -> whole molecules in the conventional cell (JSON).

Geometry of record = the final frame of results/stage1/<ID>/relax_fixedcell.out (fixed-cell PBE+D3(BJ) relax at the
X-ray cell; the frame the optics and the descriptors use, analysis/s2_20261202/descriptors/README.md). Read with
ase.io.read(format='espresso-out', index=-1). The C-centred SA_NO3 calculation cell is expanded to the conventional
cell with P_inverse of systems/<ID>/system_info.json (conventional rows = P_inverse . calculation rows). Molecules =
connected components of the bond graph (ASE natural cutoffs x 1.15, as check_fragments.py / the pdos and
descriptor tracks), unwrapped by breadth-first search over minimum-image bonds and translated so that the molecule
centroid lies in [0, 1) of the conventional cell. Cation axis u = S - N(ammonium) (N bonded to a ring C and three H).
No numbers from here are printed on the figure; the JSON feeds fig1_packing.py (Pi).

Run (piserver, /data/work/s2_20261203/figures):
  ~/.venvs/sulfa/bin/python -I fig1_geometry.py --root stage --out out/fig1_geometry.json
"""
import argparse
import hashlib
import json
import os
import sys
from collections import deque

import numpy as np
import ase
import ase.io
from ase.build import make_supercell
from ase.neighborlist import NeighborList, natural_cutoffs

SALTS = {  # relax_fixedcell.out md5 (descriptor README) and system_info.json md5 (repo, 3 Dec 2026)
    'SA_NO3': ('2ce0cff276a153c9cc63716217b55c57', 'e9ace0c35bb7410aef84c6655916c682'),
    'SA_H2PO4': ('1e45efc90714212d590ca2f01a9a420b', '5a348b1fd9541b9f0501af59117357e8'),
    'SA_ClO4': ('d88d65da6f8533f81f751f27c0f37274', '8690097805b38bc0a8de85b864503f26'),
    'SA_Cl': ('ba8fe6ad0b46280a4be52fb716b7e845', '191880362eb4a3fca685d6937015e7bf'),
    'SA_SO4': ('9533fb95ba8398690195044e3db3a035', 'a91d1a5d2e138a965ace3d957d5f3d7f'),
}


def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        h.update(f.read())
    return h.hexdigest()


def molecules(atoms, mult=1.15):
    cut = natural_cutoffs(atoms, mult=mult)
    nl = NeighborList(cut, self_interaction=False, bothways=True, skin=0.0)
    nl.update(atoms)
    n = len(atoms)
    seen = np.full(n, -1)
    shift = np.zeros((n, 3))  # lattice shift (fractional) of each atom in the unwrapped molecule
    mols, bonds = [], []
    for s0 in range(n):
        if seen[s0] >= 0:
            continue
        mid = len(mols)
        seen[s0] = mid
        q = deque([s0])
        members = [s0]
        while q:
            i = q.popleft()
            idx, offs = nl.get_neighbors(i)
            for j, o in zip(idx, offs):
                sj = shift[i] + o
                if seen[j] < 0:
                    seen[j] = mid
                    shift[j] = sj
                    members.append(j)
                    q.append(j)
                elif seen[j] == mid and not np.allclose(shift[j], sj):
                    sys.exit('molecule wraps onto itself (polymeric network?)')
                if i < j:
                    bonds.append((int(i), int(j)))
        mols.append(sorted(members))
    return mols, shift, bonds


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    res = {'ase': ase.__version__, 'numpy': np.__version__, 'script_md5': md5(os.path.abspath(__file__)),
           'systems': {}}
    for sid, (m_relax, m_info) in SALTS.items():
        p_relax = os.path.join(a.root, 'results/stage1', sid, 'relax_fixedcell.out')
        p_info = os.path.join(a.root, 'systems', sid, 'system_info.json')
        if md5(p_relax) != m_relax or md5(p_info) != m_info:
            sys.exit(f'{sid}: md5 mismatch')
        prim = ase.io.read(p_relax, format='espresso-out', index=-1)
        with open(p_info) as f:
            info = json.load(f)
        fr = info['frame']
        calc = np.array(fr['calc_lattice_A'])
        dcell = float(np.max(np.abs(prim.cell.array - calc)))
        if dcell > 1e-4:
            sys.exit(f'{sid}: cell differs from calc_lattice_A by {dcell}')
        Pinv = np.array(fr.get('P_inverse', np.eye(3)), dtype=float)
        conv_atoms = make_supercell(prim, np.rint(Pinv).astype(int)) if fr.get('centring', 'P') != 'P' else prim.copy()
        conv = np.array(fr['conventional_lattice_A'])
        dconv = float(np.max(np.abs(conv_atoms.cell.array - conv)))
        if dconv > 1e-4:
            sys.exit(f'{sid}: conventional cell differs by {dconv}')
        conv_atoms.wrap()
        mols, shift, bonds = molecules(conv_atoms)
        frac = conv_atoms.get_scaled_positions(wrap=True) + shift
        sym = conv_atoms.get_chemical_symbols()
        out_pos = np.zeros_like(frac)
        mol_info = []
        for mid, mem in enumerate(mols):
            f = frac[mem]
            cen = f.mean(axis=0)
            t = -np.floor(cen + 1e-9)
            out_pos[mem] = (f + t) @ conv_atoms.cell.array
            els = sorted({sym[i] for i in mem})
            kind = 'cation' if 'C' in els else 'anion'
            entry = {'atoms': [int(i) for i in mem], 'kind': kind,
                     'formula': ''.join(f'{e}{sum(1 for i in mem if sym[i] == e)}' for e in els)}
            if kind == 'cation':
                memset = set(mem)
                nb = {i: [] for i in mem}
                for i, j in bonds:
                    if i in memset and j in memset:
                        nb[i].append(j)
                        nb[j].append(i)
                n_amm = [i for i in mem if sym[i] == 'N' and sum(sym[j] == 'H' for j in nb[i]) == 3
                         and any(sym[j] == 'C' for j in nb[i])]
                s_at = [i for i in mem if sym[i] == 'S']
                if len(n_amm) != 1 or len(s_at) != 1:
                    sys.exit(f'{sid}: cation {mid}: N_amm {n_amm} S {s_at}')
                u = out_pos[s_at[0]] - out_pos[n_amm[0]]
                entry.update({'N_amm': int(n_amm[0]), 'S': int(s_at[0]), 'u': u.tolist()})
            mol_info.append(entry)
        cats = [m for m in mol_info if m['kind'] == 'cation']
        res['systems'][sid] = {
            'source': f'results/stage1/{sid}/relax_fixedcell.out', 'source_md5': m_relax,
            'system_info_md5': m_info, 'spacegroup_label_in_system_info': info.get('spacegroup'),
            'cell_conventional_A': conv_atoms.cell.array.tolist(), 'max_dev_calc_cell_A': dcell,
            'max_dev_conv_cell_A': dconv, 'natoms_calc': len(prim), 'natoms_conv': len(conv_atoms),
            'symbols': sym, 'positions_A': out_pos.tolist(),
            'bonds': [(i, j) for i, j in bonds], 'molecules': mol_info,
            'n_cations': len(cats), 'n_anions': len(mol_info) - len(cats),
            'mean_u': np.mean([m['u'] for m in cats], axis=0).tolist(),
        }
        print(sid, len(prim), len(conv_atoms), 'molecules', len(mols), 'cations', len(cats), 'dcell', dcell)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, 'w') as f:
        json.dump(res, f, indent=0)
        f.write('\n')


if __name__ == '__main__':
    main()
