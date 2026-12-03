# Ordered structural models

Record here every structure that is NOT a direct COD download: what was changed, why, and the source.

## KDP (KH2PO4): three ordered models (HANDOVER Stage 0.6, PLAN.md §6.6)

These are models, not COD entries. `scripts/build_kdp_models.py` builds all three from untouched COD CIFs in
`structures/raw/` (md5s in `structures/raw/md5sums.txt`). No coordinates were typed by hand. Every number below is in
`kdp_models.json`, which the script writes, unless another source is named.

```
python3 -I scripts/build_kdp_models.py           # writes the files below and kdp_models.json; exit 1 if a check fails
md5sum -c structures/raw/md5sums.txt
```

| File | Content |
|---|---|
| `KDP_a_Fdd2.cif`, `.extxyz`, `_primitive.extxyz` | (a) ferroelectric Fdd2, H ordered as published |
| `KDP_b_ice.cif`, `.extxyz` | (b) ice-rule ordered H in the 295 K I-42d cell (P2₁2₁2₁). Not centred, so no separate primitive file |
| `KDP_c_midH.cif`, `.extxyz`, `_primitive.extxyz` | (c) paraelectric I-42d, H at the O···O midpoint |
| `kdp_models.json` | Sources, md5s, checks, the ice-rule enumeration, frames and the Fdd2→tetragonal rotation |

### Sources (downloaded from COD on 28 Oct 2026)

| Role | File (md5) | Reference | What the CIF holds |
|---|---|---|---|
| (i) room temperature, tetragonal | `structures/raw/9010000.cif` (`d0c9c8bb49e49f698decc5300c144b52`), https://www.crystallography.net/cod/9010000.cif | Nelmes, Meyer & Tibballs, *J. Phys. C* **15**, 59–75 (1982), doi:10.1088/0022-3719/15/1/005 | I-42d, a = 7.4521, c = 6.974 Å, T = 295 K. K, P and O fully occupied. H sits on a general site with occupancy 0.5, so there are two half-sites per O–H···O bond, 0.367 Å apart (O–H 1.066 Å). The CIF does not state the radiation |
| (ii) ferroelectric, ordered H | `structures/raw/1008193.cif` (`bbdc427163a379947a8e54d9ccb73fa0`), https://www.crystallography.net/cod/1008193.cif | Levy, Peterson & Simonsen, "Neutron diffraction study of the ferroelectric modification of potassium dihydrogen phosphate", *Phys. Rev.* **93**, 1120–1121 (1954), doi:10.1103/PhysRev.93.1120 | Fdd2, a = 10.53, b = 10.44, c = 6.90 Å, all sites fully occupied, R = 0.059. The coordinates are in a non-standard origin ("F d d 2 S"), and the CIF's own operator list matches them. The CIF gives no DOI and no temperature |

- **Bibliography check:** author order, title, pages and year of both DOIs were checked against Crossref on 28 Oct 2026
  (api.crossref.org/works/&lt;doi&gt;). COD 1008193 lists the authors as Peterson, Levy, Simonsen; Crossref gives Levy,
  Peterson, Simonsen.
- **Temperature of (ii):** the AMCSD copy of the same paper (COD 9009237, https://www.crystallography.net/cod/9009237.cif)
  notes "sample at T = 113 K".
- **COD search:** a formula search for "H2 K O4 P"
  (https://www.crystallography.net/cod/result?formula=H2%20K%20O4%20P&format=json, 28 Oct 2026) returned 22 entries.
  These were not used:

| COD | Why not used |
|---|---|
| 9009237 | AMCSD copy of Levy et al. 1954. It lists the standard Fdd2 operators but keeps the non-standard-origin coordinates. Expanded, it gives O–O 1.476 Å and P–O contacts of 2.78 Å, which is not KDP. Its H z is also 0.1335, against 0.1355 in COD 1008193 (a 0.014 Å difference) |
| 1008175 | Same paper, but no H atoms |
| 9007430, 9007431 | Frazer & Pepinsky 1953 (116/126 K): H not located (O and O–H appear as half-occupied pseudo-atoms) |
| 9009999 | Nelmes et al. 1982 at 127 K, not room temperature |
| 7020834–7020842 | Cai & Katrusiak 2013: high pressure, 0.21–2.28 GPa |
| 1530416, 1539762 | a = 7.34 and 7.278 Å, far from the ambient 7.45 Å |
| 1010458 | West 1930: an early X-ray study with H placed at the bond midpoint (8d), not refined; superseded by (i) |
| 1010576 | Hassel 1925: O and H are dummy sites (−1, −1, −1) with no coordinates |
| 3500142 | Monoclinic P2₁/c polymorph |
| 9007582 | Baur 1973, doi:10.1107/S0567740873007454, a P2₁2₁2₁ reconstruction of the local environment in paraelectric KDP. With its own operators it gives O···O 2.28/2.61 Å and breaks the ice rules. An origin shift makes it plausible, but more than one shift works, so it was not used, not even as a cross-check |

- **Reproducing the rejections:** download the file to a scratch folder and run
  `python3 -I scripts/build_kdp_models.py --diagnose FILE.cif`.

### The models

Space groups are from spglib at symprec 10⁻³ Å, and they are the same at 10⁻² Å. Distances are from the built cells.

| Model | Space group | Atoms, conventional / primitive | P–O (Å) | O–H / H···O (Å) | O···O (Å) | Ice rules | Cell |
|---|---|---|---|---|---|---|---|
| (a) `KDP_a_Fdd2` | Fdd2 (43), mm2 | 64 (F) / 16 | 1.525, 1.562 | 1.068 / 1.432 | 2.499 | yes | 10.53 × 10.44 × 6.90 Å (113 K) |
| (b) `KDP_b_ice` | P2₁2₁2₁ (19), 222 | 32 (P) / 32 | 1.540 | 1.066 / 1.429 | 2.494 | yes | 7.4521 × 7.4521 × 6.974 Å (295 K) |
| (c) `KDP_c_midH` | I-42d (122), -42m | 32 (I) / 16 | 1.540 | 1.247 / 1.247 | 2.494 | n/a (symmetric bridge) | 7.4521 × 7.4521 × 6.974 Å (295 K) |

- **Composition:** every model is K4P4O16H8 per 32 atoms.
- **Density:** the volume per formula unit is 94.82 Å³ for (a) and 96.82 Å³ for (b) and (c), so (a) is 2.1 % denser.
- **d components allowed by symmetry:** found by group-averaging over each model's spglib operations.
  - (a): d15, d24, d31, d32, d33, in the Fdd2 frame.
  - (b) and (c): d14, d25, d36, in the tetragonal frame.
  - The primitive extxyz files give the same components as their conventional cells, which confirms that they share
    the conventional frame.

#### (a) Ferroelectric Fdd2, as published

- **Construction:** COD 1008193 is expanded with its own operator list (64 atoms). Nothing is changed.
- **Ice rules:** they hold, with two H per PO4 and one H per O–H···O bond.
- **Proton pattern:** every H lies within 0.099 Å of a half-site of the 295 K structure, namely those of ice
  configuration `00001100`. That configuration is in the Fdd2 class of the enumeration under (b), in which every PO4
  has both H on its upper (or both on its lower) O pair.
- **Precision:** this is a 1954 study, and the two COD copies differ in H z by 0.014 Å. Stage 1 relaxes all atoms at
  this fixed cell.

**Frame and rotation to the tetragonal frame.** Model (a) is written with x ∥ a_o, y ∥ b_o and z ∥ c, where a_o and
b_o are the Fdd2 axes. The rotation was fixed by fitting model (a) onto the 295 K I-42d framework of COD 9010000:

- **Candidates:** eight proper settings were tried. The tetragonal a axis was put along each of ±(a_o+b_o)/2 and
  ±(a_o−b_o)/2, with the polar axis kept or reversed.
- **Fit:** fractional coordinates were compared in the Nelmes metric, allowing every P-site origin.
  - The four settings at θ = −44.75° or 135.25° fit, with a heavy-atom RMSD of 0.044 Å.
  - The four at θ = +44.75° or −135.25° do not, with an RMSD of 1.000 Å; they are the inverted framework.
  - The two sets differ by 90°, which reverses the sign of d36 and d14. The four fitting settings differ only by E, C2x,
    C2y and C2z, which leave d36 and d14 unchanged.
- **Chosen setting:** θ = −45°, with the polar axis along +z.
  - The angle is rounded from 44.75° because a_o ≠ b_o; the two tetragonal axes of the Fdd2 cell are 90.49° apart.
  - In this setting x_t ∥ a_o − b_o and y_t ∥ a_o + b_o. Equivalently, a_o ∥ [110] and b_o ∥ [−110] of the tetragonal
    cell.

```
R = [[ 1/√2, -1/√2, 0],      rows: x_t, y_t, z_t written in the Fdd2 Cartesian frame
     [ 1/√2,  1/√2, 0],      v_t = R v_o
     [ 0,     0,    1]]      d_t[i,j,k] = R[i,l] R[j,m] R[k,n] d_o[l,m,n]
```

- **Resulting tensor in the tetragonal frame**, from the Fdd2-frame components (checked numerically with a random mm2
  tensor):
  - d36,t = (d31 − d32)/2;
  - d14,t = d25,t = (d15 − d24)/2;
  - d31,t = d32,t = (d31 + d32)/2;
  - d15,t = d24,t = (d15 + d24)/2;
  - d33,t = d33.
- **Comparison with d36 of KDP:** use d36,t.

#### (b) Ice-rule ordered H in the room-temperature I-42d cell

- **Construction:** the 40 sites of COD 9010000 are expanded. The two half-sites of each bond are paired; there are
  8 bonds, with sites 0.367 Å apart.
- **Enumeration:** every one of the 2⁸ = 256 ways of keeping one H per bond was tried. The 18 choices that obey the ice
  rules (two H per PO4, one per bond) were classified with spglib. Classes are orbits under the 16 operations of I-42d,
  so the members of a class are domain states of one ordering.

| Class | Point group | Polar | Configurations | Proton pair on each PO4 | Σ unit vectors P→O(H) per cell |
|---|---|---|---|---|---|
| Fdd2 (43) | mm2 | yes | 2 | both on the upper or both on the lower O pair | (0, 0, 4.56) |
| P2₁2₁2₁ (19) | 222 | **no** | 4 | one upper, one lower O ("lateral") | (0, 0, 0) |
| Cc (9) | m | yes | 4 | lateral | (−1.60, 1.60, 0) |
| P2₁ (4) | 2 | yes | 8 | lateral | (0, 1.60, 0) |

- **Background:** the split of the six ice-rule H2PO4 configurations into two with a dipole along c and four with a
  dipole perpendicular to c goes back to Slater, *J. Chem. Phys.* **9**, 16–33 (1941), doi:10.1063/1.1750821 (checked
  against Crossref). The labels "polar" and "lateral" are ours.
- **Selection rule (coded in the script):** take the ice-rule class that is non-polar and has the highest point-group
  order. That is P2₁2₁2₁, and within it the first configuration in enumeration order, `01010110`. The other three are
  its domain states.

**Why P2₁2₁2₁:**

1. **Ice rules:** it obeys them, as HANDOVER 0.6 asks.
2. **Non-polar:** like the paraelectric phase whose d36 is the benchmark. The Fdd2 class repeats model (a)'s ordering,
   and Cc and P2₁ are polar with lower symmetry.
3. **Same tensor form as -42m:** its 2₁ axes lie along the tetragonal a, b and c (every spglib rotation is diagonal).
   - Point group 222 is a subgroup of -42m, so only d14, d25 and d36 are non-zero, and d36 is read directly in the
     tetragonal frame.
   - d14 and d25 need not be equal. Their difference is one measure of the ordering effect.
4. **Brackets the configuration types:** every PO4 in (b) has a lateral proton pair, and every PO4 in (a) a polar one.
   The two models therefore cover both kinds of ice-rule configuration. The spread in d between (a) and (b) estimates
   how much the KDP reference depends on the H ordering. PLAN.md §6.6 requires "≥ 0.3 × KDP" against both.

**Details of (b):**

- **Atom positions:** heavy atoms and the kept H sites are exactly as published. The ordering lowers the symmetry, so
  the Stage 1 fixed-cell relaxation can move the heavy atoms within P2₁2₁2₁.
- **Cell:** the ordering removes the I-centring translation. The 32-atom cell is therefore primitive, as spglib's
  find_primitive also gives.
- **Frame:** x ∥ a, y ∥ b, z ∥ c of the tetragonal cell, so R is the identity.
- **Energy:** which of the (a) and (b) orderings is lower in energy at the 295 K cell is not known. Neither model's role
  depends on it.

#### (c) Paraelectric I-42d with H at the bond midpoint

- **Construction:** heavy atoms come from COD 9010000. Each H is placed at the midpoint of the two O atoms of its bond.
  This is Wyckoff 8d (x, 1/4, 1/8) of I-42d (spglib), with O–H = O···O/2 = 1.247 Å on both sides.
- **Offset from the experimental sites:** the mean of the two half-sites lies 0.006 Å from this point, on the same
  2-fold axis, because the measured O–H···O bond is slightly bent.
- **Same model type as:**
  - Jia et al., *RSC Adv.* **10**, 26479 (2020), doi:10.1039/d0ra03136d. Their PBE-relaxed P-KDP has H–O ≈ 1.21 Å
    (`reference/plan_research_2026-10-28/plan_literature_result.json`).
  - Materials Project mp-696752, with O–H 1.259/1.259 Å (`reference/plan_research_2026-10-28/q_beyond_ipa_result.json`).
- **Differences from those models:** our start is the 295 K experimental cell, not their relaxed geometries. A
  symmetry-preserving fixed-cell relaxation keeps H on the 2-fold axis and optimises only its x coordinate.
- **Primitive cell:** 16 atoms.
- **Frame:** tetragonal, so R is the identity.

### Frames and primitive cells

- **Conventional cells:** written as CIF (P1, 6-decimal fractional coordinates, occupancy 1, provenance in the comment
  header) and as extxyz. Both were read back with ASE (and the CIF with gemmi) and agree to better than 10⁻⁸ Å.
- **Primitive cells:** written as extxyz only. Their lattice vectors are in the conventional Cartesian frame:
  - F: (b+c)/2, (a+c)/2, (a+b)/2;
  - I: (−a+b+c)/2, (a−b+c)/2, (a+b−c)/2.
  A tensor computed on a primitive file is therefore already in the conventional frame. For (a) it still needs R.
- **Why no primitive CIF:** a CIF stores only cell parameters, and readers rebuild the cell with a ∥ x. That would
  silently change the frame.
- **system_info.json:** `make_inputs.py` writes the frame as "x||a, y in ab-plane". For a primitive extxyz that
  statement is wrong; use the frames given here.

### Caveats for input generation (not changed here; `scripts/make_inputs.py` belongs to another task)

1. **X–H normalisation:** `make_inputs.py` sets every X–H to the neutron-normalised value (O–H 0.983 Å) by moving H
   along its shortest bond.
   - (a) and (b): this shortens the measured O–H of 1.07 Å by about 0.08 Å before relaxation.
   - (c): both O atoms are 1.247 Å from H, inside the script's 1.3 Å search radius. H would be moved to 0.983 Å from
     whichever O wins on rounding noise, which destroys the I-42d midpoint model.
   - **Needed:** an option to skip the normalisation for KDP.
2. **ABINIT `chkprim`** (PLAN.md §6.1): use the 16-atom primitive extxyz files for (a) and (c). For (b) the 32-atom cell
   is already primitive.
3. **Temperatures:** model (a) uses the 113 K Fdd2 cell; (b) and (c) use the 295 K cell. That matches PLAN.md §6.6
   ("Fdd2 from COD"; the ice-rule and midpoint models in the I-42d cell).
