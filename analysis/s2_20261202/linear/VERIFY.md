# VERIFY: S2 linear track candidate rows (independent verifier, 2 Dec 2026)

**Verdict: READY.** All 94 candidate values were recomputed on a separate path, and every one matches the
candidate at the printed digits. No fix is required before the append. Section 6 lists optional note improvements.

Object checked: `analysis/s2_20261202/linear/candidate_rows.csv` (md5 f4c8b0a17e6918eb9408a85f561b65ee, 94 rows),
generator `make_linear_rows.py` (4a38455c), `lin1550_s2.py` (d9ca7c11), `out/lin1550_s2.json` (e67dc854), README.md.
Nothing in the repo, the archive, piserver or msi was changed. The only new repo file is this one.

## 1. How the values were recomputed (own code, no builder code imported)

- **Where it ran.** msi, `~/s2_20261202_verify/linear/`, conda python (numpy 2.5.4).
- **Inputs staged there:** 230 files, each md5-checked on msi against the Pi (`MD5SUMS.expected` c8442d6c: ALL OK).
  - 156 archived `*-linopt.out` files: 26 sets of 6 components. Each file's md5 also equals its entry in the archive
    `MD5SUMS*` (0 unconfirmed).
    - Production sets for all 8 systems.
    - The −/+0.3 eV sets of KDP_a, KDP_b, SA_NO3, SA_H2PO4 and SA_ClO4.
    - The band sets: SA_NO3 nbs462/693, SA_H2PO4 nbs506/759, SA_ClO4 nbs1012/1518, SA_Cl nbs1224, SA_SO4 nbs1368.
  - 74 repo files: every source in the README table, the eight `gs.abi`, and summary.csv.
- **Script:** `verify_linear.py` (md5 77ca5fb69a49d4bab53e1628e44b7b06). Output: `verify_out.txt` (2aa4cf56).
  - **Reading the files.** Own linopt parser: header component / scissor / broadening, and the Re and Im eps sections.
  - **Tensor.** Linear interpolation in ω at E = 1239.84198 eV nm / λ; static = the first grid point, 0.008163416 eV.
    The 3×3 tensor is built from the six files, and components forbidden by the point group are set to 0. The largest
    forbidden value read was 1.4e-25.
  - **Principal values.** `numpy.linalg.eigh`; n_i = √ε_i and Δn = n3 − n1.
  - **Axes.** Unit vectors, largest component positive; angle from +z toward +x folded into (−90, 90].
  - **Angle of c.** Parsed directly from each monoclinic `gs.abi` rprim: SA_NO3 −17.039°, SA_H2PO4 −11.067°,
    SA_ClO4 −3.716°. These equal the JSON `conventional_lattice_A` values and the notes.
  - **Lattice rows.** The eps_ion tensors were read from the phonon JSONs:
    - KDP: `lattice_term[λ].eps_ion_diag`, with ω = 10^7/λ cm⁻¹ asserted;
    - salts: `lattice_term_full.eps_ion_λ.tensor`, full 3×3 including xz.
- **Second script:** `verify_refs.py` (9b7e5db7; output `verify_refs_out.txt` 8f9e0c63). It checks every `L<n>` the
  candidate rows cite against summary.csv.
- **Builder's `--check`.** Run once on the Pi (`python3 -B … --check`), for reproducibility only: "check OK". The md5s
  of candidate_rows.csv, the map and the README were unchanged afterwards.

## 2. Results

| Group | Rows | Result |
|---|---|---|
| Principal n, Δn (546 / 1550 / static), IPA ε∞ principal | 1–66 | 66/66 equal. The linopt tensors equal the JSON-of-record `re_eps` at 1064/532/546/static: max \|ΔT\| 1.4e-25, max \|Δn_i\| 4.4e-16. The 1550 nm blocks equal `lin1550_s2.json` (≤ 2.2e-16), item 3.6 `lin1550.json` for SA_NO3 (0.1851369124, identical) and `optic_hse_lin1550.json` for SA_Cl / SA_SO4 (identical). |
| Notes of rows 1–66 | 66 | Checked as strings: the 7-decimal n, principal ε, Cartesian Re ε (incl. xz), Δn to 7 decimals, max \|Im ε_ii\|, axis vectors and angles (from +z and from c), and the angle of c. 0 mismatches. |
| Δn + lattice term, 1064 / 532 nm (ar1083 / A8 base, D-2) | 67–76 | 10/10 equal. KDP_a 0.0423549 / 0.0504388 (term −0.0089067 / −0.0021314). KDP_b 0.0295279 / 0.0370965. SA_NO3 0.1876298 / 0.2049466. SA_H2PO4 0.1425401 / 0.1561575. SA_ClO4 0.1303062 / 0.1479193. The notes' n_xyz / principal-n before → after and the n3 axis angles with the lattice term (+45.54, +45.37, +38.42, +38.39, −26.61, −26.03°) were also reproduced. |
| Scissor −/+0.3 eV on Δn(1064) | 77–81 | 5/5 equal. KDP_a +2.1321/−2.0376, KDP_b +1.8586/−1.7886, SA_NO3 +4.0739/−3.7180, SA_H2PO4 +3.9806/−3.6166, SA_ClO4 +5.1449/−4.6098 %. The linopt header scissors are 0.3 eV (0.0110247 Ha) either side of the NC value, with equal broadening. The 532 nm / static triples and axis rotations (≤ 0.204°) in the notes also match. |
| Band rows | 82–94 | 13/13 equal. HANDOVER rule (relative to the smaller count): SA_Cl 0.4970/0.4876 %, SA_SO4 0.4273/0.4176 %, SA_NO3 0.1020/0.0990 %, SA_H2PO4 0.1042/0.1014 %, SA_ClO4 0.0196/0.0190 %. dΔn(1064): −0.0016047, −0.0002687, −0.0001755, −0.0001588, −0.0000059. Doublings (relative to the larger count): −0.4539, −0.5491, −0.0278 %. The band sets have the same scissor and broadening as production. The per-component values and the 532 / static entries in the notes match. |

Format checks:
- The header equals summary.csv line 1; 95 CRLF records with no bare LF; 9 fields per row.
- git_commit is `PENDING_COMMIT` and date `2026-12-02` in all 94 rows.
- All 94 (system, quantity) keys are new to summary.csv and unique. There is no key overlap with the pdos, shg or lf
  candidate files.
- The text is pure ASCII, with no 'vc-relaxed', no INTERIM and no stale 'NOT TESTED'.

Citations:
- All 49 cited (repo file, md5 prefix) pairs match, as do the 8 archive MD5SUMS prefixes.
- The optic binary hashes c038e3cd / f311c739 are those of the rows of record.
- 50 distinct L-numbers are cited. All point to the intended rows, and all 50 row values quoted after an L-number equal
  summary.csv (verify_refs: 0 to review). The GONOGO cells quoted (0.04235, 0.02952, 0.18763, 0.14254, 0.13031) equal
  GONOGO_TABLE.csv.

## 3. Frames and directions

- **Orthorhombic and KDP systems.** The axis names were checked against the diagonal Re ε:
  - KDP_a: n1 z(c), n2 x(a_o), n3 y(b_o).
  - KDP_b: n1 z, n2 x, n3 y (in-plane pair 6e-5 apart, exact Cartesian axes by symmetry).
  - SA_Cl: b < c < a, as the L349 note.
  - SA_SO4: b < a < c, as the L544 note.
  - KDP_c: ε_xx = ε_yy exactly, so n_e is along z.
- **Monoclinic salts.** The y eigenvector is ±b in every block. The in-plane vectors and angles agree to the printed
  digits.
- **Lattice-term frame.** The QE ph.x tensors use the same frame as the ABINIT optic and DFPT tensors, including the
  sign of xz: QE ε∞ xz +0.26970 / +0.18592 / −0.17954 (L307 / L237 / L274) against ABINIT DFPT +0.26806 / +0.18417 /
  −0.17793 (L206 / L145 / L176). So adding eps_ion to Re ε_el needs no rotation.
- **KDP lattice definition.** The per-axis definition used for KDP equals the principal-value one, since both tensors
  are diagonal. For the salts the principal values of the full tensor are used, as L370 / L389 / L347.

## 4. Defaults and scope

- **D-1.** Values come from full precision and are rounded once, at the decimals of comparable rows:
  - 5 decimals for n, Δn and ε (as L167 and L62);
  - 1 decimal in % for the scissor rows (L353 / L548);
  - 5 decimals for dΔn (L354 / L549);
  - 2 decimals in % for the doubling rows (L191 / L196 / L322).
  - The go/no-go cell built from rounded inputs (KDP_b 0.02952) is given in the note next to the new value 0.02953.
- **D-2.** Every lattice row is on the ar1083 / A8 Δn of record.
  - KDP_b is 0.02953, as D-2 asks.
  - KDP_a's term was recomputed on the ar1083 base (−0.008907 against L286's route-R −0.00891), and this is stated.
- **D-6.** All 11 KDP_c rows begin with "SI ONLY".
- **D-9 geometry label.** SA_H2PO4 and SA_ClO4 say "fixed-cell relaxed geometry at the X-ray cell (ERRATA)". The other
  systems use their record wording.
- **Superseded inputs.** None is used as a source: no route-R, INTERIM or US-Δ value, and no 1012-band SHG.
  Route-R values appear only in notes, as named comparisons.
- **Scope.** Optics only: no energetics, no proton-transfer content. Structures appear only as COD / CIF identifiers.

## 5. Value mismatches

None.

## 6. Minor notes (optional, none blocks the append)

1. **Cross-reference the SA_Cl / SA_SO4 band rows.** Rows 82–85 (1224→1632, 1368→1824) do not cite L354 / L549.
   - Those rows are the 816→1632 / 912→1824 doubling rows (−0.00853 / −0.00346) with the never-adopted V4-draft "FAIL".
   - The two sets are not in conflict (different steps, and the L354 / L549 notes already quote −0.00160 / −0.00027 and
     ruling 2A).
   - One clause such as "the doubling 816→1632 is row L354 (V4-draft limits, not adopted)" would spare a reader of
     summary.csv the apparent PASS / FAIL clash.
2. **KDP band-convergence caveat.** No KDP row (KDP_a, KDP_b, KDP_c) says how its band convergence stands.
   - The true statement: not tested on the ar1083 route; nband_sum = F11 from the route-R KDP_c band series (L57 / L68:
     Δn(1064) 0.05463 → 0.05455, 320 → 440); see the note of L197.
   - It is worth adding at least to the KDP lattice (67–70) and scissor (77–78) rows, which feed the KDP benchmark and
     the error budget.
3. **The candidate is more precise than L371.** Row 72 gives the SA_NO3 532 nm n3 axis with the lattice term as
   +45.37° (full precision 45.3748°); the L371 note says 45.38°, a double rounding of the phonon JSON's 45.375.
4. **Full-precision value for row 94.** Row 94 (SA_ClO4 dΔn 1518→2024, value −0.00001) sits at the rounding floor
   (full −0.0000059), and its note gives no full-precision value. Adding "−0.0000059" would help.
5. **The six polar-salt ×1.333 rows (89–94).** These additions are correct. Keeping them is the owner's choice.
   - They are relative to the smaller band count, as band_check_linear.json.
   - The other convention would change the third decimal of the HANDOVER-rule rows (e.g. SA_Cl 0.497 → 0.495). Each
     note states its convention.
6. **IPA ε∞ rows give principal values.** The DFPT ε∞ rows are Cartesian (xx/yy/zz/xz). A component-by-component
   IPA-vs-DFPT table would need the Cartesian IPA values, which are only in the notes.
7. **Cross-track.** The lf track's KDP LF % rows quote the IPA static Δn 0.05084 / 0.03825 / 0.04783 from the JSON.
   These become rows here (`Delta_n_static_IPA_production_ar1083`); the values agree, and the lead may point those
   notes to them after the append.
8. **"Pccn" in the SA_Cl LOTs.** It appears only as "spglib standard symbol Pccn", next to the CIF's Pbnb setting
   (copied from L349). That is fine in summary.csv; the paper text uses Pbnb (D-9).

## 7. Reproduce

1. On msi: `cd ~/s2_20261202_verify/linear && md5sum -c MD5SUMS.expected && /data/miniforge3/envs/py/bin/python -I
   verify_linear.py && /data/miniforge3/envs/py/bin/python -I verify_refs.py`.
2. Expect `FAILS 0` and "0 to review".
3. Copies of both scripts were kept in a scratch folder on the controller. msi has no backup of its own, so copy them if they
   are to be kept.
