# VERIFY: track "descriptors" (independent verifier, 2 Dec 2026, ~23:15 IST)

**Verdict: READY-WITH-FIXES.** I recomputed all 93 values with my own code, and all 93 match the candidate file at row
precision. The three required fixes below are text defects only: broken protocol clauses in the level_of_theory field,
a wrong reference geometry in five notes, and a missing ERRATA statement. No value changes. After the fixes the lead
regenerates the rows, runs `--check`, and repeats the comparison in step 2 below.

## What was verified

**Object.** `candidate_rows.csv` (md5 f39666016ab26719d7c4138438398f83, 93 rows), `candidate_rows_map.json`
(e15573b4), the generators `struct_descriptors_s2.py` (47d32f65) and `make_descriptor_rows.py` (4d01937d), and
`out/hbonds_SI.csv` (2529e510). The builder's files are unchanged: md5s are the same before and after my work, and
summary.csv is still 624 lines with md5 15681bcc.

**Independent recomputation.** I wrote my own code and did not import, copy or run the builder's descriptor code.
- Where it ran: msi, `~/s2_20261202_verify/descriptors/` (new folder), Python 3.12.16, numpy 2.5.4, spglib 2.8.0.
- Inputs: 46 files staged from the Pi with rsync, and `md5sum -c` passed on msi for every one (the 5 relax_fixedcell.out,
  3 relax_optb88.out, 5 Hnorm_cell.xyz, 5 Hnorm.cif, 5 system_info.json, 8 gs.abi, the 5 optic JSONs of record,
  the 5 raw CIFs, summary.csv, and the candidate and builder outputs used for comparison).
- Scripts (md5 identical on msi and in a scratch folder on the controller):
  - `verify_desc.py` (4b02c4a7);
  - `extra_checks.py` (d03bd9cb);
  - `symcodes.py` (4e0246b0);
  - the row comparison `compare_rows.py` (8193a84a), which ran on the Pi in seconds on the pulled JSON.
- Outputs, pulled back with md5 checked on both ends: `verify_values.json` 5ad70c17, `extra_checks.json` 2f61ec04,
  `symcodes.json` ae6eb50e. They are on msi under `out/`. Total run time about 6 s on 1 core.

**How my method differs from the builder's.**
- Readers: my own QE-output parser (celldm(1) × the `crystal axes` block, final `ATOMIC_POSITIONS (crystal)`), my own
  xyz, gs.abi and CIF parsers, and my own CIF symmetry-operator parser.
- Structure: molecules from my own bond cut-offs, unwrapped by breadth-first search over images in [-2, 2]³.
- Cation axes: u = S − N(ammonium), where N(ammonium) is the N with 3 H, found by connectivity. The ring normal is the
  SVD normal of the 6 ring C. Q is diagonalised with eigh.
- Optics: the indicatrix is re-diagonalised from `re_eps`. d_ijk is built from the Voigt `d_pm_V` and checked against
  χ/2 (largest difference 0).
- Φ: in closed form, checked against a 20,000-direction Fibonacci average (agreement ≤ 1e-7).
- H-bonds: explicit search over all images with the D-9 strict criterion and the Bondi criterion.
- Network dimensionality: potentials on a spanning tree, then the rank of the cycle vectors, per component and for the
  union of components. The two agree in every case.
- Sheets: built from both all-atom and heavy-atom centroids.
- Published bonds: atom labels mapped from the raw CIFs by applying the symmetry operators and matching to the
  X-ray xyz. All atoms were labelled, with a 0.02 Å tolerance for heavy atoms. Each bond was then matched by exact
  atom identity and lattice image.

## Results of the checks

1. **Values: 93/93 identical at row precision; 0 mismatches.**
   - Full-precision agreement is within the 3.3e-10 the builder reports.
   - Closest rounding margin: SA_H2PO4 ⟨cos²(ring normal, n_α)⟩ = 0.7172499622, 3.8e-8 from the 0.71725 boundary,
     far larger than the 1e-10 agreement.
   - Key values I reproduced:

     | Quantity | Values |
     |---|---|
     | θ_p (°) | 58.5592 / 48.4292 / 76.2495 |
     | Φ | 0.586778 / 0.681054 / 0.307124 / 0 / 0 |
     | cos(F, K(d)) | −0.26299 / −0.18580 / −0.39401 (A8 2024-band tensor, ae795c50) |
     | Angle between ⟨u⟩ and the vector part w (°) | 8.687 / 21.486 |
     | S_ring | 0.920983 / 0.581255 / 0.409609 / 0.827694 / 0.504563 |
     | Strict H-bonds per cation | 5 / 7 / 6 / 5 / 5 |
     | Bondi H-bonds per cation | 6 / 7 / 7 / 5 / 5 |
     | Per anion (acc/don/donors) | 3/0/3, 5/2/5, 4/0/4, 3/0/3, 8/0/8 |
     | Bifurcated H per cation | 0 / 0 / 1 / 0 / 0 |
     | Network dimensionality | 3/3/3/0, 3/3/1/1, 3/3/2/0, 3/2/1/0, 3/3/0/0 |
     | Published bonds matched | 7/7, 5/6, 5/5, 5/6 |
     | Sheet order | SA_Cl 0.816383; SA_SO4 0 (6e-17), half-sheet 0.972046 |
     | N_cat (nm⁻³) | 4.1482 / 3.7621 / 3.9513 / 4.3780 / 4.5702 |

   - All 13 X-ray and optB88 sensitivity values also match.
2. **SI table `hbonds_SI.csv`: 79/79 rows reproduced.** Labels D/H/A, H···A and D···A agree to 1e-3 Å and the angle to
   0.1°; copies per cell and both criterion flags agree. I found no bond that the table lacks. The CIF-style symmetry
   codes of A agree for all 31 X-ray rows, and the optgeom and optB88 rows use the same codes as the X-ray rows.
3. **Published-bond findings confirmed.**
   - SA_ClO4 N2–H2C···O4 (2_655): 114.62° in optgeom and 118.82° in the X-ray geometry, so it fails the 120° cut. The
     model-only bond N2–H2B···O3 (2_755) has H···A 2.460 Å, D···A 3.186 Å, 126.3°.
   - SA_SO4 N2–H2B···O1 (7_565): optgeom 2.4996 Å and 118.01°. In the X-ray geometry it has 2.510 Å and 120.64°, so it
     passes the Bondi criterion and fails the strict one.
   - "22 of 24 published bonds" is correct: 7 + 5 + 5 + 5 of 7 + 6 + 5 + 6.
4. **Geometry identity.**
   - The final frame of relax_fixedcell.out equals both gs.abi files for every salt: cell ≤ 1.5e-7 Å, positions ≤ 7e-15 Å.
   - The X-ray xyz cell equals the relax cell to ≤ 4.3e-6 Å, and the optB88 cell equals the relax cell exactly.
   - spglib finds Cc, Pc, P2₁, Pccn (No. 56, the standard symbol of Pbnb) and Pbcn on the geometries of record. No row
     prints "Pccn".
5. **md5 of every cited file.** All 61 files in `cited_files` match on the Pi. The piserver copies of the JSON, SI CSV,
   independent-check JSON and cations CSV match the repository copies.
6. **Form.**
   - The header is byte-identical to summary.csv line 1, and all 94 lines end in CRLF (no bare LF or CR).
   - Every row has 9 fields, git_commit = PENDING_COMMIT, and date = 2026-12-02.
   - (system, quantity) pairs are unique, and none is in summary.csv L1–L624 or in the shg, linear, lf, pdos or
     literature candidate files.
   - The text contains no "vc-relax", "Pccn", "[PENDING", INTERIM, route-R, US-Delta or 10.0.3 input.
   - `make_descriptor_rows.py --check` gives CHECK OK and writes nothing (md5s unchanged).
7. **L-numbers.** All 24 cited L-numbers point to the intended rows: L88/89/91/94/95/97/100/101/103/104/106/109/110
   (stage-1 RMSD and H-bond rows), L169/172/180/183 (records), L191 (+2.41 %, MET) and L196 (+4.05 %, MET),
   L322/323/326, L349 and L544.
8. **Notes, numbers spot-checked.** All of these agree with my values:
   - N···S distances 5.994 / 5.999 / 6.000 Å;
   - angle of p to c: 88.36° and 2.58°;
   - p axis angles to n_α/n_β/n_γ;
   - Q eigenvalues;
   - largest ring out-of-plane distance;
   - indicatrix axis angles to a and c, and their 1064 → 532 nm rotation (0.08 / 0.55 / 0.68 / 0.00 / 0.00°);
   - \|K\|/\|d\| 0.9975 / 0.9882 / 0.9757;
   - max\|Im d\|/max\|Re d\| 0.0179 / 0.0122 / 0.0281;
   - w = (−0.7795, 0, −0.0918) at −173.28° and (−0.2438, 0, 0.4227) at 119.97°;
   - raw-d vector angles 5.76 and 16.69°;
   - dipolar and octupolar cosines and shares;
   - mean H···A and D···A by class;
   - densities 1.6202 / 1.6879 / 1.7890 / 1.5169 / 1.6790 g cm⁻³;
   - the SA_Cl sheet spacings 7.070 / 8.777 Å. The S ends of neighbouring sheets do face each other across the
     7.07 Å gap: S at 6.042 and 9.805 Å.
   - SA_SO4: half-sheets 1.040 Å apart (non-H centroids), N···S overlap 5.18 Å, inter-sheet gap 8.25 Å. The inversion
     centre inside a sheet is at (½, ½, ½), relating cations 3 and 7.
   - The optics geometry lies within 0.160 / 0.196 / 0.262 / 0.233 / 0.266 Å of the X-ray structure.
9. **Scope and S2_DEFAULTS.**
   - D-9: the four fixes are in place.
     - Only Cl⁻ is a Cl acceptor: Bondi count for SA_ClO4 is 16 → 14 bonds per cell.
     - SA_ClO4 uses the A8 tensor from L323.
     - SA_Cl and SA_SO4 are on the V4 axes. SA_Cl: n_α ∥ b, n_β ∥ c, n_γ ∥ a. SA_SO4: n_α ∥ b, n_β ∥ a, n_γ ∥ c.
     - The H-bond criterion is the strict one.
   - Other D-9 items:
     - CT axis N → S, with C(ipso)–C(ipso) as the check (0.40–0.85°);
     - p = ⟨u⟩ for point group m and b for P2₁, with the d vector-part check;
     - Bondi counts as a sensitivity;
     - the layer order is defined and flagged;
     - SA_Cl in the Pbnb setting;
     - geometry = the fixed-cell relax.
   - D-1: values come from full-precision sources. D-8: the SA_ClO4 SHG-tensor row (line 19) starts with NOT
     BAND-CONVERGED and cites L322.
   - No energetics. The structures are cited as the structure papers' measurements, with COD numbers and references
     matching `structures/expected_cells.csv`.

## Fixes required before append

**F1. Broken protocol clauses in level_of_theory (16 rows).**
- Rows (file lines): 15–18, 21–23, 26–28, 36–38, 41–43.
- Cause: `prot_clauses()` in `make_descriptor_rows.py` (l.240–245) splits the cited row's level_of_theory on "; "
  without regard to parentheses, then drops the second half of the split clauses.
- Example, line 15 (L180 protocol): "NC HSE scissor 0.0597507 Ha (1.6259 eV; nband_sum 924 (11 x nocc 84; k 5x5x4;
  PBE+D3(BJ) fixed-cell geometry at the X-ray cell)". Two parentheses stay open, nband_sum and k read as if they sat
  inside the scissor parenthesis, and these are lost:
  - "results/stage2/SA_NO3/scissor_nc.json)";
  - "all converged bands of the 1020-band EVK, nbdbuf 96)".
- The same happens for:
  - SA_H2PO4 (L169/L172): the scissor clause;
  - SA_Cl (L349): "nband 1796, 1632 converged to tolwfr)";
  - SA_SO4 (L544): "nband 2008, 1824 converged to tolwfr)".
- No existing summary.csv row has unbalanced parentheses in its level_of_theory (0 of 623).
- **Fix:** split only at depth-0 "; " and keep whole clauses, then assert that the parentheses balance in every
  level_of_theory, source_file and note.

**F2. Wrong reference geometry in the notes of the five optB88 sensitivity rows.**
- Rows (file lines): 84, 85, 90, 91, 93.
- The notes say "same atom order as the geometry of record (largest displacement 0.142 A, heavy atoms 0.075 A)" for
  SA_NO3, 0.225 / 0.130 for SA_ClO4 and 0.170 / 0.107 for SA_Cl.
- These are displacements from the **H-normalised X-ray structure**. The JSON says so:
  `geometries.optB88.atom_mapping.reference = "xray_Hnorm (same index)"`, and I reproduce 0.1419 / 0.0748,
  0.2251 / 0.1296 and 0.1699 / 0.1067 against the X-ray structure.
- Against the geometry of record (PBE+D3(BJ)) the displacements are 0.061 / 0.055, 0.107 / 0.107 and 0.186 / 0.186 Å.
- **Fix:** in `make_descriptor_rows.py` l.728, name the reference correctly ("as the H-normalised X-ray structure"),
  or quote both comparisons.

**F3. The ERRATA statement is never written (9 rows).**
- Rows (file lines): 17, 18, 19, 26, 27, 28, 31, 32, 33.
- `ERRTXT` is defined at `make_descriptor_rows.py` l.198 but used nowhere.
- Rows 17–19 restate the L169/L323 protocol with "PBE+D3(BJ) fixed-cell geometry at the X-ray cell", but L169/L323
  (like L172/L326, which rows 26–28 and 31–33 cite as their indicatrix rows) say "PBE+D3(BJ) vc-relaxed geometry".
- The correction itself is right: results/ERRATA.md (27 Nov), which I re-verified above (point 4).
- But the rows differ from the rows they cite without saying so. The sibling shg track (15 rows) and linear track
  (28 rows) cite `results/ERRATA.md (md5 9a75b375 …)` in the same situation.
- **Fix:** append ERRTXT, with the ERRATA md5, to these rows.

## Minor notes (optional)

- **m1. The N_cat notes use the QE cell volume.** The six-decimal value in the note comes from the QE-printed cell:
  V 482.13245 Å³ gives 4.148238 nm⁻³. The X-ray xyz/CIF cell (482.13253 Å³) gives 4.148237, and the
  `xray_Hnorm.cation_number_density_nm3` field in the JSON holds that value. The differences are ≤ 2.3e-6 nm⁻³ in
  all salts and the row values are identical, but a row named `_xray_cell` could take the xray field.
- **m2. "1.04 A apart" is a literal** in `make_descriptor_rows.py` l.712. It is correct (1.040 Å with non-H centroids),
  but it is better read from the JSON. Note also that the half-sheet separation depends on the centroid: with
  all-atom centroids the two SA_SO4 half-sheets are 0.006 Å apart (gaps 9.283 / 0.006 Å). This supports the
  "one interdigitated sheet" reading; the level_of_theory states non-H centroids, so the text is accurate.
- **m3. Sign wording of cos(F, K(d))** (rows 15, 17, 19 and the README). The notes call "the sign of the cation β along
  N → S" a convention. It is physics: the PySCF oriented-gas β_uuu is −91 embedded and +377 bare for SA_NO3 (not
  rows). Suggest: "the sign depends on the u = N → S convention, on the sign of the cation's β_uuu, and on the χ(2)
  sign convention of optic; |cos| measures the shape agreement".
- **m4. Row 16 sets the azimuth of w equal to the shg-track row** d_Kleinman_sym_vector_part_angle_from_a (−173.3°,
  which agrees), and quotes w with \|w\| = 0.785 pm/V. The shg track's `…vector_part_norm` is 0.6080 pm/V =
  √(3/5)\|w\|, the norm of the l = 1 tensor part. The two are consistent, and one clause would stop a reader seeing a
  mismatch.
- **m5. Optional for row 18:** the SA_H2PO4 vector-part angle is 18.8° with the nb14/nbs1288 tensor (A7; L243 is a
  band-extension point). This would quantify the sensitivity the note describes.
- **m6. Owner questions** in the README (SA_SO4 layer value, the published-bond wording, row count, sign of cos) are
  untouched. On the evidence, sheet = 0 with half-sheet 0.972 as a separate row is well founded: the half-sheets
  interleave, overlapping by 5.18 Å of a 5.76 Å N···S projection.

## Not verified

- The builder's run logs and timing files, beyond their md5s.
- The 17 Nov regression numbers, beyond the A7 table values quoted in the notes: 12 / 14 / 16 / 40 / 40 bonds per cell
  under the Bondi criterion, and cos −0.498. These agree with A7.
- The PySCF ‖F‖ cross-check (≤ 2.3e-12), which is README-only and not in any row.
