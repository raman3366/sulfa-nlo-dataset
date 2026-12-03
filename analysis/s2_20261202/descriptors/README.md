# S2 track "descriptors": structural descriptors of the five salts (2 Dec 2026)

## Scope

This track makes candidate `results/summary.csv` rows for the HANDOVER Stage-4 structural descriptors of the five
4-sulfamoylanilinium salts (SA_NO3, SA_H2PO4, SA_ClO4, SA_Cl, SA_SO4). There are no KDP rows and no energetics.

- **Authority:**
  - decision S2-2 ("yes", `reports/decisions/2026-12-02_S2_start.md`);
  - definitions D-9 of `reports/s2_20261202/S2_DEFAULTS.md` (approved S2-5);
  - inputs from inventory A7 (`reports/s2_20261202/inventory/A7_descriptor_inputs.md`, md5 c9a7b71a).
- **Compute:** post-processing of archived geometries and optic JSONs only, no new DFT. Python ran on piserver (one
  process at a time). The Pi did orchestration and light checks.
- **Not done here:** nothing is appended to summary.csv and nothing is committed. The rows carry `git_commit =
  PENDING_COMMIT`.

**Result:** 93 candidate rows in `candidate_rows.csv`, md5 0e63edb69fdf804b2575926eb6784d6f. The rows are listed in the
row-list section below. This is the version after the verifier's fixes (`VERIFY.md`, section "Fixes after VERIFY.md"
below). It replaces md5 f39666016ab26719d7c4138438398f83; text changed, no value changed.

## Files

### This folder (repository)

| File | md5 | What |
|---|---|---|
| `struct_descriptors_s2.py` | 47d32f6580992eca40175e7a92a796f5 | The descriptor script: an S2 rewrite of `analysis/quality_2026-11-17/struct_descriptors.py` (c56b3c7d, kept unchanged) with the four D-9 fixes. |
| `check_descriptors_independent.py` | d5b941327b259f5393d3b58c611f840f | Independent checker. It shares no code with the script (details under Checks run). |
| `stage_and_run.sh` | b6c5f2e47104eaef2af4da16aff5afd5 | Steps `stage` / `run` / `check` / `pull`: an rsync mirror on piserver, md5 on both ends, outputs pulled back with md5. |
| `make_descriptor_rows.py` | 846efda47f6c9e80d3122d9d67513723 | Row generator (stdlib only). Options `--root`, `--check`, `--commit HASH`, as `shg/make_rows.py`. |
| `candidate_rows.csv` | 0e63edb69fdf804b2575926eb6784d6f | The 93 rows. Header = summary.csv line 1, CRLF, date 2026-12-02, git_commit PENDING_COMMIT. |
| `candidate_rows_map.json` | 556bd5af55f50f3ec4b7160055e5fe71 | Row → JSON field of each value, plus every cited file with its full md5. |

### `out/` (pulled from `piserver:/data/work/s2_20261202/descriptors/out/`; `MD5SUMS.piserver` checked on the Pi)

| File | md5 | What |
|---|---|---|
| `struct_descriptors_s2.json` | 451766a38c5945e29a6a7db957685634 | All descriptors, 3 geometries, both H-bond criteria, input md5s, geometry checks, 17 Nov regression. |
| `hbonds_SI.csv` | 2529e5105e032299b0f8a0e276ab81df | **SI table (manuscript S7).** Symmetry-unique N/O–H···A bonds per salt and geometry. Columns: CIF labels, CIF-style symmetry code of A, D–H, H···A, D···A, angle, copies per cell, per cation, a flag for each criterion, and the published values where matched. |
| `cations_s2.csv` | c606924ad597bbda27410008d1d2785a | Per-cation u, ring normal, centroid, check angle. |
| `struct_descriptors_s2.txt` | e04b323246f174352c533ba3e3072327 | Human-readable summary. |
| `independent_check.json` | 46cb60e20da83aeaf00387b6f9a85069 | 503 comparisons, verdict PASS. |
| `*.log`, `*.time` | see `MD5SUMS.piserver` | Run logs. The descriptor run took 11 s wall and 112 MB RSS. |

The piserver work folders `mirror/`, `out/` and `dev/` (development runs) are left in place; nothing was deleted.

### Sources (md5 as recorded in the JSON `inputs` and re-verified by the row generator)

**Geometry of record ("optgeom")** is the final frame of `results/stage1/<ID>/relax_fixedcell.out`:

| Salt | relax md5 | Optics chain gs.abi | systems/ gs.abi |
|---|---|---|---|
| SA_NO3 | 2ce0cff2 | 99af1775 | — |
| SA_H2PO4 | 1e45efc9 | 77f05e7e | — |
| SA_ClO4 | d88d65da | `stage_a/nb22` d996f280 | 646bcff3 |
| SA_Cl | ba8fe6ad | `stage_v4/nb6` 1a455a19 | 5d38950f |
| SA_SO4 | 9533fb95 | `stage_v4/nb6` 5c918425 | e610c0ab |

- The final frame equals both gs.abi files: cell ≤ 1.5e-7 Å with alat = celldm(1), positions ≤ 5e-16 Å, same species
  order. So the descriptors describe exactly the structure the optics used.
- ERRATA (27 Nov) applies: "vc-relaxed" in the LOT of L169/L172/L323/L326 is wrong. The nine rows that restate the
  protocol of those rows say so and cite `results/ERRATA.md` (md5 9a75b375); see F3 below.

**Sensitivity geometries:**
- X-ray, H-normalised: `systems/<ID>/00_structure/<ID>_Hnorm_cell.xyz`. md5s: SA_NO3 88f84b94, SA_H2PO4 82475c93,
  SA_ClO4 35086169, SA_Cl 05bd79d2, SA_SO4 22c58007.
  - Checked equal to `<ID>_Hnorm.cif` (fractions ≤ 1.2e-9).
  - Checked against the calc_lattice (≤ 4e-11 Å) and the chain gs cell (≤ 4.4e-6 Å).
- optB88-vdW: `results/stage1/<ID>/relax_optb88.out`, converged for SA_NO3 (9eefe38a), SA_ClO4 (bcad4039) and SA_Cl
  (d3acad9e). There is none for SA_H2PO4, and the SA_SO4 relax did not converge.

**Indicatrix and d tensor (optic JSONs of record):**

| Salt | JSON | md5 | Rows |
|---|---|---|---|
| SA_NO3 | `production_ar1083/optic_hse_analysis.json` | 81730d4e | L183 / L180 |
| SA_H2PO4 | `production_ar1083/optic_hse_analysis.json` | 0c13fb5e | L172 / L169 |
| SA_ClO4 | `a8_ar1083/optic_hse_nbs2024_analysis.json` | ae795c50 | L326 / L323 (A8 2024 bands; never the 1012-band production file) |
| SA_Cl | `msi_reruns_ar1083/optic_hse_analysis.json` (V4) | e85efcea | L349 |
| SA_SO4 | `msi_reruns_ar1083/optic_hse_analysis.json` (V4) | c6a6cf81 | L544 |

The generator asserts that each JSON is the source of its row and that Δn(1064) reproduces the row value.

**Structure-paper CIFs** (`structures/raw/`) supply atom labels, symmetry operators and the published `_geom_hbond`
lists:

| Salt | CIF | md5 | Published N/O–H···A list |
|---|---|---|---|
| SA_NO3 | 1577091 | 76c50416 | none |
| SA_H2PO4 | 2239894 | 7b85a519 | yes |
| SA_ClO4 | 2238404 | 04190d7c | yes |
| SA_Cl | 2226098 | 58eb262f | yes |
| SA_SO4 | 2237608 | 3c6813ad | yes |

**Helpers and other inputs:**
- Helpers: `scripts/optic_analysis.py` f0726aba (`read_abinit_structure`, `point_group`) and `scripts/optics_tools.py`
  1196a3fe (`powder`, used only for the 17 Nov Φ quadrature check).
- `systems/<ID>/system_info.json` gives the frame.
- The 17 Nov output `analysis/quality_2026-11-17/struct_descriptors.json` (f3e19b97) is used for regression only.
- `results/summary.csv`: the first 624 lines, md5 15681bcc.

## Definitions and formulas (D-9)

**Frame.** x ∥ a, y ∥ b, z = x × y. Every tensor and direction in the rows uses this frame.
- SA_NO3 is calculated in the C-centred primitive cell, written in the same frame.
- SA_Cl uses the CIF's Pbnb setting: a 7.4608, b 7.7278, c 31.694 Å, never "Pccn".
- For SA_Cl and SA_SO4, z ∥ c.

**Cation geometry.**
- CT axis u = unit(S − N(ammonium)), where N(ammonium) is the N with three H.
- Check axis: C(ipso-N) → C(ipso-S). The angle between the two axes is a row.
- Ring normal: the least-squares-plane normal of the six ring C.

**Polar reference p.**
- Point group m (Cc, Pc): p = ⟨u⟩/|⟨u⟩|. It lies in the a–c mirror plane, which is asserted.
- P2₁: p = b, with ⟨u⟩·p > 0.
- mmm: no polar axis. ⟨u⟩ = 0 and F = 0 are asserted.

**Order parameters.** θ_p = ∠(u, p), the same for every cation (Z′ = 1). The rows give ⟨cos θ⟩, ⟨cos³θ⟩ and
⟨cos θ sin²θ⟩.

**Zyss–Oudar Φ.**
- Tensor: F_IJK = ⟨u_I u_J u_K⟩.
- Definition: Φ = √(7⟨F_∥²⟩), with ⟨F_∥²⟩ = ⟨(F:eee)²⟩ over directions e. This is the 17 Nov definition.
- Evaluation is in closed form: ⟨F_∥²⟩ = (2|F|² + 3|v|²)/35, v_I = F_IJJ = ⟨u_I⟩, so Φ = √((2|F|² + 3|v|²)/5).
- The 17 Nov 40,000-direction average agrees to ≤ 4.3e-9.

**DFT comparison (polar salts, Re d at 1064 nm of the SHG row of record).**
- K(d) is the Kleinman symmetrisation: K_ijk = (d_ijk + d_jki + d_kij)/3.
- Frobenius cosine: cos(F, K(d)).
- Dipolar part P1_ijk = (δ_ij w_k + δ_ik w_j + δ_jk w_i)/5, with w_i = T_ijj.
- The rows give the angle between ⟨u⟩ and w(K(d)), which is the D-9 check of the polar reference.

**Ring order.**
- Q = ⟨(3nn − 1)/2⟩. S_ring is its largest eigenvalue; the director is the matching eigenvector (the mean ring normal).
- The rows give the director's axis angles to n_α/n_β/n_γ, and ⟨cos²⟩ of the ring normals and of the CT axes to each
  indicatrix axis.
- n_α < n_β < n_γ are the principal axes of the IPA Re ε at 1064 nm in the JSON of record.

**H-bonds.**
- Criterion of record: D···A ≤ 3.2 Å, H···A ≤ 2.5 Å, ∠D–H···A ≥ 120°.
- Donor: the N or O within 1.3 Å of the H.
- Acceptors: all O, the sulfonamide N, and Cl⁻ only. The Cl of ClO₄⁻ is never an acceptor.
- Sensitivity criterion: Bondi sum, H···A < r_vdW(H) + r_vdW(A), angle ≥ 120°, with the same acceptor set.
- Counts reported:
  - per cell and per cation;
  - per anion: accepted / donated / distinct donor ions;
  - bifurcated H: an H with more than one acceptor.
- Network dimensionality: the rank of the lattice translations of the closed cycles of the periodic molecular graph,
  for all bonds and for the cation–anion, cation–cation and anion–anion subsets.

**Sheet (layer) polar order (SA_Cl, SA_SO4).**
- Cations are grouped by the height of their centroid along c. The heights are sorted cyclically and split at gaps
  > 2.0 Å.
  - SA_Cl: any threshold from 0 to 7.07 Å gives the same sheets.
  - SA_SO4: any threshold from 1.04 to 8.25 Å gives the same sheets.
- Sheet polar order = |⟨u⟩| over the cations of one sheet. The script asserts it is the same in every sheet.
- The "half-sheet" order uses cations of equal height instead.

**Packing.** Cation number density = number of cations / V of the X-ray cell, read from the X-ray geometry
(`xray_Hnorm`, the cell of `<ID>_Hnorm_cell.xyz`). All geometries keep the X-ray cell; the QE-printed cell of the
geometry of record gives the same row value (differences ≤ 2.3e-6 nm⁻³) and is quoted in the note.

## Checks run

1. **Geometry identity.** For every salt the relax final frame equals the gs.abi of the optics chain and of `systems/`
   (cell ≤ 1.5e-7 Å, positions ≤ 5e-16 Å). The X-ray xyz equals the Hnorm CIF, the calc_lattice and the chain cell.
   Atom order is the same in all three geometries, checked by nearest-atom mapping (largest displacement 0.27 Å, margin
   ≥ 1.18 Å). The point group was checked with spglib.
2. **Independent implementation** (`check_descriptors_independent.py`, on piserver). It uses:
   - ASE `espresso-out` and `extxyz` readers;
   - ASE neighbour lists, with scipy connected components for the molecules;
   - eigh ring normals;
   - an indicatrix re-diagonalised from `re_eps`, not read from `principal_axes_columns`;
   - an exact Gauss–Legendre × uniform-φ quadrature for Φ;
   - its own Voigt map and Kleinman formula;
   - weighted union-find for dimensionality;
   - published bonds placed from the raw CIFs by geometry only (no labels).

   **Result: 503 comparisons, 0 failed.** Real-valued descriptors agree to ≤ 3.3e-10, and every count, dimensionality
   and published match is identical.
3. **Regression against the 17 Nov file.**
   - Unchanged (differences ≤ 4e-16): ‖F‖, N_cat, S_ring and Φ (against the 17 Nov quadrature value).
   - Changed only where a defect was fixed:
     - SA_ClO4 Bondi bonds per cell 16 → 14, because of the perchlorate-Cl acceptor;
     - SA_ClO4 cos(F, K(d)) −0.498 → −0.394, because of the superseded tensor.
4. **‖F‖ against the archived PySCF oriented-gas JSONs** (`/root/sulfa-nlo-archive/msi/runs/pyscf_prod_20261126/og/*.json`,
   `comparisons.zyss_oudar_F_norm`; md5 88643091, d751adab, 161a5c79, 9f6c2633, 58bfe813): agreement ≤ 2.3e-12. This
   was a read-only check on the Pi.
5. **Determinism.** A second run gave byte-identical JSON, SI CSV and cations CSV.
   - `make_descriptor_rows.py --check`: **CHECK OK**, 93 rows reproduced byte for byte; map reproduced (rerun after
     the VERIFY.md fixes: CHECK OK on md5 0e63edb6).
   - `--commit` was only smoke-tested (again after the fixes, with `--outdir` in a scratch folder). It stops when the
     cited files are not in the commit, as designed.
6. **Row rules.**
   - Header equals summary.csv line 1; every line ends in CRLF; 9 fields per row.
   - (system, quantity) pairs are unique and not in L1–L624 or in the shg/linear/pdos/lf candidate files.
   - No "vc-relax", no "Pccn" and no "[PENDING" anywhere.
   - Parentheses balance in every level_of_theory, source_file and note; the generator stops otherwise (F1).
   - Each SA_ClO4 row that uses the SHG tensor starts its note with the option-A NOT BAND-CONVERGED flag.
7. **Published H-bond validation** (identity, not only counts). A published bond is matched when the H and A labels
   agree and the model acceptor lies within 0.8 Å of the published acceptor position.

   | Salt | Published | Matched (strict, optgeom) | Count per cation (model / published) | Notes |
   |---|---|---|---|---|
   | SA_H2PO4 | 7 | 7/7 | 7 / 7 | |
   | SA_Cl | 5 | 5/5 | 5 / 5 | |
   | SA_ClO4 | 6 | **5/6** | 6 / 6 | The published bifurcated N2–H2C···O4 (2_655; H···A 2.30 Å, 122°) has an angle of 114.6° in the model (118.8° in the H-normalised X-ray structure), so it fails the 120° cut. A model-only N2–H2B···O3 (2_755; H···A 2.460 Å, D···A 3.186 Å, 126.3°) takes its place. A7 reported "6 = 6" because it compared counts only. |
   | SA_SO4 | 6 | **5/6** | 5 / 6 | The weak bifurcated N2–H2B···O1 (7_565; published H···A 2.57 Å) has 2.500 Å and 118.0° in the model. It is matched under Bondi in the X-ray geometry (6/6). |

   - SA_NO3: its CIF has no `_geom_hbond` list.
   - The strict per-cation counts are identical in the PBE+D3(BJ), X-ray and optB88 geometries for every salt.

## Row list (93 rows; values as written in `candidate_rows.csv`)

| Quantity | Unit | SA_NO3 | SA_H2PO4 | SA_ClO4 | SA_Cl | SA_SO4 |
|---|---|---|---|---|---|---|
| `polar_reference_azimuth_ac_from_a_optgeom` | deg | -164.60 | 98.49 | — | — | — |
| `theta_CT_NS_to_polar_axis_optgeom` | deg | 58.56 | 48.43 | 76.25 | — | — |
| `ZO_mean_cos_cos3_cos_sin2_CT_NS_to_polar_axis_optgeom` | -/-/- | 0.5216/0.1419/0.3797 | 0.6635/0.2922/0.3714 | 0.2377/0.0134/0.2243 | — | — |
| `ZO_Phi_CT_NS_optgeom` | - | 0.5868 | 0.6811 | 0.3071 | 0 | 0 |
| `ZO_F_cos_sim_vs_Kleinman_d_1064nm_production_ar1083` | - | -0.263 | -0.186 | — | — | — |
| `angle_mean_CT_NS_vs_Kleinman_d_vector_part_1064nm_production_ar1083` | deg | 8.7 | 21.5 | — | — | — |
| `ZO_F_cos_sim_vs_Kleinman_d_1064nm_a8_ar1083` | - | — | — | -0.394 | — | — |
| `ring_normal_order_S_ring_optgeom` | - | 0.9210 | 0.5813 | 0.4096 | 0.8277 | 0.5046 |
| `ring_director_angle_to_n_alpha_n_beta_n_gamma_1064nm_production_ar1083` | deg/deg/deg | 6.37/90.00/83.63 | 4.04/90.00/85.96 | — | — | — |
| `ring_normal_cos2_to_n_alpha_n_beta_n_gamma_1064nm_production_ar1083` | -/-/- | 0.9357/0.0527/0.0116 | 0.7172/0.2792/0.0036 | — | — | — |
| `CT_NS_cos2_to_n_alpha_n_beta_n_gamma_1064nm_production_ar1083` | -/-/- | 0.0654/0.7279/0.2067 | 0.2398/0.5597/0.2005 | — | — | — |
| `ring_director_angle_to_n_alpha_n_beta_n_gamma_1064nm_a8_ar1083` | deg/deg/deg | — | — | 3.44/90.00/86.56 | — | — |
| `ring_normal_cos2_to_n_alpha_n_beta_n_gamma_1064nm_a8_ar1083` | -/-/- | — | — | 0.6042/0.3936/0.0022 | — | — |
| `CT_NS_cos2_to_n_alpha_n_beta_n_gamma_1064nm_a8_ar1083` | -/-/- | — | — | 0.0223/0.0565/0.9212 | — | — |
| `ring_director_angle_to_n_alpha_n_beta_n_gamma_1064nm_v4_ar1083` | deg/deg/deg | — | — | — | 0.00/90.00/90.00 | 0.00/90.00/90.00 |
| `ring_normal_cos2_to_n_alpha_n_beta_n_gamma_1064nm_v4_ar1083` | -/-/- | — | — | — | 0.8851/0.1142/0.0007 | 0.6697/0.3300/0.0003 |
| `CT_NS_cos2_to_n_alpha_n_beta_n_gamma_1064nm_v4_ar1083` | -/-/- | — | — | — | 0.0623/0.6042/0.3335 | 0.0270/0.0551/0.9179 |
| `angle_CT_NS_vs_CipsoN_CipsoS_axis_optgeom` | deg | 0.40 | 0.48 | 0.71 | 0.73 | 0.85 |
| `cation_number_density_xray_cell` | nm^-3 | 4.1482 | 3.7621 | 3.9513 | 4.3780 | 4.5702 |
| `hbonds_per_cation_DA3.2_HA2.5_120deg_optgeom` | - | 5 | 7 | 6 | 5 | 5 |
| `hbonds_per_anion_accepted_donated_distinct_donor_ions_DA3.2_HA2.5_120deg_optgeom` | -/-/- | 3/0/3 | 5/2/5 | 4/0/4 | 3/0/3 | 8/0/8 |
| `bifurcated_H_per_cation_DA3.2_HA2.5_120deg_optgeom` | - | 0 | 0 | 1 | 0 | 0 |
| `hbond_network_dim_all_catan_catcat_anan_DA3.2_HA2.5_120deg_optgeom` | -/-/-/- | 3/3/3/0 | 3/3/1/1 | 3/3/2/0 | 3/2/1/0 | 3/3/0/0 |
| `hbonds_per_cation_Bondi_vdW_120deg_optgeom` | - | 6 | 7 | 7 | 5 | 5 |
| `hbonds_published_identity_matched_DA3.2_HA2.5_120deg_optgeom` | - | — | 7/7 | 5/6 | 5/5 | 5/6 |
| `sheet_polar_order_CT_NS_optgeom` | - | — | — | — | 0.8164 | 0 |
| `half_sheet_polar_order_CT_NS_optgeom` | - | — | — | — | — | 0.9720 |
| `theta_CT_NS_to_polar_axis_xray` | deg | 58.49 | 48.57 | 75.75 | — | — |
| `theta_CT_NS_to_polar_axis_optB88geom` | deg | 58.77 | — | 76.26 | — | — |
| `ring_normal_order_S_ring_xray` | - | 0.9258 | 0.6012 | 0.3975 | 0.8401 | 0.4969 |
| `ring_normal_order_S_ring_optB88geom` | - | 0.9257 | — | 0.3950 | 0.8120 | — |

**Field conventions:**
- **level_of_theory:** "geometric descriptor of the QE PBE+D3(BJ) (two-body) fixed-cell relax at the X-ray cell; SSSP 1.3
  70/560 Ry; forces 1e-4 Ry/bohr …", as in L88–L111.
  - Indicatrix rows add the protocol clauses of their Δn row; DFT-comparison rows add those of the SHG row.
  - Protocol clauses are the whole depth-0 clauses (split at "; " outside parentheses) of the cited row that start
    with "ABINIT 10.8.3 optic", "NC HSE scissor", "nband_sum" and "k ", followed by "PBE+D3(BJ) fixed-cell geometry
    at the X-ray cell". Where the cited row says "vc-relaxed" (L169/L172/L323/L326), that clause carries the pointer
    "geometry label of L<n> corrected: results/ERRATA.md md5 9a75b375".
- **source_file:** `path (md5 xxxxxxxx; origin)` for the descriptor JSON, the geometry, and the optic JSON, SI CSV or CIF
  where used.
- **note:** the formula, the frame, the input L-numbers with md5 prefixes, the generator chain with md5 prefixes, and the
  caveats.
- The SA_ClO4 cos-sim note starts with the option-A NOT BAND-CONVERGED flag (L322).

**Rounding:**
- angles: 2 decimals; the vector-part angle 1 decimal, as the shg track's −173.3;
- order parameters and cos²: 4 decimals; cosines: 3 decimals;
- N_cat: 4 decimals; counts: integers.
- Exact symmetry zeros are written "0", and the note says so.

## Decisions taken here and deviations from S2_DEFAULTS / the inventory plan

1. **Geometry sensitivity is given as rows for θ_p and S_ring only; everything else goes in notes.**
   - Why these two: they are the main-text descriptors (Table 1), and the error budget will quote their per-geometry
     values.
   - The other descriptors are in the notes of the optgeom rows:
     - the strict H-bond counts per cation are identical in all geometries;
     - the notes also give Φ, ⟨cos θ⟩, ⟨cos²(normal, n_α)⟩ and the sheet order in each geometry.
2. **Sheet definition (SA_Cl, SA_SO4).**
   - D-9 asks for a "layer polar order" without defining the layer. Here a sheet is a set of cations whose centroid
     heights along c are separated by gaps ≤ 2.0 Å, and the result does not depend on the threshold over a wide range.
   - SA_Cl: 0.8164, the same as A7's c/4-slab value.
   - SA_SO4: **0**, exactly, by symmetry. A7 reported 0.972, which is the "half-sheet" value: the two half-sheets are
     1.04 Å apart, have opposite u·c, and their N···S spans overlap by 5.18 Å, so they interdigitate and do not form
     separate layers.
   - Both SA_SO4 numbers are rows (`sheet_…` 0, `half_sheet_…` 0.9720). Owner question 1 asks which one the text calls
     the layer polar order.
3. **SA_ClO4 published H-bond validation is 5/6 by identity, not A7's "6 = 6".** The counts agree; one published bond
   fails the 120° cut and a model-only bond replaces it (see Checks run, item 7).
4. **The X-ray sensitivity geometry is read from `<ID>_Hnorm_cell.xyz`, not `<ID>_Hnorm.cif`.**
   - Reason: SA_NO3's Hnorm CIF is the primitive cell. A CIF keeps only cell parameters, so it loses the frame.
   - The xyz is checked equal to the CIF.
5. **Φ is evaluated in closed form.** The 17 Nov definition is unchanged, and the old quadrature is kept as a check
   (≤ 4.3e-9).
6. **alat is read from `celldm(1)`, not from the "lattice parameter (alat)" line.** The cell now matches gs.abi to
   1.5e-7 Å instead of 7e-5 Å. The descriptors move by < 1e-7.
7. **The cation density is named `_xray_cell`, not `_optgeom`.** Every geometry here keeps the X-ray cell, so the number
   is a property of the X-ray cell.
8. **cos(F, K(d)) is quoted signed**, as computed. A7 suggested |·|.
   - The sign depends on the u = N → S convention, on the sign of the cation's β_uuu (physics, not a convention:
     VERIFY.md m3) and on the χ(2) sign convention of optic. The notes say that |cos| is the shape measure.
   - The notes also give the dipolar and octupolar part cosines. The vector parts agree in direction (cos 0.989,
     0.931, 1.000); the octupolar parts are anticorrelated (−0.54, −0.54, −0.94).
9. **Row count is 93**, against the "about 60–80" in the brief. This is the D-9 list for five salts plus 13 sensitivity
   rows. The siblings have 74–94 rows. Trimming options are in owner question 3.
10. **The published-bond lists are matched in the optics geometry (optgeom).** The X-ray-geometry result is in each
    note.

## Numbers not made rows (and why)

| Number | Where it is | Why not a row |
|---|---|---|
| Angles of the polar axis p to n_α/n_β/n_γ (A7 #10) | Notes of the θ_p and azimuth rows; JSON | Not in D-9's list. For SA_ClO4, p = b = n_β by symmetry. |
| Angle of the ring director to p (A7 #9) | JSON (`angle_ring_director_to_p_deg`: 67.00/46.48/90.00) | Not in D-9. A7's 67.65/54.22/51.14 are the per-ring axis angles between each ring normal and p (one value per salt since Z′ = 1; they can be recomputed from `cations_s2.csv`). They are not the director angle. |
| ⟨cos²⟩ of the NO₃⁻ normals to the indicatrix (A7 #16) | JSON (0.4121/0.4432/0.1446) | Not in D-9. The anion orientation is nearly isotropic over n_α/n_β. |
| ‖F‖, the dipolar share of F, and the dipolar share of K(d) (A7 #6) | Notes of the Φ and cos-sim rows | Secondary. The SA_NO3 K(d) split is already the shg track's \|D1\|/\|D3\| rows. |
| Angle of ⟨u⟩ vs the K(d) vector part for SA_ClO4 | Note | 0 by symmetry: both lie along b in P2₁. |
| CT azimuth about b for SA_ClO4 (A7 #3, 107.9°) | JSON | Not needed for any D-9 quantity. |
| H-bond counts by donor/acceptor group and by class, mean H···A and D···A by class, the N–H H-bonded fraction (A7 #19, #22) | Notes of `hbonds_per_cation_…` | Context for the counts. They can become rows if the text prints them. |
| Bondi-criterion bifurcated H, dimensionality and per-anion counts | Notes | Only the per-cation Bondi count was asked for as the sensitivity. |
| V per cation, density, Kitaigorodskii C_k (0.729, 0.726, 0.753, 0.694, 0.745) | Notes of the density rows | V per cation = 1/N_cat. C_k comes from the 17 Nov grid method with Bondi radii, has not been validated, and is information only. |
| Sheet spacings, a–b area per cation, the u·c sign sequence, the half-sheet N···S overlap | Notes of the sheet rows; JSON | Context for the sheet order. |
| Values in the X-ray and optB88 geometries other than θ_p and S_ring | Notes; JSON | Decision 1. |
| Indicatrix axis directions of the monoclinic salts (e.g. SA_NO3 n_α at 45.2° from a and 27.7° from c) | Notes of the indicatrix rows | These are linear-optics quantities that belong to the linear track (owner question 4). |
| KDP_a H-bond reference (A7 #20, #21) | — | The brief says no KDP. |
| PySCF ‖F‖ cross-check | This README (≤ 2.3e-12) | A check, not a result. |
| `hbonds_DA_within_0.05A_*` (L80–L110) | — | Existing X-ray agreement metrics, not H-bond counts. The H-bond notes say so. |
| SA_H2PO4 vector-part angle with the nb14/nbs1288 tensor (VERIFY.md m5: 18.8°, A7) | A7 only | Needs a second d tensor (the L243 band-extension point, not of record) that this track's JSON does not hold. Making it a row would need a new run of the descriptor script on that tensor. Row 18 already states that the direction is sensitive to the tensor details. |

## Owner questions

1. **SA_SO4 "layer polar order".** Should the text print the sheet value 0 (interdigitated antiparallel bilayer; exact by
   symmetry), or the half-sheet value 0.972 (A7's c/4-slab number)? Both are rows. The lead's default is the sheet value
   0 for the descriptor table, with the half-sheet value in the text only if the bilayer is described.
   The verifier (VERIFY.md m6) finds the sheet value well founded: the half-sheets interleave, overlapping by 5.18 Å of
   a 5.76 Å N···S projection. It also notes that the half-sheet separation depends on the centroid: 1.040 Å with
   non-H centroids (as the rows state), 0.006 Å with all-atom centroids, which supports the one-sheet reading.
2. **SA_ClO4 and SA_SO4 published-H-bond statement.**
   - SA_ClO4: the counts agree (6 = 6) but the identity match is 5/6, because the published N2–H2C···O4 fails the 120°
     cut at 114.6°.
   - SA_SO4: 5/6, because the weak N2–H2B···O1 at H···A 2.50 Å fails at 118°.
   - Proposed wording: "the criterion reproduces 22 of the 24 published N/O–H···A bonds; the two exceptions are weak
     bifurcated components near the angle cut". Is that acceptable?
3. **Row count (93).** Keep all, or trim? Candidates to drop: the CT ⟨cos²⟩ triples (5), the CT-vs-ring-axis check
   angles (5; they could go in a methods sentence without numbers), and the SA_SO4 half-sheet row (1).
4. **Indicatrix axis directions of the monoclinic salts** (n_α/n_γ angles to a and c) are not rows anywhere. If the text
   or Fig. 1 prints them, should the linear track make them rows?
5. **Sign of cos(F, K(d)).** Quote it signed, as now, or as |cos| (A7's suggestion)?

## Fixes after VERIFY.md

The independent verifier (`VERIFY.md`, md5 6e5ee4b6, 2 Dec 2026) found all 93 values right and asked for three text
fixes. All three are made in `make_descriptor_rows.py` (md5 4d01937d → 846efda4). The rows were regenerated with the
generator (`candidate_rows.csv` f3966601 → 0e63edb6, map e15573b4 → 556bd5af); the CSV was not edited by hand.

| Fix | Rows (file lines) | How it was applied |
|---|---|---|
| **F1** protocol clauses broken at "; " inside parentheses | 15–18, 21–23, 26–28, 36–38, 41–43 | New `depth0_split()` splits a level_of_theory only at "; " outside parentheses. `prot_clauses()` keeps whole clauses and stops unless exactly one clause starts with each of "ABINIT 10.8.3 optic", "NC HSE scissor", "nband_sum" and "k ", each balanced. The scissor_nc.json paths and the "all converged bands of the 1020-band EVK, nbdbuf 96" / "nband 1796, 1632 converged to tolwfr" / "nband 2008, 1824 converged to tolwfr" tails are back. `row()` now stops when any level_of_theory, source_file or note has unbalanced parentheses. A negative test (a scratch copy with the old split) stops at L180 in both guards. Indicatrix rows also gained the geometry clause "PBE+D3(BJ) fixed-cell geometry at the X-ray cell", as the DFT-comparison rows already had. |
| **F2** optB88 notes named the wrong reference geometry | 84, 85, 90, 91, 93 | The note now reads "same atom order as the H-normalised X-ray structure and the geometry of record; nearest-atom mapping to the H-normalised X-ray structure: this optB88-vdW geometry lies within 0.142 A of it (heavy atoms 0.075 A), the geometry of record within 0.160 A (heavy atoms 0.112 A)" (SA_NO3; 0.225/0.130 and 0.262/0.236 for SA_ClO4; 0.170/0.107 and 0.233/0.157 for SA_Cl). The generator stops unless `atom_mapping.reference` is "xray_Hnorm (same index)" for both geometries. The optB88-to-record displacements the verifier computed (0.061/0.055, 0.107/0.107, 0.186/0.186 A) are not quoted: the descriptor JSON holds no per-atom coordinates, and quoting them would need a new run. |
| **F3** ERRATA statement never written | 17, 18, 19, 26, 27, 28, 31, 32, 33 | `errtxt(s, n)` replaces the unused `ERRTXT`. It is written into the note of every row whose level_of_theory restates the protocol of L169/L172/L323/L326, before the DERIVED ROW clause: "geometry label of L<n> corrected: the level_of_theory of L<n> names a variable-cell relaxed geometry; results/ERRATA.md (md5 9a75b375, 27 Nov 2026) records that the optics inputs of that row are the fixed-cell relax at the X-ray cell (results/stage1/<ID>/relax_fixedcell.out), and this generator verifies it again (the final relax frame equals the optics gs.abi to 5.2e-08 A in the cell and 0 A in the positions)" (numbers of SA_H2PO4; SA_ClO4 5.1e-08 and 5.5e-16 A). The geometry clause of the level_of_theory carries the short pointer, as in the shg track. The set {L169, L172, L323, L326} is computed from summary.csv and asserted. The wording avoids the literal "vc-relax", which the generator forbids in row text. |

**Minor notes:**
- **m1, applied.** The value of `cation_number_density_xray_cell` comes from the X-ray geometry field
  (`xray_Hnorm.cation_number_density_nm3`); the source_file is now `<ID>_Hnorm_cell.xyz`, and the map points to that
  field. The generator stops if the rounded value differs from the QE-cell value. The note quotes both cells
  (SA_NO3: X-ray 482.133 Å³, 4.148237 nm⁻³; QE 482.132 Å³, 4.148238 nm⁻³). C_k is labelled as that of the geometry of
  record, since the X-ray geometry has none in the JSON.
- **m2, applied.** The SA_SO4 half-sheet separation comes from the JSON (`max_gap_inside_sheet_A`, 1.0405 Å), labelled
  "non-H centroids". It is asserted equal to the smallest cyclic gap between the full-precision centroid heights.
  Written as 1.04, the text is unchanged apart from the label.
- **m3, applied.** In the three cos(F, K(d)) notes and in decision 8: "the sign of the cosine depends on the u = N -> S
  convention, on the sign of the cation's beta_uuu and on the chi(2) sign convention of optic; |cos| measures the shape
  agreement". The PySCF β_uuu values the verifier quotes are not rows and are not quoted.
- **m4, applied.** Rows 16 and 18 quote |w| (0.7849 and 0.4879 pm/V) and the norm of the l = 1 tensor part,
  √(3/5)|w| (0.6080 and 0.3779 pm/V). Row 16 says this |P1| is the shg track's
  `d_Kleinman_sym_vector_part_norm_1064nm_production_ar1083` (0.607977 there, 0.6079771 here).
- **m5, not applied.** A second d tensor would need a new descriptor run (see "Numbers not made rows").
- **m6.** The owner questions are unchanged; the verifier's evidence is added to question 1.

**Checks after the fixes:**
- `make_descriptor_rows.py --check`: CHECK OK.
- Value comparison with the pre-fix file f3966601: system, quantity, value and unit are identical in all 93 rows.
  - The text differs in the 93 notes, since every note carries the generator md5 (4d01937d → 846efda4).
  - It also differs in the 20 level_of_theory fields of lines 15–19, 21–23, 26–28, 31–33, 36–38 and 41–43 (F1, the
    geometry clause, F3), and in the 5 source_file fields of lines 45–49 (m1).
  - Normalising the generator md5, the note changes are confined to lines 15–19, 26–28, 31–33, 45–49, 80–81 and
    84/85/90/91/93, as intended.
- Form: the header equals summary.csv line 1, all 94 lines end in CRLF, every row has 9 fields, git_commit is
  PENDING_COMMIT and the date is 2026-12-02.
  - (system, quantity) pairs are unique and are in neither summary.csv L1–L624 nor the shg, linear, lf, pdos or
    literature candidate files.
  - Parentheses balance in all fields (as in all 623 rows of summary.csv). There is no "vc-relax", "Pccn", "[PENDING",
    INTERIM, route-R, US-Delta or "10.0.3 input".
- `cited_files` in the map: unchanged except the generator's own md5. summary.csv is still 624 lines with md5 15681bcc.
- `--commit HEAD` smoke test, with `--outdir` in a scratch folder: it stops because the cited files are not yet
  committed, as designed.

## Reproduce

From the repository root on the Pi:

```
bash analysis/s2_20261202/descriptors/stage_and_run.sh all
python3 -I analysis/s2_20261202/descriptors/make_descriptor_rows.py --root .
python3 -I analysis/s2_20261202/descriptors/make_descriptor_rows.py --root . --check
```

- `stage_and_run.sh all` stages to piserver, runs the script and the checker, and pulls the outputs with md5 checked.
  The first make_descriptor_rows.py command writes the rows; `--check` reproduces them byte for byte.
- After the lead commits this folder, `make_descriptor_rows.py --root . --commit <hash>` checks that every cited file has
  its cited md5 in that commit. It then stamps git_commit, after which `tools/append_rows.py
  analysis/s2_20261202/descriptors/candidate_rows.csv` does the dry run.
