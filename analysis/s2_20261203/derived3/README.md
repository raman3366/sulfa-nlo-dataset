# S2 track derived3: rows requested by the internal referee R1 (3 Dec 2026)

## 1. Scope

This track holds 50 candidate rows for `results/summary.csv`. They answer the "Rows needed" of the internal referee R1
(`paper/manuscript/review/R1_referee.md`, md5 7772f9ad). They are the open items 1–5, 7–9, 11 and 12 of
`paper/manuscript/FINAL_CHECK.md` §7:

| FINAL_CHECK §7 | R1 item | what | rows (§6) |
|---|---|---|---|
| 1 | M1 | pilot local-field factor on max\|d\|/d36, SA_NO3 vs KDP_a; per-component T for d12 / d26 | 1–3 |
| 2 | M2 | T variants (matched band fractions, PEAD numerators), \|T − 1\| | 4–6 |
| 8 | M13 / FIXES item 8 | static-point powder ratio and the static-consistent T² estimate (2.835) | 7–8 |
| 3 | M3 | AlP normalisation test: R/DFPT, (R+AR)/DFPT, the AlP d, the d = χ/2 anchor | 9–20 |
| 12 | M4 | total-power (∥ + ⊥) powder averages, salt/KDP ratios, total-power R_LF and T | 21–34 |
| 4 | M5 | Kleinman spread normalised by max\|d\| | 35–39 |
| 5 | M9 | largest \|d∥\| over directions, SA_H2PO4 and SA_ClO4 | 40–41 |
| 7 | M11 | Γ spread of the HSE06 − PBE shift near the SA_NO3 band edges | 42–45 |
| 9 | m2 | R1 (linear IPA/LF factor) in LDA and in PBE, and their difference | 46–48 |
| 11 | m20 | KDP_a static LDA DFPT and IPA d36 / d14 in the tetragonal frame | 49–50 |

The PLAN 6.5 criterion (|T − 1| > 0.20) is not repeated here. It is a candidate row of the S2 track `protocol`
(`all|protocol_lf_pilot_T_minus_1_limit`, 20 %). §7 items 6, 10 and 13 belong to other tracks.

Owner rule: "use only numbers that are rows in results/summary.csv; no new compute unless I ask". Every value here comes
from a deterministic script. The scripts read summary.csv rows (first 1333 lines, md5 42d4c4f7…), archived outputs and
inputs (md5 checked), project documents (md5 checked) and literature (`lit_anchor.json`). No DFT, no optic run and no
other compute was done. The Python ran on piserver; the light stdlib scripts ran on the Pi. Nothing outside this folder
was changed. Nothing was appended to summary.csv, and nothing was committed.

The independent verification (`VERIFY.md`, READY-WITH-FIXES) found no wrong value and asked for two text fixes (F-1, the
reading of the coefficient set printed as Kurtz–Perry; F-2, the AlP extrapolation rule). Both are applied, together with
the minor notes; see §10. No row value, unit, system or quantity changed.

## 2. Files

| file | md5 | what |
|---|---|---|
| `compute_derived3.py` | 73b32b2ed020392ec6206df028865e9f | generator (numpy, scipy; imports `scripts/optics_tools.py` for the Fibonacci check); STOPs on any mismatch with the rows and fields it reproduces; `--check` re-runs and compares byte for byte |
| `derived3_values.json` | e5d8b076eb6150e38681b4f80ad3105f | its output, full precision (piserver, Python 3.12.3, numpy 2.5.4) |
| `independent_check.py` | dad97ed804debb15ce0f005172959219 | stdlib only, separate routes (§5); writes the expected value string of every row |
| `independent_check.json` | 21e1376661abd4d659386f491b9133be | 289 / 289 checks PASS, 50 expected row values, no near ties in rounding |
| `lit_anchor.json` | 954d9777fc867b30e5ad375d3832ed22 | literature values read for M3 (AlP) and M4 (the coefficient set printed as Kurtz–Perry); its "reading_of_the_cyclic_sum" corrected after VERIFY F-1 |
| `VERIFY.md` | 63664b7e394d4b42c00f22bab8fd7961 | the independent verification (not edited here) |
| `make_rows.py` | (in each row's note) | writes `candidate_rows.csv`, `candidate_rows_map.json` and the row table below; `--check`; `--commit HASH` |
| `candidate_rows.csv` | (see `--check`) | 50 rows; header = summary.csv line 1; CRLF; ASCII; date 2026-12-03; git_commit PENDING_COMMIT |
| `candidate_rows_map.json` | | row → derived3 fields, input rows, R1 item |

How it ran. Every input was staged to `piserver:/data/work/s2_20261203/derived3/mirror/` at its repository-relative
path: 79 files, md5 checked on both ends (list `staged.md5` there; after the fixes its three entries for this folder's
`compute_derived3.py`, `independent_check.py` and `lit_anchor.json` carry the current md5, and all 79 entries match both
the mirror and the Pi repository). The commands of the current outputs (after the VERIFY fixes, in
`/data/work/s2_20261203/derived3/fix1/`; the first outputs stay one level up) were:

```
~/.venvs/sulfa/bin/python -I mirror/analysis/s2_20261203/derived3/compute_derived3.py --root mirror --out fix1/derived3_values.json
~/.venvs/sulfa/bin/python -I mirror/analysis/s2_20261203/derived3/compute_derived3.py --root mirror --out fix1/derived3_values.json --check
cd fix1 && python3 -I ../mirror/analysis/s2_20261203/derived3/independent_check.py --root ../mirror --values derived3_values.json --out independent_check.json
```

Both outputs were pulled back with md5 checked on both ends. Then, on the Pi:

```
python3 -I make_rows.py            # write
python3 -I make_rows.py --check    # byte-for-byte regeneration
python3 -I make_rows.py --commit H # after the lead's commit H: verify every cited file in H, then stamp git_commit
```

## 3. Sources (md5 checked by the scripts)

| key | path | md5 | used for |
|---|---|---|---|
| Q3 | validation/lf_chi2_pilot/RESULT_q3_SA_NO3.json | f8b589f6 | M1, M2, M4 pilot, m2 |
| Q3MD | validation/lf_chi2_pilot/RESULT_q3.md | 0f5d3bbc | printed T_max, matched T, R6 (string checks) |
| STEP1 | validation/lf_chi2_pilot/RESULT_step1_KDPa_mm2.json | fb2ee3c1 | KDP_a side of M1, M2, M4 pilot; m20 |
| S18 | validation/optic1083/s18/san_powder_benchmark.json | 9ae95f52 | static-point powder ratio (M13) |
| NO3 / H2PO4 / ClO4 / KDP_a / KDP_b | results/stage3/…/optic_hse_analysis.json (ClO4: a8_ar1083/optic_hse_nbs2024_analysis.json) | 81730d4e / 0c13fb5e / ae795c50 / 6105ddfb / eeae75c7 | M4, M5, M9 |
| H2PO4_nb14_1288 | results/stage3/SA_H2PO4/nb14_ar1083/optic_hse_nbs1288_analysis.json | ec3120ca | M5 band trend (note) |
| PLAN, DQ3, DEC | PLAN.md; validation/lf_chi2_pilot/DESIGN_Q3_SA_NO3.md; reports/decisions/2026-11-29_DECISIONS.md | 1857fb18; b726b234; e8386f77 | the 20 % criterion text (M2) |
| ALP | validation/optic_antiresonant/normalisation/norm_summary.json | ade4703e | M3 (generator) |
| ALP raw | validation/optic_antiresonant/normalisation/runs/… (52 files) | each against runs/MD5SUMS.txt (8cfe8845) | M3 (independent check: abinit/anaddb/optic outputs parsed directly) |
| ALP_RES, ALP_TAB | …/normalisation/RESULT.md; norm_table.md | 18427461; c91d7fee | M3 string checks |
| LIT | analysis/s2_20261203/derived3/lit_anchor.json | 954d9777 | M3 literature rows; M4 coefficient set |
| HSE | validation/hse_nc_crosscheck/SA_NO3/hse_nc_e90.out | 64dd95d5 | M11 |
| HSE_RES, SC_NO3, A6 | …/SA_NO3/RESULT.md; results/stage2/SA_NO3/scissor_nc.json; reports/s2_20261202/inventory/A6_pdos_inputs.md | 23b15f4e; 50481a59; 66619174 | M11 checks |
| EPS5 | results/stage5/SA_NO3/eps_inf_lf_vs_ipa.json | 9182214d | m2 (R1_PBE recomputed independently) |
| optics_tools | scripts/optics_tools.py | 1196a3fe | Fibonacci powder check in the generator |
| docs | paper/manuscript/review/R1_referee.md; validation/lf_chi2_pilot/DESIGN.md | 7772f9ad; f5a8d961 | cited in notes (make_rows checks md5 and a quoted string) |
| living | reports/s2_20261202/S2_DEFAULTS.md (D-12 windows) | checked by string | M11 windows |

Literature (open preprints only; generic client, no login, no paywall; the versions of record were not read; the PDFs
are not committed, their md5 are in `lit_anchor.json`):

- Dal Corso, Mauri, Rubio, PRB 53 (1996) 15638, read in arXiv:mtrl-th/9508006v1, Table I: AlP χ(2) = 39 pm/V.
- Veithen, Gonze, Ghosez, PRB 71 (2005) 125107, read in arXiv:cond-mat/0409067v1, Table I: AlP d123 = 21 pm/V
  (present), 19 pm/V (Dal Corso as tabulated).
- Cheng et al., arXiv:1803.00748, SI Eq. 10/11: the coefficient set 19/105, 13/105, 44/105, 13/105, 5/7, printed as the
  Kurtz–Perry average, its 13/105 cross term written over "abc, cyclic" (three terms). Their mm2 form, Eq. 11, prints
  that cross term as 26/105 d113 d322, twice what Eq. 10 gives; Eq. 11 is not consistent with Eq. 10. Kurtz & Perry
  (J. Appl. Phys. 39 (1968) 3798) and Cyvin et al. (J. Chem. Phys. 43 (1965) 4083) were not read.

## 4. Formulas

- **M1.** factor = (max\|d_DFPT\| / max\|d_IPA\|)(SA_NO3, nband_sum 924) / R_LF(d36, KDP_a, 440). Each max is taken over
  that side's own 10 m-allowed components. KDP_a uses d36_t = (d15 − d24)/2 on the DFPT side (Kleinman-symmetric) and
  (d31 − d32)/2 on the IPA side, in the Fdd2 frame rotated by −45° about c. Per-component T_il = R_LF(d_il, SA_NO3) /
  R_LF(d36, KDP_a).
- **M2.** T = R_LF,KP(SA_NO3)/R_LF,KP(KDP_a). R_LF,KP = (⟨d∥²⟩_DFPT/⟨d∥²⟩_IPA)^½. The matched band fractions are
  nband_sum = 11, 8.25, 5.5 × nocc on both sides. The PEAD variant takes both numerators from usepead 1.
- **M13.** Static estimate = P_IPA(lowest optic energy 0.008163 eV) × T². P_IPA comes from
  `san_powder_benchmark.json points.static`.
- **M3.** d = χ/2 on both routes. Static optic d = Re χ_xyz(ω→0)/2, with **both R and R+AR** extrapolated linearly to
  ω = 0 from the first two grid rows (0.008163 and 0.016327 eV): `norm_summary.json` chi_w0, as in the RESULT.md §5
  table. R = `nlinopt`; R+AR = `nonlin2 .FALSE.`; (R+AR)/R uses `nonlin2 .TRUE.` as R. Variant (in the notes of rows 12,
  13, 15): R+AR is even in ω, so it may be taken at the first grid row (RESULT.md §4 calls that row static), R still
  extrapolated. Row 12 then becomes 2.2966 (rounds to 2.297, not 2.296); the even-in-ω estimate
  (e2²χ1 − e1²χ2)/(e2² − e1²) also rounds to 2.297 (independent check). Rows 13 (2.000) and 15 (2.191 / 2.410) do not
  change. The anchor is d14_DFPT / (χ_DalCorso/2) and d14_DFPT / d123_Veithen.
- **M4.** For a unit field direction e, P_i = d_ijk e_j e_k. The averages are:
  - ⟨d∥²⟩ = (2\|D\|² + 3\|t\|²)/35, where D is the full permutation symmetrisation and t_i = D_ijj;
  - ⟨\|P\|²⟩ = (\|u\|² + 2\|d\|²)/15, where u_i = d_ijj (d symmetric in jk only);
  - ⟨d⊥²⟩ = (⟨\|P\|²⟩ − ⟨d∥²⟩)/2 per transverse direction (= `optics_tools.powder()[1]`);
  - total power = ⟨d∥²⟩ + ⟨d⊥²⟩. For a lone d33 this is 15/105 + 3/105 = 18/105.

  R_LF,tot and T_tot use the total-power averages of the pilot tensors. Verification: Fibonacci (40,000 directions,
  ≤ 2e-4), and in the independent check a Gauss–Legendre(8) × 16-φ product rule, exact for these degree-4/6 polynomials
  (1e-12). The checks reproduce the parallel rows of record: L187, L203, L629–L637 and L694, and L618 / L520 / L619
  (pilot).

  Other conventions, in the notes only (not rows):
  - the dipole-integrated power ⟨\|P\|²⟩ = ⟨d∥²⟩ + 2⟨d⊥²⟩;
  - the coefficient set printed as Kurtz–Perry by Cheng et al. (Eq. 10), on the Kleinman-symmetrised D, cross term over
    the three cyclic (a, b, c) as printed. It equals exactly (11/12)⟨d∥²⟩ + (7/4)⟨d⊥²⟩ of D = (25\|D\|² + 13\|t\|²)/210
    and is rotation-invariant. The generator STOPs if either fails (identity to 1e-12 for every tensor; invariance to
    1e-12 over 2000 seeded random rotations); lone d33 gives 19/105, a lone D_xyz 5/7, a lone D_xxz 44/105;
  - the reading of that cross term over all six orderings of distinct (a, b, c), which Cheng's Eq. 11 implies, is not
    rotation-invariant. Over 2000 random frames it spans 0.602–0.798 (SA_NO3), 0.102–0.135 (KDP_a) and 0.101–0.134
    (KDP_b) (pm/V)² (`derived3_values.json` kp.kp_reading_test). Its numbers depend on the calculation frame and are
    not given in any note.
- **M5.** normalised spread = max over the Kleinman sets of (max − min of Re χ in the set) / max\|Re χ\| over all
  computed SHG components, at 0.008163 eV. This equals the set-normalised L-row spread × `optic_analysis.py`'s
  relative_size.
- **M9.** max over unit n of \|Σ n_i n_j n_k Re d_ijk\|. The search uses the derived2 code (400,000 Fibonacci directions
  + Nelder–Mead). The independent check uses one-dimensional reductions: for point group m, derived2's; for point group
  2 (axis y), d∥ = c(D_yyy c² + 3(1 − c²) q), maximised for each q in the eigenvalue range of the in-plane quadratic
  form.
- **M11.** The shift is s_n = e_n(HSE06, final cycle) − e_n(PBE, first SCF) at Γ, rank-matched by band index. The
  windows are W = 0.5 and 1.0 eV (and 0.2 in the notes) from the Γ PBE VBM/CBM (D-12). The rows give the spread
  max − min of s_n over the window's VB and CB bands, and the pair deviation (s_c − s_v) − Δ_HSE over all VB–CB pairs.
- **m2.** R1 = (ε_IPA − 1)/(ε_LF − 1), diagonal, sciss 0. The difference row is 100 (R1_LDA/R1_PBE − 1).
- **m20.** d36_t = (d31 − d32)/2 and d14_t = (d15 − d24)/2 of the Fdd2 components (L522, L523).

## 5. Checks

- **compute_derived3.py** STOPs unless every source md5 matches, summary.csv's first 1333 lines match, and the rows it
  reproduces match. The reproduced rows are L180, L182, L187, L519, L520, L522, L523, L618–L622, L625, L1119, L1120,
  L153, L169, L323, L1156, L175, L186, L245, L329, L690 and L691. Further STOP conditions:
  - the RESULT_q3 fields reproduced: T, T_max, matched and PEAD T to 1e-15, R6 to 1e-14;
  - the largest-component identity at nband_sum 924 not DFPT d12 = d26 and IPA d33;
  - the optic route not (R+AR)/2 with chi_scale 0.5 at version 10.8.3;
  - the three criterion strings missing from PLAN / DESIGN_Q3 / DECISIONS;
  - the Fibonacci average differing from the closed forms by more than 2e-4;
  - the cyclic coefficient set differing from (11/12)⟨d∥²⟩ + (7/4)⟨d⊥²⟩(D) by more than 1e-12 (relative), or changing by
    more than 1e-12 under 2000 seeded random rotations; the lone-component values 19/105, 5/7, 44/105 not reproduced;
  - an AlP first grid row not at 0.008163 eV;
  - the d_par maximum for SA_NO3 not reproducing L1156;
  - the Γ gaps not reproducing scissor_nc.json and L153.

  `--check` reproduces `derived3_values.json` byte for byte.
- **independent_check.py** (stdlib, no numpy, no optics_tools) passes 289 / 289 checks. Each check compares against the
  derived3 value, a summary row, or a printed string:
  - M1: the per-component dicts re-read, and KDP d36 rebuilt at 440/330/220 for both routes;
  - M2: T recomputed from the band-trend fields, a different JSON path;
  - the static ratio by the exact pairing sum;
  - M3: all 52 raw AlP outputs re-parsed, each md5 checked against runs/MD5SUMS.txt; norm_table.md rows and the
    RESULT.md sentences reproduced; the first-row variant of R+AR for every run, and the statement that row 12 at the
    first row and with the even-in-ω estimate rounds to 2.297 while rows 13 and 15 do not change;
  - M4: the product-rule quadrature; ⟨\|P\|²⟩ and its ratios; the cyclic coefficient set from the written-out sums,
    its identity with (11/12)⟨d∥²⟩ + (7/4)⟨d⊥²⟩ of D by the product rule, its invariance under three fixed Euler
    rotations, the change of the six-ordering reading under the same rotations, and lone d33 / D_xyz / D_xxz;
  - M5: the sets rebuilt from static χ;
  - M9: the one-dimensional reductions;
  - M11: a regex parse of the QE output, with the A6 §7 top-10 / bottom-10 spreads (0.443 / 0.246) and the RESULT.md
    edges reproduced, and the eigenvalue-header line numbers (536 / 1274) that the level of theory cites;
  - m2: R1_PBE from the stage-5 JSON;
  - m20: the formula checked against L522 / L523 and the L519 note.

  It writes each row's expected string with Decimal half-up rounding. No value lies within 1e-6 of a rounding tie.
- **make_rows.py** checks:
  - the md5 pins and the cited strings;
  - every value equal to independent_check.json, with the same key set;
  - no (system, quantity) already in summary.csv or in another `analysis/s2_20261203/*/candidate_rows.csv`
    (derived2, inputs, literature2, literature3 and protocol, as of 3 Dec);
  - ASCII only, and no empty field.

## 6. Rows

The row table is written by `make_rows.py`:

<!-- ROWS:BEGIN (written by make_rows.py; do not edit by hand) -->
| # | R1 item | system | quantity | value | unit | input rows |
|---|---|---|---|---|---|---|
| 1 | M1 | SA_NO3 | R_LF_static_LDA_max_abs_d_DFPT_over_max_abs_d_IPA | 0.6411 | - | L621, L622, L180, L182 |
| 2 | M1 | SA_NO3 | R_LF_static_LDA_max_abs_d_factor_to_KDP_a_d36 | 0.8895 | - | L519, L619, L621, L622, L625 |
| 3 | M1 | SA_NO3 | R_LF_static_LDA_ratio_T_d12_d26_to_KDP_a_d36 | 1.0479/1.2184 | -/- | L519, L619, L620, L622 |
| 4 | M2 | SA_NO3 | R_LF_static_LDA_KP_ratio_T_to_KDP_a_matched_band_fractions_924_440_693_330_462_220 | 0.7514/0.7304/0.7720 | -/-/- | L520, L618, L619 |
| 5 | M2 | SA_NO3 | R_LF_static_LDA_KP_ratio_T_to_KDP_a_PEAD_numerators | 0.7502 | - | L619 |
| 6 | M2 | SA_NO3 | R_LF_static_LDA_KP_ratio_T_abs_T_minus_1 | 0.2486 | - | L619 |
| 7 | M13 (FIXES item 8) | SA_NO3 | powder_SHG_x_KDP_lowest_omega_production_ar1083 | 5.022 | x KDP | L187, L642, L166 |
| 8 | M13 (FIXES item 8) | SA_NO3 | powder_SHG_x_KDP_lowest_omega_LF_static_T2_scaled_estimate_production_ar1083 | 2.835 | x KDP | L187, L619, L1119, L1120 |
| 9 | M3 | AlP_zincblende | d14_static_LDA_DFPT_full_ecut30_k6_normalisation_test | 20.78 | pm/V | L149 |
| 10 | M3 | AlP_zincblende | d14_static_LDA_DFPT_PEAD_ecut30_k6_normalisation_test | 19.83 | pm/V | - |
| 11 | M3 | AlP_zincblende | optic_R_over_DFPT_static_d14_ecut30_k6_nbs58 | 1.148 | - | L149 |
| 12 | M3 | AlP_zincblende | optic_RAR_over_DFPT_static_d14_ecut30_k6_nbs58 | 2.296 | - | L149 |
| 13 | M3 | AlP_zincblende | optic_RAR_over_R_static_d14_ecut30_k6_nbs58 | 2.000 | - | - |
| 14 | M3 | AlP_zincblende | optic_R_over_DFPT_static_d14_min_max_10_runs | 1.095/1.205 | -/- | L149 |
| 15 | M3 | AlP_zincblende | optic_RAR_over_DFPT_static_d14_min_max_10_runs | 2.191/2.410 | -/- | L149 |
| 16 | M3 | AlP_zincblende | eps_minus_1_IPA_over_DFPT_static_ecut30_k6_nbs58 | 1.105 | - | - |
| 17 | M3 | AlP_zincblende | chi2_static_LDA_calc_DalCorso1996 | 39 | pm/V | - |
| 18 | M3 | AlP_zincblende | d123_static_LDA_calc_Veithen2005 | 21 | pm/V | - |
| 19 | M3 | AlP_zincblende | d123_static_LDA_calc_DalCorso1996_as_tabulated_Veithen2005 | 19 | pm/V | - |
| 20 | M3 | AlP_zincblende | d14_static_LDA_DFPT_ecut30_k6_over_DalCorso1996_half_chi2_and_Veithen2005_d123 | 1.066/0.990 | -/- | - |
| 21 | M4 | SA_NO3 | d_sq_powder_total_power_par_plus_perp_1064nm_production_ar1083 | 0.57436 | (pm/V)^2 | L694 |
| 22 | M4 | SA_H2PO4 | d_sq_powder_total_power_par_plus_perp_1064nm_production_ar1083 | 0.22427 | (pm/V)^2 | - |
| 23 | M4 | SA_ClO4 | d_sq_powder_total_power_par_plus_perp_1064nm_a8_ar1083 | 0.01898 | (pm/V)^2 | L323 |
| 24 | M4 | KDP_a_Fdd2 | d_sq_powder_total_power_par_plus_perp_1064nm_production_ar1083 | 0.09853 | (pm/V)^2 | - |
| 25 | M4 | KDP_b_ice | d_sq_powder_total_power_par_plus_perp_1064nm_production_ar1083 | 0.09750 | (pm/V)^2 | - |
| 26 | M4 | SA_NO3 | powder_SHG_total_power_x_KDP_1064nm_production_ar1083 | 5.829 | x KDP | L187 |
| 27 | M4 | SA_NO3 | powder_SHG_total_power_x_KDP_b_1064nm_production_ar1083 | 5.891 | x KDP | L203 |
| 28 | M4 | SA_H2PO4 | powder_SHG_total_power_x_KDP_1064nm_production_ar1083 | 2.276 | x KDP | L629 |
| 29 | M4 | SA_H2PO4 | powder_SHG_total_power_x_KDP_b_1064nm_production_ar1083 | 2.300 | x KDP | L630 |
| 30 | M4 | SA_ClO4 | powder_SHG_total_power_x_KDP_1064nm_a8_ar1083 | 0.193 | x KDP | L631 |
| 31 | M4 | SA_ClO4 | powder_SHG_total_power_x_KDP_b_1064nm_a8_ar1083 | 0.195 | x KDP | L632 |
| 32 | M4 | SA_NO3 | R_LF_static_LDA_total_power_powder | 0.4881 | - | L618, L621, L622 |
| 33 | M4 | KDP_a_Fdd2 | R_LF_static_LDA_total_power_powder | 0.7113 | - | L520, L522, L523 |
| 34 | M4 | SA_NO3 | R_LF_static_LDA_total_power_ratio_T_to_KDP_a | 0.6862 | - | L619 |
| 35 | M5 | SA_NO3 | Kleinman_spread_lowest_omega_normalised_by_max_abs_d_production_ar1083 | 16.7 | % | L186 |
| 36 | M5 | SA_H2PO4 | Kleinman_spread_lowest_omega_normalised_by_max_abs_d_production_ar1083 | 23.8 | % | L175, L245 |
| 37 | M5 | SA_ClO4 | Kleinman_spread_lowest_omega_normalised_by_max_abs_d_a8_ar1083 | 26.4 | % | L329 |
| 38 | M5 | KDP_a_Fdd2 | Kleinman_spread_lowest_omega_normalised_by_max_abs_d_production_ar1083 | 5.1 | % | L690 |
| 39 | M5 | KDP_b_ice | Kleinman_spread_lowest_omega_normalised_by_max_abs_d_production_ar1083 | 2.5 | % | L691 |
| 40 | M9 | SA_H2PO4 | max_abs_d_par_over_directions_1064nm_production_ar1083 | 1.0958 | pm/V | L169, L1156 |
| 41 | M9 | SA_ClO4 | max_abs_d_par_over_directions_1064nm_a8_ar1083 | 0.2416 | pm/V | L323, L1156 |
| 42 | M11 | SA_NO3 | Delta_HSE_shift_spread_VB_top_CB_bottom_0.5eV_Gamma_NC_rank_matched | 0.2458/0.1003 | eV/eV | L153 |
| 43 | M11 | SA_NO3 | Delta_HSE_pair_correction_minus_Delta_HSE_min_max_VB_top_CB_bottom_0.5eV_Gamma_NC_rank_matched | -0.2996/+0.0465 | eV/eV | L153 |
| 44 | M11 | SA_NO3 | Delta_HSE_shift_spread_VB_top_CB_bottom_1.0eV_Gamma_NC_rank_matched | 0.3785/0.1003 | eV/eV | L153 |
| 45 | M11 | SA_NO3 | Delta_HSE_pair_correction_minus_Delta_HSE_min_max_VB_top_CB_bottom_1.0eV_Gamma_NC_rank_matched | -0.4323/+0.0465 | eV/eV | L153 |
| 46 | m2 | SA_NO3 | R1_linear_IPA_over_LF_LDA_sciss0_xx_yy_zz | 1.3616/1.3497/1.3498 | -/-/- | - |
| 47 | m2 | SA_NO3 | R1_linear_IPA_over_LF_PBE_sciss0_xx_yy_zz | 1.3551/1.3417/1.3413 | -/-/- | L206 |
| 48 | m2 | SA_NO3 | R1_linear_LDA_vs_PBE_sciss0_rel_diff_xx_yy_zz | +0.49/+0.60/+0.64 | %/%/% | L206 |
| 49 | m20 | KDP_a_Fdd2 | d_static_DFPT_LDA_full_mm2proj_d36_d14_tetragonal_frame | 0.515132/0.515132 | pm/V | L519, L522, L164 |
| 50 | m20 | KDP_a_Fdd2 | d_static_IPA_LDA_nbs440_d36_d14_tetragonal_frame | 0.714728/0.698878 | pm/V | L519, L523 |
<!-- ROWS:END -->

### Where each row is meant to go

Line numbers are those of R1's "Where" in the reviewed draft.

| rows | manuscript sentence / cell |
|---|---|
| 1–2 | §3.5 (l. 606–620): a new sentence on what the pilot implies for the largest-component ratio (R1 M1, change 2), e.g. "for max\|d\|/d36 the pilot gives a factor 0.89 (the largest component changes from d33 to d12 = d26), against T = 0.75 for the powder ratio"; abstract / highlight 3 / Conclusions: the wording "the powder ratio need not cancel local fields" (change 4); Table 4 note next to the SA_NO3 entries (change 3); Table S14 |
| 3 | the same §3.5 sentence or Table S14: for single components T_il = 1.05 (d12) and 1.22 (d26), so the ratio may rise |
| 4–6 | §3.5 and Table 5 entry (vi): the robustness of T, as error bars or a note on Fig. 5c (R1 M2, change 1); \|T − 1\| beside the 20 % criterion (change 2, with the protocol-track row) |
| 7–8 | Table S11 and §3.5 l. 621–635: both variants of the estimate, 2.835 (static) and 3.39 (1064 nm, L1120) (R1 M13, change 1) |
| 9–16 | SI: a new short section "Normalisation of the IPA χ(2) (AlP check)" (R1 M3, change 3; SI `\open` l. 187); §2.3 l. 187–195: χ_IPA = (χ_R + χ_AR)/2 in optic's normalisation, with R/DFPT 1.15 and (R+AR)/DFPT 2.30 as the reason (changes 1, 4) |
| 17–20 | the same SI section: the absolute anchor d = χ/2 (Dal Corso 39 → 19.5 pm/V; Veithen 21 pm/V; our 20.78 pm/V) |
| 21–31 | §2.3 l. 219–225 (Eq. (2) is the longitudinal average) and §3.4 l. 534–539; Table 4 note c; an SI table of the total-power averages and ratios beside L187 / L203 / L629–L632 (R1 M4, first option) |
| 32–34 | §3.5 or Table 5 (vi): T with the total-power average (0.686), and the remark that T of record does not depend on the static Kleinman asymmetry (R1 M4 / M5) |
| 35–39 | §2.3 l. 195–200 and the last column of Table 4: the Kleinman spread normalised by max\|d\| (R1 M5, change 2) |
| 40–41 | Table S10 beside L1156 (SA_NO3); §2.3 / Table 4 caption: max\|d\| is frame-dependent, the frame-free bound is max\|d∥\| (R1 M9, change 2) |
| 42–45 | §3.2 l. 423–430: the range over which the hybrid correction varies between states at Γ (R1 M11, change 1) and whether it is below the ±0.3 eV scissor step (change 2: yes within 0.5 eV, no at 1.0 eV for the VB) |
| 46–48 | §3.5 l. 631–632, assumption (iii): R1_LDA and R1_PBE differ by at most 0.64 % (R1 m2); the reason for LDA is in row 48's note (DESIGN.md) |
| 49–50 | §3.4 / §4 (vii) or Table S14: the absolute static LDA DFPT d36 of KDP_a, 0.5151 pm/V (R1 m20); the literature comparison is not made (§8) |

## 7. Findings and deviations (beyond rounding)

No value differs beyond rounding from a summary.csv row, a note, a RESULT file or R1's own arithmetic:

- 0.8895 vs R1's "about 0.89";
- the matched T 0.7304–0.7720 and the PEAD T 0.7502;
- T_max 1.0479 / 1.2184;
- AlP 1.15–1.16 / 2.30;
- the static estimate 5.022 × T² = 2.835;
- R6 +0.49 / +0.60 / +0.64 %;
- SA_NO3 max\|d∥\| 1.4992.

Points the lead should know:

1. **Identity of the largest component (M1).** R1 writes "the largest component changes identity". This holds, but the
   pilot's IPA largest component is d33 (1.682273 pm/V at nband_sum 924 and 693; d12 at 462), with d11 at 99.6 % of
   it. It is not the production d11. The DFPT largest is d12 = d26 (1.078443). With the IPA side taken at d11 the factor
   is 0.8929 instead of 0.8895. The note gives both. The L619 note already prints "d12/d33/d33 at nband_sum 462/693/924".
2. **The coefficient set printed as Kurtz–Perry (M4; corrected after VERIFY F-1).** R1 quotes 19/105, 13/105, 44/105,
   13/105, 5/7 (Cheng et al., Eq. 10). Read as printed, with the cross term over the three cyclic (a, b, c), the set is
   rotation-invariant and equals exactly (11/12)⟨d∥²⟩ + (7/4)⟨d⊥²⟩ of the Kleinman-symmetrised tensor. It is neither
   the longitudinal average (lone d33: 15/105) nor ∥ + ⊥ (18/105); it gives 19/105. Cheng's own mm2 form (Eq. 11)
   doubles the cross term, as if it ran over all six orderings; that reading is not rotation-invariant, so its numbers
   (which the first version of the notes printed) were artefacts of the calculation frame and are removed.
   - Salt/KDP ratios, KDP_a / KDP_b, at 1064 nm:

     | salt | ∥ (rows of record) | ∥ + ⊥ (rows 26–31) | cyclic set (11/12, 7/4) | ⟨\|P\|²⟩ |
     |---|---|---|---|---|
     | SA_NO3 | 5.999 / 6.381 (L187 / L203 print 6.00 / 6.38) | 5.829 / 5.891 | 5.829 / 5.791 | 5.751 / 5.681 |
     | SA_H2PO4 | 2.341 / 2.490 (L629 / L630) | 2.276 / 2.300 | 2.277 / 2.262 | 2.246 / 2.219 |
     | SA_ClO4 (A8) | 0.236 / 0.251 (L631 / L632) | 0.193 / 0.195 | 0.177 / 0.175 | 0.173 / 0.171 |

     (every value from `derived3_values.json` kp.ratios, printed in the notes of rows 26–31; the ∥ column reproduces the
     L-rows.) Against KDP_a the cyclic set and ∥ + ⊥ agree to 0.006 % (SA_NO3) and 0.034 % (SA_H2PO4); for SA_ClO4 the
     cyclic set is 8.3 % lower. Against KDP_b the cyclic set is 1.7 % lower for both SA_NO3 and SA_H2PO4 and 9.9 % lower
     for SA_ClO4. Pilot T: 0.7514 (∥, L619), 0.6862 (∥ + ⊥, row 34), 0.6531 (cyclic set), 0.6544 (⟨\|P\|²⟩).
   - The rows use the exact ∥ + ⊥ average. Which average the paper calls "Kurtz–Perry" is an owner question (§9).
3. **The total-power averages include the non-Kleinman part of d.** The longitudinal average does not. Hence
   T_tot = 0.6862 (\|T − 1\| 0.3138) carries the static IPA Kleinman asymmetry, which T of record does not. Against
   the parallel ratios, the total-power salt/KDP ratios are lower by 2.8 % (SA_NO3, SA_H2PO4 vs KDP_a), 7.7 / 7.6 %
   (vs KDP_b), and 18.4 / 22.5 % (SA_ClO4 vs KDP_a / KDP_b).
4. **Normalised Kleinman spread (M5).** Normalised by max\|d\|, the spreads are 16.7 / 23.8 / 26.4 / 5.1 / 2.5 %
   (SA_NO3 / SA_H2PO4 / SA_ClO4 / KDP_a / KDP_b).
   - **SA_ClO4.** R1 explains its 107.8 % by the tiny pair d23/d34. Normalised, it is still 26.4 %, because the whole
     SA_ClO4 tensor is small (max\|d\| 0.23 pm/V; not band-converged).
   - **SA_H2PO4.** The largest normalised set (d15/d31) is not the set of L175 (d24/d32). On the nb14 EVK at 1288 bands
     it falls to 18.9 %.
5. **M11 against the ±0.3 eV step.** Within the 0.5 eV window, the VB / CB spreads are 0.2458 / 0.1003 eV and every
   pair deviation is in −0.2996 … +0.0465 eV, so inside 0.3 eV (barely, for the pair 82 → 87). In the 1.0 eV window, the
   VB spread is 0.3785 eV and the pair deviation reaches −0.4323 eV (79 → 87), both beyond it. Rank matching is a proxy
   (A6 §7 called these "Diagnostic only, not rows"; they are rows now because R1 M11 asks for them). Windows are
   measured from the Γ edges: the Γ PBE gap is 3.7146 eV, while L38 gives the indirect band-edge gap of 3.6674 eV.
6. **AlP range.** The L149 note prints "1.15–1.16". Over all 10 runs, R/DFPT is 1.095–1.205 and rises with the optic
   band count. Rows 14–15 give the full range, and the ecut-30 / 58-band values (1.148 / 2.296) are the reference.
7. **`validation/optic_antiresonant/normalisation/RESULT.md` md5 (18427461) ≠ its entry in that folder's MD5SUMS.txt
   (0c1e40e3).** RESULT.md was edited after the 16 Nov review (commit be31188). The rows cite the committed version.
   Every number comes from norm_summary.json (md5 matches MD5SUMS.txt) and the raw outputs (all 52 match runs/MD5SUMS.txt).
8. **Decimals of the estimate.** The static estimate is a row at 3 decimals (2.835, as FIXES / R1 quote it). Its 1064 nm
   sibling L1120 has 2 decimals (3.39). D-18 lets the text round for display.
9. **Literature anchors read in preprints only** (arXiv versions of Dal Corso 1996 and Veithen 2005). RESULT.md §3
   already quoted the same values. Cheng 2018 is a preprint too.
10. **Units.** Multi-value rows use the repeated style ("-/-", "%/%/%", "eV/eV") of L1124 / L1134. The two pm/V pairs
    of m20 keep a single "pm/V", as their siblings L519–L523 and L620–L622 do.

## 8. Not made

- **Lacivita et al. 2009 (and Trinquet 2024) KDP DFPT/CPKS d36** for comparison with row 49 (R1 m20): not read in this
  track. This is a literature-track task. Row 49 is ready for that comparison.
- **The scaled max\|d\|/d36 estimate** (L625 × factor = 2.126): not made. The factor is static LDA without scissor, and
  no 1064 nm local-field calculation exists. Making an estimate row is the lead's call.
- **The 0.2 eV-window M11 rows and the A6 top-10 / bottom-10 spreads:** in the notes only.
- **Rows on the printed Kurtz–Perry coefficient set (cyclic reading) and on ⟨\|P\|²⟩:** in the notes only (§7 point 2).
  The six-ordering reading is in no note, because it depends on the frame.
- **The PLAN 6.5 criterion protocol row:** made by the `protocol` track.
- **The type-I phase-matched d_eff (R1 M13 option):** needs n(λ) phase matching. It is not in this track's list;
  L688 exists as information.

## 9. Owner questions

1. Which powder average should the paper call "Kurtz–Perry"? The options are:
   - the longitudinal ⟨d∥²⟩ (the rows of record, Eq. (2); lone d33 15/105);
   - the total power ⟨d∥²⟩ + ⟨d⊥²⟩ (rows 21–34; forward detection without an analyser; lone d33 18/105);
   - the set printed as Kurtz–Perry by later papers (Cheng et al. Eq. 10, read as printed), which equals
     (11/12)⟨d∥²⟩ + (7/4)⟨d⊥²⟩ (lone d33 19/105; Kurtz & Perry 1968 not read here);
   - the dipole-integrated power ⟨\|P\|²⟩ = ⟨d∥²⟩ + 2⟨d⊥²⟩ (lone d33 21/105).

   For SA_NO3 and SA_H2PO4 against KDP_a the last three give the same ratio within 1.4 % (∥ + ⊥ and the cyclic set
   within 0.04 %), and all three are 2.7–4.2 % below the longitudinal ratio. Against KDP_b (7.6–11.0 % below) and for
   SA_ClO4 (18–32 % below) the conventions differ more (§7 point 2).
2. The static estimate 2.835 (3 decimals) next to L1120 3.39 (2 decimals): keep, or round to 2.84 for symmetry?
3. Are the AlP literature anchors, read in the arXiv preprints (versions of record not read), acceptable for the SI?
   The verifier re-fetched the three preprints and found the same md5 and the same printed values.

## 10. Fixes after VERIFY

The independent verification (`VERIFY.md`, md5 63664b7e, verdict READY-WITH-FIXES) reproduced all 50 values under both
half-up and half-even rounding, and found no value mismatch. VERIFY.md itself was not edited. What was changed:

**F-1 (required): the coefficient set printed as Kurtz–Perry.**
- **The error.** The first version summed Cheng's 13/105 cross term over all six orderings of distinct (a, b, c), to
  match their mm2 Eq. 11. That reading is not rotation-invariant, so the numbers it put in the notes of rows 21–34
  (0.695547, 0.280063, 0.020388, 0.102536, 0.121866 (pm/V)²; ratios 6.7835, 5.7075, 2.7314, 2.2981, 0.1988, 0.1673;
  R_LF 0.4630 / 0.7122; T 0.6501) depended on the calculation frame. README §7.2's claim that no a⟨d∥²⟩ + b⟨d⊥²⟩
  reproduces the set was also wrong.
- **compute_derived3.py.** `kp_cheng_cyclic` now reads the cross term as printed in Eq. 10: three cyclic terms. The new
  STOP checks are:
  - the identity with (11/12)⟨d∥²⟩ + (7/4)⟨d⊥²⟩ of the Kleinman-symmetrised tensor, for every tensor;
  - invariance over 2000 seeded random rotations;
  - the lone-component values 19/105, 5/7 and 44/105.

  The six-ordering reading stays only in `kp.kp_reading_test`: its calculation-frame value is labelled frame-dependent
  and given with its range over the rotations. ⟨|P|²⟩ ratios and pilot T were added (minor note 1).
- **independent_check.py.** It does the same checks by its own route: written-out sums, the product rule on the
  symmetrised tensor, and three fixed Euler rotations. It also shows that the six-ordering reading changes under those
  rotations.
- **make_rows.py.** The notes of rows 21–34 now give the cyclic values (with the identity) and ⟨|P|²⟩, and say that the
  six-ordering reading is not invariant. No six-ordering number is in any note.
- **lit_anchor.json.** "reading_of_the_cyclic_sum" is corrected; its md5 went from e17bd13f to 954d9777, and the
  literature rows cite the new md5.
- **README.** §3, §4 (M4), §5, §7 point 2 and §9 question 1 are rewritten.
- **Result.** The cyclic set agrees with VERIFY: salt/KDP_a 5.829 / 2.277 / 0.177 and salt/KDP_b 5.791 / 2.262 / 0.175.
  The six-ordering ranges over 2000 frames (SA_NO3 0.602–0.798, KDP_a 0.102–0.135, KDP_b 0.101–0.134 (pm/V)²) are
  consistent with VERIFY's 20,000-frame ranges, and slightly narrower (0.600–0.799, 0.102–0.135, 0.101–0.134).

**F-2 (required): the AlP extrapolation rule (rows 11–15).**
- **The fix.** The level of theory now says that both R and R+AR are linearly extrapolated from the first two grid rows
  (norm_summary chi_w0, as RESULT.md §5).
- **compute_derived3.py.** It records the first-grid-row variant of R+AR for every run.
- **Row notes.** Row 12 gives 2.2966, which rounds to 2.297. Row 13 gives 2.000141, row 15 gives 2.1906 / 2.4102; both
  keep their row values.
- **independent_check.py.** It re-reads the first row from the raw outputs. It checks that row 12 at the first row and
  with the even-in-ω estimate both round to 2.297, and that rows 13 and 15 are unchanged.

**Minor notes.**
1. **⟨|P|²⟩ convention.** Its ratios and pilot T are added to the notes of rows 21–34, and it is named as an option in
   owner question 1.
2. **Row 1.** It now prints "|d33| 0.9432 (modulus; Re d33 0.9431, the value in the L180 note)".
3. **M11 level of theory.** It cites the eigenvalue headers at l. 536 / 1274, after the "End of self-consistent
   calculation" lines 534 / 1272. The independent check confirms the header lines.
4. **Row 34.** It labels both T values: the exact average 0.751356 and the Fibonacci value of record 0.751357.
5. **`AlP_zincblende`.** The label is kept: a test system without precedent in summary.csv. The notes of rows 9–10 say
   "test system of the optic normalisation check, not a system of the paper", and rows 11–16 name the AlP
   normalisation test in their level of theory; rows 17–19 are literature values.
6. **Row 19.** The note now says that Dal Corso's 39/2 = 19.5 pm/V is printed as 19 by Veithen (half-up rounding of 19.5
   would give 20).
7. **Owner questions 2 and 3.** They stand (§9).
8. **piserver `staged.md5`.** Its stale entries for this folder's scripts were refreshed. All 79 entries match the
   mirror and the Pi repository.

**Outputs after the fixes.**
- `derived3_values.json` e5d8b076 (`--check` byte for byte on piserver).
- `independent_check.json` 21e13766 (289 / 289 PASS).
- `make_rows.py --check` OK.

Every row's system, quantity, value, unit, date and git_commit field is unchanged. Only level_of_theory (rows 11–15 and
42–45), note and source_file (the new md5) differ.
