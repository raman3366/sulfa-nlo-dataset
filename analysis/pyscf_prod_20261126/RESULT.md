# PySCF production (item 2.1(b)): result of the msi run 26-27 Nov 2026

Written 29 Nov 2026 (Track C) from the archived outputs only. Status: **collected and recomputed; not accepted as a whole against DESIGN.md section 9** (T2, T2b, T7 and four T1 cation-beta tests fail; section 5 below). **Ruling R2 (Anantha, 29 Nov 2026, `reports/decisions/2026-11-29_DECISIONS.md`, option A): cation alpha is a result; beta and the oriented-gas SHG are indicative, with the radius/basis/charge spreads as their uncertainty. The anion alpha, which R2 does not rule on separately, is labelled as failing the basis test.** Nothing was appended to `results/summary.csv`; `rows_candidate.csv` holds 128 final candidate rows with the R2 labels (md5 d9421166, git_commit bf72a3d). No queue job, VM or file on msi was touched.

Independent verifier (29 Nov 2026): every number below was recomputed with separate code from the archived results.json files and agrees (per-run tensors to 1e-13 a.u.; T-test deltas, OG sums, eps_LL, d_OG, A3 to the printed digits). make_result.py was edited for notes and labels only (P1 values added where a note promised them; T1 flag and NOT ACCEPTED flag on the LF-2 and A3 rows; frame on the A3 rows; variant labels in 4.4/4.6; T5/T6 fractions labelled; P1/P6 label on the LUMO sentence). collect_result.py was changed in one place: the SA_ClO4 periodic static d now comes from the 2,024-band run that the owner's option A (25 Nov) names, not the staged 1,012-band file; this moves only the SA_ClO4 periodic comparisons (information, no criterion). No row value changed.

Frame of every tensor below: the crystal Cartesian frame of the calculation cell, x || a, y in the a-b plane (|| b for the orthorhombic and b-unique monoclinic cells), z = x cross y (system_info 'frame'); SA_Cl in the CIF's Pbnb setting; SA_NO3 in the primitive C-centred calculation cell, same Cartesian frame. alpha_ij = d mu_i / d F_j; beta in the Taylor (T) convention mu = mu0 + alpha F + 1/2 beta F F, static, Kleinman-symmetric (route A). beta_vec_i = (1/3) sum_j (beta_ijj + beta_jij + beta_jji). Atomic units unless stated.

## 1. Sources and recomputation

- Archive: `/root/sulfa-nlo-archive/msi/runs/pyscf_prod_20261126/` (pull of msi `/data/runs/pyscf_prod_20261126`), `MD5SUMS` md5 e173c062 with 1003 entries; every entry re-hashed here: 0 mismatches.
- Driver log `logs/driver.log` (md5 7d693657): 105 runs started, 105 ended, 105 PASS, 0 FAIL, 7 conditional runs not needed (P6/A6/T1b of SA_NO3; A6 of the other four salts). First line 2026-11-26T22:06:26+0530, last 2026-11-27T17:53:19+0530.
- Owner policies used by the driver (`policy/`): `p0d_daug_cation.json` (pyscf_default_canonical_orthogonalisation_1e-6, runs M1-SA_NO3, M2-SA_NO3); `t8_max_cycles.json` (max_cycles 12; applied to Q-SA_Cl and Q-SA_SO4, written before they started).
- Own code: `collect_result.py` (md5 f5905013) re-reads the 78 archived `results.json` files, symmetrises alpha, recomputes beta_vec and the norms, P0a-c/e/g, T1-T8, and the oriented-gas sums with its own crystal handling (ASE read of the archived relax_fixedcell.out, spglib symprec 1e-3); it imports none of the production scripts. Output `result_recompute.json` (md5 6fbad0cc); `make_result.py` writes this file and the rows from it.
- Agreement with the msi outputs: stored vs recomputed alpha_iso, |beta_vec|, |beta|_F max abs diff 1.1e-13 a.u.; every T1, T2, T2b, T3, T5, T6, T7, anion-basis and T8 pass/fail identical to the verdict files; oriented gas: eps_LL max abs diff 1.3e-15, d (LF-1 HSE) max abs diff 5.7e-08 pm/V (relative ~1e-7: the SI beta factor here is DESIGN 7's 3.206361e-53, og_analysis.py uses 3.2063613061e-53).
- Cost: 78 PySCF runs, 18.6 h of run wall time (plus phase 1 and the tool steps; driver 2026-11-26T22:06 to 2026-11-27T17:53 IST); design estimate 13.5-17.5 h, bound 30 h. Largest max RSS 2.89 GiB, largest sampled swap 28.3 MiB (P0g limit 6.0 GiB).

## 2. Verdicts against DESIGN.md section 9 (criteria fixed before the runs)

| id | test | criterion (DESIGN 9) | result (recomputed here) | verdict |
|---|---|---|---|---|
| V0 | dry builds | nao/naux as section 5; P0d | SA_NO3 cation nao/naux: aug-cc-pVDZ 338/1276, aug-cc-pVTZ 717/1600, d-aug (ETB) 473/2822, (D+d) (ETB) 343/2253 (= DESIGN 5 table and the ETB estimates); d-aug cation min overlap eigenvalue 2.55e-10 < 1e-7, deferred to the owner (approved 2026-11-27) | PASS |
| V1 | cutter regression on the gate cluster | <= 1e-8, field <= 1e-6 a.u. | positions 5.0e-09 A, charges 4.4e-16, field vs log 2.7e-07 a.u., rock salt 1.747565 | PASS |
| V2 | cpks_prod.py flags off vs BLAS A/B | <= 1.3e-7 rel | alpha_iso 5.5e-10, |beta_vec| 1.9e-09 (recomputed 91.599673 / 369.87866 a.u.) | PASS |
| V3 | ESP fitter | sum q exact, dipole <= 2 % | sum q - 1 = 2.2e-16, KKT vs null space 5.1e-12 e, dipole 0.145 %, ESP rel. RMS 1.32 % | PASS |
| V4 | oriented-gas code | 1e-10 | msi selftest PASS; independently, the sums here agree with og/*.json (above) and F_norm with struct_descriptors.json to 2.3e-12 | PASS |
| V5 | d-aug basis file | even-tempered, md5 | md5 daeb3eae; BSE cross-check H, C, N, O | PASS |
| V6 | dynamic alpha | only if OD-11 = D1 | not applicable (OD-11 = D0) | n/a |
| V7 | wB97X-D FF smoke gate | gate G0-G2 | gate PASS, route A (analytic 2n+1 incl. k_xc) | PASS |
| P0a-g | every run (78) | SCF 1e-12/1e-8 <= 200 cycles; CPKS residual <= 1e-6; alpha pos. def.; overlap >= 1e-7; MM = -q_QM, contact >= 1.3 A, neutral cell, anion HOMO < 0; RSS + swap <= 6 GiB | max SCF cycles 36; max CPKS residual 5.6e-08; max |alpha_own - alpha_pkg| 1.0e-12; min QM-MM contact 1.4760 A; all anion HOMOs < 0; E3_xc/|beta_A| 0.0027-0.0593 (P0f, information); d-aug cation P0d by the owner's exception (17 overlap eigenvectors <= 1e-6 removed), aug-cc-pVTZ cation 3 removed | PASS (recomputed; driver p0.json agree) |
| T1 | radius, SA_NO3 | alpha_iso <= 0.5 %, principal <= 1 %; cation |beta_vec| <= 2 %, |beta|_F <= 3 %, angle <= 3 deg (or abs <= 1 % of bare |beta_vec|); anion |beta|_F <= 3 % | cation alpha_iso 0.0224 %, principal 0.0382 %; |beta_vec| 3.19 % (abs 3.04 vs floor 4.82), |beta|_F 0.268 %, angle 2.51 deg; anion alpha_iso 0.0497 %, |beta|_F 0.0634 % | cation PASS (by the floor), anion PASS |
| T1 | radius, SA_H2PO4 | alpha_iso <= 0.5 %, principal <= 1 %; cation |beta_vec| <= 2 %, |beta|_F <= 3 %, angle <= 3 deg (or abs <= 1 % of bare |beta_vec|); anion |beta|_F <= 3 % | cation alpha_iso 0.0785 %, principal 0.493 %; |beta_vec| 29.9 % (abs 27.99 vs floor 4.76), |beta|_F 20.2 %, angle 19.35 deg; anion alpha_iso 0.0487 %, |beta|_F 0.924 %; **20 vs 25 A** cation |beta_vec| 1.73 % (abs 1.64), |beta|_F 0.867 %, angle 0.56 deg (vector diff 1.88) | cation FAIL, anion PASS; 20/25: PASS |
| T1 | radius, SA_ClO4 | alpha_iso <= 0.5 %, principal <= 1 %; cation |beta_vec| <= 2 %, |beta|_F <= 3 %, angle <= 3 deg (or abs <= 1 % of bare |beta_vec|); anion |beta|_F <= 3 % | cation alpha_iso 0.244 %, principal 0.986 %; |beta_vec| 68.3 % (abs 76.39 vs floor 4.34), |beta|_F 55 %, angle 7.90 deg; anion alpha_iso 0.0559 %, |beta|_F 1.8 %; **20 vs 25 A** cation |beta_vec| 21.9 % (abs 31.37), |beta|_F 18.1 %, angle 3.91 deg (vector diff 32.53) | cation FAIL, anion PASS; 20/25: FAIL |
| T1 | radius, SA_Cl | alpha_iso <= 0.5 %, principal <= 1 %; cation |beta_vec| <= 2 %, |beta|_F <= 3 %, angle <= 3 deg (or abs <= 1 % of bare |beta_vec|); anion |beta|_F <= 3 % | cation alpha_iso 0.0491 %, principal 0.453 %; |beta_vec| 29.4 % (abs 27.25 vs floor 4.95), |beta|_F 14.8 %, angle 20.68 deg; anion alpha_iso 0.0184 %, |beta|_F 0.136 %; **20 vs 25 A** cation |beta_vec| 3.91 % (abs 3.48), |beta|_F 2.25 %, angle 3.65 deg (vector diff 6.75) | cation FAIL, anion PASS; 20/25: FAIL |
| T1 | radius, SA_SO4 | alpha_iso <= 0.5 %, principal <= 1 %; cation |beta_vec| <= 2 %, |beta|_F <= 3 %, angle <= 3 deg (or abs <= 1 % of bare |beta_vec|); anion |beta|_F <= 3 % | cation alpha_iso 0.0755 %, principal 0.47 %; |beta_vec| 55 % (abs 30.00 vs floor 4.04), |beta|_F 21.1 %, angle 8.79 deg; anion alpha_iso 0.0167 %, |beta|_F 0.00577 %; **20 vs 25 A** cation |beta_vec| 21.6 % (abs 14.99), |beta|_F 9.03 %, angle 7.87 deg (vector diff 17.20) | cation FAIL, anion PASS; 20/25: FAIL |
| T1 | floor use | owner: absolute floor 1 % of the bare |beta_vec| | |beta_vec| passed only through the floor: SA_NO3 15/20 A, SA_Cl 20/25 A; |beta|_F or angle passed only through the floor: none (so no verdict depends on applying the floor to the angle) | - |
| T2 | basis, SA_NO3 cation: d-aug-cc-pVDZ, embedded (M1) | alpha < 2 %; |beta_vec|, |beta|_F < 10 % | alpha_iso 0.505 %, principal 0.785 %; |beta_vec| 124.46 vs 95.15 (30.8 %), |beta|_F 16 %, angle 1.60 deg | FAIL |
| T2 | basis, SA_NO3 cation: aug-cc-pVTZ, embedded (M3) | alpha < 2 %; |beta_vec|, |beta|_F < 10 % | alpha_iso 0.19 %, principal 0.264 %; |beta_vec| 114.97 vs 95.15 (20.8 %), |beta|_F 12.3 %, angle 1.14 deg | FAIL |
| T2 | basis, SA_NO3 cation: d-aug-cc-pVDZ, bare (M2 vs P5) | alpha < 2 %; |beta_vec|, |beta|_F < 10 % | alpha_iso 0.267 %, principal 0.323 %; |beta_vec| 475.20 vs 481.60 (1.33 %), |beta|_F 1.23 %, angle 0.06 deg | PASS |
| T2 | basis, five embedded anions (M10) | alpha_iso and each principal < 2 % (beta reported) | aug-cc-pVTZ (iso/principal max): SA_NO3 3.51 %/5.34 %; SA_H2PO4 1.73 %/2.25 %; SA_ClO4 2.2 %/2.47 %; SA_Cl 17.6 %/20.3 %; SA_SO4 3.12 %/3.47 %. d-aug: SA_NO3 7 %/9.95 %; SA_H2PO4 3.91 %/4.77 %; SA_ClO4 5.22 %/5.88 %; SA_Cl 28.7 %/29.1 %; SA_SO4 6.69 %/7.11 % | FAIL (10 of 10) |
| T2b | aug-cc-pV(D+d)Z | as T2 | SA_NO3 cation: alpha_iso 0.0393 %, |beta_vec| 10.7 %, |beta|_F 10.6 %; anions alpha_iso SA_H2PO4 0.296 %; SA_ClO4 0.401 %; SA_Cl 0.266 %; SA_SO4 0.424 % | cation FAIL; anions PASS 4 of 4 |
| T3 | wB97X-D vs CAM-B3LYP, SA_NO3 cation | no pass/fail; flag > 25 % / > 5 % | alpha_iso 0.0763 %, |beta_vec| 0.765 %, |beta|_F 1.89 %, angle 1.26 deg | no flag |
| T4 | Romberg field step | covered by the gate + V7 | gate route A = FF to 2e-4 (20 Nov); V7 PASS | covered |
| T5 | grid 6 vs 5 | alpha_iso <= 0.1 %; beta <= 0.5 % | relative (fractions, not %): alpha_iso 1.8e-07, |beta_vec| 4.9e-06, |beta|_F 1.9e-06 | PASS |
| T6 | conventional vs DF, def2-SVP bare | alpha <= 0.1 %; beta <= 0.5 % | relative (fractions, not %): alpha_iso 1.0e-05, principal 8.7e-05, |beta_vec| 2.6e-05, |beta|_F 1.4e-05 | PASS |
| T7 | point vs Gaussian MM 1.0 A, SA_NO3 cation | alpha_iso <= 1 %, |beta_vec| <= 5 % | 1.0 A: alpha_iso 0.00892 %, |beta_vec| 54.5 %; 0.5 A (information): 0.0986 %, 15.6 % | FAIL |
| T7 | point vs Gaussian MM 1.0 A, SA_SO4 anion | alpha_iso <= 1 %, |beta|_F <= 5 % | 1.0 A: alpha_iso 2.52 %, |beta|_F 11.1 %; 0.5 A (information): 1.61 %, 7.3 % | FAIL |
| T7 | point vs Gaussian MM 1.0 A, SA_H2PO4 anion | alpha_iso <= 1 %, |beta|_F <= 5 % | 1.0 A: alpha_iso 0.349 %, |beta|_F 18.9 %; 0.5 A (information): 0.727 %, 8.25 % | FAIL |
| T8 | self-consistent ESP charges | max dq <= 1e-3 e, dmu <= 1e-3 a.u., <= 8 cycles (owner: 12) | SA_NO3 7 cycles (cap 8), dq 3.1e-05 e, residual 2.4e-05 e, dmu 1.5e-04 a.u.; SA_H2PO4 7 cycles (cap 8), dq 8.6e-05 e, residual 7.8e-05 e, dmu 4.0e-04 a.u.; SA_ClO4 6 cycles (cap 8), dq 2.1e-04 e, residual 1.1e-04 e, dmu 4.8e-04 a.u.; SA_Cl 8 cycles (cap 12), dq 9.4e-05 e, residual 2.4e-05 e, dmu 6.0e-04 a.u.; SA_SO4 7 cycles (cap 12), dq 4.6e-05 e, residual 5.7e-05 e, dmu 2.4e-04 a.u. | PASS 5 of 5; all within the original 8 cycles |
| T9 | SO4 2- site symmetry | reported; symmetrised tensor used | A1 deviation from 2-fold invariance: alpha 1.1e-14, beta 2.9e-12 | reported |
| T10 | oriented-gas symmetry | map RMSD <= 0.02 A; forbidden <= 1e-10 | atom-by-atom images of the QM ions under all operations within 7.8e-15 A; SA_Cl/SA_SO4 B sums 0.0e+00 of the norm sum; forbidden components zero by construction | PASS |

## 3. Phase 1: charges, Ewald fields, fit-set differences (DESIGN 6.3: reported before any T1 verdict)

| salt | T8 cycles | ESP rel. RMS cation / anion | QM dipole reproduction cation / anion | |E2| cation 15 / 20 / 25 A (a.u.) | residual RMS after the field fit, cation 15 / 20 / 25 A (a.u.) | fit-set difference -> implied |beta_vec| shift at the gate slope, cation 20 A / 25 A (a.u.) |
|---|---|---|---|---|---|---|
| SA_NO3 | 7 | 1.03 % / 2.23 % | 0.243 % / 8.1 % | 0.01393 / 0.01545 / 0.01336 | 1.77e-03 / 1.31e-03 / 5.93e-04 | 2.22 / 1.33 |
| SA_H2PO4 | 7 | 0.95 % / 1.22 % | 0.0696 % / 0.824 % | 0.01947 / 0.01789 / 0.01566 | 3.76e-03 / 1.98e-04 / 4.59e-04 | 0.24 / 0.04 |
| SA_ClO4 | 6 | 0.951 % / 1.52 % | 0.227 % / 7.19 % | 0.00879 / 0.00740 / 0.00745 | 5.64e-03 / 1.89e-03 / 2.08e-03 | 4.63 / 5.98 |
| SA_Cl | 8 | 0.994 % / 2.52 % | 0.327 % / n/a (one atom) | 0.00461 / 0.00679 / 0.00744 | 6.41e-03 / 1.94e-03 / 1.83e-03 | 5.00 / 0.21 |
| SA_SO4 | 7 | 1.15 % / 1.13 % | 0.213 % / 13 % | 0.00334 / 0.00052 / 0.00249 | 3.15e-03 / 1.40e-03 / 9.75e-04 | 0.70 / 1.47 |

Implied |beta_vec| shift from the fit-set difference, relative to the reported cation |beta_vec|: SA_NO3 2.34 % (20 A); SA_H2PO4 0.0429 % (25 A); SA_ClO4 4.17 % (25 A); SA_Cl 0.231 % (25 A); SA_SO4 2.12 % (25 A).

Observation (no criterion): the salt that passes T1 at 20 vs 25 A (SA_H2PO4) has the smallest residual RMS left after the uniform-field fit at 20 and 25 A (SA_H2PO4 1.98e-04 / 4.59e-04 a.u.); the salts that fail at 20 vs 25 A have SA_ClO4 1.89e-03 / 2.08e-03 a.u.; SA_Cl 1.94e-03 / 1.83e-03 a.u.; SA_SO4 1.40e-03 / 9.75e-04 a.u. (20 / 25 A). E2 removes only the uniform part of the cluster-vs-Ewald difference; DESIGN 6.3 lists E3 (field-gradient term, new code) for the case 'T1 fails with E2'.

## 4. Headline numbers (recomputed) and their sensitivity partners

For the four salts whose T1 cation test fails at 15 vs 20 A, DESIGN 9 says 'run 25 A; report the largest radius; flag the salt'. The reported cation values for those salts are therefore the 25 A run (P6), flagged; the 20 A production value (P1, used by og_analysis.py) is shown beside it.

### 4.1 Cation alpha (accepted: every alpha criterion of T1, T2, T2b, T5, T6, T7 passes)

| salt | reported run | alpha_iso (a.u.) | A^3 | principal (a.u.) | 15 A | 20 A (P1) | 25 A | C1 charges | E0 | bare |
|---|---|---|---|---|---|---|---|---|---|---|
| SA_NO3 | P1 | 108.652 | 16.101 | 75.66/106.96/143.34 | 108.628 | 108.652 | - | 109.262 | 109.346 | 109.623 |
| SA_H2PO4 | P6 | 108.931 | 16.142 | 74.92/107.44/144.43 | 108.844 | 108.929 | 108.931 | 109.600 | 109.665 | 109.717 |
| SA_ClO4 | P6 | 108.977 | 16.149 | 75.89/107.15/143.89 | 109.141 | 108.876 | 108.977 | 109.419 | 108.971 | 108.945 |
| SA_Cl | P6 | 108.950 | 16.145 | 75.54/106.69/144.62 | 108.893 | 108.946 | 108.950 | 114.819 | 109.148 | 109.915 |
| SA_SO4 | P6 | 108.659 | 16.102 | 76.46/107.20/142.31 | 108.688 | 108.606 | 108.659 | 109.775 | 108.602 | 108.963 |

SA_NO3 cation method partners (alpha_iso, a.u.): aug-cc-pVTZ 108.859 (+0.19 %); d-aug-cc-pVDZ 109.201 (+0.50 %); aug-cc-pV(D+d)Z 108.610 (-0.04 %); wB97X-D 108.735 (+0.08 %); Gaussian MM 1.0 A 108.662 (+0.01 %).

### 4.2 Cation beta (NOT accepted: T2, T2b, T7 fail; T1 fails for four salts; indicative by ruling R2)

| salt | reported run | |beta_vec| (a.u.) | esu | |beta|_F | beta_uuu (a.u.) | angle(beta_vec, u) | 15 A | 20 A (P1) | 25 A | C1 charges | E0 | bare | bare beta_uuu, angle |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SA_NO3 | P1 | 95.15 | 8.221e-31 | 106.68 | -91.1 | 153.7 deg | 92.1 | 95.2 | - | 127.6 | 380.0 | 481.6 | 377.1, 5.2 deg |
| SA_H2PO4 | P6 | 95.25 | 8.229e-31 | 119.40 | -102.3 | 144.9 deg | 65.6 | 93.6 | 95.3 | 65.9 | 366.1 | 475.7 | 367.9, 3.6 deg |
| SA_ClO4 | P6 | 143.24 | 1.238e-30 | 134.96 | -129.1 | 175.7 deg | 188.3 | 111.9 | 143.2 | 111.6 | 150.9 | 434.2 | 327.6, 2.1 deg |
| SA_Cl | P6 | 89.08 | 7.696e-31 | 114.20 | -86.9 | 134.6 deg | 65.3 | 92.6 | 89.1 | 1549.5 | 237.2 | 494.9 | 387.8, 2.8 deg |
| SA_SO4 | P6 | 69.51 | 6.005e-31 | 95.32 | -77.5 | 155.0 deg | 84.5 | 54.5 | 69.5 | 343.8 | 48.2 | 404.4 | 310.9, 4.5 deg |

SA_NO3 cation method partners (|beta_vec|, a.u.): aug-cc-pVTZ 114.97 (+20.8 %); d-aug-cc-pVDZ 124.46 (+30.8 %); aug-cc-pV(D+d)Z 105.34 (+10.7 %); wB97X-D 95.88 (+0.8 %); grid 6 95.15 (-0.0 %); Gaussian MM 0.5 A 80.31 (-15.6 %); Gaussian MM 1.0 A 43.27 (-54.5 %).

Facts behind the beta failures:

- The embedding (C3 charges + E2 field) reduces |beta_vec| from the bare 404-495 a.u. to 55-112 a.u. (20 A) and reverses beta along the N->S axis (bare beta_uuu +311 to +388 a.u.; embedded -105 to -65 a.u.). The reported beta is the small remainder of a large cancellation, so the relative criteria of T1/T2/T7 act on a difference.
- In absolute terms (units of the bare SA_NO3 |beta_vec| = 481.6 a.u.): T2 d-aug embedded 6.09 %, TZ embedded 4.12 %, (D+d) 2.12 %, d-aug bare 1.33 %, Gaussian MM 1.0 A 10.8 % (information; the owner's absolute floor applies to T1 only).
- Bare d-aug passes T2 (1.33 %); embedded d-aug (30.8 %) and embedded aug-cc-pVTZ (20.8 %) both fail; no bare aug-cc-pVTZ run exists. OD-8 reads an embedded-only d-aug failure as spill-out (OD-10), and T7 fails as well. The embedded C3+E2 cation LUMO at 20 A (P1) is above zero (SA_NO3 +0.25, SA_H2PO4 +0.53, SA_ClO4 +0.07, SA_Cl +1.30, SA_SO4 +1.33 eV; C1+E2: -0.57, -0.98, -1.32, -2.74, -1.68; bare: -4.72, -4.73, -4.66, -4.70, -4.59 eV); at 25 A (P6): SA_H2PO4 +0.73, SA_ClO4 -0.02, SA_Cl +1.51, SA_SO4 +0.40 eV.
- The DF confound of TD-4 does not explain the failure: aug-cc-pVTZ uses its JKFIT set (naux 1600) and fails too; the optional TD-4 control was not run.
- HOMO-LUMO gaps of the cation runs (eV; P1 C3+E2 / P4 C1+E2 / P3 C3 E0 / P5 bare): SA_NO3 8.75 / 7.90 / 6.13 / 8.10; SA_H2PO4 8.77 / 7.77 / 6.10 / 8.16; SA_ClO4 8.76 / 7.32 / 8.54 / 8.29; SA_Cl 8.74 / 4.95 / 8.23 / 8.10; SA_SO4 8.68 / 5.78 / 8.68 / 8.10. The SA_Cl C1 run (P4) is an outlier: gap 4.95 eV, alpha_iso 114.8 a.u., |beta_vec| 1549 a.u. (a low-lying virtual under the C1 charges); it dominates the SA_Cl C1-vs-C3 spread and the C1 partners of the SA_Cl eps_LL.

### 4.3 Anion alpha and beta (NOT accepted: T2 anion alpha fails for all five; R2: labelled as failing the basis test, beta indicative)

| salt | alpha_iso A1 (a.u.) | A^3 | principal | 15 A (A2) | C1 (A3L) | bare (A4) | aug-cc-pVTZ | d-aug | (D+d) | Gaussian 1.0 A | |beta|_F A1 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| SA_NO3 NO3- | 29.065 | 4.307 | 17.95/34.35/34.90 | 29.05 | 29.72 | 31.06 | 30.09 | 31.10 | - | - | 76.21 |
| SA_H2PO4 H2PO4- | 41.494 | 6.149 | 40.13/41.11/43.25 | 41.51 | 43.76 | 47.36 | 42.21 | 43.11 | 41.37 | 41.35 | 57.90 |
| SA_ClO4 ClO4- | 38.004 | 5.632 | 37.13/38.11/38.77 | 38.03 | 38.49 | 39.04 | 38.84 | 39.99 | 37.85 | - | 27.74 |
| SA_Cl Cl- | 20.364 | 3.018 | 19.70/20.33/21.06 | 20.37 | 21.54 | 23.09 | 23.95 | 26.21 | 20.42 | - | 13.86 |
| SA_SO4 SO4 2- | 42.407 | 6.284 | 41.09/42.94/43.20 | 42.41 | 44.80 | never (bare SO4 2-) | 43.73 | 45.24 | 42.23 | 41.34 | 39.66 |

SA_H2PO4 H-bonded anion pair (A5, information): 42.504 a.u. per anion, 2.43 % above A1.

### 4.4 Oriented gas: LF-2 eps_LL and Delta n (depends on the anion alpha; the anion share is small)

| salt | variant | n_LL principal | Delta_n_LL | share cation / anion / non-additivity | 15 A | 25 A | C1 charges | anion aug-cc-pVTZ | bare | DFPT Delta_n HSE NC / scissor-0 |
|---|---|---|---|---|---|---|---|---|---|---|
| SA_NO3 | P1/A1 | 1.4619/1.6853/1.7532 | 0.2913 | 0.3028 / 0.0549 / -0.0664 | 0.2907 | - | 0.2970 | 0.2923 | 0.3086 | 0.1438 / 0.1685 |
| SA_H2PO4 | P6/A1 | 1.5150/1.6682/1.6837 | 0.1688 | 0.1700 / 0.0132 / -0.0145 | 0.1662 | 0.1688 | 0.1724 | 0.1669 | 0.1768 | 0.1051 / 0.1170 |
| SA_ClO4 | P6/A1 | 1.5347/1.5738/1.8332 | 0.2985 | 0.3010 / 0.0064 / -0.0089 | 0.3025 | 0.2985 | 0.2926 | 0.2956 | 0.3110 | 0.1281 / 0.1469 |
| SA_Cl | P6/A1 | 1.4573/1.6929/1.7278 | 0.2705 | 0.2698 / 0.0042 / -0.0036 | 0.2707 | 0.2705 | 0.2982 | 0.2774 | 0.2886 | no DFPT eps yet (Q2) |
| SA_SO4 | P6/A1 | 1.5360/1.5944/1.8689 | 0.3328 | 0.3377 / 0.0047 / -0.0095 | 0.3323 | 0.3328 | 0.3305 | 0.3271 | 0.3528 | no DFPT eps yet (Q2) |

eps_LL against DFPT eps_inf (polar salts, HSE NC rows; P1/A1 20 A variant for every salt, the reported P6 values are in the table above): principal n SA_NO3 LL 1.462/1.685/1.753 vs DFPT 1.460/1.601/1.604 (axis angles 4.0/90.0/90.0 deg); SA_H2PO4 LL 1.515/1.668/1.684 vs DFPT 1.507/1.588/1.612 (axis angles 16.1/90.0/90.0 deg); SA_ClO4 LL 1.535/1.575/1.829 vs DFPT 1.528/1.553/1.656 (axis angles 4.9/0.0/4.9 deg). The point-dipole Lorentz-Lorenz sum over-predicts the largest index and Delta n by a factor 1.61-2.30 against the HSE NC DFPT values. With LF-1 (DFPT local fields), eps_OG gives Delta n SA_NO3 0.2310; SA_H2PO4 0.1337; SA_ClO4 0.2224.

### 4.5 Oriented gas: static d with LF-1 (HSE NC eps_inf), cation + anion (OD-6 headline; NOT accepted, rests on the cation beta; indicative by ruling R2)

Convention: d_IJK [pm/V] = 1e12 (1/(4 eps0 V)) sum f_Ia f_Jb f_Kc B_abc with B in SI (C^3 m^3 J^-2), d = chi(2)/2, Boyd's instantaneous convention P(2) = eps0 chi(2) E E matched to the T-convention beta, static; V = calculation-cell volume; Voigt indices in the crystal frame above. Absolute OG/periodic ratios depend on the optic chi(2) convention: the convention-free comparison is the ratio to SA_NO3. The overall sign of the optic d relative to the PySCF convention is not established in the project (struct_descriptors.py l.27: 'read |cos-sim|'). Periodic static d (optic lowest frequency): SA_NO3 results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json (md5 81730d4e, nband_sum 924); SA_H2PO4 results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json (md5 0c13fb5e, nband_sum 1012); SA_ClO4 results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json (md5 ae795c50, nband_sum 2024); SA_ClO4 from the 2,024-band runs by the owner's option A (25 Nov), not the staged 1,012-band file that the msi og step used.

| salt | variant | allowed components (pm/V) | rms d_par total / cation-only / anion-only (pm/V) | ratio to SA_NO3 | periodic static rms d_par (pm/V), ratio to SA_NO3 | |cos| vs periodic | LF-1 scissor-0 rms |
|---|---|---|---|---|---|---|---|
| SA_NO3 | P1/A1 (20 A) | d11 +0.3496, d12 +0.4782, d13 -0.1823, d15 -0.1975, d24 -0.0321, d26 +0.4782, d31 -0.1975, d32 -0.0321, d33 -0.1277, d35 -0.1823 | 0.3261 / 0.2817 / 0.1459 | 1.000 | 0.5200, 1.000 | 0.496 | 0.3721 (P1) |
| SA_H2PO4 | P6/A1 (25 A, reported) | d11 -0.1497, d12 +0.1417, d13 +0.0373, d15 +0.2427, d24 -0.6062, d26 +0.1417, d31 +0.2427, d32 -0.6062, d33 -0.5586, d35 +0.0373 | 0.4109 / 0.3885 / 0.1271 | 1.260 | 0.3484, 0.670 | 0.483 | 0.4497 (P1) |
| SA_H2PO4 | P1/A1 (20 A) | d11 -0.1443, d12 +0.1430, d13 +0.0373, d15 +0.2442, d24 -0.6011, d26 +0.1430, d31 +0.2442, d32 -0.6011, d33 -0.5449, d35 +0.0373 | 0.4048 / 0.3822 / 0.1271 | 1.242 | 0.3484, 0.670 | 0.486 | 0.4497 (P1) |
| SA_ClO4 | P6/A1 (25 A, reported) | d14 -0.0621, d16 +0.0417, d21 +0.0417, d22 +0.0254, d23 +0.3247, d25 -0.0621, d34 +0.3247, d36 -0.0621 | 0.1813 / 0.2141 / 0.0467 | 0.556 | 0.1237, 0.238 | 0.084 | 0.2050 (P1) |
| SA_ClO4 | P1/A1 (20 A) | d14 -0.0531, d16 +0.0414, d21 +0.0414, d22 -0.0365, d23 +0.3527, d25 -0.0531, d34 +0.3527, d36 -0.0531 | 0.1833 / 0.2139 / 0.0467 | 0.562 | 0.1237, 0.238 | 0.139 | 0.2050 (P1) |

Sensitivity of the oriented-gas d (rms d_par relative to the production P1/A1 value; cos = Kleinman-tensor cosine similarity with the production tensor, convention-free; same-partner ratio to SA_NO3 where the partner exists for SA_NO3):

| salt | partner | rms d_par (pm/V) | change | cos vs production | vector-part angle vs production | same-partner ratio to SA_NO3 |
|---|---|---|---|---|---|---|
| SA_NO3 | cation 15 A | 0.3338 | +2.4 % | +0.999 | 2.4 deg | - |
| SA_NO3 | cation + anion 15 A | 0.3340 | +2.4 % | +1.000 | 1.6 deg | - |
| SA_NO3 | C1 charges (cation P4 + anion A3L) | 0.3517 | +7.9 % | +0.380 | 163.1 deg | - |
| SA_NO3 | E0 (no Ewald field, cation) | 1.4777 | +353.2 % | -0.432 | 135.8 deg | - |
| SA_NO3 | bare cation + bare anion | 1.2808 | +292.8 % | -0.579 | 137.9 deg | - |
| SA_NO3 | cation aug-cc-pVTZ | 0.3586 | +10.0 % | +0.997 | 0.5 deg | - |
| SA_NO3 | cation d-aug | 0.3688 | +13.1 % | +0.991 | 0.9 deg | - |
| SA_NO3 | cation (D+d) | 0.3563 | +9.3 % | +0.999 | 1.7 deg | - |
| SA_NO3 | cation wB97X-D | 0.3300 | +1.2 % | +0.999 | 1.9 deg | - |
| SA_NO3 | cation Gaussian MM 1.0 A | 0.2433 | -25.4 % | +0.961 | 18.2 deg | - |
| SA_NO3 | anion aug-cc-pVTZ | 0.3411 | +4.6 % | +0.995 | 1.1 deg | - |
| SA_NO3 | anion d-aug | 0.3999 | +22.6 % | +0.961 | 8.9 deg | - |
| SA_NO3 | cation + anion aug-cc-pVTZ | 0.3725 | +14.2 % | +0.995 | 1.5 deg | - |
| SA_NO3 | LF-1 scissor-0 eps_inf | 0.3721 | +14.1 % | - | - | - |
| SA_H2PO4 | cation 15 A | 0.3073 | -24.1 % | +0.987 | 4.3 deg | 0.921 |
| SA_H2PO4 | cation + anion 15 A | 0.3185 | -21.3 % | +0.988 | 7.1 deg | 0.954 |
| SA_H2PO4 | cation 25 A | 0.4109 | +1.5 % | +1.000 | 0.5 deg | - |
| SA_H2PO4 | C1 charges (cation P4 + anion A3L) | 0.5065 | +25.1 % | -0.540 | 162.6 deg | 1.440 |
| SA_H2PO4 | E0 (no Ewald field, cation) | 1.4911 | +268.3 % | -0.385 | 155.2 deg | 1.009 |
| SA_H2PO4 | bare cation + bare anion | 1.6931 | +318.2 % | -0.753 | 147.9 deg | 1.322 |
| SA_H2PO4 | anion aug-cc-pVTZ | 0.3929 | -2.9 % | +0.998 | 1.0 deg | 1.152 |
| SA_H2PO4 | anion d-aug | 0.4190 | +3.5 % | +0.987 | 11.9 deg | 1.048 |
| SA_H2PO4 | anion Gaussian MM 1.0 A | 0.3874 | -4.3 % | +0.996 | 0.4 deg | - |
| SA_H2PO4 | LF-1 scissor-0 eps_inf | 0.4497 | +11.1 % | - | - | - |
| SA_ClO4 | cation 15 A | 0.1893 | +3.2 % | +0.986 | 0.0 deg | 0.567 |
| SA_ClO4 | cation + anion 15 A | 0.1904 | +3.8 % | +0.985 | 0.0 deg | 0.570 |
| SA_ClO4 | cation 25 A | 0.1813 | -1.1 % | +0.993 | 0.0 deg | - |
| SA_ClO4 | C1 charges (cation P4 + anion A3L) | 0.2593 | +41.4 % | +0.647 | 180.0 deg | 0.737 |
| SA_ClO4 | E0 (no Ewald field, cation) | 0.5200 | +183.6 % | -0.088 | 180.0 deg | 0.352 |
| SA_ClO4 | bare cation + bare anion | 0.4953 | +170.1 % | -0.746 | 180.0 deg | 0.387 |
| SA_ClO4 | anion aug-cc-pVTZ | 0.1841 | +0.4 % | +1.000 | 0.0 deg | 0.540 |
| SA_ClO4 | anion d-aug | 0.1719 | -6.3 % | +0.996 | 0.0 deg | 0.430 |
| SA_ClO4 | LF-1 scissor-0 eps_inf | 0.2050 | +11.8 % | - | - | - |

Reading: the radius, basis, method and smearing partners keep the shape of the d tensor (cos >= 0.96 with the production tensor) and move rms d_par by up to 25 %; the charge-model partner C1 changes the shape (cos SA_NO3 +0.38, SA_H2PO4 -0.54, SA_ClO4 +0.65) and reverses the vector part (angle 163, 163, 180 deg); E0 and bare change the magnitude by a factor of 2.7-4.5. The OG ratio to SA_NO3 (SA_H2PO4 1.26, SA_ClO4 0.56) does not reproduce the periodic ratio (SA_H2PO4 0.67, SA_ClO4 0.24); the same-partner ratios above span SA_H2PO4 0.87-1.44, SA_ClO4 0.35-0.87. SA_ClO4's periodic SHG is not band-converged (~19 %, owner option A).

### 4.6 A3 closure (anion part from DFPT, polar salts; a consistency check by construction)

| salt | variant | iso A_an,eff from DFPT HSE NC (a.u., cell) | PySCF A1 anion sum iso | difference | with scissor-0 eps_inf (P1/A1) | difference |
|---|---|---|---|---|---|---|
| SA_NO3 | P1/A1 (20 A) | 31.28 | 58.13 | 85.9 % | 54.22 | 7.21 % |
| SA_H2PO4 | P6/A1 (25 A, reported) | 62.31 | 82.99 | 33.2 % | 81.56 | 1.75 % |
| SA_H2PO4 | P1/A1 (20 A) | 62.32 | 82.99 | 33.2 % | 81.56 | 1.75 % |
| SA_ClO4 | P6/A1 (25 A, reported) | 52.67 | 76.01 | 44.3 % | 70.61 | 7.65 % |
| SA_ClO4 | P1/A1 (20 A) | 52.87 | 76.01 | 43.8 % | 70.61 | 7.65 % |

SA_Cl and SA_SO4 are centrosymmetric: B = 0 exactly (T10), so only alpha, eps_LL and Delta n exist there; they have no DFPT eps_inf yet, so LF-1 and A3 are not available.

## 5. Against DESIGN section 9: what passed, what failed, what the design says next

Passed: V checks V0, V1, V2, V3, V4, V5, V7 (V6 not applicable); P0 for all 78 runs; T1 alpha for every salt; T1 anion for every salt; T1 cation 15/20 A for SA_NO3 (|beta_vec| through the owner's floor); T1 cation 20/25 A for SA_H2PO4; T2 cation alpha (d-aug, TZ); T2 bare d-aug (alpha and beta); T2b anions (4 of 4); T2b cation alpha; T3 (no flag); T5; T6; T7 alpha for SA_NO3 cation, SA_H2PO4 anion; T8 (5 of 5); T9 reported; T10.

Failed, with the action DESIGN 9 / section 13 prescribes:

- T1 cation beta, SA_H2PO4: 15/20 A FAIL; the 25 A run was made (P6) and 20/25 A is PASS. Action: report the largest radius (25 A) and flag the salt (done in the rows). E3 is the design's next option (6.3, new code).
- T1 cation beta, SA_ClO4: 15/20 A FAIL; the 25 A run was made (P6) and 20/25 A is FAIL (|beta_vec| 21.9 %, angle 3.91 deg). Action: report the largest radius (25 A) and flag the salt (done in the rows). E3 is the design's next option (6.3, new code).
- T1 cation beta, SA_Cl: 15/20 A FAIL; the 25 A run was made (P6) and 20/25 A is FAIL (angle only: 3.65 deg; |beta_vec| 3.91 % passes through the floor). Action: report the largest radius (25 A) and flag the salt (done in the rows). E3 is the design's next option (6.3, new code).
- T1 cation beta, SA_SO4: 15/20 A FAIL; the 25 A run was made (P6) and 20/25 A is FAIL (|beta_vec| 21.6 %, angle 7.87 deg). Action: report the largest radius (25 A) and flag the salt (done in the rows). E3 is the design's next option (6.3, new code).
- T2 cation beta (SA_NO3): d-aug and aug-cc-pVTZ embedded both FAIL. OD-8 (by cause): 'both -> stop and ask'. Bare d-aug passes, so the d-aug failure is embedded-only (OD-8: spill-out, OD-10).
- T2b cation beta (SA_NO3, (D+d) 10.7 %): FAIL. Action: '(D+d) throughout' (new production runs).
- T2 anion alpha: all five embedded anions FAIL with aug-cc-pVTZ and with d-aug. Action: OD-8 (TZ fails -> aug-cc-pVTZ throughout; both -> stop and ask).
- T7 (point vs Gaussian MM 1.0 A): FAIL for the SA_NO3 cation beta (54.5 %), the SA_SO4 anion alpha and beta, and the SA_H2PO4 anion beta. Action: owner chooses smeared charges throughout or point charges with the spread quoted.

Consequence for the rows (ruling R2, 29 Nov 2026): cation alpha (embedded and bare) is a result ([RESULT, ...]); every beta-derived quantity (cation beta, anion beta, d_OG, ratios, the embedding spreads) is [INDICATIVE, ...] with the radius/basis/charge spreads quoted in its note as the uncertainty (for SA_H2PO4 and SA_ClO4 the d_OG notes also quote SA_NO3's cation basis and smeared-MM spreads, the only such tests); the anion alpha, which R2 does not rule on separately, is [FAILS THE BASIS TEST, ...], and eps_LL, Delta n, its shares and the A3 closure state that they depend on it (row types R2 does not name). The validation rows carry the recomputed, independently verified verdicts.

## 6. Candidate rows

`analysis/pyscf_prod_20261126/rows_candidate.csv`: 128 rows with the R2 labels, summary.csv's header and column order, CRLF, git_commit bf72a3d, md5 d9421166. Per salt: cation alpha tensor and alpha_iso, beta_vec and |beta_vec|, bare alpha_iso and |beta_vec| (intrinsic), anion alpha tensor, alpha_iso and |beta|_F, eps_LL, Delta_n_LL and its two shares, the two embedding spreads, T1 rows and the anion basis rows; polar salts also the d_OG components (total and cation-only), rms d_par, the ratio to SA_NO3 and the A3 closure; SA_NO3 the T2/T2b/T3/T5/T6/T7 validation rows; SA_SO4 and SA_H2PO4 the anion T7 rows. Each row's source_file names the archived results.json (md5) or og JSON, and result_recompute.json for the 25 A oriented-gas values.

## 7. Open questions for Anantha (asked 29 Nov; ruling R2 the same day)

**Ruling R2 (Anantha, 29 Nov 2026, option A of `reports/decisions/2026-11-29_rulings_phonons_pyscf_lf.md`):** cation alpha is a result; beta and the oriented-gas SHG are indicative, with the spreads from the radius/basis/charge tests as their uncertainty; no further beta convergence runs (option B not taken). This settles the reporting side of questions 1, 2, 3 and 5 below; question 4 is applied as the rows have it (DESIGN 9: largest radius, P6) and was not ruled separately; questions 6 and 7 stay open (information only).

1. **Basis failure path (OD-8 'both fail -> stop and ask').** The embedded SA_NO3 cation beta moves by 20.8 % with aug-cc-pVTZ and 30.8 % with d-aug (bare d-aug 1.33 %); the embedded anion alpha_iso moves by up to 17.6 % with aug-cc-pVTZ (SA_Cl) and 28.7 % with d-aug (SA_Cl). Options in the design: aug-cc-pVTZ throughout (contingency 18-33 h on msi, section 10), (D+d) throughout, or stop the beta part and report alpha only.
2. **Spill-out (T7 / OD-10).** Smeared MM charges throughout, or point charges with the T7 spread quoted?
3. **Radius (T1).** At 20 vs 25 A the cation beta still fails for SA_ClO4 (|beta_vec| 21.9 %), SA_SO4 (|beta_vec| 21.6 %); SA_Cl fails only the 3 deg angle criterion (3.65 deg). Accept the flagged 25 A values, go to a larger radius, or implement E3 (field-gradient correction, DESIGN 6.3)?
4. **Which tensors are 'reported' for the T1-failed salts.** These rows apply DESIGN 9 ('report the largest radius', P6); og_analysis.py used P1 (20 A) for all. Confirm.
5. **Charge model.** C1 vs C3 changes the shape and the vector part of the oriented-gas d (cos SA_NO3 +0.38, SA_H2PO4 -0.54, SA_ClO4 +0.65). DESIGN 6.2 treats C1 vs C3 as the embedding-model uncertainty; with that spread the oriented-gas d has no defined sign or shape. Should the beta/d part be reported only as a range, or dropped from the paper?
6. **Sign of the optic chi(2).** The vector-part comparison with the periodic static d is sign-sensitive; the project has not fixed the sign of ABINIT optic's chi(2) relative to the PySCF field convention. The rows quote |cos|.
7. **Optional TD-4 control** (aug-cc-pVDZ with the ETB set, ~0.25 h on msi) was not run; it would isolate the DF part of the d-aug/(D+d) deltas. Run it?

## 8. Reproduce

```
/root/.venvs/sulfa/bin/python -I analysis/pyscf_prod_20261126/collect_result.py --base /root/sulfa-nlo-archive/msi/runs/pyscf_prod_20261126 \
    --repo /root/workspace/R012_sulfa-nlo --out analysis/pyscf_prod_20261126/result_recompute.json
/root/.venvs/sulfa/bin/python -I analysis/pyscf_prod_20261126/make_result.py --json analysis/pyscf_prod_20261126/result_recompute.json \
    --dir analysis/pyscf_prod_20261126 --repo /root/workspace/R012_sulfa-nlo
```
