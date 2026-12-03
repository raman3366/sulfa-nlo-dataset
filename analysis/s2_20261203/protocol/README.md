# S2 track "protocol": protocol settings and acceptance criteria as candidate rows (3 Dec 2026)

## Scope

The Methods, the SI and several table captions refer to protocol settings and acceptance criteria that they could not
print because no row of `results/summary.csv` held them. They say "a fixed step", "a preset limit", "a fixed tolerance",
"the code default" and so on, and five SI `\open` markers stand in for values. This folder turns each of those settings
into one candidate row. It covers FINAL_CHECK §7 item 6; items 1–6, 8 and 14 of the writers' `rows_needed` (ASSEMBLY_REPORT §8)
and the protocol parts of its items 7 and 13, FINAL_CHECK §7 item 10 (the screening parameter) and the protocol part of item 2 (the |T − 1|
criterion).

- **No new compute.** Each value is read as written from its authoritative source: an input of record, a script
  constant, a decision record, HANDOVER/PLAN, or, for the one code default, the Quantum ESPRESSO 7.5 source. Every
  source is pinned by md5 in `pins.json`: 276 files, 177 in the repository and 99 in the archive (seven repository
  files added after VERIFY; see "Fixes after VERIFY").
- **Arithmetic is used only for checking:** cell-volume ratios and element counts for Z, (s ± 0.3 eV)/Ha for the
  scissor step, gap differences for δ_NC and products for nkpt. No computed number is written as a value.
- **Two living files grow** (PROGRESS.md and reports/s2_20261202/S2_DEFAULTS.md). Their md5 changes, so the generator
  checks them by the exact strings it quotes (`LIVING` in the generator) instead of by md5.
- **Nothing outside this folder was modified.** summary.csv is not appended. Nothing is committed.

## Files

| file | what |
|---|---|
| `make_protocol_rows.py` | generator (stdlib, ran on the Pi); modes: write, `--check`, `--commit HASH`, `--list-files` |
| `check_protocol_rows.py` | independent check (stdlib); writes `check_result.json` |
| `pins.json` | md5 of every cited file (md5 pinned in the generator: 79a9a9d71cac0dafe5d1818347d7cb86; before VERIFY 553eb9c33e124e9c08ae2aaa8917e620) |
| `check_result.json` | 141 checks, 0 FAIL; `expected_row_values` for the 58 rows |
| `VERIFY.md` | the independent verifier's report (not edited here); its fixes are recorded under "Fixes after VERIFY" |
| `candidate_rows.csv` | 58 candidate rows (header = summary.csv line 1, CRLF, ASCII, date 2026-12-03, git_commit PENDING_COMMIT) |
| `candidate_rows_map.json` | per row: parsed source strings, files with md5, the summary.csv rows that use it, the target sentence |
| `sources/qe-7.5/` | six files of the Quantum ESPRESSO 7.5 source (GPL), fetched on 3 Dec 2026 with a generic client from the public `qe-7.5` tag; listed below |

QE 7.5 source files (`https://gitlab.com/QEF/q-e/-/raw/qe-7.5/<path>`, HTTP 200, fetched twice with the same md5):

| file | upstream path | md5 | what it shows |
|---|---|---|---|
| INPUT_PW.def | PW/Doc/INPUT_PW.def | 88e1b2b24ee035dd7e0ead38fce032a5 | `var screening_parameter` … `default {0.106}` |
| dft_setting_routines.f90 | XClib/dft_setting_routines.f90 | 695456c56f4b9971b8de0e3703850c0e | `! HSE` / `IF ( igcx ==12 …) THEN exx_fraction = 0.25_DP; screening_parameter = 0.106_DP`; a changed value prints `EXX Screening parameter changed:` |
| qe_dft_list.f90 | XClib/qe_dft_list.f90 | 46dac1713dcdc688703283ba5ae45c7b | 'HSE' = IDs 1,4,12,4,0,0; note "The range separation in Gaussian is precisely 0.11 bohr^-1, instead of 0.106 bohr^-1 in this implementation" |
| input_parameters.f90 | Modules/input_parameters.f90 | 045430f94aac0c171aecfac6bbe54472 | namelist default `screening_parameter = -1.0_DP` (sentinel) |
| input.f90 | PW/src/input.f90 | a0b0448122c61349bfdbe2e1b830c202 | `IF (screening_parameter >= 0.0_DP) CALL set_screening_parameter(...)` |
| qe_version.h | include/qe_version.h | 0b5a02323aa546eb018da1c777a9a25d | `version_number = '7.5'` |

## How to run (on the Pi; stdlib only)

```
python3 -I check_protocol_rows.py          # independent route -> check_result.json (must end "0 FAIL")
python3 -I make_protocol_rows.py           # rows, map and the row table below (PENDING_COMMIT)
python3 -I make_protocol_rows.py --check   # byte-for-byte regeneration check
python3 -I make_protocol_rows.py --commit <hash>   # after the lead's commit: verify the commit holds every cited
                                                   # repository file with its md5, then stamp git_commit
```

## Checks

The generator stops on any of the following:
- a pinned md5 differs;
- the first 1333 lines of summary.csv do not have md5 42d4c4f7ad7fda5b49ed326c8b38190a;
- a quoted living-file string is missing;
- a row is incomplete or non-ASCII;
- a (system, quantity) key is a duplicate, is already in summary.csv, or is already in another
  `analysis/s2_20261203/*/candidate_rows.csv` or `paper/**/candidate_rows.csv`;
- `check_result.json` has a failure, was written by another check script, other pins or another summary.csv, or
  disagrees with any (value, unit).

Consistency checks inside the generator:
- **Z:** the CIF Z equals the Z of expected_cells. The relaxed structure of record has an integer volume ratio to the
  CIF cell, and its element counts × ratio = Z × formula unit.
- **Scissor:** round((s ± 0.3 eV)/27.211386245988, 7) equals `scissor_{plus,minus}300meV_Ha` of every scissor_nc.json
  and the `scissor` of all 69 archived ±0.3 eV run inputs, and the repo copies are byte-identical.
- **δ_NC:** δ_NC raw = gap_qe − gap_abinit exactly, |δ_NC| < 0.0005 eV, and the value recorded is 0.
- **HSE runs:** 12 HSE inputs set `input_dft = 'hse'` and no screening keyword. The 8 outputs print v7.5, HSE
  (1 4 12 4 0 0 0) and EXX-fraction 0.25, and never "Screening parameter changed".
- **Route R:**
  - k test: the archived nscf_fullbz.abi ngkpt and kptopt 3 match the dense mesh, and nkpt = the product of the mesh.
  - cutoff test: the ecut echo in gs.abo equals the archived gs.abi and nscf_fullbz.abi.
  - nband_sum and scissor 0 are the same in all route-R optic inputs.
- **SA_ClO4 scan:** all 8 inputs per count have the same nband_sum and scissor 0.0440294 Ha, and each equals its archived
  run input.
- **Rows that use a setting:** the band-rule rows meet or fail the rule as their notes say, and L619's note holds
  |T − 1| = 0.2486.
- **Added after VERIFY:**
  - linear band rule: the five Re ε rule rows (L783, L785, L790, L792, L794) say "relative to the smaller band count";
    the Δn rows L787–L789 say "relative to the larger band count, as row L…" and each cites the SHG band row of its own
    salt; L784, L786, L791, L793 and L795 are absolute changes; the block L783–L795 is contiguous. In both
    band_check_linear.json files, `max_abs_eps_rel` = max (to − from)/from and reproduces the row values (0.497/0.488,
    0.427/0.418);
  - static check: every line of the two static_root.txt files is parsed (7 roots, limit 0.4 %, PASS, normalised by
    component 222, ω = 0 worst below 0.4 %); per job, only component 323 is over 0.4 %; the quoted strings are present in
    W1_RESULT.md, A9_RUNBOOK.md and RERUN_CHECKS.md; the KDP_b one-component SHG lines give 12 jobs, all below 0.4 %;
  - scissor of record: scissor_NC, scissor_NC_Ha and input_optic_scissor equal scissor_nc.json, and the scissor_NC(_Ha)
    notes carry the 0.0005 eV rule and the ±0.3 eV Ha values; the `_EIG`-route values in the scissor_nc.json notes are
    below 0.0005 eV;
  - wfk and build caveats: the quoted numbers (5.4e-9, 3.6e-6, 9.46e-11, 7.07e-6; 0.59 %, 1e-5 eV, 1 ulp), A1's
    "PASS on every optic limit" and the ARM64 carry-over sentence are present in their RESULT files;
  - the two missed published bonds (L1038, L1040) fail the D-9 criterion on the angle only, as their notes give;
  - route R: nband_sum = round_up4(2.4 × nocc) = `nband_converged` of the compare JSONs.

`check_protocol_rows.py` takes routes of its own:
- it reads script constants through the Python `ast`, not regular expressions;
- Z comes from expected_cells through `csv.DictReader` (KDP_a from the ordered CIF) and the cell volume from the
  printed crystal axes and alat, with atoms counted in the last `ATOMIC_POSITIONS` block;
- the scissor step comes from the scissor values of the run inputs, (s₊ − s)·Ha and (s − s₋)·Ha, which agree with
  0.3 eV within the two 7-decimal Ha roundings;
- the wfk limits come from the plan's acceptance list (efficiencies.md) rather than RESULT.md;
- the build limits come from splitting the plan's markdown table into cells;
- route R is read from the run outputs and inputs, not from the compare JSONs;
- after VERIFY: the L783–L795 conventions are read from the row names and notes and compared with the expected
  grouping; band_check_linear.json `eps_rel` is recomputed per component; the static_root.txt lines are split into
  fields (not one regular expression); the KDP_b per-job values come from their own pattern; the scissor-of-record rows
  are compared with the run-input scissor and with Delta_HSE_NC.

Result: 141 checks, 0 FAIL (108 before VERIFY).

## Rows

<!-- ROWS:BEGIN (written by make_protocol_rows.py; do not edit by hand) -->
| # | system | quantity | value | unit | rows that use it | meant for |
|---|---|---|---|---|---|---|
| 1 | SA_NO3 | Z_formula_units_per_conventional_cell | 4 | - | - | Table 1 (Z), SI structure table |
| 2 | SA_H2PO4 | Z_formula_units_per_conventional_cell | 2 | - | - | Table 1 (Z), SI structure table |
| 3 | SA_ClO4 | Z_formula_units_per_conventional_cell | 2 | - | - | Table 1 (Z), SI structure table |
| 4 | SA_Cl | Z_formula_units_per_conventional_cell | 8 | - | - | Table 1 (Z), SI structure table |
| 5 | SA_SO4 | Z_formula_units_per_conventional_cell | 4 | - | - | Table 1 (Z), SI structure table |
| 6 | KDP_a_Fdd2 | Z_formula_units_per_conventional_cell | 8 | - | - | Table 1 (Z), SI structure table |
| 7 | KDP_b_ice | Z_formula_units_per_conventional_cell | 4 | - | - | Table 1 (Z), SI structure table |
| 8 | KDP_c_midH | Z_formula_units_per_conventional_cell | 4 | - | - | Table 1 (Z), SI structure table |
| 9 | all | protocol_geometry_check_heavy_atom_RMSD_limit | 0.10 | A | L79, L82, L85, L88, L91, L94, L97, L100, L103, L106, L109 | Section 3.1 (RMSD criterion), Table S-geometry caption |
| 10 | all | protocol_geometry_check_hbond_DA_tolerance | 0.05 | A | L80, L83, L86, L89, L92, L95, L98, L101, L104, L107, L110 | Table 1 note b, Section 3.1, Table S-geometry, SI H-bond paragraph |
| 11 | all | protocol_geometry_check_hbond_set_HA_max | 2.6 | A | L80, L83, L86, L89, L92, L95, L98, L101, L104, L107, L110 | Table 1 note b, Table S-geometry caption |
| 12 | all | protocol_geometry_check_hbond_set_angle_min | 120 | deg | L80, L83, L86, L89, L92, L95, L98, L101, L104, L107, L110 | Table 1 note b, Table S-geometry caption |
| 13 | all | protocol_hbond_criterion_DA_max | 3.2 | A | L1012-L1015, L1017-L1020, L1022-L1025, L1027-L1030, L1032-L1035, L1037-L1040 | Methods H-bond sentence, SI H-bond paragraph, Table S-hbonds caption |
| 14 | all | protocol_hbond_criterion_HA_max | 2.5 | A | L1012-L1015, L1017-L1020, L1022-L1025, L1027-L1030, L1032-L1035, L1037-L1040 | Methods H-bond sentence, SI H-bond paragraph, Table S-hbonds caption |
| 15 | all | protocol_hbond_criterion_angle_min | 120 | deg | L1012-L1015, L1017-L1020, L1022-L1025, L1027-L1030, L1032-L1035, L1037-L1040 | Methods H-bond sentence, SI H-bond paragraph, Section 3.1 |
| 16 | all | protocol_hbond_published_match_acceptor_tolerance | 0.8 | A | L1037-L1040 | Table 1 note e, Section 3.1, Table S-hbonds |
| 17 | all | protocol_pdos_window_W1_narrow | 0.2 | eV | L892-L893, L900-L901, L908-L909, L916-L917, L926-L927, L936-L937, L946-L947, L956-L957 | Methods PDOS paragraph, SI S-sec:pdos, Table S-pdos caption |
| 18 | all | protocol_pdos_window_W2_primary | 0.5 | eV | L890-L891, L896, L898-L899, L904, L906-L907, L912, L914-L915, L920-L922, L924-L925, L930-L932, L934-L935, L940-L942, L944-L945, L950-L952, L954-L955, L960-L962 | Methods PDOS paragraph, SI S-sec:pdos, Table S-pdos caption |
| 19 | all | protocol_pdos_window_W3_wide | 1.0 | eV | L894-L895, L902-L903, L910-L911, L918-L919, L928-L929, L938-L939, L948-L949, L958-L959 | Methods PDOS paragraph, SI S-sec:pdos, Table S-pdos caption |
| 20 | all | protocol_scissor_sensitivity_step | 0.3 | eV | L189-L190, L193-L195, L202, L330, L353, L548, L778-L782, L878-L889, L1137-L1148 | Methods 'a fixed step', SI S-sec:scissor l.39, Table 5 note a, Table S-scissor caption, SI l.295, Section 4 |
| 21 | all | protocol_scissor_delta_NC_zero_threshold | 0.0005 | eV | L150-L153, L156, L159, L161-L162, L193-L194, L557, L878-L889, L1263-L1270 | Methods l.80-82, SI S-sec:scissor l.24 |
| 22 | KDP_a_Fdd2 | delta_NC_raw | -0.000073 | eV | L162, L878, L884, L1263 | SI S-sec:scissor l.24 (the measured values behind 'below the rounding') |
| 23 | KDP_b_ice | delta_NC_raw | 0.000057 | eV | L161, L879, L885, L1264 | SI S-sec:scissor l.24 (the measured values behind 'below the rounding') |
| 24 | KDP_c_midH | delta_NC_raw | -0.000024 | eV | L150, L880, L886, L1270 | SI S-sec:scissor l.24 (the measured values behind 'below the rounding') |
| 25 | SA_NO3 | delta_NC_raw | -0.000061 | eV | L153, L881, L887, L1265 | SI S-sec:scissor l.24 (the measured values behind 'below the rounding') |
| 26 | SA_H2PO4 | delta_NC_raw | -0.000021 | eV | L151, L882, L888, L1266 | SI S-sec:scissor l.24 (the measured values behind 'below the rounding') |
| 27 | SA_ClO4 | delta_NC_raw | -0.000112 | eV | L152, L883, L889, L1267 | SI S-sec:scissor l.24 (the measured values behind 'below the rounding') |
| 28 | SA_Cl | delta_NC_raw | -0.000097 | eV | L156, L193, L1268 | SI S-sec:scissor l.24 (the measured values behind 'below the rounding') |
| 29 | SA_SO4 | delta_NC_raw | -0.000096 | eV | L159, L194, L1269 | SI S-sec:scissor l.24 (the measured values behind 'below the rounding') |
| 30 | all | input_qe_hse_nc_screening_parameter | 0.106 | bohr^-1 | L150-L153, L155-L156, L158-L159, L161-L162, L1204-L1224 | Methods l.64 'screening parameter at the code default' |
| 31 | all | protocol_band_rule_linear_Re_eps_limit | 1 | % | L783, L785, L790, L792, L794 | SI S-sec:bands l.109 (\open), Table S-bandlin |
| 32 | all | protocol_band_rule_SHG_max_abs_d_limit | 5 | % | L191, L196, L322, L613, L683 | SI S-sec:bands l.133 (\open), Section 3.4, Table S-bandshg, Table S-convergence note |
| 33 | all | protocol_optic_RAR_static_check_limit | 0.4 | % | - | Methods l.116-117 'within a preset tolerance checked for every production run', SI split-runs paragraph |
| 34 | all | protocol_wfk_route_check_linear_spectra_limit | 1e-6 | - | - | Methods l.97 'within preset tolerances', SI S-sec:routes 'against preset limits' |
| 35 | all | protocol_wfk_route_check_SHG_spectra_limit | 1e-5 | - | - | Methods l.97 'within preset tolerances', SI S-sec:routes 'against preset limits' |
| 36 | all | protocol_wfk_route_check_n_Delta_n_abs_limit | 1e-5 | - | - | Methods l.97 'within preset tolerances', SI S-sec:routes 'against preset limits' |
| 37 | all | protocol_wfk_route_check_d_ij_rel_limit | 1e-4 | - | - | Methods l.97 'within preset tolerances', SI S-sec:routes 'against preset limits' |
| 38 | all | protocol_wfk_route_check_powder_d2_rel_limit | 1e-4 | - | - | Methods l.97 'within preset tolerances', SI S-sec:routes 'against preset limits' |
| 39 | all | protocol_wfk_route_check_eigenvalue_limit | 1e-10 | Ha | - | Methods l.97 'within preset tolerances', SI S-sec:routes 'against preset limits' |
| 40 | all | protocol_build_check_spectra_rel_limit | 1e-6 | - | - | SI builds paragraph 'within preset limits' |
| 41 | all | protocol_build_check_energy_column_limit | 2e-6 | eV | - | SI builds paragraph 'within preset limits' |
| 42 | all | protocol_build_check_d_rel_limit | 1e-5 | - | - | SI builds paragraph 'within preset limits' |
| 43 | all | protocol_build_check_RAR_Re_chi_rel_limit | 0.5 | % | - | SI builds paragraph 'within preset limits' |
| 44 | all | protocol_lf_pilot_T_minus_1_limit | 20 | % | L619 | Methods l.205 (T), Section 3.5, SI S-sec:q3 |
| 45 | KDP_c_midH | input_abinit_conv_routeR_ngkpt_dense | 9x9x9 | - | L60 | Table S-convergence note b, SI S-sec:conv |
| 46 | KDP_c_midH | input_abinit_conv_routeR_nkpt_dense | 729 | - | L60 | Table S-convergence note b ('denser k mesh') |
| 47 | KDP_c_midH | input_abinit_conv_routeR_ecut_step1 | 48 | Ha | L59 | Table S-convergence note b ('higher cutoff'), SI S-sec:conv |
| 48 | KDP_c_midH | input_abinit_conv_routeR_ecut_step2 | 52 | Ha | L59 | Table S-convergence note b ('higher cutoff'), SI S-sec:conv |
| 49 | KDP_c_midH | input_optic_conv_routeR_nband_sum | 96 | - | L59-L60 | SI S-sec:conv 'a reduced number of bands', Table S-convergence (b) |
| 50 | SA_H2PO4 | input_abinit_conv_routeR_ngkpt_dense | 10x5x5 | - | L67, L1152 | Table S-convergence note b, SI S-sec:conv |
| 51 | SA_H2PO4 | input_abinit_conv_routeR_nkpt_dense | 250 | - | L67, L1152 | Table S-convergence note b ('denser k mesh') |
| 52 | SA_H2PO4 | input_abinit_conv_routeR_ecut_step1 | 48 | Ha | L63 | Table S-convergence note b ('higher cutoff'), SI S-sec:conv |
| 53 | SA_H2PO4 | input_abinit_conv_routeR_ecut_step2 | 52 | Ha | L63 | Table S-convergence note b ('higher cutoff'), SI S-sec:conv |
| 54 | SA_H2PO4 | input_optic_conv_routeR_nband_sum | 224 | - | L63, L67, L1152 | SI S-sec:conv 'a reduced number of bands', Table S-convergence (b) |
| 55 | KDP_c_midH | input_optic_conv_routeR_broadening_low | 0.001 | Ha | L61 | Table S-convergence note b ('broadening values'), SI S-sec:conv |
| 56 | KDP_c_midH | input_optic_conv_routeR_broadening_high | 0.004 | Ha | L61 | Table S-convergence note b ('broadening values'), SI S-sec:conv |
| 57 | SA_ClO4 | input_optic_nband_sum_scan_half_a8 | 1012 | - | L322, L674, L679, L789 | Table S-convergence and Table S-bandshg ('half / three-quarter / full'), SI S-sec:bands |
| 58 | SA_ClO4 | input_optic_nband_sum_scan_three_quarter_a8 | 1518 | - | L331, L794-L795 | Table S-convergence and Table S-bandshg ('half / three-quarter / full'), SI S-sec:bands |
<!-- ROWS:END -->

Sources per group (md5 prefixes; full md5 in `pins.json`):

- **Z:**
  - structures/expected_cells.csv (3ae4d51c), raw CIFs (2226098 58eb262f, 2237608 3c6813ad, 1577091 76c50416,
    2239894 7b85a519, 2238404 04190d7c, 1008193 bbdc4271, 9010000 d0c9c8bb) and structures/ordered/KDP_a_Fdd2.cif
    (4ba4f3da);
  - results/stage1/<ID>/relax_fixedcell.out: KDP_a a1355eef, KDP_b 5d299f95, KDP_c d6f86e1f, SA_NO3 2ce0cff2,
    SA_H2PO4 1e45efc9, SA_ClO4 d88d65da, SA_Cl ba8fe6ad, SA_SO4 9533fb95.
- **Geometry check:** HANDOVER.md Stage 1 (85ee4f4c), scripts/compare_to_xrd.py (7220790c),
  scripts/stage1_summary_rows.py (82cd37d8); acceptances in PROGRESS.md L103, L133 and L177 (living file).
- **H-bond criterion and published-bond match:**
  - analysis/s2_20261202/descriptors/struct_descriptors_s2.py (47d32f65) and out/struct_descriptors_s2.json (451766a3);
  - S2_DEFAULTS D-9 (living file).
- **PDOS windows:** analysis/s2_20261202/pdos/pdos_fragments.py (d99eb688) and out/pdos_fragments.json (d9045e0b);
  S2_DEFAULTS D-12 (living file).
- **Scissor:**
  - scripts/scissor.py (4b52e71b; D03_EV, NC_RULE_EV, HA_EV);
  - reports/PLAN_2026-11-16_decisions.md §1 (239c4fe0);
  - HANDOVER.md;
  - results/stage2/<ID>/scissor_nc.json: KDP_a fd09be47, KDP_b 0fc2dfa5, KDP_c e8d12689, SA_NO3 50481a59,
    SA_H2PO4 ae4f010a, SA_ClO4 27801a01, SA_Cl 904da189, SA_SO4 d768d38b;
  - the 69 ±0.3 eV run inputs listed below;
  - the scissor-of-record rows (cited after VERIFY): scissor_NC L193–L194 and L878–L883, scissor_NC_Ha L884–L889,
    input_optic_scissor L1263–L1270.
- **Screening parameter:** sources/qe-7.5 (above), and the HSE inputs and outputs below.
- **Band rules:**
  - HANDOVER.md Stage 3;
  - reports/decisions/2026-11-27_rulings_SA_ClO4_phonons_SA_Cl_bands.md (7e680343), with answer 2A in PROGRESS.md L639;
  - PLAN.md §6.3 (1857fb18);
  - PLAN_2026-11-16 §7 item 2 (a), approved in PROGRESS.md L349;
  - reports/decisions/2026-12-01_G8_ruling.md (71e2dd75);
  - after VERIFY: results/stage3/SA_Cl/msi_reruns_ar1083/band_check_linear.json (9be6ec74) and
    results/stage3/SA_SO4/msi_reruns_ar1083/band_check_linear.json (66cca5a2), for the reference count.
- **(R+AR)/2 static check:** validation/optic1083/RERUN_CHECKS.md (0eb29fb4), validation/optic1083/reruns/check_rerun.py
  (317c0a9b), PLAN_2026-11-16 §3. After VERIFY, for the split SA_ClO4 runs: validation/optic1083/a8/W1_RESULT.md
  (759c63c8), a8/w1/static_root.txt (fc0e9f1d), a8/w2/out/static_root.txt (6be510d1), a8/w2/A9_RUNBOOK.md (36e321f8)
  and a8/scripts/static_root.py (a66db2e3).
- **wfk route limits:** validation/optic_wfk_route/RESULT.md (b826793a), reference/plan_research_2026-11-14/efficiencies.md
  (0761ff39).
- **Build limits:** PLAN_2026-11-16 §3 table (a)/(b), validation/optic1083/RESULT.md (a0e01f5b),
  validation/optic1083/RESULT_piserver_arm64.md (d6ba9397).
- **Local-field test:** PLAN.md §6.5, reports/decisions/2026-11-29_DECISIONS.md R3 (e8386f77),
  reports/decisions/2026-11-29_rulings_phonons_pyscf_lf.md (cf298bd5).
- **Route R:**
  - results/conv/compare_{KDP_c_k 94a56bd5, KDP_c_ecut 8fbcae4d, KDP_c_broadening 8a1d5cba, SA_H2PO4_k b2dfe6d7,
    SA_H2PO4_ecut 61f7f391}.json;
  - results/conv/k45/<ID>/optic_pbe.log;
  - results/conv/ecut48|ecut52/<ID>/gs.abo;
  - results/conv/*/<ID>/optic_pbe*.in;
  - the archived gs.abi and nscf_fullbz.abi listed below.
- **SA_ClO4 scan:** results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs{1012,1518}_*.in and their archived run inputs
  (listed below).

## Where each row goes: `\open` markers and phrases

| place in the manuscript | text now | row key(s) that replace it | suggested wording (lead's choice) |
|---|---|---|---|
| si_methods.tex l.39 `\open{the value of the scissor shift …}` | "raised and lowered by a fixed shift" | `all, protocol_scissor_sensitivity_step` (0.3 eV) | "… by ±0.3 eV" |
| 02_methods.tex l.86; 04_error_budget.tex l.12; table5 note a; tableS_scissor caption; si.tex l.295 | "a fixed step / shift" | `all, protocol_scissor_sensitivity_step` | "by ±\rvu{…}" |
| 02_methods.tex l.80–82; si_methods.tex l.24 | "below the rounding of the scissor … was not added" | `all, protocol_scissor_delta_NC_zero_threshold` (0.0005 eV); `<ID>, delta_NC_raw` (8 rows, largest \|δ\| 0.000112 eV on the recorded route, SA_ClO4) | "below 0.0005 eV for every system and was set to zero" (after VERIFY: the raw values sit at the 1e-4 eV print resolution of the QE gap, and the `_EIG`-text route recorded for four systems reaches 0.000172 eV for SA_Cl, so quote the rule, not a maximum) |
| 02_methods.tex l.64 | "with the screening parameter at the code default for HSE06 [Krukau2006]" | `all, input_qe_hse_nc_screening_parameter` (0.106 bohr^-1) | "screening parameter 0.106 bohr⁻¹ (the Quantum ESPRESSO default for HSE)"; keep Krukau for HSE06 itself, not for 0.106 (see Flags 6) |
| si_methods.tex l.109 `\open{the limit of the linear band rule …}` | "by less than a preset limit" | `all, protocol_band_rule_linear_Re_eps_limit` (1 %) | "by less than 1 %"; the Re ε changes are relative to the smaller band count (Flags 1) |
| si_methods.tex l.133 `\open{the limit of the second-harmonic band rule …}`; 02_methods l.165; 03d l.19; tableS_convergence first note | "a preset limit" / "the band-count rule" | `all, protocol_band_rule_SHG_max_abs_d_limit` (5 %) | "by less than 5 %" |
| tableS_convergence and tableS_bandshg "half / three-quarter / full" for SA_ClO4 | words | `SA_ClO4, input_optic_nband_sum_scan_half_a8` (1012), `…_three_quarter_a8` (1518); full = existing row L1259 `input_optic_nband_sum` (2024) | print the counts if wanted |
| 02_methods.tex l.116–117; si_methods.tex l.176–177 (split runs) | "within a preset tolerance checked for every production run" | `all, protocol_optic_RAR_static_check_limit` (0.4 %) | "within 0.4 % of the largest static component"; for the split runs, "of the largest static component of the run" (the SA_ClO4 one-component jobs are checked over the whole run, not per job: Flags 10) |
| 02_methods.tex l.97; si_methods.tex l.166–168 | "within preset tolerances" / "against preset limits … all limits were met" | `all, protocol_wfk_route_check_{linear_spectra, SHG_spectra, n_Delta_n_abs, d_ij_rel, powder_d2_rel, eigenvalue}_limit` | the exponent strings pass through make_values.py as written (Flags 7); "all limits were met" with the SI's finer-grid qualification is accurate (Flags 4) |
| si_methods.tex l.189–190 (builds) | "within preset limits before production use" | `all, protocol_build_check_{spectra_rel, energy_column, d_rel, RAR_Re_chi_rel}_limit` | should say that two limits were formally missed and accepted as build-neutral, and that the ARM64 build relied on byte-identical outputs to carry the x86-64 checks over (Flags 3) |
| si_methods.tex l.276 `\open{the tolerance needs a protocol row …}`; table1 note b; 03a l.24; tableS_geometry caption | "within a fixed tolerance" | `all, protocol_geometry_check_hbond_DA_tolerance` (0.05 A) with `all, protocol_geometry_check_hbond_set_HA_max` (2.6 A) and `…_set_angle_min` (120 deg) | "within 0.05 Å … counted over the N/O–H···A contacts with H···A < 2.6 Å and an angle > 120° found in both structures"; the sentence now implies the D-9 criterion (Flags 2) |
| 03a_structures.tex l.12–16 (RMSD values, no criterion); tableS_geometry caption | RMSD printed without a criterion | `all, protocol_geometry_check_heavy_atom_RMSD_limit` (0.10 A) | optional; printing it shows SA_Cl, SA_ClO4 and SA_SO4 over the target (Flags 5) |
| 02_methods.tex l.242–243; si_methods.tex l.271–273; tableS_hbonds caption; table1 note e | 3.2 / 2.5 / 120 printed as whitelisted labels | `all, protocol_hbond_criterion_DA_max` (3.2 A), `…_HA_max` (2.5 A), `…_angle_min` (120 deg) | optional: replace the whitelisted literals by rows |
| table1 note e "Published bonds matched"; 03a l.20–23 | matching rule not stated | `all, protocol_hbond_published_match_acceptor_tolerance` (0.8 A) | "same H and acceptor labels, acceptor within 0.8 Å of the published position" |
| 02_methods.tex l.222–223; si_methods.tex l.218–219; tableS_pdos captions | 0.2 / 0.5 / 1.0 eV printed as whitelisted labels | `all, protocol_pdos_window_W1_narrow` (0.2 eV), `…_W2_primary` (0.5), `…_W3_wide` (1.0) | optional: replace the whitelisted literals by rows |
| si_methods.tex l.95–97 (S-sec:conv); tableS_convergence note (b) | "denser k mesh, higher cutoff, broadening values … described in Section S-sec:conv", which does not give them | `KDP_c_midH` / `SA_H2PO4`, `input_abinit_conv_routeR_ngkpt_dense` (9x9x9 / 10x5x5), `…_nkpt_dense` (729 / 250), `…_ecut_step1` (48 Ha), `…_ecut_step2` (52 Ha), `input_optic_conv_routeR_nband_sum` (96 / 224); `KDP_c_midH, input_optic_conv_routeR_broadening_low` (0.001 Ha), `…_high` (0.004 Ha) | put them in S-sec:conv or in note (b) (Flags 8) |
| Table 1 (no Z) | – | `<ID>, Z_formula_units_per_conventional_cell` (8 rows) | a Z line per crystal |
| 02_methods.tex l.205; 03e; SI S-sec:q3 (rows_needed 7) | "T would equal unity" | `all, protocol_lf_pilot_T_minus_1_limit` (20 %) | "differs from unity by more than 20 % (\|T − 1\| = 0.25 for SA_NO3)": the 0.2486 is in the L619 note only (not made here, see Not made) |
| si_methods.tex l.187 `\open{AlP ratios}`; l.274 `\open{reference: Bondi}`; 01_introduction l.39; 02_methods l.265; 06_declarations; si.tex l.76 | – | not this track | – |

## Flags for the lead (deviations found while tracing the sources)

1. **Linear band rule, reference count** (corrected after VERIFY F1).
   - The five Re ε rule rows (L783, L785, L790, L792, L794) take the change relative to the *smaller* band count. That
     is their notes, and band_check_linear.json for SA_Cl and SA_SO4: (to − from)/from.
   - In the same block L783–L795, the Δn rows L787–L789 are relative to the *larger* count. They use the scan_doubling.py
     convention, each as the SHG band row of its own salt (L191, L196, L322).
   - L784, L786, L791, L793 and L795 are absolute changes.

   The SI S-sec:bands sentence ("each change is relative to the value at the larger band count") and the Table
   S-convergence caption are right for the SHG rows and for L787–L789. They are wrong only for the Re ε rows: Table
   S-bandlin (si_methods.tex l.118) and the Table S-convergence row "Re ε at 1064 nm / 532 nm, three-quarter to full".
   The verdicts do not change (largest 0.497 %, against 1 %).
2. **D···A agreement count.** The SI paragraph puts this count right after the D-9 criterion (3.2/2.5/120), which reads
   as though D-9 is the bond set. The counts in rows L80–L110 come from a different set: compare_to_xrd.py's
   (H···A < 2.6 Å, angle > 120°, N/O donors, O/N/Cl acceptors), over bonds found in both structures (per cell; distances
   rounded to 0.001 Å, ≤ 0.05 Å inclusive).
3. **Builds "within preset limits".** The x86-64 build missed two limits formally:
   - the linopt energy column is out by 1 ulp, up to 1e-5 eV against 2e-6 eV;
   - KDP_a d31 Re χ is −0.59 % against 0.5 %.

   The lead accepted both as build-neutral on 16 Nov (validation/optic1083/RESULT.md). The SI sentence should say so.

   The ARM64 build ran validations 1 and 2 only (AlP and KDP_c; verdict PASS). PLAN 16 Nov §3 asked for (a), (b) and
   (e) in full, and RESULT_piserver_arm64.md lists what it did not run. RESULT.md records why that was enough: the SHG
   files are byte-identical to the x86-64 build, so the x86-64 checks at 240/440 bands carry over. "Each build
   reproduced … within preset limits" is therefore true for ARM64 only through that carry-over.
4. **wfk routes "all limits were met"** (no change needed; withdrawn after VERIFY minor 5).
   - At the default FFT grids, A1 missed only the 1e-10 Ha eigenvalue limit on reduced KDP_a (5.4e-9 Ha; the reference
     breaks symmetry), and A3 missed the linear limit on Si (3.6e-6).
   - Every route met every limit on finer grids and on production-size KDP_a.
   - The SI qualifies the irreducible-wedge route (A3), and says A1 "met every limit on the optical outputs". That is
     accurate: RESULT.md gives A1 "PASS on every optic limit". The earlier remark that A1 needs the same qualification
     was wrong.
5. **RMSD criterion.** HANDOVER Stage 1 asked for a heavy-atom RMSD < 0.10 Å and every D···A within 0.05 Å. With
   PBE+D3(BJ):
   - SA_Cl (0.130 Å), SA_ClO4 (0.107 Å) and SA_SO4 (0.116 Å) are over the RMSD target;
   - among the salts, only SA_H2PO4 has every D···A within 0.05 Å.

   Anantha accepted each geometry: SA_ClO4 on 30 Oct (with KDP_c and SA_NO3, PROGRESS L103), SA_Cl on 30 Oct (L133)
   and SA_SO4 on 31 Oct (L177). Printing the 0.10 Å row next to the RMSD values in Section 3.1 shows the three salts over
   it. Section 3.1 already says "larger".
6. **Screening parameter and the Krukau citation.** QE 7.5 uses 0.106 bohr⁻¹ for 'hse', and its own source note says
   the Gaussian reference implementation uses 0.11 bohr⁻¹. Krukau et al. (2006) define HSE06 with 0.11 bohr⁻¹ (VERIFY
   minor 9 confirms this). The Methods cite Krukau 2006 right after "the code default", which reads as though 0.106 is
   Krukau's value. Print 0.106 as the QE default, and keep Krukau for the functional only.

   The unit "bohr^-1" needs a make_values.py `UNIT_TEX` entry before the row is printed, for example
   `'bohr^-1': r'\,bohr$^{-1}$'`. The fallback `\,bohr^-1` puts `^` in text mode, which is a LaTeX error.
7. **Exponent values** (corrected after VERIFY minor 4). The wfk and build limits are written as in their sources (1e-6,
   1e-5, 1e-4, 1e-10, 2e-6). make_values.py passes such strings through as written: Table S-settings already prints
   tb:L1317 "1e-12" and tb:L1318 "1e-10". So these rows print as they are. A typeset form (1 × 10⁻⁶) is a typographic
   choice, not a requirement.
8. **Table S-convergence note (b)** points to S-sec:conv for the denser mesh, the higher cutoff and the broadening
   values, but S-sec:conv does not give them. The route-R rows supply them. Route R used 2.4 × nocc bands, rounded up
   to a multiple of 4 (96 for KDP_c, nocc 40; 224 for SA_H2PO4, nocc 92). The base broadening was the production value,
   0.002 Ha.
9. **Minor.**
   - The SI comment dates ruling 2A to 27 Nov. It was asked on 27 Nov and answered on 29 Nov 2026 at 06:44 IST
     (PROGRESS L639).
   - The (R+AR)/2 static check is decided at ω = 0. The one-grid-step value is kept for the record; SA_ClO4 nbs506 was
     0.425 % there, but that run is not a production input.
   - PLAN 6.5 writes the local-field threshold as "~20 %". Ruling R3 fixed it as the 20 % test on the d ratio.
   - Z for SA_SO4 counts the 2:1 formula unit C12H18N4O8S3, so there are 8 cations per cell (VERIFY minor 8). If Table 1
     prints Z, it should state the formula unit; the row note does.
10. **Split runs: the static check** (new after VERIFY F2). The SI split-runs paragraph says the static check of the
    (R+AR)/2 protocol "was made for every split job".
    - **KDP_b:** this holds per job. Its 12 one-component SHG jobs reach at most 0.0106 % at ω = 0 (RERUN_CHECKS.md P6/P7).
    - **SA_ClO4:** the check that decides is over the whole run (8 one-component jobs), normalised by the run's largest
      static component, d22. This is the rule of W1_RESULT.md and A9_RUNBOOK.md step 4. All 7 runs pass at ω = 0
      (0.0169–0.0606 %).
    - **SA_ClO4 per job:** taken per job as written (each job normalised by itself), the d34 job (component 323, |2R| ~4 %
      of d22's) is over 0.4 % in four runs: 1.040 % (hse 2024), 1.704 % (hse 1518), 0.562 % (hse 1012) and 0.588 %
      (hseUS 1012, the continuity root with the US scissor).

    Suggested wording: "the static check of the (R+AR)/2 protocol was made for every split run over all of its jobs,
    within 0.4 % of the run's largest static component".

## Fixes after VERIFY

VERIFY.md (md5 d3fead19, not edited; verdict READY-WITH-FIXES, 58 items, 0 value mismatches). No value, unit or key
changed: the same 58 rows, with notes and source fields corrected. Each fix below is made in the generator or the
README, and the generator checks it against its source.

| item | what was done |
|---|---|
| **F1** (required) | Row `all, protocol_band_rule_linear_Re_eps_limit`: the citation now reads "the notes of L783, L785, L790, L792 and L794, and" both band_check_linear.json files with path and md5, now pinned. The note now says how the rest of the block L783–L795 is taken: the Δn rows L787–L789 relative to the larger count, L784, L786, L791, L793 and L795 absolute. The generator derives the three groups from summary.csv and stops if a note differs. It also checks that `max_abs_eps_rel` = max (to − from)/from and reproduces 0.497/0.488 and 0.427/0.418. README Flag 1 and the owner question are corrected the same way. |
| **F2** (required) | Row `all, protocol_optic_RAR_static_check_limit`: "for split runs the whole root decides" is now sourced. It cites W1_RESULT.md (759c63c8), w1/static_root.txt (fc0e9f1d) and w2/out/static_root.txt (6be510d1), and also A9_RUNBOOK.md (36e321f8, wave 2 step 4 "This decides") and scripts/static_root.py (a66db2e3). All are pinned, in source_file and in the note. The note adds the caveat parsed from the two static_root.txt files: per job as written, d34 (323) is over 0.4 % in four runs (1.040, 1.704, 0.562 and 0.588 %), while all 7 runs pass over the whole run (0.0169–0.0606 % at ω = 0). The supported wording is "within 0.4 % of the largest static component of the run", not per job. The KDP_b one-component jobs are stated as per-job passes (12 jobs, ≤ 0.0106 %). New README Flag 10. |
| minor 1 | wfk rows: "at most" (inclusive ≤) for the linear-spectra, SHG-spectra and eigenvalue limits; "below" (strict <) for n/Δn, d_ij and powder, as RESULT.md writes them. The map records the comparison. |
| minor 2 | The δ_NC rule row, the step row and the eight δ_NC_raw rows now cite the scissor-of-record rows: scissor_NC L193–L194 and L878–L883, scissor_NC_Ha L884–L889, input_optic_scissor L1263–L1270. These rows are in their "rows that use it" lists. The generator checks each against scissor_nc.json, and checks that the scissor_NC(_Ha) notes carry the 0.0005 eV rule and the ±0.3 eV Ha values. |
| minor 3 | Remarks on the draft or the tooling were moved out of the row notes, into Flags 1, 3, 4, 5, 6 and 7 and the mapping table. Rows 9, 30, 31 and 34–43 as VERIFY listed, and also rows 13, 15 and 17–19 (the "whitelisted label" remarks and a Section 3.1 pointer), 21 ("replaces the words … Methods l.82, SI l.24") and 49/54 (the quoted SI phrase). The data facts stay in the notes: missed limits, acceptances, the QE source note, the default-grid misses. |
| minor 4 | Flag 7 corrected: exponent strings pass through make_values.py. Flag 6 states the real `UNIT_TEX` problem for bohr^-1 (a LaTeX error). |
| minor 5 | Flag 4 withdrawn as moot. The owner question on A1 is dropped. |
| minor 6 | δ_NC_raw notes now say the value sits at the 1e-4 eV print resolution of the QE gap. The four GSR-based rows give the `_EIG`-text value recorded in scissor_nc.json (SA_NO3 −0.000026, SA_ClO4 −0.000119, SA_Cl −0.000172, SA_SO4 +0.000008 eV), each below 0.0005 eV. The rule row gives both maxima. The suggested wording is now "below 0.0005 eV for every system". |
| minor 7 | JSON pointers corrected: `results[i].optic_parameters.nband_sum, every i`; `results[0]` and `results[2].optic_parameters.broadening`. |
| minor 8 | Flag 9 bullet on the SA_SO4 formula unit. |
| minor 9 | No change needed. Flag 6 keeps "print 0.106 as the QE default; keep Krukau for the functional". |

Also corrected while applying the fixes (found on re-reading the sources):
- **L787–L789** cite three different rows: L787 cites L191, L788 cites L196 and L789 cites L322, each its own salt's SHG
  band row. VERIFY's "as row L191" is exact only for L787, so the note names all three.
- **Root range:** VERIFY gives 0.0205–0.0606 % for the whole-root values. Over all 7 runs the range is 0.0169–0.0606 %;
  the +0.3 eV run is the lowest. The note gives the full range and the largest ω1 value (0.494 %, pbe 2024, for the
  record).
- **Row 15:** "near this limit (Section 3.1)" is replaced by what the notes of L1038 and L1040 give. Each missed bond
  fails the criterion on the angle only (model 114.6° and 118.0°), with H···A and D···A within the limits. The
  generator checks this.
- **Route-R nband_sum rows:** "2.4 x nocc" is made exact: 2.4 × nocc rounded up to a multiple of 4 (2.4 × 92 = 220.8,
  so 224). This is checked against `nband_converged` and `nocc` in the compare JSONs.
- **Build rows:** the ARM64 coverage is now stated as data in the note (Flag 3), with the quoted strings checked in both
  RESULT files.
- **Pins and checks:**
  - 7 repository files were added to pins.json (list below). Their md5 in HEAD equals the working tree.
  - pins.json md5 changed from 553eb9c3 to 79a9a9d7.
  - check_protocol_rows.py gained 33 checks (141 in all, 0 FAIL).

Files after the fixes (md5):

| file | md5 now | md5 verified by VERIFY |
|---|---|---|
| `make_protocol_rows.py` | fe19a2a64c8f5c45fb7c203c61132a73 | 0c2fd0ad |
| `check_protocol_rows.py` | 06b35f8f330fa7bc2031f0e16c9c958e | d6432b95 |
| `check_result.json` | c574d640ba6592990385cce0f4c3e2fe | 96ef4c6d |
| `pins.json` | 79a9a9d71cac0dafe5d1818347d7cb86 | 553eb9c3 |
| `candidate_rows.csv` | 7498bed942ace6157fb4168b370c4919 | 2289e6f7 |
| `candidate_rows_map.json` | 47e6167e2a08f086a8131adae02d353c | ba527193 |
| `VERIFY.md` | d3fead19ce45eddc3e8ef87578671965 | d3fead19 (unchanged) |

README.md changed too (VERIFY: 668117fa); its md5 cannot be written inside itself. Commands run on the Pi: `python3 -I check_protocol_rows.py` (141 checks, 0 FAIL), `python3 -I make_protocol_rows.py`, `python3 -I make_protocol_rows.py --check` (check OK, 276 pinned sources unchanged).

## Not made (and why)

- **AlP normalization ratios** (SI l.187 `\open`): these are results, not protocol settings. They belong to the
  derived/rows track (FINAL_CHECK §7 item 3).
- **Bondi reference and Bondi radius sums** (SI l.274 `\open`): a reference is needed, not a row. The sums O 2.72,
  N 2.75 and Cl 2.95 Å are literature constants, written in struct_descriptors_s2.json. They would need the Bondi 1964
  values verified first.
- **|T − 1| = 0.2486 for SA_NO3:** a derived value, now only in the L619 note. It belongs to the derived track
  (rows_needed 7, FINAL_CHECK §7 item 2). This track supplies only the 20 % criterion.
- **Angles of the two missed published H bonds** (rows_needed 9), **SA_NO3 PDOS edge-state offsets** (10), **d₁₁₁
  shares** (11), **the Zhang CBM reading** (12) and **the Fig. 2 PDOS zero shift** (13): these are results or readings,
  not protocol settings.
- **Band counts of the other salts' scans** (SA_NO3 231/462/693/924, SA_H2PO4 253/506/759/1012, SA_Cl 816/1224/1632,
  SA_SO4 912/1368/1824): they are condition labels in existing row names, and the production counts are existing
  `input_optic_nband_sum` rows. Only SA_ClO4's 1012/1518 were asked for.
- **A row for SA_ClO4 nband_sum 2024:** it already exists (L1259, `input_optic_nband_sum`).
- **The other build-check limits** of PLAN 16 Nov §3: f = F/T within 0.3 %, below the gap 1 %, time ratio ≤ 2.1, and the
  (d) static limits. The SI does not refer to them.

## File lists (md5)

**+-0.3 eV scissor inputs (archived run inputs; repo copies, where present, are byte-identical):**

| file | md5 |
|---|---|
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_a_Fdd2/production_ar1083/optic_hse.in` | e8c226df6c48101da4424c1c05b8483f |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_a_Fdd2/production_ar1083/optic_hse_plus300meV.in` | 429fa71386c28cc85f2a357311f93b1d |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_a_Fdd2/production_ar1083/optic_hse_minus300meV.in` | 925b3b22693f844753adb0c5cf3a57ad |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin11.in` | 601dce9bb29733c8eb39f2e020378693 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin12.in` | cd8005450fc25a3b5916e44ab4381a50 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin13.in` | 0b704d4bb6751a265c02a1f0509461fe |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin22.in` | ab461007bc281827bf229049302124cf |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin23.in` | c8c8d4a53145643af778cbadeafd6eaa |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin33.in` | 79978acb23312dad2f85f03c170351a7 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_shg123.in` | 7eca323f943c7ec94a0c354bea99d8bd |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_shg213.in` | fbbcc4dd50e7313eca3c470f386fee1a |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_shg312.in` | 172915db3e1a049f6d4a0674c2527936 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_plus300meV_lin11.in` | f0b3791aedc3460baa298f46d82d22c1 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_plus300meV_lin12.in` | 40d842e8a7d030af0991038ad824e254 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_plus300meV_lin13.in` | cc4a14e4ffa50877f83d81adae426e39 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_plus300meV_lin22.in` | 8de860416b7135cb8dd2f882ee65a54a |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_plus300meV_lin23.in` | efc22498b6333afce51ba75a350a4bf4 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_plus300meV_lin33.in` | 590fa7750c159d337d9671738307abd2 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_plus300meV_shg123.in` | 68af6d011242ab6ca510e359853b4452 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_plus300meV_shg213.in` | 55c66d2d356008924fa782f10eaf7c28 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_plus300meV_shg312.in` | 84bc11ded0dd5a5be9199a3ef46cc3e5 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_minus300meV_lin11.in` | d569e8e3772b6f99ea53da50e52c0d19 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_minus300meV_lin12.in` | f78005dc6d9499a0b127a08e622f2cb9 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_minus300meV_lin13.in` | 9f552446a8baae149164aab0478dc354 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_minus300meV_lin22.in` | 16f76e3bc375f0cdd43dd241d10890d1 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_minus300meV_lin23.in` | f6adcbd69e1ab4b8718534a176ccfd77 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_minus300meV_lin33.in` | 99c86ead5f01b03e2965982a18d92410 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_minus300meV_shg123.in` | f69d704793702484ab15142a6120ec3e |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_minus300meV_shg213.in` | ae3837b930212863f7fd3bf2bd4fa60d |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_minus300meV_shg312.in` | 5330d7d1dccd5295bd1624eba06938e5 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_c_midH/production_ar1083/optic_hse.in` | 32975cf599ed409167b8bb7b05820aab |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_c_midH/production_ar1083/optic_hse_plus300meV.in` | 6ea12018ec2a49187825588da2f3a89e |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_c_midH/production_ar1083/optic_hse_minus300meV.in` | 65cf830185efaa4e78c9f7d05520ddc7 |
| `/root/sulfa-nlo-archive/skdt/s1/ar1083/SA_NO3/production_ar1083/optic_hse.in` | f8e13d8f82a2e7763af8d82fb0398a1d |
| `/root/sulfa-nlo-archive/skdt/s1/ar1083/SA_NO3/production_ar1083/optic_hse_plus300meV.in` | 3f62540f2d661f35e8988681e2cb553b |
| `/root/sulfa-nlo-archive/skdt/s1/ar1083/SA_NO3/production_ar1083/optic_hse_minus300meV.in` | fbbf4c8f5cfd2389cbfb49586f2c6f14 |
| `/root/sulfa-nlo-archive/msi/ar1083/SA_H2PO4/production_ar1083/optic_hse.in` | cb6ed3f57024b058b729b0879dc5d93a |
| `/root/sulfa-nlo-archive/msi/ar1083/SA_H2PO4/production_ar1083/optic_hse_plus300meV.in` | 94d0a9ecbd2cd6b9447b87c976360727 |
| `/root/sulfa-nlo-archive/msi/ar1083/SA_H2PO4/production_ar1083/optic_hse_minus300meV.in` | 21cbfa2f76b4f8bd7492fe1d1d3f33da |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg112_lin22.in` | 7ba67b85a864e830a18f1af7612e2abd |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg123_lin11.in` | 551d466eeb5812f82fbe3f9c2f8295b2 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg211_lin33.in` | a5d22e8e075a98162346447e1ae9f541 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg213_lin12.in` | d4b80294651fbad08cd5d8a6249bda00 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg222_lin23.in` | e3d3a120b67be1582295e3f78c1032bd |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg233_lin13.in` | 5e7b58ae88e6c9d9cb2cf4897cf35ffb |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg312.in` | 8534b0708d99396344a6ec296a39009e |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg323.in` | 9b3cbb91d408d059c974aec6a705c3ce |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_plus300meV_nbs2024/optic_hse_plus300meV_nbs2024_shg112_lin22.in` | d23d90a12cee1b99092498ab8ccfdada |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_plus300meV_nbs2024/optic_hse_plus300meV_nbs2024_shg123_lin11.in` | 8ee80b839a4089217457adcccfb3b9dc |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_plus300meV_nbs2024/optic_hse_plus300meV_nbs2024_shg211_lin33.in` | b0c314969d7ffbccbdf432b4a3e86795 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_plus300meV_nbs2024/optic_hse_plus300meV_nbs2024_shg213_lin12.in` | 1e66ea3e2e0e6b8eff63db1543cf61a6 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_plus300meV_nbs2024/optic_hse_plus300meV_nbs2024_shg222_lin23.in` | 1275261cadc1522e138ec9ea72af8bef |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_plus300meV_nbs2024/optic_hse_plus300meV_nbs2024_shg233_lin13.in` | 715bdd1ebf3bf587c60fcbcb41d2a47d |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_plus300meV_nbs2024/optic_hse_plus300meV_nbs2024_shg312.in` | 876a3438b8b28ba61c0e1a453a9444f1 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_plus300meV_nbs2024/optic_hse_plus300meV_nbs2024_shg323.in` | 7c176e7e86381e91ea6c8a1be2b7b842 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_minus300meV_nbs2024/optic_hse_minus300meV_nbs2024_shg112_lin22.in` | 1b1617f24c30005d41810c811db45b3f |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_minus300meV_nbs2024/optic_hse_minus300meV_nbs2024_shg123_lin11.in` | 2961bb56b8c97c4a656c982ddf56a48a |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_minus300meV_nbs2024/optic_hse_minus300meV_nbs2024_shg211_lin33.in` | a2fa2791f9c10abba815f143551fbe58 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_minus300meV_nbs2024/optic_hse_minus300meV_nbs2024_shg213_lin12.in` | 9ebfeb3fa5659d21dba70e19fde7205c |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_minus300meV_nbs2024/optic_hse_minus300meV_nbs2024_shg222_lin23.in` | 54889e6e121e08f51a1d3e37c269e231 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_minus300meV_nbs2024/optic_hse_minus300meV_nbs2024_shg233_lin13.in` | f7bb0db1d0f2b0987921b5aa016097be |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_minus300meV_nbs2024/optic_hse_minus300meV_nbs2024_shg312.in` | fc7518be7cca25a8ee5f5a2075a30fc8 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_minus300meV_nbs2024/optic_hse_minus300meV_nbs2024_shg323.in` | d7ab0c2aaf95ac6d50949c498ff1deac |
| `/root/sulfa-nlo-archive/msi/v4_reruns/SA_Cl/run/optic_hse/optic_hse.in` | ae5a9d079ce5510647c09daad064efd8 |
| `/root/sulfa-nlo-archive/msi/v4_reruns/SA_Cl/run/optic_hse_plus300meV/optic_hse_plus300meV.in` | beb7b6613c7c5d899302b94121bce82e |
| `/root/sulfa-nlo-archive/msi/v4_reruns/SA_Cl/run/optic_hse_minus300meV/optic_hse_minus300meV.in` | 5ec6ab4e9d1316e227eec6beeec84126 |
| `/root/sulfa-nlo-archive/msi/v4_reruns/SA_SO4/run/optic_hse/optic_hse.in` | e1f4c1dad2d48c89bace86e32336945b |
| `/root/sulfa-nlo-archive/msi/v4_reruns/SA_SO4/run/optic_hse_plus300meV/optic_hse_plus300meV.in` | cd518893e57621759f7c953fe9a5972a |
| `/root/sulfa-nlo-archive/msi/v4_reruns/SA_SO4/run/optic_hse_minus300meV/optic_hse_minus300meV.in` | e84109f0f010077c5832695f28e2162b |

**HSE06 inputs and outputs of record (screening-parameter row):**

| file | md5 |
|---|---|
| `validation/hse_nc_crosscheck/KDP_a_Fdd2/hse_nc_e90.in` | 82369876a09d2b33393b851331b57fa4 |
| `validation/hse_nc_crosscheck/KDP_a_Fdd2/hse_nc_e90.restart.in` | 2e0ee9ee02196901dbbd76e3a6d8ce8b |
| `validation/hse_nc_crosscheck/KDP_a_Fdd2/hse_nc_e90.out` | 4a3339dfd70b955c4503122201625f5b |
| `validation/hse_nc_crosscheck/KDP_b_ice/hse_nc_e90.in` | b091f0d0fe3d0f54213e9ed7e0814890 |
| `validation/hse_nc_crosscheck/KDP_b_ice/hse_nc_e90.restart.in` | da123de17092d5448b707098d2a0fb6c |
| `validation/hse_nc_crosscheck/KDP_b_ice/hse_nc_e90.out` | 7b779d641b5baee79dd246481f2c1811 |
| `validation/hse_nc_crosscheck/KDP_c_midH/hse_nc_e90.in` | 708cd34825098398ccb394c300f6497f |
| `validation/hse_nc_crosscheck/KDP_c_midH/hse_nc_e90.out` | 03a0bada0dd5fc0c7ea8cccde7bbfa88 |
| `validation/hse_nc_crosscheck/SA_NO3/hse_nc_e90.in` | c448f5a735c613057b788ba7c2f274b3 |
| `validation/hse_nc_crosscheck/SA_NO3/hse_nc_e90.out` | 64dd95d58ec8d7609665e526946243d6 |
| `validation/hse_nc_crosscheck/SA_H2PO4/hse_nc_e90.in` | df4d0d791876f8ea2475c5b9a47c736c |
| `validation/hse_nc_crosscheck/SA_H2PO4/hse_nc_e90.out` | 456e7e0559a75324a52bc89afbd608eb |
| `validation/hse_nc_crosscheck/SA_ClO4/hse_nc_e90.in` | 9254648403a6612bc6de95b453bf8f54 |
| `validation/hse_nc_crosscheck/SA_ClO4/hse_nc_e90.out` | 428380a077bc8ec3caa5b164cfaafb3d |
| `validation/hse_nc_crosscheck/SA_Cl/hse_nc_e90.in` | 05c6193e15f9df970f3f56bd7ad9b71e |
| `validation/hse_nc_crosscheck/SA_Cl/hse_nc_e90.restart.in` | da74aa2f75e1ba32c74194d93f2d6010 |
| `validation/hse_nc_crosscheck/SA_Cl/hse_nc_e90.seg0-3.out` | 48cf85b47eb291f9217c127b367d5cc3 |
| `validation/hse_nc_crosscheck/SA_SO4/hse_nc_e90.in` | 81db6c17c0a0d9081c6002b8d9d0fcbd |
| `validation/hse_nc_crosscheck/SA_SO4/hse_nc_e90.restart.in` | 7e2d984ea2d9d7564369c13d067221f3 |
| `validation/hse_nc_crosscheck/SA_SO4/hse_nc_e90.seg0-5.out` | 8c2b942277707d92fd0bff6ee1ac1374 |

**SA_ClO4 band-scan inputs, nband_sum 1012 and 1518 (repo copy and archived run input):**

| file | md5 |
|---|---|
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1012_shg112_lin22.in` | 7db623cec06a6a527c7695b756fbc49a |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs1012/optic_hse_nbs1012_shg112_lin22.in` | 7db623cec06a6a527c7695b756fbc49a |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1012_shg123_lin11.in` | 23aec1c24326a2ee12535b8f6c90e8b9 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs1012/optic_hse_nbs1012_shg123_lin11.in` | 23aec1c24326a2ee12535b8f6c90e8b9 |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1012_shg211_lin33.in` | d17d7414d32d3a68520f44d70ba9ca99 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs1012/optic_hse_nbs1012_shg211_lin33.in` | d17d7414d32d3a68520f44d70ba9ca99 |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1012_shg213_lin12.in` | 7b3608f08de248f20d39dec8469efc38 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs1012/optic_hse_nbs1012_shg213_lin12.in` | 7b3608f08de248f20d39dec8469efc38 |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1012_shg222_lin23.in` | f0e2f98d6a2db23ddfc26dcf6b4920d4 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs1012/optic_hse_nbs1012_shg222_lin23.in` | f0e2f98d6a2db23ddfc26dcf6b4920d4 |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1012_shg233_lin13.in` | 929ef8a32d9e786cdf8e1480b17ccade |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs1012/optic_hse_nbs1012_shg233_lin13.in` | 929ef8a32d9e786cdf8e1480b17ccade |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1012_shg312.in` | a03c99c98b3b00ef155861b34b8fa25f |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs1012/optic_hse_nbs1012_shg312.in` | a03c99c98b3b00ef155861b34b8fa25f |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1012_shg323.in` | 888cd96fea76c0f2481ad15b50f1bfd6 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs1012/optic_hse_nbs1012_shg323.in` | 888cd96fea76c0f2481ad15b50f1bfd6 |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1518_shg112_lin22.in` | e1ade18a74fc1af538ff4017d02e29ae |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs1518/optic_hse_nbs1518_shg112_lin22.in` | e1ade18a74fc1af538ff4017d02e29ae |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1518_shg123_lin11.in` | 3de7965e873671af20911b79c870b8d1 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs1518/optic_hse_nbs1518_shg123_lin11.in` | 3de7965e873671af20911b79c870b8d1 |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1518_shg211_lin33.in` | 665b4b08cfc564fd0f5edaf1c093d54f |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs1518/optic_hse_nbs1518_shg211_lin33.in` | 665b4b08cfc564fd0f5edaf1c093d54f |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1518_shg213_lin12.in` | b75dc4a3347a4698a72fa88ab2c81a10 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs1518/optic_hse_nbs1518_shg213_lin12.in` | b75dc4a3347a4698a72fa88ab2c81a10 |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1518_shg222_lin23.in` | f5e0bed6f806feb975e5220f49256885 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs1518/optic_hse_nbs1518_shg222_lin23.in` | f5e0bed6f806feb975e5220f49256885 |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1518_shg233_lin13.in` | 44c467a69fa684a95d8653b77fff64c6 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs1518/optic_hse_nbs1518_shg233_lin13.in` | 44c467a69fa684a95d8653b77fff64c6 |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1518_shg312.in` | 0c1148521345604e8a82da5d04b177ad |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs1518/optic_hse_nbs1518_shg312.in` | 0c1148521345604e8a82da5d04b177ad |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1518_shg323.in` | ec3fd9fc909f130c56d1c447d7ec0eca |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs1518/optic_hse_nbs1518_shg323.in` | ec3fd9fc909f130c56d1c447d7ec0eca |

**Route-R archived run inputs:**

| file | md5 |
|---|---|
| `/root/sulfa-nlo-archive/v1_final/runs/conv/k45/KDP_c_midH/03_abinit_optics/gs.abi` | 3749bde5819ac7882358fdd30b27ae6f |
| `/root/sulfa-nlo-archive/v1_final/runs/conv/k45/KDP_c_midH/03_abinit_optics/nscf_fullbz.abi` | 6ef731fe21d22dbf1950b0b3452ec384 |
| `/root/sulfa-nlo-archive/v1_final/runs/conv/ecut48/KDP_c_midH/03_abinit_optics/gs.abi` | b1a0d190451b4523563e17a617b47a05 |
| `/root/sulfa-nlo-archive/v1_final/runs/conv/ecut48/KDP_c_midH/03_abinit_optics/nscf_fullbz.abi` | a2cd060a4d8cd09eec506e55089046e6 |
| `/root/sulfa-nlo-archive/v1_final/runs/conv/ecut52/KDP_c_midH/03_abinit_optics/gs.abi` | bedb7dd837bfcaa22c43a967d5bd8678 |
| `/root/sulfa-nlo-archive/v1_final/runs/conv/ecut52/KDP_c_midH/03_abinit_optics/nscf_fullbz.abi` | a494e7923351cb495f74883052e741ba |
| `/root/sulfa-nlo-archive/v1_final/runs/conv/broad/KDP_c_midH/03_abinit_optics/gs.abi` | afbf463acb4008ba8f06778c3d8cfc57 |
| `/root/sulfa-nlo-archive/v1_final/runs/conv/broad/KDP_c_midH/03_abinit_optics/nscf_fullbz.abi` | 40ed7d61a5234628da1adf4845a2efd4 |
| `/root/sulfa-nlo-archive/r5_runs/conv/k45/SA_H2PO4/03_abinit_optics/gs.abi` | 50fb80c261804823e402647a4abf4669 |
| `/root/sulfa-nlo-archive/r5_runs/conv/k45/SA_H2PO4/03_abinit_optics/nscf_fullbz.abi` | f545c15acf69df6ff2e3f6e550925568 |
| `/root/sulfa-nlo-archive/r5_runs/conv/ecut48/SA_H2PO4/03_abinit_optics/gs.abi` | bf65dc92455735730f51465c70f89524 |
| `/root/sulfa-nlo-archive/r5_runs/conv/ecut48/SA_H2PO4/03_abinit_optics/nscf_fullbz.abi` | d774d30f0106c771831aba540c78382a |
| `/root/sulfa-nlo-archive/r5_runs/conv/ecut52/SA_H2PO4/03_abinit_optics/gs.abi` | 986325d8e705de6bf02444270cc1b6a9 |
| `/root/sulfa-nlo-archive/r5_runs/conv/ecut52/SA_H2PO4/03_abinit_optics/nscf_fullbz.abi` | 936dd5e2d4818f09510f1710675abe51 |

**Files added after VERIFY (F1, F2; repository files, md5 in HEAD equal to the working tree on 3 Dec 2026):**

| file | md5 |
|---|---|
| `validation/optic1083/a8/W1_RESULT.md` | 759c63c84cf861a3f3f496f682f748ff |
| `validation/optic1083/a8/w1/static_root.txt` | fc0e9f1db19376d7e74f6d6b64653c26 |
| `validation/optic1083/a8/w2/out/static_root.txt` | 6be510d13a29eab02d2b1035f16faab0 |
| `validation/optic1083/a8/w2/A9_RUNBOOK.md` | 36e321f851b65d8a5d74cc459d681e10 |
| `validation/optic1083/a8/scripts/static_root.py` | a66db2e35ed180b0dc668b3ffec9da19 |
| `results/stage3/SA_Cl/msi_reruns_ar1083/band_check_linear.json` | 9be6ec74b64c05bd056bdcfab65b893e |
| `results/stage3/SA_SO4/msi_reruns_ar1083/band_check_linear.json` | 66cca5a2ba7b8ad49cde93474cffe4b5 |
