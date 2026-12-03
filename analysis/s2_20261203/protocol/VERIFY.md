# VERIFY: S2 track "protocol" (protocol settings and acceptance criteria), independent verification, 3 Dec 2026

**Verdict: READY-WITH-FIXES.** I re-read every one of the 58 values from its primary source with my own code and found
0 value mismatches. Every md5 matches. The keys are new, and the generator's `--check` passes. Two note fixes are
needed before the rows are appended (§3, F1–F2). Neither one changes a value.

## 1. What was verified, and how

Objects verified (md5 at the start; unchanged at the end):

| object | md5 |
|---|---|
| `candidate_rows.csv` | `2289e6f7266b2484366963200c1313c2` |
| `make_protocol_rows.py` | `0c2fd0ad6abd17d761b84245fda3d828` |
| `check_protocol_rows.py` | `d6432b95f43eaa5e190049b2a4fba934` |
| `check_result.json` | `96ef4c6df2e78e7f5bcced7810b95785` (108 checks, 0 FAIL, this script and these pins) |
| `pins.json` | `553eb9c33e124e9c08ae2aaa8917e620` |
| `candidate_rows_map.json` | `ba527193096bbfb92b0fba1332670069` |
| `README.md` | `668117fa0c65cfda68470a200ac2e65b` |

`results/summary.csv`: 1333 lines, md5 `42d4c4f7ad7fda5b49ed326c8b38190a`. It was not touched.

- **My verifier** is `analysis/s2_20261203/verify_protocol/verify_protocol.py` (md5 `ce42df7c`; stdlib; run on the
  Pi, read-only outside its folder). I wrote it from scratch and did not import or copy the builder's code. Its output
  is `verify_protocol/verify_result.json` (md5 `03aba04b`): **129 checks, 0 FAIL**.
- **Generator check.** `python3 -I make_protocol_rows.py --check` reports "check OK" and changed no file (md5 the same
  before and after).
- **`--commit` path.** I read it and did not run it: running it could stamp files outside my folder. It checks the
  pinned repo files, the track files, the living-file strings and summary.csv's first 1333 lines in the given commit,
  and only then rewrites the CSV. It is sound.
- **QE 7.5 source.** I fetched the six QE 7.5 files again from the public `qe-7.5` tag with a generic client into
  `verify_protocol/qe_fetch/` (HTTP 200). Each md5 equals the track copy in `sources/qe-7.5/`.

### Independent routes

| group | how I re-derived it |
|---|---|
| format and keys | header equals summary.csv line 1; ASCII; CRLF only; 9 non-empty fields; date and PENDING_COMMIT. Keys are unique, absent from summary.csv, and absent from all 12 other `candidate_rows.csv` (s2_20261202/*, s2_20261203/* including the in-progress derived3, and paper/figures) |
| md5 | every `path (md5 xxxxxxxx` in source_file and notes (89 pairs) against the file; all 269 `pins.json` entries against the full md5 (170 repo, 99 archive) |
| Z (8) | CIF `_cell_formula_units_Z` and `_chemical_formula_sum`; expected_cells Z and atoms_per_cell (KDP_a: ordered CIF, Z 8). The CIF volume from the cell constants is compared with the QE `unit-cell volume`, giving ratios 1/2/4 exactly. Element counts of the last `Begin final coordinates` block × ratio = Z × formula unit, for all 8 |
| geometry check | HANDOVER Stage 1 "RMSD < 0.10 Å, every H-bond D···A within 0.05 Å"; compare_to_xrd `dHA < 2.6 and ang > 120`; stage1_summary_rows `<= 0.05 + 1e-9` over bonds with both DA_ref and DA_model. Note claims: RMSD ≥ 0.10 only for SA_Cl/SA_ClO4/SA_SO4 (L88/L94/L109); only SA_H2PO4 has every bond within 0.05 Å |
| D-9, match | struct_descriptors_s2.py `HB_ANGLE = 120.0`, `HB_DA_MAX, HB_HA_MAX = 3.2, 2.5`, inclusive tests; `match_published` `< 0.8`; the json `criteria.strict`; the S2_DEFAULTS D-9 string (Unicode original) |
| PDOS | `WINDOWS = [0.2, 0.5, 1.0]` and `windows_eV` in the json; D-12 string |
| scissor step | Read from the 69 archived run inputs themselves: 1/1/1 for KDP_a, KDP_c, SA_NO3, SA_H2PO4, SA_Cl and SA_SO4; 9/9/9 for KDP_b; 8/8/8 for SA_ClO4 nbs2024. In each, (s₊ − s)·Ha and (s − s₋)·Ha equal 0.3 eV within 1e-5 eV, and every input scissor equals scissor_nc.json |
| δ_NC | the `delta_nc_raw_eV` field equals the row, and gap_qe − gap_abinit equals it within 5e-7 eV. The values are below 0.0005 eV and `delta_nc_eV` is 0. The LOT k set ('gamma', 1 k; KDP_c 'sub2', 4 k) equals the json |
| screening | INPUT_PW.def `default {0.106}`; dft_setting_routines `igcx ==12 … screening_parameter = 0.106_DP`; sentinel −1.0; input.f90 applies it only if ≥ 0. `set_screening_parameter` always prints "EXX Screening parameter changed". 12 `hse_nc_e90*.in` set `input_dft = 'hse'` and no screening keyword. 8 outputs: PWSCF v.7.5, HSE (1 4 12 4 0 0 0), EXX-fraction 0.25, no "changed" line |
| band rules | HANDOVER Stage 3 "< 10 % / < 1 %"; ruling 2A text; PROGRESS 29 Nov 06:44 "1A + 2A"; PLAN 6.3 "< 5 % over the last doubling"; PLAN 16 Nov §7.2(a). L783/L785 (band_check_linear.json: eps_rel = (to − from)/from) and L790/L792/L794 are relative to the smaller count; verdict values L191/L196/L322/L613/L683 |
| limits | RERUN_CHECKS "Limit 0.4 %" and check_rerun `limit=0.004`; PLAN 16 Nov §3 "Every later rerun … 0.4 %"; the six wfk limits parsed from RESULT.md "The limits:" sentence; the four build limits parsed from the PLAN 16 Nov §3 table; RESULT.md x86 deviations (−0.59 %, 1e-5 eV, accepted build-neutral); ARM64 "Verdict: PASS"; PLAN 6.5 "~20 %"; ruling R3; L619 note |
| route R | archived nscf_fullbz.abi `ngkpt 9 9 9` / `10 5 5`, `kptopt 3`. The archived nscf_fullbz.abo and optic_pbe.log print nkpt 729 / 250. The archived gs.abi and nscf_fullbz.abi have ecut 48/52, and gs.abo echoes 4.8E+01 and 5.2E+01. The route-R optic inputs (k45, ecut48, ecut52, broad) all have nband_sum 96 / 224 and scissor 0. Broadening is 0.001/0.002/0.004 Ha |
| SA_ClO4 scan | 8 inputs each for nbs1012 and nbs1518: nband_sum 1012 / 1518, each byte-identical to its archived run input; L1259 = 2024 |

## 2. Results

- **Values:** 58/58 are equal to the primary sources. Units are right (A, deg, eV, %, Ha, bohr^-1, '-'). Names follow
  the inputs track (`input_qe_hse_nc_*`, `input_abinit_*`, `input_optic_*`) and the existing 'all' rows.
- **md5:** every cited file matches its md5 prefix, and all 269 pins match in full.
- **Keys:** all 58 are new and unique, with no collision with any other track.
- **Completeness:** every item of the task list has a row, or maps to an existing row (SA_ClO4 2024 is L1259): Z per
  crystal, the ±0.3 eV step, D-9 3.2/2.5/120, the 0.05 Å and 0.8 Å tolerances, the PDOS windows, the route-R
  250/729 k, 48→52 Ha and broadening, SA_ClO4 1012/1518, the linear and SHG band rules, the (R+AR)/2 and wfk limits,
  and the screening parameter (a code default; the row says so and cites the QE 7.5 source). The `\open` and phrase
  map in the README covers SI l.39, 109, 133 and 276, and the "fixed step", "preset", "fixed tolerance", "code
  default", "below the rounding" and "described in S-sec:conv" phrases. I checked its line numbers against the tex.
- **Builder flags 1–8:** confirmed against the sources. The one exception is the scope of flag 1 (F1 below).

## 3. Fixes required (note text only; no value changes)

**F1. Row `all, protocol_band_rule_linear_Re_eps_limit`: the note's "(the L783-L795 notes and band_check_linear.json)"
is inaccurate.**
- Within L783–L795, only the Re ε rule rows L783, L785, L790, L792 and L794 take the change relative to the smaller
  band count.
- L787–L789 (Δn over the last doubling) say "relative to the larger band count, as row L191".
- L784, L786, L791, L793 and L795 are absolute changes.

Change the parenthesis to "(the notes of L783, L785, L790, L792 and L794, and band_check_linear.json)".

Correct README Flag 1 and owner question 1 ("rows L783–L795") the same way. The SI sentence "each change is relative
to the value at the larger band count" is right for the SHG rows and for the Δn half-to-full rows L787–L789 (Table
S-convergence). It is wrong only for the Re ε rows, which appear in Table S-bandlin and in the Table S-convergence row
"Re ε, three-quarter to full".

**F2. Row `all, protocol_optic_RAR_static_check_limit`: the note says "for split runs the whole root decides" without
a source, and leaves out the caveat the data show.**

Cite the sources:
- `validation/optic1083/a8/W1_RESULT.md` (md5 759c63c8);
- `validation/optic1083/a8/w1/static_root.txt` (fc0e9f1d);
- `validation/optic1083/a8/w2/out/static_root.txt` (6be510d1).

All three are tracked.

Add the caveat. For the SA_ClO4 one-component jobs, the check as written per job exceeds 0.4 % at ω = 0 for the
smallest component d34 (323): 0.562 % (hse 1012), 1.040 % (hse 2024) and 1.704 % (hse 1518). Every root passes, with
the worst values 0.0205–0.0606 % at ω = 0. The SI split-runs paragraph says the check "was made for every split job",
so the text the row supports is the root-normalised check: "within 0.4 % of the largest static component". The README
already suggests that wording.

## 4. Minor notes (lead's choice; not blocking)

1. **"Below" against "≤".** Rows `protocol_wfk_route_check_{linear_spectra, SHG_spectra, eigenvalue}_limit` say
   "must stay below", but RESULT.md writes "≤" for these three ("<" is right for n/Δn, d and powder). Elsewhere the
   builder states strict or inclusive explicitly, so "at most" would be consistent.
2. **The scissor of record is cited by its Δ_HSE^NC rows.** The δ_NC rows and row
   `protocol_scissor_delta_NC_zero_threshold` cite L150–L162 as "the scissor of record". The scissor-of-record rows
   are `scissor_NC` (L878–L883, L193, L194; Ha in L884–L889) and `input_optic_scissor` (L1263–L1270). Their notes
   apply the 0.0005 eV rule and give the ±0.3 eV Ha values, so they belong in the "rows that use it" lists of the
   step and rule rows.
3. **Manuscript and tooling remarks in permanent row notes.** Rows 9, 30, 31 and 34–43 carry such remarks ("the SI
   phrase … is not literally true", "the Methods should not attribute 0.106 to the Krukau 2006 citation", "unit
   bohr^-1 is not in make_values.py UNIT_TEX", "make_values.py has no exponent format"). They go stale once the draft
   is fixed. They belong in README flags; the data facts (missed limits, acceptances) can stay.
4. **README Flag 7 and owner question 7 overstate the exponent problem.**
   - Exponent strings already pass through make_values.py and are printed as they are: Table S-settings prints
     tb:L1317 "1e-12" and tb:L1318 "1e-10". Formatting them is a typographic choice.
   - The `bohr^-1` unit does need a UNIT_TEX entry: the fallback `\,bohr^-1` puts `^` in text mode, which is a LaTeX
     error.
5. **README owner question 4 is moot.** The SI already limits A1 to "every limit on the optical outputs", and that is
   accurate: A1's only default-grid miss was the eigenvalue check.
6. **Precision of δ_NC_raw.** The values sit at QE's print resolution (1e-4 eV). The `_EIG`-text route (1e-5 Ha)
   gives different values at that level, recorded in scissor_nc.json notes: SA_Cl −0.000172, SA_SO4 +0.000008,
   SA_NO3 −0.000026 and SA_ClO4 −0.000119 eV. Both routes are below 0.0005 eV. The README's suggested "(at most
   0.00011 eV in magnitude)" holds only for the recorded GSR route. Printing "below 0.0005 eV for every system" is the
   safe form.
7. **Source pointer.** The source strings `optic_parameters.nband_sum` and `.broadening` of the compare_*.json files
   are under `results[i]`.
8. **Z for SA_SO4** counts the 2:1 formula unit C12H18N4O8S3 (8 cations per cell). Table 1 should state the formula
   unit if Z is printed. The note already does.
9. **Screening parameter, context for the owner question.** Krukau et al. (2006) define HSE06 with ω = 0.11 bohr⁻¹.
   QE's 'hse' uses 0.106 bohr⁻¹, and QE's own source note says so. The flag is therefore correct: print 0.106 as the QE
   default, and keep the Krukau citation for the functional only.

## 5. Files written by this verification

- `analysis/s2_20261203/verify_protocol/verify_protocol.py`, `verify_result.json` and `qe_fetch/` (6 QE 7.5 files,
  refetched).
- This `VERIFY.md` (a new file).

No existing file was modified, summary.csv was not appended, and nothing was committed.
