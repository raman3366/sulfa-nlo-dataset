# VERIFY: S2 track "inputs" (method-parameter rows), independent verification, 3 Dec 2026

**Verdict: READY-WITH-FIXES.** All 157 values are correct: I re-read every one from the primary files with my own code
and found 0 value mismatches. Five wording or coverage fixes are needed before the rows are appended (§3). Four of
them correct statements in level_of_theory or note text that the Methods section would otherwise copy. None of the
fixes changes a value.

## 1. What was verified, and how

Objects verified (md5 at the start of verification):

| object | md5 |
|---|---|
| `candidate_rows.csv` | `c899b65c31c8797253db6911bb5aa4e2` |
| `make_input_rows.py` | `c911610ff347f176cd446cbb94c75b0d` |
| `check_input_rows.py` | `3ac9d642569df0a36f78909169d38c29` |
| `input_rows_map.json` | `ae174dc1903eac9ea153b9df261e083f` |
| `README.md` | `8fe7b9faea3157323af2e9e9bd974696` |
| `paper/tables/TableS2_settings.md` | `95802d7b0d5868be211580626b87d590` |

`results/summary.csv` has 1099 lines, md5 `ee8449aa72250c9643583d74a4050959`, and was not touched.

### Runs

All runs were on piserver in a new folder, `/data/work/s2_20261203/verify_inputs/`, one process at a time.

- **Staging.** I staged 520 repo and archive files there with rsync and checked md5 at both ends: the generator's
  374 files plus 146 more. The extra files are summary.csv and this track's files, the archived run outputs and
  inputs used to re-identify the runs of record, the DFPT y/z legs, `a2.abi` and `run_meta_a2.txt`.
- **My verifier,** `analysis/s2_20261203/verify_inputs/verify_inputs.py` (md5 `84eb7968`). I wrote it from scratch;
  it shares no code with the builder's scripts. Result: **2981 checks, 0 failed, 0 files missing**
  (`verify_inputs/verify_result.json`, md5 `fa412639`, pulled back with md5 checked).
- **Generator `--check`:** "check OK", 157 rows, 374 files, each matching its pinned md5.
- **Builder's checker** (`check_input_rows.py`): PASS, 2454 checks, 0 failed. Its `check_result.json` came out
  byte-identical (md5 `6b58816e`).
- **`--commit d4536bd`,** run on a scratch copy: it refuses, as it should, because the two scripts are not in that
  commit. Nothing was written.
- **Repo files at HEAD:** all 203 cited repo files are at HEAD d4536bd with their pinned md5, checked with `git show`.
- **Chain md5s on the Pi:** I ran full md5sum on the three EVK files and the GSR of the five DFPT-route chains (about
  20 GB, read-only).

### What my verifier checks

- **Format:**
  - header = summary.csv line 1;
  - CRLF line endings, ASCII, 9 fields per row;
  - date 2026-12-03 and git_commit PENDING_COMMIT;
  - (system, quantity) unique, and none of the 157 keys is already in summary.csv;
  - no "vc-relax" wording.
- **source_file:** all 591 per-entry checks pass. Every md5 prefix was recomputed from the file. Every
  "= archived run input" copy was compared with its archive file.
- **Values:** each value was re-read with my own parsers:
  - Fortran namelists (QE, optic) and `K_POINTS`;
  - ABINIT free-format inputs, and the abo "preprocessed" echo block;
  - QE output echoes;
  - linopt grids;
  - PySCF JSON.

  This holds for every file of every `all` row: 46 QE PBE inputs and 40 outputs, 10 HSE inputs, 16 chain inputs,
  23 optic inputs, 24 DFPT legs, 6 `ph_gamma.in` plus 6 `ph_collect.in`, and 5 PySCF runs.
- **The run of record, re-identified from independent evidence:**
  - **QE relax / SCF / DOS / k_opt / bands:** the archived run folder is the one whose output has the same md5 as
    the repo `results/stage1|2/<ID>/*.out` that the band-edge and geometry rows cite. The repo inputs equal that
    folder's inputs (111 copy checks), and so does SA_Cl's bands run in r3_final.
  - **HSE06 NC:** the output is the one `scissor_nc.json` cites, with md5 equal. The inputs it read ("Reading input
    from") are exactly the inputs the rows list, including the SA_Cl/SA_SO4 restart inputs.
  - **ABINIT optics chains:** the optic `wfkfile` equals the NSCF `outdata_prefix`_GSR.nc. The GSR md5 is in the
    staging record for all 8 systems:
    - SA_ClO4: the "GSR 1e7e90a7…" line of `run_meta_a2.txt`;
    - SA_Cl/SA_SO4: `MANIFEST.md5`.

    For KDP_a, KDP_b, KDP_c, SA_NO3 and SA_H2PO4, all three EVK files and the GSR in the chain folder also match
    their records byte for byte (full md5sum).
  - **DFPT:** every x/y/z leg input equals its archived run input, including the SA_Cl/SA_SO4 per-leg lanes. Every
    leg echoes nkpt and dfpt_sciss and prints ABINIT 10.0.3.
  - **Q3:** the six Q3 repo inputs equal the archived run inputs. The IPA optic logs print 10.0.3.
  - **PySCF:** the cited rows L391–L488 cite exactly these P1/P6 results.json files. Each cluster md5 equals
    `meta.cluster.md5`.
- **Cross-relations:**
  - optic scissor × 27.211386 equals the Delta_HSE_NC row within 6e-5 eV (8/8), and equals scissor_Ha in
    scissor_nc.json, which equals dfpt_sciss;
  - k_opt = ngkpt = DFPT mesh;
  - nband_sum ≤ nband − nbdbuf;
  - NSCF kptrlatt = diag(ngkpt);
  - nkpt = the product of the mesh (kptopt 3) or IBZ (SA_Cl/SA_SO4, kptopt 1, as noted);
  - DFPT nkpt = the time-reversal half of the mesh (8/8);
  - 1332 frequency points: first point = domega, last = 1332 × domega = 0.3996 Ha < maxomega.
- **k counts and other numbers in the notes:**
  - "18 / 95 / 46 irreducible k" and the like, against the outputs;
  - band-path vertex count;
  - nbdbuf and the converged-band counts;
  - Q3 nkpt1 46 and 33.
- **L-references:** 730 checks. Every L-number in the notes exists, belongs to the row's system (or to the system
  named before it in `all` rows), and is not INTERIM or superseded.
- **Table S2:** every non-empty cell equals the `value` of the (column, quantity) row, every empty cell has no row,
  units match, and all 157 rows appear (461 checks).

## 2. Values: no mismatch

| group | rows | result |
|---|---|---|
| (a)/(b) QE PBE: cutoffs, forc_conv_thr, SCF/DOS/k_opt meshes, band-path k, projwfc | 37 | all equal; repo inputs = inputs of the archived runs whose outputs the rows cite |
| (b) HSE06 NC: 90/360 Ry, ecutfock 360 Ry (printed), nqx 1x1x1, EXX 0.25 (printed), k mesh, k count | 21 | all equal |
| (c) ABINIT chain: ecut 42, GS tolvrs 1.0d-18, ngkpt, NSCF nkpt, NSCF nband | 26 | all equal; chain of record confirmed by GSR (8/8) and EVK (5/5) md5 |
| (d) optic: broadening, domega, maxomega, 1332 points, nband_sum, scissor | 20 | all equal over the 23 production inputs |
| (e) DFPT ecut, tolvrs, nkpt, nband, dfpt_sciss; ph.x tr2_ph | 27 | all equal over 24 legs, 6 ph_gamma.in and 6 ph_collect.in |
| (f) Q3 | 18 | all equal |
| (g) PySCF | 8 | all equal |

## 3. Fixes required (wording or coverage only; no value changes)

**F1. The nqx note is wrong.** It appears in row 41 `all input_qe_hse_nc_nqx` and in rows 51–58
`input_qe_hse_nc_nkpt`.

- Row 41 says that nqx 1x1x1 means "the Fock operator uses the q = k' − k differences of the k mesh itself (no q
  sub-sampling)". That is the opposite of what QE does.
  - nqx1–3 set the EXX q mesh. A 1x1x1 q mesh has one point, q = 0, so the Fock operator at each k is built from the
    orbitals at the same k only.
  - The outputs show this. They print `EXX: q-point mesh: 1 1 1`. In the KDP_a output, every listed (k+q) point
    carries iq = 1. The line "setup a grid of 36 q-points" counts k+q points, which here are just the 36 k points.
- Rows 51–58 say "(= EXX q points, nqx 1x1x1)". That is also wrong: the EXX q mesh has 1 point, not nkpt points.
- Suggested wording: "nqx 1x1x1: EXX q mesh = q = 0 only (QE prints 'EXX: q-point mesh: 1 1 1'); the exchange at
  each k uses the orbitals at that k. For the salts (one k point) this equals the k mesh; for KDP_a/KDP_c (4x4x4)
  and KDP_b (3x3x3) the exchange is sampled more coarsely than the k mesh."
- **Lead/owner question (not a row change).** The KDP Delta_HSE^NC (L161, L162, L150) used q = 0-only exchange on a
  4x4x4 / 3x3x3 k mesh. Existing rows describe it only as "36 k (4x4x4 …)". The Methods text and the error budget
  should state this beside the D-11 Γ-only caveat for the salts.

**F2. KDP_a HSE06 ran with `nosym = .true.`** (QE prints "No symmetry found"). Rows 43 and 51 do not say so.

- The 36 k are the 4x4x4 mesh reduced by time reversal only, not symmetry-irreducible points. KDP_c has the same
  mesh with 8 symmetry operations and 13 k, and KDP_b's 8 k are symmetry-reduced.
- Rows 51–58 call these numbers "irreducible k points". That is wrong for KDP_a.
- Fix: add "nosym .true. (no symmetry; 36 = time-reversal-reduced 4x4x4)" to the KDP_a HSE rows. Add a Table S2
  footnote so that 36 vs 13 for the same mesh is explained. No other HSE input sets nosym; checked.

**F3. "Route A1" is the wrong label for the production DFPT-route chains.**

- Where it appears: rows 61, 62, 63, 64 and 68 (`input_abinit_ngkpt` of KDP_a, KDP_b, SA_NO3, SA_H2PO4, KDP_c), in
  both level_of_theory and note, and the "(A1)" labels in the README "Runs of record" table.
- In this project, A1 means `wfk_optics_fullbz` on the IBZ WFK (`validation/optic_wfk_route/RESULT.md`).
  - This same candidate file uses "A1 route" in that sense for the Q3 denominators, as L519–L522 do.
  - The production chain (full-BZ NSCF + three DFPT DDK legs) is called "the DFPT route" there (RESULT.md l.208,
    l.328; PLAN_A_2026-11-17.md).
- Fix: replace "route A1:" with "DFPT route:". The route text should also show the NSCF-IBZ step: the full-BZ NSCF
  reads `nscf_ibzo_WFK`.

**F4. Code version of the SA_ClO4 DDK step.**

- The D2-A2 `wfk_ddk` run, whose EVKs the A8 optic runs read, was ABINIT 10.8.3:
  - `run_meta_a2.txt` says "binary …abinit-10.8.3… version 10.8.3";
  - the `a2.abo` header also says 10.8.3.
- Row 59 (`all input_abinit_optics_ecut`) says "ABINIT 10.0.3 … GS, NSCF and DDK of the optics chain", and the SA_ClO4
  route text gives no version. A Methods sentence copied from these rows would be wrong for SA_ClO4.
- Fix: add "(SA_ClO4 D2-A2 wfk_ddk: ABINIT 10.8.3, run_meta_a2.txt)" to row 59 and to the SA_ClO4 chain LOT.
- All other chain steps print 10.0.3 (checked: GS, NSCF and DDK abo/log files of the 8 chains). SA_Cl/SA_SO4 A3 are
  10.0.3 per L349/L544.

**F5. Task item (a) "convergence thresholds (etot/forc/press as set)": etot_conv_thr has no row.**

- The builder lists it under "not made" ("scaled per system").
- The values are 1.6d-05, 3.2d-05, 4.8d-05, 5.4d-05, 5d-05, 0.000168, 0.00018 and 1.6d-05 Ry. Each is exactly
  1.0e-6 Ry × nat, and SCF conv_thr is 1.0e-10 Ry × nat.
- A Methods line on relaxation thresholds cannot be printed without these rows.
- Fix: add 8 rows `input_qe_relax_etot_conv_thr`, value as written, with a note giving nat. If Methods will say "per
  atom", optionally add one `all` row with the per-atom value and its formula. Otherwise the lead records that the
  omission is accepted.
- press does not apply (fixed cell, no press), and no smearing is used (occupations 'fixed').

## 4. Minor notes (no change required)

1. **ABINIT version for GS/NSCF.** The task text said "ABINIT 10.8.3 ground state/NSCF". The outputs print 10.0.3 for
   GS, NSCF and DFPT DDK, and the builder correctly used 10.0.3. Only optic is 10.8.3, plus the SA_ClO4 D2-A2 step
   (F4). OUTLINE §2 should read "ABINIT 10.0.3 (GS/NSCF/DDK, DFPT ε∞, Q3) and optic 10.8.3".
2. **Table S2 footnote for nkpt.** The `input_abinit_nscf_nkpt` line mixes full-BZ counts (kptopt 3) with IBZ counts
   for SA_Cl (9) and SA_SO4 (18, kptopt 1). The row notes say so; the table needs a footnote.
3. **PySCF level_of_theory.** It omits the Ewald uniform-field correction, which every run applies
   (`meta.args.uniform_field`; DESIGN.md §6.3, option E2). Methods should mention it. It is a per-run vector, not a
   printed number.
4. **Pseudopotential version wording.** The ABINIT rows say "NC-SR v0.4" and the HSE rows say "NC-SR 0.4.1". These
   are the same table (PSEUDOS.md: the site label "ONCVPSP v0.4.1", the GitHub PDv0.4 files byte-identical).
   Methods should use one wording.
5. **HSE06 screening parameter.** QE does not print it, so there is no row. If Methods prints ω, it needs a source
   (QE documentation or literature row) or should say "QE default".
6. **Mixed exponent styles** (`1.0d-18`, `1.0e-12`, `1.0d-16`, `1e-12`, `1.0E-10`) and the unit `Ry/bohr` are not
   handled by make_values.py, as the builder flagged. The TeX table must format them by hand.
7. **Pre-existing wording, not this track.** L169 and L323 (level_of_theory) say "vc-relaxed geometry". The task
   rule says the geometry of record is fixed-cell. This track's rows use "fixed-cell", correctly.
8. **Two `system = all` source_file lists** name one file per system, not every file checked. This is declared, and
   the full lists are in the README and the map; I re-checked every file independently.

## 5. Deliverables against the task list

All requested items are present except etot_conv_thr (F5):

- (a) cutoffs, k mesh, forc_conv_thr; occupations 'fixed' (text, no number);
- (b) band-path nk, DOS mesh, k_opt mesh, projwfc; HSE q mesh, ecutfock, nqx, EXX fraction, k mesh and k count;
- (c) ecut, ngkpt with the shift in the note, NSCF nkpt (full BZ, or IBZ where so noted), nband; the pseudopotential
  family as level_of_theory text;
- (d) all six optic items;
- (e) DFPT ecut, k, scissor; ph.x tr2_ph;
- (f) Q3;
- (g) PySCF, with functional and basis as text.

The README holds scope, sources with md5, formulas and relations, checks, the row list, deviations and owner
questions. TableS2_settings.md is present, and every cell is a row.

## 6. Files written by this verification (new files only)

- `analysis/s2_20261203/inputs/VERIFY.md` (this file)
- `analysis/s2_20261203/verify_inputs/verify_inputs.py`
- `analysis/s2_20261203/verify_inputs/verify_result.json`

No existing file was modified. Nothing was appended to summary.csv, and nothing was committed.
