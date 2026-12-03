# S2 track "inputs": method-parameter candidate rows (3 Dec 2026; fixes after VERIFY.md applied the same day)

Session S2 (post-processing and paper writing). The owner's rule: "use only numbers that are rows in results/summary.csv;
no new compute unless I ask". The Methods section and SI Table S2 print computational settings (cutoffs, k meshes,
band counts, scissors, tolerances), so each setting becomes a row here. Nothing was computed: the rows are settings read
from the input files of record, or from the run output where the code prints a setting that no input carries.

## Files in this folder

| file | what it is |
|---|---|
| `make_input_rows.py` | generator (stdlib only). Reads each file of record, checks its pinned md5, parses the setting, cross-checks it, writes the outputs below |
| `check_input_rows.py` | independent check (shares no code with the generator; starts from the CSV alone). Writes `check_result.json` |
| `candidate_rows.csv` | the candidate rows: header = summary.csv line 1, CRLF, ASCII, date 2026-12-03, git_commit `PENDING_COMMIT` |
| `input_rows_map.json` | every row with the files it was parsed from and the parsed values; all files read with full md5 |
| `check_result.json` | every check of `check_input_rows.py` with PASS/FAIL |
| `README.md` | this file. The part between the ROWS markers is written by the generator |
| `VERIFY.md` | the independent verifier's report (READY-WITH-FIXES); not edited here. What was done about each item: section "Fixes after VERIFY.md" |

The generator also writes `paper/tables/TableS2_settings.md`, the draft of SI Table S2. Each of its cells is the value
of one candidate row: the row heading is the quantity, the column heading is the system, and the column `all` holds the
(all, quantity) row.

## How to run

All runs were on piserver (`~/.venvs/sulfa/bin/python`, Python 3.12.3), in `/data/work/s2_20261203/inputs/`. That
folder holds `root/` (the repo files read, same relative paths) and `archive/` (the archive files read, same paths as
under `/root/sulfa-nlo-archive/`). They were staged with rsync and checked by md5 at both ends.

```
python3 -I make_input_rows.py --root R --archive A           # write the outputs (git_commit PENDING_COMMIT)
python3 -I make_input_rows.py --root R --archive A --check   # regenerate in memory; compare byte for byte
python3 -I check_input_rows.py --root R --archive A          # independent check
python3 -I make_input_rows.py --commit HASH                  # on the Pi, in the repo, after the commit
python3 -I make_input_rows.py --list-files                   # the files read, with md5 (for staging)
```

`--commit HASH` checks that commit HASH holds every cited repo file with its pinned md5, and both scripts of this folder
with their current md5. Only then does it stamp `git_commit = HASH`. All 210 repo files read are already at HEAD
(d4536bd) with their pinned md5 (the 7 added with the fixes, `scripts/make_inputs.py` and six `nscf_ibz.abi`, were
checked with `git diff --quiet HEAD` and `git ls-files`). The two scripts and the outputs are new, so the stamp follows the commit that adds
them. `--check` reads git_commit from the CSV, so it passes before and after the stamp.

## Scope and selection

These are the stages of the paper's results, at the runs of record that the cited result rows come from:

- (a) QE 7.5 fixed-cell PBE+D3(BJ) relaxation at the X-ray cell;
- (b) QE PBE SCF / DOS NSCF / k_opt NSCF / band path / projwfc, and the HSE06 NC route that gives Delta_HSE^NC, the
  scissor;
- (c) the ABINIT GS -> NSCF chain of the optics (NSCF and DDK steps ABINIT 10.0.3, except the SA_ClO4 D2-A2
  wfk_ddk step, 10.8.3);
- (d) optic 10.8.3;
- (e) ABINIT DFPT eps_inf with local fields at the NC scissor, and QE ph.x Gamma phonons;
- (f) the Q3 static LDA nonlinear DFPT chi(2) pilot and its IPA denominator;
- (g) the PySCF cation alpha.

There are 8 systems: KDP_a_Fdd2, KDP_b_ice, SA_NO3, SA_H2PO4, SA_ClO4, SA_Cl, SA_SO4, and KDP_c_midH (SI only, D-6).

The rows cover the settings a reader needs to reproduce a number and that Methods or Table S2 would print:

- cutoffs;
- the relaxation thresholds: force (one `all` row) and energy (per system as written, plus the per-atom value);
- every k mesh, with its k count where the count is a property of the run;
- band counts (NSCF nband, optic nband_sum, DFPT nband);
- scissors;
- SCF and phonon tolerances that define convergence;
- the optic frequency grid and broadening;
- the HSE06 exchange settings;
- the PDOS broadening;
- the Q3 FFT grid and functional;
- the PySCF grid, tolerances and embedding radius.

To avoid hundreds of trivial rows:

- A setting that is the same in every file of a stage is one row with system `all`. The generator checks it in every
  file. For example, the PBE cutoffs are checked in 46 QE inputs and echoed by 40 outputs.
- A system's setting that is the same in all its legs, segments or split inputs is one row. Examples: the 9 KDP_b_ice
  and 8 SA_ClO4 optic roots; the x/y/z DFPT legs; the SA_Cl/SA_SO4 HSE restart segments.
- source_file lists the first file of each system. The note says how many files were checked, and the full list is
  below.

Result: 166 rows, 23 of them `all` rows. By system: SA_NO3 25, KDP_a_Fdd2 24, SA_H2PO4 / SA_ClO4 / SA_Cl / SA_SO4 16
each, KDP_b_ice 15, KDP_c_midH 15. (Before the fixes: 157 rows; the 9 added rows are the 8
`input_qe_relax_etot_conv_thr` rows and `all input_qe_relax_etot_conv_thr_per_atom`.) Each note names the result rows (L-numbers) that used the setting. Each reference is
checked against summary.csv: for a per-system row, the cited line must be that system's row with the expected quantity.

## Value conventions

- The value is the string exactly as written in the input, for example `1.0d-18`, `0.0665493000`, `1.0E-10`, `0.40`.
  A k mesh is written `NxNxN` (QE `K_POINTS automatic` first three numbers; ABINIT `ngkpt`). The shift (all meshes are
  Gamma-centred, shift 0 0 0, checked) is in the note. `gamma` means QE `K_POINTS gamma` (Gamma only, real
  wavefunctions). `1x1x1` means `K_POINTS automatic 1 1 1 0 0 0`, also Gamma only (k count 1, checked).
- Units are as the code reads them: Ry (QE, including the per-atom energy threshold), Ha (ABINIT, optic, PySCF
  conv_tol), eV (projwfc DeltaE), Ry/bohr (QE forc_conv_thr), A (PySCF embedding radius). Dimensionless values use `-`.
  - `make_values.py` UNIT_TEX knows Ry, Ha, eV, A and `-`. `Ry/bohr` falls back to the raw string.
  - Fortran exponents (`1.0d-18`, `1.0d-16`) print verbatim unless the TeX table writes them by hand from the row.
    make_values has no exponent format.
- These values are not written in any input. The row takes them from the run output and the note says so:
  - `input_qe_hse_nc_ecutfock`: the QE default, printed as "cutoff for Fock operator";
  - `input_qe_hse_nc_exx_fraction`: set by `input_dft 'hse'`, printed as "EXX-fraction";
  - the k counts `input_qe_bands_nkpt`, `input_qe_hse_nc_nkpt`, `input_abinit_nscf_nkpt`,
    `input_abinit_dfpt_eps_nkpt` and `input_abinit_q3_nkpt_halfbz`, printed by the codes;
  - `input_optic_frequency_points`, counted in the linopt file.
- One value is one division of values as written: `input_qe_relax_etot_conv_thr_per_atom` = etot_conv_thr / nat
  (`1.0e-06` Ry for all 8 systems; the 8 ratios agree within 1e-15 Ry; rounded once). It is also the formula of the
  input generator (`scripts/make_inputs.py`: `etot = 1e-5 * nat / 10`), which the generator checks in the script.

## Chain identification (which run is "of record")

The generated table "Runs of record" below gives the archive folder of each stage and system. Two rules decide it:

1. **The repo copy must equal the archived run copy.** For every input read from the repo, the generator checks that
   its md5 equals the copy in the archived run folder. source_file says "= archived run input <path>". The HSE06
   inputs and outputs are in the repo run folders `validation/hse_nc_crosscheck/<ID>/`. Each output is the one that
   `results/stage2/<ID>/scissor_nc.json` cites with its md5, and the inputs are the ones that output says it read
   ("Reading input from ...").
2. **The ABINIT chain must be the one the production optic run read.** Several archived chains exist for some systems.
   For example, KDP_a_Fdd2 has an r1_final chain whose NSCF input and GSR differ from production. The chain of record is
   the one whose NSCF GSR file has the md5 recorded when the production optic run was staged:
   - KDP_a / KDP_b / KDP_c: `piserver/ar1083/ref/<ID>/MD5SUMS.archive`;
   - SA_NO3: the evk folder record of the skdt s1 run;
   - SA_H2PO4: `.archive_evk_md5` of the msi run;
   - SA_ClO4: `run_meta_a2.txt` of the D2-A2 wfk_ddk run on the A4 WFK, whose EVKs the A8 optic runs read;
   - SA_Cl / SA_SO4: `MANIFEST.md5` of the msi V4 reruns.

   The optic input's `wfkfile` must also be that GSR's name. The generator stops if either check fails. The
   independent check repeats it from the note. The md5 is in the nscf_nband row's note.

**Route names** follow `validation/optic_wfk_route/RESULT.md`. The "DFPT route" is GS -> NSCF IBZ (kptopt 1) -> NSCF
full BZ (kptopt 3, started from `nscf_ibzo_WFK`) -> three DFPT DDK legs -> optic (RESULT.md l.208, l.328): KDP_a,
KDP_b, KDP_c, SA_NO3, SA_H2PO4. "A1" there means `wfk_optics_fullbz` on the IBZ WFK; in this file it appears only in the
Q3 rows, for the IPA denominators, as in L519-L522. SA_ClO4 used the D2-A2 route (`wfk_ddk` on the full-BZ WFK of
PLAN_A step A4, ABINIT 10.8.3), SA_Cl and SA_SO4 the A3 route (`wfk_ddk` on the IBZ WFK). The generator checks each
step from the inputs: the full-BZ NSCF's `getwfk_filepath` is `nscf_ibzo_WFK`; the IBZ NSCF (`nscf_ibz.abi`, repo copy
= archived run copy) has kptopt 1, starts from `gso_WFK` and has the chain's ngkpt, nband and ecut; the SA_ClO4
`a2.abi` is `optdriver 8` / `wfk_task "wfk_ddk"` on `nscf_fullbzo_WFK`, with the md5 that `run_meta_a2.txt` records.

The other result-row choices follow the inventory and rulings (A5 for the spectra, A3 for the phonons, the go/no-go
table):

- the optics rows: production_ar1083, SA_ClO4 a8_ar1083 at nband_sum 2024 (L322-L331 of record), SA_Cl/SA_SO4 v4
  msi_reruns_ar1083;
- DFPT eps_inf: the `*_hse` legs with the NC scissor;
- phonons: the rescue / B5 collect inputs;
- Q3: L519-L521, L618-L620;
- PySCF: the P1/P6 runs of L391-L488.

No superseded run is cited: no INTERIM, no route-R 10.0.3 SHG (L149), no US-Delta HSE, no SA_ClO4 1012-band SHG.

## Consistency relations used (no derived values are printed)

No row is computed from other numbers. These relations are checks only:

- QE band path: number of k = (sum of the crystal_b segment weights, last vertex excluded) + 1 = "number of k points"
  in bands.out.
- Scissor: `input_optic_scissor` (Ha) x 27.211386 equals the Delta_HSE_NC row (eV) to 6e-5 eV, for all 8 systems.
  `input_optic_scissor` equals `scissor_Ha` of `results/stage2/<ID>/scissor_nc.json` and equals
  `input_abinit_dfpt_eps_dfpt_sciss`.
- Bands: optic nband_sum <= NSCF nband - nbdbuf (only converged bands are summed).
- Frequency grid: the linopt energies are k x domega, k = 1..N, with N x domega < maxomega. Here N = 1332, the last
  point is 0.3996 Ha, and maxomega is 0.40.
- k meshes:
  - k_opt NSCF mesh (QE) = ABINIT optics ngkpt = DFPT eps_inf ngkpt (all three checked);
  - relax = SCF = ph.x SCF mesh (checked);
  - Q3 IPA NSCF mesh = Q3 DFPT mesh.
- Echoes: each NSCF output's kptrlatt echo = diag(ngkpt), and its ecut, nband, kptopt and ixc echoes equal the input.
  Each DFPT output's dfpt_sciss, nband and ecut echoes equal the input.
- Relaxation: etot_conv_thr = 1.0e-6 Ry x nat in all 8 relax inputs; each relax output prints
  "(criteria: energy < E Ry, force < F Ry/Bohr)" with E and F equal to the input values at the printed precision, and
  "number of atoms/cell" = the input's nat.
- HSE06 exchange: every output prints "EXX: q-point mesh: 1 1 1" (= nqx). In the runs with more than one k point the
  (k+q) list has one entry per k point, with the same coordinates as the k list, and "setup a grid of N q-points" has
  N = the k count. So the exchange uses q = 0 only.
- KDP_a_Fdd2 HSE06 (`nosym = .true.`, output "No symmetry found"): its k weights give multiplicities 1 or 2 of the
  4x4x4 mesh points, summing to 64 (8 self-conjugate points and 28 pairs), so the 36 k are reduced by time reversal
  only. No other HSE input of record sets nosym (checked). No relax / SCF / DOS / k_opt input sets nosym; the
  `scf_ph.in` of KDP_a_Fdd2 and KDP_c_midH does (stated in their `input_qe_scf_kmesh` notes).
- Code versions: NSCF outputs and the DDK outputs (ddk_x/y/z.abo) of the five DFPT-route chains print ABINIT 10.0.3;
  the SA_ClO4 `run_meta_a2.txt` binary line and the `a2.abo` header print 10.8.3; the SA_Cl/SA_SO4 A3 version is
  read from the cited rows L349/L544 ("..., ABINIT 10.0.3").
- PySCF: `meta.args.uniform_field` of each run = the cluster file's `ewald_correction_field_au` (Ewald correction E2).

## Checks

**Generator (stops on any failure).**

- md5 pins: every file read (404: 210 repo, 194 archive) is checked against its pinned md5, and summary.csv's first
  1099 lines against ee8449aa72250c9643583d74a4050959.
- Copies: repo copy = archived run copy.
- Echoes: input = output echo (QE cutoffs and k counts; ABINIT kptrlatt, nband, kptopt, ecut, ixc, dfpt_sciss; Q3
  nband in all datasets; ngfft, ixc).
- Consistency:
  - all legs, segments and split roots agree;
  - all `all`-row files agree;
  - the relations above hold.
- Method identity:
  - HSE input_dft 'hse' with gygi-baldereschi, ecutfock not set, PWSCF v.7.5;
  - D3 settings;
  - relax = calculation 'relax' (fixed cell);
  - DOS on tetrahedra;
  - DFPT legs kptopt 2 / rfelfd 3;
  - ph.x epsil;
  - every SHG optic input has do_antiresonant .FALSE., and SA_Cl/SA_SO4 have no SHG components;
  - PySCF camb3lyp / aug-cc-pvdz / aug-cc-pvdz-jkfit / point-charge embedding / no PCM, and the cluster file md5 =
    results.json meta.cluster.md5.
- Cited result rows:
  - each one is checked to be that system's row with the expected quantity;
  - the PDOS rows (L890-L962) state the projwfc degauss/DeltaE and the DOS mesh read here.
- Output format: keys unique, not in summary.csv, ASCII, single-line fields, no "vc-relax" wording.

**`--check`.** The generator is regenerated in memory and compared byte for byte with candidate_rows.csv, the map, the
README row block and TableS2_settings.md.

**Independent check (`check_input_rows.py`).** It uses its own tokenizers: Fortran namelist, ABINIT free format,
output echoes, linopt blocks, JSON.

- Format: header, CRLF, ASCII, date, one git_commit, unique keys absent from summary.csv.
- Sources: opens every source_file path and checks its 8-character md5 and the "= archived run input" md5 equality.
- Values: re-reads the value from each cited file and compares the strings.
- References: checks every L-reference (exists; right system).
- Cross-checks:
  - against the level_of_theory text of earlier result rows: k mesh, nband_sum, DFPT nband, Q3 mesh/k count/ngfft,
    PySCF grid/tolerances/R_c, projwfc degauss/DeltaE, DOS mesh, the HSE and DFPT k counts;
  - scissor Ha vs Delta_HSE_NC eV;
  - dfpt_sciss = scissor;
  - k_opt = ngkpt;
  - nband_sum <= nband;
  - the chain GSR md5 is in the named record.
- Checks added with the fixes (section 6 of its docstring):
  - etot_conv_thr / nat = 1e-6 Ry, nat stated in the note, the relax output's criteria line and atom count, and the
    per-atom row;
  - the nqx note says q = 0 only (no "k' - k" wording); the old "irreducible k ... = EXX q points" wording is gone;
    "nosym .true." appears in the HSE kmesh/nkpt notes exactly where the cited HSE input sets it, and the output
    prints "No symmetry found" exactly there; the output's EXX q mesh is 1 1 1 and its (k+q) count = the k count;
    the scf_kmesh notes state the scf_ph.in nosym exactly where it is set, and the cited relax/SCF inputs set none;
  - no "A1" label on any chain row; each ngkpt row names one route; for the full-BZ chains the cited NSCF starts from
    `nscf_ibzo_WFK` and the cited `nscf_ibz.abi` has kptopt 1 and starts from `gso_WFK`;
  - the SA_ClO4 D2-A2 version 10.8.3 in `run_meta_a2.txt` and `a2.abo`, stated in the SA_ClO4 ngkpt and the
    `all input_abinit_optics_ecut` level_of_theory;
  - the PySCF level_of_theory names the Ewald uniform field (E2), and each run's field = the cluster's;
  - one pseudopotential wording ("NC-SR v0.4 PBE standard", never "NC-SR 0.4.1") in the chain, DFPT and HSE rows;
  - Table S2: every cell = the row value, every empty cell has no row, all rows shown.

Run record (piserver, 3 Dec 2026): see the end of this file.

## Deviations from S2_DEFAULTS and from the task's row format

- **S2_DEFAULTS: none.**
  - D-1: the rows come from a script reading md5-checked archived inputs, with an independent check.
  - D-6: KDP_c_midH rows exist for the SI only.
  - D-11: the HSE k-mesh notes say the salts' Delta_HSE is Gamma only.
  - D-12: projwfc settings as used by the route-B PDOS rows.
- **Values from outputs:** five quantity families take their value from the run output, not the input (list above).
  The `input_` prefix is kept so that all settings form one family for Methods and Table S2.
- **`all` rows:** source_file lists one file per system, not every file. The full file list with md5 is in the
  generated block below and in input_rows_map.json.
- **level_of_theory** names the stage, code version (as printed in the outputs) and pseudopotential family, as the task
  asked. It is not a physics level.
- **Per-atom energy threshold:** `all input_qe_relax_etot_conv_thr_per_atom` is the one row whose value is not written
  in a file: it is etot_conv_thr / nat (one division, rounded once), added because a Methods sentence on the
  relaxation thresholds would quote the per-atom value. The per-system values as written are the 8
  `input_qe_relax_etot_conv_thr` rows.

## Not made (and why)

These are not rows. Methods should not print them, or should describe them in words:

- **Minor convergence controls:**
  - QE SCF conv_thr (1e-10 Ry x nat in the PBE inputs, set by the same script as etot_conv_thr) and mixing;
  - ABINIT NSCF tolwfr, nstep, the DDK/EVK leg tolerances;
  - Q3 response tolerances;
  - ph.x alpha_mix;
  - optic `tolerance`.

  They do not set any printed quantity. nbdbuf is given in the nscf_nband note.
- **Words, not numbers:**
  - route-specific DDK/EVK inputs (DFPT-route DDK legs, D2-A2 wfk_ddk, A3 EVK) are described by the route text in
    level_of_theory;
  - optic component lists are covered by the SHG/linear result rows;
  - ph.x asr/trans flags.
- **Settings already covered by other rows:**
  - the scissor in eV is the Delta_HSE_NC rows (L150-L162);
  - the phonon k mesh and cutoffs are `input_qe_scf_kmesh` and the PBE cutoff rows, which include scf_ph.in;
  - the DFPT ecut is `input_abinit_dfpt_eps_ecut`.
- **Text in level_of_theory, checked:**
  - code versions;
  - pseudopotential families, documented with md5 in `vm/README.md` 2.3 and
    `validation/hse_nc_crosscheck/PSEUDOS.md`;
  - PySCF functional, basis and auxiliary basis, and the Ewald uniform-field correction (a per-run vector);
  - KDP_a_Fdd2 HSE06 `nosym = .true.` (a logical, stated in the KDP_a HSE rows and a Table S2 note).
- **No source in the runs:** the HSE06 screening parameter. QE does not print it and no input sets it (QE default for
  input_dft 'hse'). Methods should say "the QE default screening parameter" without a number, or the lead adds a
  documentation/literature row first.
- **Out of scope:**
  - convergence-test settings (route R ecut/k/broadening): those are result rows already (D-11);
  - superseded runs;
  - the KDP_c PySCF (none exists);
  - frames and Kurtz-Perry: method definitions, not inputs.

## Owner questions

1. **(Lead/owner, from VERIFY.md F1; no row changes.)** The KDP HSE06 runs behind Delta_HSE^NC (KDP_a_Fdd2 L162,
   KDP_b_ice L161, KDP_c_midH L150) used nqx 1x1x1, that is exchange with q = 0 only, on a 4x4x4 (KDP_a, KDP_c) or
   3x3x3 (KDP_b) k mesh. The existing rows describe these runs only by their k count ("36 k (4x4x4 ...)"). Should the
   Methods text and the error budget state the q = 0-only exchange sampling for KDP next to the D-11 Gamma-only caveat
   for the salts? (For the salts, with one k point, q = 0 equals the k mesh.) The rows now say it: rows
   `all input_qe_hse_nc_nqx` and the KDP `input_qe_hse_nc_kmesh` / `input_qe_hse_nc_nkpt` notes, and the Table S2 note.

## Fixes after VERIFY.md

VERIFY.md (READY-WITH-FIXES; 0 value mismatches) asked for five fixes and listed eight minor notes. No value changed.

| item | what was done |
|---|---|
| F1 nqx wording | Rewritten: nqx 1x1x1 = q = 0 only; the exchange at each k uses the orbitals at that k; equal to the k mesh for the one-k salts, coarser than the k mesh for KDP_a/KDP_c (4x4x4) and KDP_b (3x3x3). The nkpt notes no longer say "irreducible ... = EXX q points". New generator checks: every output prints "EXX: q-point mesh: 1 1 1"; the (k+q) list has the coordinates of the k list; the "grid of N q-points" N = the k count. The owner question above carries the lead/owner part |
| F2 KDP_a nosym | The KDP_a kmesh and nkpt rows say nosym .true. ("No symmetry found"); the 36 k are the 4x4x4 mesh reduced by time reversal only (8 self-conjugate points + 28 pairs, from the output weights; generator check). The nkpt notes now distinguish nosym (KDP_a), symmetry-irreducible with the printed number of symmetry operations (KDP_b, KDP_c) and Gamma only (salts). Table S2 note added (36 vs 13 for the same mesh). The same issue in the PBE SCF mesh rows: KDP_a_Fdd2 and KDP_c_midH `scf_ph.in` set nosym .true. (ph.x lane on msi), so their `input_qe_scf_kmesh` notes now say that the ph.x SCF uses the mesh without crystal symmetry; the generator checks that no relax / SCF / DOS / k_opt input sets nosym (their k counts are symmetry-irreducible) |
| F3 route label | "route A1" replaced by "DFPT route" in the five chains' ngkpt level_of_theory and notes and in the README "Runs of record" table; the route text shows the NSCF-IBZ step (the full-BZ NSCF starts from `nscf_ibzo_WFK`, checked; `nscf_ibz.abi` added to source_file, repo copy = archived run copy). SA_ClO4 is "D2-A2 route" (with "PLAN_A step A4" for its full-BZ NSCF, so A4 is not read as RESULT.md's A4 unfold route), SA_Cl/SA_SO4 "A3 route" |
| F4 SA_ClO4 version | The chain level_of_theory (all chain rows, including `all input_abinit_optics_ecut`) now says: NSCF and DDK steps ABINIT 10.0.3 as printed in the NSCF outputs and the DFPT DDK outputs; SA_Cl/SA_SO4 A3 10.0.3 as L349/L544 state; exception: the SA_ClO4 D2-A2 wfk_ddk step ran 10.8.3 (run_meta_a2.txt and a2.abo, both read and checked). The SA_ClO4 route text says "ABINIT 10.8.3". The level_of_theory no longer implies a GS version: the GS outputs of record are not in the archived chain folders of SA_NO3 and SA_ClO4, so the GS version is not claimed |
| F5 etot_conv_thr | Added 8 rows `input_qe_relax_etot_conv_thr` (value as written, nat in the note, the output's criteria echo checked) and one row `all input_qe_relax_etot_conv_thr_per_atom` = 1.0e-06 Ry (see Deviations). The forc_conv_thr note now names the energy rows and says that no pressure threshold applies (fixed cell) |
| note 1 ABINIT 10.0.3 vs the task's "10.8.3" | Agreed; the rows were already 10.0.3. OUTLINE section 2 is outside this folder: for the lead (list below) |
| note 2 nkpt footnote | Table S2 note in group (c): full BZ (kptopt 3) except SA_Cl, SA_SO4 (IBZ, kptopt 1, linear optics only); a second note names the route of each system |
| note 3 PySCF Ewald field | Added to the PySCF level_of_theory (option E2, DESIGN.md 6.3), with a generator check that `meta.args.uniform_field` = the cluster's `ewald_correction_field_au`; Table S2 note in group (g) |
| note 4 pseudopotential wording | One wording in all chain, DFPT and HSE rows: "PseudoDojo NC-SR v0.4 PBE standard (nc-sr-04_pbe_standard; the PseudoDojo site labels the table 'ONCVPSP v0.4.1')" |
| note 5 HSE screening parameter | No row possible (not printed, not set); listed under "Not made" with the wording Methods should use |
| note 6 exponent styles, Ry/bohr | Kept: values stay as written (the task's rule). For the lead: the TeX table formats them by hand (list below) |
| note 7 L169/L323 "vc-relaxed" | Pre-existing rows outside this track; for the lead (list below). This track's rows say "fixed-cell" |
| note 8 `all` source lists | Kept as declared; the full file lists are in the generated block and input_rows_map.json |

Also: Table S2 has notes under groups (a) to (e) and (g); each value a note prints is a row value, generated from the
rows. The independent checker now also checks Table S2 cell by cell.

## For the lead (outside this folder; nothing edited there)

- `paper/manuscript/OUTLINE_optionA.md` section 2: the code versions are ABINIT 10.0.3 for NSCF/DDK, DFPT eps_inf and
  Q3, and optic 10.8.3; the SA_ClO4 D2-A2 wfk_ddk step is 10.8.3 (VERIFY.md note 1, F4).
- Methods: "PseudoDojo NC-SR v0.4 PBE standard" for both the ABINIT psp8 and the QE HSE UPF files (one table); the
  HSE06 screening parameter as "QE default" unless a source row is added; the PySCF embedding includes the Ewald
  uniform-field correction (E2); the KDP HSE06 exchange is q = 0 only (owner question 1).
- TeX: the values `1.0d-18`, `1.0d-16`, `1.6d-05` ... `0.00018`, `1.0e-06`, `1.0e-12`, `1e-12`, `1.0E-10` and the
  unit `Ry/bohr` need hand formatting (make_values.py has no exponent format and no `Ry/bohr` in UNIT_TEX).
- Pre-existing rows L169 and L323 say "vc-relaxed geometry" in level_of_theory; the geometry of record is the
  fixed-cell relaxation.

<!-- ROWS:BEGIN (written by make_input_rows.py; do not edit by hand) -->

### Rows

166 rows (candidate_rows.csv order). Value = the setting as written in the input of record (or as printed in the run output where the input does not carry it, stated in the note).

| # | system | quantity | value | unit |
|---|---|---|---|---|
| 1 | all | `input_qe_pbe_ecutwfc` | 70 | Ry |
| 2 | all | `input_qe_pbe_ecutrho` | 560 | Ry |
| 3 | all | `input_qe_relax_forc_conv_thr` | 0.0001 | Ry/bohr |
| 4 | all | `input_qe_relax_etot_conv_thr_per_atom` | 1.0e-06 | Ry |
| 5 | KDP_a_Fdd2 | `input_qe_relax_etot_conv_thr` | 1.6d-05 | Ry |
| 6 | KDP_b_ice | `input_qe_relax_etot_conv_thr` | 3.2d-05 | Ry |
| 7 | SA_NO3 | `input_qe_relax_etot_conv_thr` | 4.8d-05 | Ry |
| 8 | SA_H2PO4 | `input_qe_relax_etot_conv_thr` | 5.4d-05 | Ry |
| 9 | SA_ClO4 | `input_qe_relax_etot_conv_thr` | 5d-05 | Ry |
| 10 | SA_Cl | `input_qe_relax_etot_conv_thr` | 0.000168 | Ry |
| 11 | SA_SO4 | `input_qe_relax_etot_conv_thr` | 0.00018 | Ry |
| 12 | KDP_c_midH | `input_qe_relax_etot_conv_thr` | 1.6d-05 | Ry |
| 13 | KDP_a_Fdd2 | `input_qe_scf_kmesh` | 4x4x4 | - |
| 14 | KDP_b_ice | `input_qe_scf_kmesh` | 3x3x3 | - |
| 15 | SA_NO3 | `input_qe_scf_kmesh` | 3x3x3 | - |
| 16 | SA_H2PO4 | `input_qe_scf_kmesh` | 5x2x2 | - |
| 17 | SA_ClO4 | `input_qe_scf_kmesh` | 5x2x3 | - |
| 18 | SA_Cl | `input_qe_scf_kmesh` | 3x3x1 | - |
| 19 | SA_SO4 | `input_qe_scf_kmesh` | 3x3x2 | - |
| 20 | KDP_c_midH | `input_qe_scf_kmesh` | 4x4x4 | - |
| 21 | KDP_a_Fdd2 | `input_qe_nscf_dos_kmesh` | 8x8x8 | - |
| 22 | KDP_b_ice | `input_qe_nscf_dos_kmesh` | 6x6x6 | - |
| 23 | SA_NO3 | `input_qe_nscf_dos_kmesh` | 6x6x5 | - |
| 24 | SA_H2PO4 | `input_qe_nscf_dos_kmesh` | 9x4x4 | - |
| 25 | SA_ClO4 | `input_qe_nscf_dos_kmesh` | 9x4x5 | - |
| 26 | SA_Cl | `input_qe_nscf_dos_kmesh` | 6x6x2 | - |
| 27 | SA_SO4 | `input_qe_nscf_dos_kmesh` | 5x5x3 | - |
| 28 | KDP_c_midH | `input_qe_nscf_dos_kmesh` | 8x8x8 | - |
| 29 | KDP_a_Fdd2 | `input_qe_nscf_kopt_kmesh` | 6x6x6 | - |
| 30 | KDP_b_ice | `input_qe_nscf_kopt_kmesh` | 5x5x5 | - |
| 31 | SA_NO3 | `input_qe_nscf_kopt_kmesh` | 5x5x4 | - |
| 32 | SA_H2PO4 | `input_qe_nscf_kopt_kmesh` | 7x3x3 | - |
| 33 | SA_ClO4 | `input_qe_nscf_kopt_kmesh` | 7x3x4 | - |
| 34 | SA_Cl | `input_qe_nscf_kopt_kmesh` | 5x4x1 | - |
| 35 | SA_SO4 | `input_qe_nscf_kopt_kmesh` | 4x4x2 | - |
| 36 | KDP_c_midH | `input_qe_nscf_kopt_kmesh` | 6x6x6 | - |
| 37 | KDP_a_Fdd2 | `input_qe_bands_nkpt` | 126 | - |
| 38 | KDP_b_ice | `input_qe_bands_nkpt` | 124 | - |
| 39 | SA_NO3 | `input_qe_bands_nkpt` | 128 | - |
| 40 | SA_H2PO4 | `input_qe_bands_nkpt` | 123 | - |
| 41 | SA_ClO4 | `input_qe_bands_nkpt` | 123 | - |
| 42 | SA_Cl | `input_qe_bands_nkpt` | 124 | - |
| 43 | SA_SO4 | `input_qe_bands_nkpt` | 124 | - |
| 44 | KDP_c_midH | `input_qe_bands_nkpt` | 124 | - |
| 45 | all | `input_qe_projwfc_degauss` | 0.005 | Ry |
| 46 | all | `input_qe_projwfc_DeltaE` | 0.02 | eV |
| 47 | all | `input_qe_hse_nc_ecutwfc` | 90 | Ry |
| 48 | all | `input_qe_hse_nc_ecutrho` | 360 | Ry |
| 49 | all | `input_qe_hse_nc_ecutfock` | 360 | Ry |
| 50 | all | `input_qe_hse_nc_nqx` | 1x1x1 | - |
| 51 | all | `input_qe_hse_nc_exx_fraction` | 0.25 | - |
| 52 | KDP_a_Fdd2 | `input_qe_hse_nc_kmesh` | 4x4x4 | - |
| 53 | KDP_b_ice | `input_qe_hse_nc_kmesh` | 3x3x3 | - |
| 54 | SA_NO3 | `input_qe_hse_nc_kmesh` | 1x1x1 | - |
| 55 | SA_H2PO4 | `input_qe_hse_nc_kmesh` | gamma | - |
| 56 | SA_ClO4 | `input_qe_hse_nc_kmesh` | 1x1x1 | - |
| 57 | SA_Cl | `input_qe_hse_nc_kmesh` | gamma | - |
| 58 | SA_SO4 | `input_qe_hse_nc_kmesh` | gamma | - |
| 59 | KDP_c_midH | `input_qe_hse_nc_kmesh` | 4x4x4 | - |
| 60 | KDP_a_Fdd2 | `input_qe_hse_nc_nkpt` | 36 | - |
| 61 | KDP_b_ice | `input_qe_hse_nc_nkpt` | 8 | - |
| 62 | SA_NO3 | `input_qe_hse_nc_nkpt` | 1 | - |
| 63 | SA_H2PO4 | `input_qe_hse_nc_nkpt` | 1 | - |
| 64 | SA_ClO4 | `input_qe_hse_nc_nkpt` | 1 | - |
| 65 | SA_Cl | `input_qe_hse_nc_nkpt` | 1 | - |
| 66 | SA_SO4 | `input_qe_hse_nc_nkpt` | 1 | - |
| 67 | KDP_c_midH | `input_qe_hse_nc_nkpt` | 13 | - |
| 68 | all | `input_abinit_optics_ecut` | 42 | Ha |
| 69 | all | `input_abinit_gs_tolvrs` | 1.0d-18 | - |
| 70 | KDP_a_Fdd2 | `input_abinit_ngkpt` | 6x6x6 | - |
| 71 | KDP_b_ice | `input_abinit_ngkpt` | 5x5x5 | - |
| 72 | SA_NO3 | `input_abinit_ngkpt` | 5x5x4 | - |
| 73 | SA_H2PO4 | `input_abinit_ngkpt` | 7x3x3 | - |
| 74 | SA_ClO4 | `input_abinit_ngkpt` | 7x3x4 | - |
| 75 | SA_Cl | `input_abinit_ngkpt` | 5x4x1 | - |
| 76 | SA_SO4 | `input_abinit_ngkpt` | 4x4x2 | - |
| 77 | KDP_c_midH | `input_abinit_ngkpt` | 6x6x6 | - |
| 78 | KDP_a_Fdd2 | `input_abinit_nscf_nkpt` | 216 | - |
| 79 | KDP_b_ice | `input_abinit_nscf_nkpt` | 125 | - |
| 80 | SA_NO3 | `input_abinit_nscf_nkpt` | 100 | - |
| 81 | SA_H2PO4 | `input_abinit_nscf_nkpt` | 63 | - |
| 82 | SA_ClO4 | `input_abinit_nscf_nkpt` | 84 | - |
| 83 | SA_Cl | `input_abinit_nscf_nkpt` | 9 | - |
| 84 | SA_SO4 | `input_abinit_nscf_nkpt` | 18 | - |
| 85 | KDP_c_midH | `input_abinit_nscf_nkpt` | 216 | - |
| 86 | KDP_a_Fdd2 | `input_abinit_nscf_nband` | 484 | - |
| 87 | KDP_b_ice | `input_abinit_nscf_nband` | 968 | - |
| 88 | SA_NO3 | `input_abinit_nscf_nband` | 1020 | - |
| 89 | SA_H2PO4 | `input_abinit_nscf_nband` | 1116 | - |
| 90 | SA_ClO4 | `input_abinit_nscf_nband` | 2228 | - |
| 91 | SA_Cl | `input_abinit_nscf_nband` | 1796 | - |
| 92 | SA_SO4 | `input_abinit_nscf_nband` | 2008 | - |
| 93 | KDP_c_midH | `input_abinit_nscf_nband` | 484 | - |
| 94 | all | `input_optic_broadening` | 0.002 | Ha |
| 95 | all | `input_optic_domega` | 0.0003 | Ha |
| 96 | all | `input_optic_maxomega` | 0.40 | Ha |
| 97 | all | `input_optic_frequency_points` | 1332 | - |
| 98 | KDP_a_Fdd2 | `input_optic_nband_sum` | 440 | - |
| 99 | KDP_b_ice | `input_optic_nband_sum` | 880 | - |
| 100 | SA_NO3 | `input_optic_nband_sum` | 924 | - |
| 101 | SA_H2PO4 | `input_optic_nband_sum` | 1012 | - |
| 102 | SA_ClO4 | `input_optic_nband_sum` | 2024 | - |
| 103 | SA_Cl | `input_optic_nband_sum` | 1632 | - |
| 104 | SA_SO4 | `input_optic_nband_sum` | 1824 | - |
| 105 | KDP_c_midH | `input_optic_nband_sum` | 440 | - |
| 106 | KDP_a_Fdd2 | `input_optic_scissor` | 0.0665493000 | Ha |
| 107 | KDP_b_ice | `input_optic_scissor` | 0.0642709000 | Ha |
| 108 | SA_NO3 | `input_optic_scissor` | 0.0597507000 | Ha |
| 109 | SA_H2PO4 | `input_optic_scissor` | 0.0449260000 | Ha |
| 110 | SA_ClO4 | `input_optic_scissor` | 0.0440294000 | Ha |
| 111 | SA_Cl | `input_optic_scissor` | 0.0512690000 | Ha |
| 112 | SA_SO4 | `input_optic_scissor` | 0.0512653000 | Ha |
| 113 | KDP_c_midH | `input_optic_scissor` | 0.0653440000 | Ha |
| 114 | all | `input_abinit_dfpt_eps_ecut` | 42 | Ha |
| 115 | all | `input_abinit_dfpt_eps_tolvrs` | 1.0e-12 | - |
| 116 | KDP_a_Fdd2 | `input_abinit_dfpt_eps_nkpt` | 112 | - |
| 117 | KDP_b_ice | `input_abinit_dfpt_eps_nkpt` | 63 | - |
| 118 | SA_NO3 | `input_abinit_dfpt_eps_nkpt` | 51 | - |
| 119 | SA_H2PO4 | `input_abinit_dfpt_eps_nkpt` | 32 | - |
| 120 | SA_ClO4 | `input_abinit_dfpt_eps_nkpt` | 43 | - |
| 121 | SA_Cl | `input_abinit_dfpt_eps_nkpt` | 11 | - |
| 122 | SA_SO4 | `input_abinit_dfpt_eps_nkpt` | 20 | - |
| 123 | KDP_c_midH | `input_abinit_dfpt_eps_nkpt` | 112 | - |
| 124 | KDP_a_Fdd2 | `input_abinit_dfpt_eps_nband` | 40 | - |
| 125 | KDP_b_ice | `input_abinit_dfpt_eps_nband` | 80 | - |
| 126 | SA_NO3 | `input_abinit_dfpt_eps_nband` | 84 | - |
| 127 | SA_H2PO4 | `input_abinit_dfpt_eps_nband` | 92 | - |
| 128 | SA_ClO4 | `input_abinit_dfpt_eps_nband` | 92 | - |
| 129 | SA_Cl | `input_abinit_dfpt_eps_nband` | 272 | - |
| 130 | SA_SO4 | `input_abinit_dfpt_eps_nband` | 304 | - |
| 131 | KDP_c_midH | `input_abinit_dfpt_eps_nband` | 40 | - |
| 132 | KDP_a_Fdd2 | `input_abinit_dfpt_eps_dfpt_sciss` | 0.0665493000 | Ha |
| 133 | KDP_b_ice | `input_abinit_dfpt_eps_dfpt_sciss` | 0.0642709000 | Ha |
| 134 | SA_NO3 | `input_abinit_dfpt_eps_dfpt_sciss` | 0.0597507000 | Ha |
| 135 | SA_H2PO4 | `input_abinit_dfpt_eps_dfpt_sciss` | 0.0449260000 | Ha |
| 136 | SA_ClO4 | `input_abinit_dfpt_eps_dfpt_sciss` | 0.0440294000 | Ha |
| 137 | SA_Cl | `input_abinit_dfpt_eps_dfpt_sciss` | 0.0512690000 | Ha |
| 138 | SA_SO4 | `input_abinit_dfpt_eps_dfpt_sciss` | 0.0512653000 | Ha |
| 139 | KDP_c_midH | `input_abinit_dfpt_eps_dfpt_sciss` | 0.0653440000 | Ha |
| 140 | all | `input_qe_ph_tr2_ph` | 1.0d-16 | - |
| 141 | KDP_a_Fdd2 | `input_abinit_q3_ngkpt` | 6x6x6 | - |
| 142 | SA_NO3 | `input_abinit_q3_ngkpt` | 5x5x4 | - |
| 143 | KDP_a_Fdd2 | `input_abinit_q3_nkpt_halfbz` | 112 | - |
| 144 | SA_NO3 | `input_abinit_q3_nkpt_halfbz` | 51 | - |
| 145 | KDP_a_Fdd2 | `input_abinit_q3_nband` | 40 | - |
| 146 | SA_NO3 | `input_abinit_q3_nband` | 84 | - |
| 147 | KDP_a_Fdd2 | `input_abinit_q3_ngfft` | 96x96x96 | - |
| 148 | SA_NO3 | `input_abinit_q3_ngfft` | 96x96x96 | - |
| 149 | KDP_a_Fdd2 | `input_abinit_q3_ecut` | 42 | Ha |
| 150 | SA_NO3 | `input_abinit_q3_ecut` | 42 | Ha |
| 151 | KDP_a_Fdd2 | `input_abinit_q3_ixc` | -1012 | - |
| 152 | SA_NO3 | `input_abinit_q3_ixc` | -1012 | - |
| 153 | KDP_a_Fdd2 | `input_abinit_q3_ipa_nscf_nband` | 484 | - |
| 154 | SA_NO3 | `input_abinit_q3_ipa_nscf_nband` | 1020 | - |
| 155 | KDP_a_Fdd2 | `input_optic_q3_ipa_nband_sum` | 440 | - |
| 156 | SA_NO3 | `input_optic_q3_ipa_nband_sum` | 924 | - |
| 157 | KDP_a_Fdd2 | `input_optic_q3_ipa_scissor` | 0.0000000000 | Ha |
| 158 | SA_NO3 | `input_optic_q3_ipa_scissor` | 1.0E-10 | Ha |
| 159 | all | `input_pyscf_alpha_grid_level` | 5 | - |
| 160 | all | `input_pyscf_alpha_conv_tol` | 1e-12 | Ha |
| 161 | all | `input_pyscf_alpha_cphf_tol` | 1e-10 | - |
| 162 | SA_NO3 | `input_pyscf_alpha_embedding_radius` | 20.0 | A |
| 163 | SA_H2PO4 | `input_pyscf_alpha_embedding_radius` | 25.0 | A |
| 164 | SA_ClO4 | `input_pyscf_alpha_embedding_radius` | 25.0 | A |
| 165 | SA_Cl | `input_pyscf_alpha_embedding_radius` | 25.0 | A |
| 166 | SA_SO4 | `input_pyscf_alpha_embedding_radius` | 25.0 | A |

### Runs of record (archive folders under /root/sulfa-nlo-archive/)

| system | (a) relax | (b) SCF/DOS/k_opt/projwfc | (b) bands | (c) ABINIT GS / NSCF (route) | (c) chain evidence | (d) optic run | (e) DFPT eps_inf | (e) ph.x Gamma inputs / collect |
|---|---|---|---|---|---|---|---|---|
| KDP_a_Fdd2 | `r1_final/runs/KDP_a_Fdd2` | `r1_final/runs/KDP_a_Fdd2` | `r1_final/runs/KDP_a_Fdd2` | `v1_final/runs/KDP_a_Fdd2/03_abinit_optics` (DFPT route) | `piserver/ar1083/ref/KDP_a_Fdd2/MD5SUMS.archive` | `piserver/ar1083/KDP_a_Fdd2/production_ar1083` (1 input) | `skdt2/s5/runs/KDP_a_Fdd2/05_abinit_dfpt_eps_nc` | `msi/runs/KDP_a_Fdd2/04_phonons_20261119` / `msi/runs/KDP_a_Fdd2/04_phonons_rescue_20261120/collect/ph_collect.in` |
| KDP_b_ice | `r1_final/runs/KDP_b_ice` | `v1_runs/KDP_b_ice` | `v1_runs/KDP_b_ice` | `r1_final/runs/KDP_b_ice/03_abinit_optics` (DFPT route) | `piserver/ar1083/ref/KDP_b_ice/MD5SUMS.archive` | `piserver/ar1083/KDP_b_ice/production_ar1083` (9 inputs) | `skdt2/s5/runs/KDP_b_ice/05_abinit_dfpt_eps_nc` | `r1_final/runs/KDP_b_ice/04_phonons` / `skdt2/s5/runs/KDP_b_ice/04_phonons_rescue_20261120/collect/ph_collect.in` |
| SA_NO3 | `r1_final/runs/SA_NO3` | `v1_final/runs/SA_NO3` | `v1_final/runs/SA_NO3` | `skdt2/s3/runs/SA_NO3/03_abinit_optics` (DFPT route) | `skdt/s1/predelete_20261124/runs/ar1083/evk/SA_NO3/MD5SUMS.archive` | `skdt/s1/ar1083/SA_NO3/production_ar1083` (1 input) | `skdt/s2/runs/SA_NO3/05_abinit_dfpt_eps_nc` | `msi/runs/SA_NO3/b5_ownhw_20261124/04_phonons` / `rit-hpc/runs/SA_NO3/b5_ownhw_20261124/04_phonons_b5/collect/ph_collect.in` |
| SA_H2PO4 | `r1_final/runs/SA_H2PO4` | `r1_final/runs/SA_H2PO4` | `r1_final/runs/SA_H2PO4` | `rit-final-20261114/r3-final-20261115/data/runs/SA_H2PO4/03_abinit_optics` (DFPT route) | `msi/ar1083/SA_H2PO4/production_ar1083/.archive_evk_md5` | `msi/ar1083/SA_H2PO4/production_ar1083` (1 input) | `skdt/s2/runs/SA_H2PO4/05_abinit_dfpt_eps_nc` | `r1_final/runs/SA_H2PO4/04_phonons` / `skdt3/s7/runs/SA_H2PO4/04_phonons_b5_final/collect/ph_collect.in` |
| SA_ClO4 | `r1_final/runs/SA_ClO4` | `v1_final/runs/SA_ClO4` | `v1_final/runs/SA_ClO4` | `skdt/s4/hold_20261120/runs/conv/nb22/SA_ClO4/03_abinit_optics / skdt/s4/runs/conv/nb22/SA_ClO4/03_abinit_optics_A4/03_abinit_optics` (D2-A2 route) | `skdt/s4/runs/conv/nb22/SA_ClO4/03_abinit_optics_D2/03_abinit_optics/run_meta_a2.txt` | `skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024` (8 inputs) | `skdt/s2/runs/SA_ClO4/05_abinit_dfpt_eps_nc` | `r1_c3rit_final/runs/SA_ClO4/04_phonons` / `rit-hpc/runs/SA_ClO4/b5_ownhw_20261124/04_phonons_b5/collect/ph_collect.in` |
| SA_Cl | `r1_final/runs/SA_Cl` | `v1_final/runs/SA_Cl` | `r3_final/runs/SA_Cl` | `skdt2/s3/runs/conv/nb6/SA_Cl/03_abinit_optics` (A3 route) | `msi/v4_reruns/SA_Cl/MANIFEST.md5` | `msi/v4_reruns/SA_Cl/run/optic_hse` (1 input) | `rit-hpc/runs/q2_SA_Cl/lanes/dfpt_efield_x_hse/SA_Cl/05_abinit_dfpt_eps` | - |
| SA_SO4 | `r1_final/runs/SA_SO4` | `r1_final/runs/SA_SO4` | `r1_final/runs/SA_SO4` | `skdt3/s6/runs/conv/nb6/SA_SO4/03_abinit_optics_final` (A3 route) | `msi/v4_reruns/SA_SO4/MANIFEST.md5` | `msi/v4_reruns/SA_SO4/run/optic_hse` (1 input) | `rit-hpc/runs/q2_SA_SO4/lanes/dfpt_efield_x_hse/SA_SO4/05_abinit_dfpt_eps` | - |
| KDP_c_midH | `v1_runs/KDP_c_midH` | `v1_runs/KDP_c_midH` | `v1_runs/KDP_c_midH` | `v1_final/runs/KDP_c_midH/03_abinit_optics` (DFPT route) | `piserver/ar1083/ref/KDP_c_midH/MD5SUMS.archive` | `piserver/ar1083/KDP_c_midH/production_ar1083` (1 input) | `skdt2/s5/runs/KDP_c_midH/05_abinit_dfpt_eps_nc` | `msi/runs/KDP_c_midH/04_phonons_20261120` / `msi/runs/KDP_c_midH/04_phonons_rescue_20261120/collect/ph_collect.in` |

HSE06 NC runs: `validation/hse_nc_crosscheck/<ID>/` in the repo (inputs and the outputs that results/stage2/<ID>/scissor_nc.json cites with md5). Q3: SA_NO3 `skdt3/s6/q3_SA_NO3/runs/dfpt/main/dfpt/q3_k554.abo` (IPA: `skdt3/s6/q3_SA_NO3/runs/ipa/SA_NO3/03_abinit_optics`); KDP_a_Fdd2 `lf_step1_KDPa_20261124/runs/main/dfpt/step1_k6.abo` (IPA: `piserver/runs/validation/lf_chi2_pilot/step1/ipa/run`). PySCF: `msi/runs/pyscf_prod_20261126/runs/<ID>/<run>/results.json`, run SA_NO3 P1, SA_H2PO4 P6, SA_ClO4 P6, SA_Cl P6, SA_SO4 P6.

### Files read (each checked against its pinned md5)

404 files: 210 repo files (path relative to the repo root) and 194 archive files (under /root/sulfa-nlo-archive/). Full md5.

| file | md5 |
|---|---|
| `results/stage1/KDP_a_Fdd2/relax_fixedcell.out` | a1355eefa587be52e2cca4e0c3722f5c |
| `results/stage1/KDP_b_ice/relax_fixedcell.out` | 5d299f952fbc83108a816f635a6d2ecf |
| `results/stage1/KDP_c_midH/relax_fixedcell.out` | d6f86e1f67689cd3f0bba1b8e941e4bf |
| `results/stage1/SA_Cl/relax_fixedcell.out` | ba8fe6ad0b46280a4be52fb716b7e845 |
| `results/stage1/SA_ClO4/relax_fixedcell.out` | d88d65da6f8533f81f751f27c0f37274 |
| `results/stage1/SA_H2PO4/relax_fixedcell.out` | 1e45efc90714212d590ca2f01a9a420b |
| `results/stage1/SA_NO3/relax_fixedcell.out` | 2ce0cff276a153c9cc63716217b55c57 |
| `results/stage1/SA_SO4/relax_fixedcell.out` | 9533fb95ba8398690195044e3db3a035 |
| `results/stage2/KDP_a_Fdd2/bands.out` | d169755f683f4b12c72c78e3a23044f6 |
| `results/stage2/KDP_a_Fdd2/nscf_dos.out` | 1ce2fdf5e982f5e4766b5428374491ac |
| `results/stage2/KDP_a_Fdd2/nscf_kopt.out` | f359b955e56e545d1b27cc68597b01e4 |
| `results/stage2/KDP_a_Fdd2/scf.out` | e8ae4a0db610fa87417c5dd017f841f4 |
| `results/stage2/KDP_a_Fdd2/scissor_nc.json` | fd09be471d14c40694825f5cc6cbb575 |
| `results/stage2/KDP_b_ice/bands.out` | 7ebeb37d66d30d60ad9bec762a0cc735 |
| `results/stage2/KDP_b_ice/nscf_dos.out` | 4f26c58c8c0d019a7c91b286f3a077be |
| `results/stage2/KDP_b_ice/nscf_kopt.out` | 7b47598fa5f567876c3817d6fcae4212 |
| `results/stage2/KDP_b_ice/scf.out` | 588e6c84627b461cee5c8f5d4bf2cd4a |
| `results/stage2/KDP_b_ice/scissor_nc.json` | 0fc2dfa514e319fda4f547cd10e5a660 |
| `results/stage2/KDP_c_midH/bands.out` | 1dd2b4c60d3cea2d432b9de7a3c19605 |
| `results/stage2/KDP_c_midH/nscf_dos.out` | 2f32089d8d947711a490f0a221eb6902 |
| `results/stage2/KDP_c_midH/nscf_kopt.out` | a1815de2de69fb22a5860c848d96a79b |
| `results/stage2/KDP_c_midH/scf.out` | df1c303b09b840f7273c84ffc5e9c3a0 |
| `results/stage2/KDP_c_midH/scissor_nc.json` | e8d126893743a54c08623c52a86f1684 |
| `results/stage2/SA_Cl/bands.out` | b89ee342c2cfd9881940608e323f7665 |
| `results/stage2/SA_Cl/nscf_dos.out` | 7218b7e1045434b81a0be987bd54616a |
| `results/stage2/SA_Cl/nscf_kopt.out` | e7eafa769355f6daffd4ad9ba4c570ec |
| `results/stage2/SA_Cl/scf.out` | 82572708c4182c69075d52f5140bc77e |
| `results/stage2/SA_Cl/scissor_nc.json` | 904da1899081cf62ec8bbc34b6fb1a71 |
| `results/stage2/SA_ClO4/bands.out` | bde114a86082952e89f5d7c7913ab551 |
| `results/stage2/SA_ClO4/nscf_dos.out` | 037f1e987a6f8885aae118ffd3d86c2d |
| `results/stage2/SA_ClO4/nscf_kopt.out` | 2116369521e2de7a7b737fee0b5162c8 |
| `results/stage2/SA_ClO4/scf.out` | f48050b3285eb411f805e8d44d9bef3c |
| `results/stage2/SA_ClO4/scissor_nc.json` | 27801a01c0757b71f125b9cb8bd5cafd |
| `results/stage2/SA_H2PO4/bands.out` | efcfe203d37658e67c3029a226cd92ed |
| `results/stage2/SA_H2PO4/nscf_dos.out` | 26004204b6b33cd4f6a815cc22fdf0db |
| `results/stage2/SA_H2PO4/nscf_kopt.out` | a74f6c90a7a0428a7d82f68862c348c0 |
| `results/stage2/SA_H2PO4/scf.out` | 1d36ca52779d99ce9cbac473dac7c84f |
| `results/stage2/SA_H2PO4/scissor_nc.json` | ae4f010a8c3393f0edb85c002a13fd66 |
| `results/stage2/SA_NO3/bands.out` | ea9e1321cf895d07c252bf77f8c89530 |
| `results/stage2/SA_NO3/nscf_dos.out` | e6d441d6e702d2b1fadc95afac08b697 |
| `results/stage2/SA_NO3/nscf_kopt.out` | 7380a3ad17ab686bb30a53839288152f |
| `results/stage2/SA_NO3/scf.out` | 5246be3fcc7bc640cebb296b74f55912 |
| `results/stage2/SA_NO3/scissor_nc.json` | 50481a5951658ffa7f858c3721b72183 |
| `results/stage2/SA_SO4/bands.out` | c4e97b10f7ee6bc9bf5c9e547d82cd65 |
| `results/stage2/SA_SO4/nscf_dos.out` | 5ebe437d6c7c1aa07cf44c5d3c3f5aee |
| `results/stage2/SA_SO4/nscf_kopt.out` | ddf814688ba2454ba25cbeafc2570dbb |
| `results/stage2/SA_SO4/scf.out` | b01cbcc0b72723ec3a0f16f71e8b63c2 |
| `results/stage2/SA_SO4/scissor_nc.json` | d768d38b395616427d1b14c0365dffc0 |
| `results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse.in` | e8c226df6c48101da4424c1c05b8483f |
| `results/stage3/KDP_b_ice/production_ar1083/optic_hse_lin11.in` | 601dce9bb29733c8eb39f2e020378693 |
| `results/stage3/KDP_b_ice/production_ar1083/optic_hse_lin12.in` | cd8005450fc25a3b5916e44ab4381a50 |
| `results/stage3/KDP_b_ice/production_ar1083/optic_hse_lin13.in` | 0b704d4bb6751a265c02a1f0509461fe |
| `results/stage3/KDP_b_ice/production_ar1083/optic_hse_lin22.in` | ab461007bc281827bf229049302124cf |
| `results/stage3/KDP_b_ice/production_ar1083/optic_hse_lin23.in` | c8c8d4a53145643af778cbadeafd6eaa |
| `results/stage3/KDP_b_ice/production_ar1083/optic_hse_lin33.in` | 79978acb23312dad2f85f03c170351a7 |
| `results/stage3/KDP_b_ice/production_ar1083/optic_hse_shg123.in` | 7eca323f943c7ec94a0c354bea99d8bd |
| `results/stage3/KDP_b_ice/production_ar1083/optic_hse_shg213.in` | fbbcc4dd50e7313eca3c470f386fee1a |
| `results/stage3/KDP_b_ice/production_ar1083/optic_hse_shg312.in` | 172915db3e1a049f6d4a0674c2527936 |
| `results/stage3/KDP_c_midH/production_ar1083/optic_hse.in` | 32975cf599ed409167b8bb7b05820aab |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_shg112_lin22.in` | 7ba67b85a864e830a18f1af7612e2abd |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_shg123_lin11.in` | 551d466eeb5812f82fbe3f9c2f8295b2 |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_shg211_lin33.in` | a5d22e8e075a98162346447e1ae9f541 |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_shg213_lin12.in` | d4b80294651fbad08cd5d8a6249bda00 |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_shg222_lin23.in` | e3d3a120b67be1582295e3f78c1032bd |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_shg233_lin13.in` | 5e7b58ae88e6c9d9cb2cf4897cf35ffb |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_shg312.in` | 8534b0708d99396344a6ec296a39009e |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_shg323.in` | 9b3cbb91d408d059c974aec6a705c3ce |
| `results/stage3/SA_H2PO4/production_ar1083/optic_hse.in` | cb6ed3f57024b058b729b0879dc5d93a |
| `results/stage3/SA_NO3/production_ar1083/optic_hse.in` | f8e13d8f82a2e7763af8d82fb0398a1d |
| `scripts/make_inputs.py` | 777e0ba9bc2f10621ecf82207c49e9f7 |
| `stage_a/nb22/SA_ClO4/03_abinit_optics/gs.abi` | d996f2803883e610ce693fa801a19532 |
| `stage_a/nb22/SA_ClO4/03_abinit_optics/nscf_fullbz.abi` | c9475a390274fec1606a7957c2e9708f |
| `stage_a/nb22/SA_ClO4/03_abinit_optics/nscf_ibz.abi` | ce321b99d619c271e84a719517cd7741 |
| `stage_v4/nb6/SA_Cl/03_abinit_optics/gs.abi` | 1a455a19b71f979f3fcf6d6ec4995910 |
| `stage_v4/nb6/SA_Cl/03_abinit_optics/nscf_ibz.abi` | ec13b3ffe23edbd17f6b7499b78c7dca |
| `stage_v4/nb6/SA_SO4/03_abinit_optics/gs.abi` | 5c918425c3f9ae8f7c390279830b5464 |
| `stage_v4/nb6/SA_SO4/03_abinit_optics/nscf_ibz.abi` | a18b555b8f17321ecc57f070f9370493 |
| `systems/KDP_a_Fdd2/01_qe_relax/relax_fixedcell.in` | 6ef8aa645f6fe2d602b47b8ab0ddf739 |
| `systems/KDP_a_Fdd2/02_qe_electronic/bands.in` | 263720a386c1e101ea814d2105e0ddcd |
| `systems/KDP_a_Fdd2/02_qe_electronic/nscf_dos.in` | 2fc6bbad56d95918e05e2627e0f7a9e5 |
| `systems/KDP_a_Fdd2/02_qe_electronic/nscf_kopt.in` | be2b4701226b75378172ba7bb93c30aa |
| `systems/KDP_a_Fdd2/02_qe_electronic/projwfc.in` | 0f6614441f802a6323feea3254c5a764 |
| `systems/KDP_a_Fdd2/02_qe_electronic/scf.in` | dbcf4e68015b829ffab34f0a9be15afb |
| `systems/KDP_a_Fdd2/03_abinit_optics/gs.abi` | e651195c2c98b1999441763bc6ada0df |
| `systems/KDP_a_Fdd2/03_abinit_optics/nscf_fullbz.abi` | 661d68b96f1b4a6ae27b50a7321e0f9a |
| `systems/KDP_a_Fdd2/03_abinit_optics/nscf_ibz.abi` | 06fe42c650dffd808e0575195fa778f4 |
| `systems/KDP_a_Fdd2/04_phonons/ph_gamma.in` | ab1323d595f0105c8ca8761f285cffe3 |
| `systems/KDP_a_Fdd2/04_phonons/scf_ph.in` | ba9a0c46fd91834aa3717ae478648192 |
| `systems/KDP_a_Fdd2/05_abinit_dfpt_eps/efield_x_hse.abi` | d8858ddbbc64f1e2d85e76ebd2107d86 |
| `systems/KDP_a_Fdd2/05_abinit_dfpt_eps/efield_y_hse.abi` | 9e0fbfdcd2d275663592243d32f98dac |
| `systems/KDP_a_Fdd2/05_abinit_dfpt_eps/efield_z_hse.abi` | d79ea9b4ef0852c73d9b0dce80429d87 |
| `systems/KDP_a_Fdd2/05_abinit_dfpt_eps/nscf_half.abi` | 6f9986d4a7c3cdd61ef9244ff21e5591 |
| `systems/KDP_b_ice/01_qe_relax/relax_fixedcell.in` | dccf47b16eba766b9a7436837509128a |
| `systems/KDP_b_ice/02_qe_electronic/bands.in` | 944db0fa03ff11421253a1bf0724407f |
| `systems/KDP_b_ice/02_qe_electronic/nscf_dos.in` | 86580a8f0fdc7ce990718617866aacc3 |
| `systems/KDP_b_ice/02_qe_electronic/nscf_kopt.in` | c8717da6e7048d01d2709d2253c14270 |
| `systems/KDP_b_ice/02_qe_electronic/projwfc.in` | b02974602aacafa7b652289b54309909 |
| `systems/KDP_b_ice/02_qe_electronic/scf.in` | 81119579b71c57e0fdcd3d527dd6b3de |
| `systems/KDP_b_ice/03_abinit_optics/gs.abi` | b0fbf73f69f9b974e8f721e80a790fb8 |
| `systems/KDP_b_ice/03_abinit_optics/nscf_fullbz.abi` | 99782fa061d1e27c63ae3775f5afafd6 |
| `systems/KDP_b_ice/03_abinit_optics/nscf_ibz.abi` | c82be2bb562f8b2b57942a00e99177f0 |
| `systems/KDP_b_ice/04_phonons/ph_gamma.in` | c126f4faa64da68b7963c706cd752d52 |
| `systems/KDP_b_ice/04_phonons/scf_ph.in` | a48c0fe667c204193b13a5328642a974 |
| `systems/KDP_b_ice/05_abinit_dfpt_eps/efield_x_hse.abi` | 7b561ad7aa6535bd588bd8411937bf64 |
| `systems/KDP_b_ice/05_abinit_dfpt_eps/efield_y_hse.abi` | 968166d161f1f29c3fe708e80c0ee91f |
| `systems/KDP_b_ice/05_abinit_dfpt_eps/efield_z_hse.abi` | a5f0fd449d9d9c14d46a667526f8a44b |
| `systems/KDP_b_ice/05_abinit_dfpt_eps/nscf_half.abi` | a4bd55387a194632f0b7b4a8329cd609 |
| `systems/KDP_c_midH/01_qe_relax/relax_fixedcell.in` | c223915b57966d4c23f4dbdf97deddcd |
| `systems/KDP_c_midH/02_qe_electronic/bands.in` | e0c0580b309fee4c02d54a24cb784caf |
| `systems/KDP_c_midH/02_qe_electronic/nscf_dos.in` | ecca5643d47c1941f19e3958db0cd463 |
| `systems/KDP_c_midH/02_qe_electronic/nscf_kopt.in` | 2f5ac902887bb2709703463e51565715 |
| `systems/KDP_c_midH/02_qe_electronic/projwfc.in` | 049eb5450e7215901916eae742dace1a |
| `systems/KDP_c_midH/02_qe_electronic/scf.in` | 5982a6a262740c1a2d75a72500d9bc45 |
| `systems/KDP_c_midH/03_abinit_optics/gs.abi` | d3c65a728f5b4aab192fb546770f74f7 |
| `systems/KDP_c_midH/03_abinit_optics/nscf_fullbz.abi` | 3babbe1799a26f0f442b636a7af6488c |
| `systems/KDP_c_midH/03_abinit_optics/nscf_ibz.abi` | 1d6fa6d11251daf74a6c691775f55dcc |
| `systems/KDP_c_midH/04_phonons/ph_gamma.in` | 2f22417e69079765927012a98d254255 |
| `systems/KDP_c_midH/04_phonons/scf_ph.in` | b697fc2d593344d2eb81bf4a7ddc5bc4 |
| `systems/KDP_c_midH/05_abinit_dfpt_eps/efield_x_hse.abi` | 804ad40edc32849bb2317c383f2eb481 |
| `systems/KDP_c_midH/05_abinit_dfpt_eps/efield_y_hse.abi` | 9cd53c398d247040bc3c1f601e7c48f5 |
| `systems/KDP_c_midH/05_abinit_dfpt_eps/efield_z_hse.abi` | 74587fe6af9f3d7c75ce36d174399359 |
| `systems/KDP_c_midH/05_abinit_dfpt_eps/nscf_half.abi` | c13cf2f3b3c587bc2bd85cd5b9b936b5 |
| `systems/SA_Cl/01_qe_relax/relax_fixedcell.in` | 89bf845acc8ebb9046047c91b57e51a2 |
| `systems/SA_Cl/02_qe_electronic/bands.in` | ae2e63a931d65586253ce506cbe31804 |
| `systems/SA_Cl/02_qe_electronic/nscf_dos.in` | 591e2ab88ad7fa0be810540f746cee50 |
| `systems/SA_Cl/02_qe_electronic/nscf_kopt.in` | c343e7cec7b3d5fbae2fcebd12e68651 |
| `systems/SA_Cl/02_qe_electronic/projwfc.in` | 0a78da450c43ef5a2d2ffcd8be5e905f |
| `systems/SA_Cl/02_qe_electronic/scf.in` | bb66984d7415c258e3d0854554dcf6f8 |
| `systems/SA_Cl/05_abinit_dfpt_eps/efield_x_hse.abi` | 2d9b803131b0efc5dff34fba859df6fe |
| `systems/SA_Cl/05_abinit_dfpt_eps/efield_y_hse.abi` | 54aee5af58af9642ef8429e9f001cf00 |
| `systems/SA_Cl/05_abinit_dfpt_eps/efield_z_hse.abi` | 8a98464b96e47d5edf8e214250631742 |
| `systems/SA_Cl/05_abinit_dfpt_eps/nscf_half.abi` | d62f9e7f5d5bf189fa1c2a453752820c |
| `systems/SA_ClO4/01_qe_relax/relax_fixedcell.in` | 4e85ee808d96c38137a6388811b6e9ca |
| `systems/SA_ClO4/02_qe_electronic/bands.in` | 2e2d0aeb46b85c34345ce89055d7836b |
| `systems/SA_ClO4/02_qe_electronic/nscf_dos.in` | 422e45bb3ed60e32dc19208f11ef3619 |
| `systems/SA_ClO4/02_qe_electronic/nscf_kopt.in` | c0fa7c3ce7ffdf74d27b29bdea155429 |
| `systems/SA_ClO4/02_qe_electronic/projwfc.in` | 0c6cd706fbb18a51cae185bcdb16a823 |
| `systems/SA_ClO4/02_qe_electronic/scf.in` | 3cba1bf60f8cc48694f34aa8919c466f |
| `systems/SA_ClO4/04_phonons/ph_gamma.in` | 17706955cc2de9defc25ce406ca167d6 |
| `systems/SA_ClO4/04_phonons/scf_ph.in` | abef2d7d0124732047594ef08ceef600 |
| `systems/SA_ClO4/05_abinit_dfpt_eps/efield_x_hse.abi` | c3841fb195747928b635d5b345e72789 |
| `systems/SA_ClO4/05_abinit_dfpt_eps/efield_y_hse.abi` | 4f82a679844344eed8527093f99e7c97 |
| `systems/SA_ClO4/05_abinit_dfpt_eps/efield_z_hse.abi` | 9303da25c3dd7188e09819312d47b87c |
| `systems/SA_ClO4/05_abinit_dfpt_eps/nscf_half.abi` | 2ca5c8b7e5280d42af6f0b5e7abdbc07 |
| `systems/SA_H2PO4/01_qe_relax/relax_fixedcell.in` | 094d37b58ced179b4ff681e5c5dc5fea |
| `systems/SA_H2PO4/02_qe_electronic/bands.in` | cf83fde2fbff3f6a23c3b5417430326c |
| `systems/SA_H2PO4/02_qe_electronic/nscf_dos.in` | 85d15d6d2152c33544e5b75387cc38ef |
| `systems/SA_H2PO4/02_qe_electronic/nscf_kopt.in` | 396116a0e009ea51b536ec5412a10114 |
| `systems/SA_H2PO4/02_qe_electronic/projwfc.in` | 42b37b7ef795bcc0fae8e995348fe6a9 |
| `systems/SA_H2PO4/02_qe_electronic/scf.in` | f035de1d2af4aa598d1e13961eb9f315 |
| `systems/SA_H2PO4/03_abinit_optics/gs.abi` | 77f05e7e7e49cad2b3d62a1fbbfb6120 |
| `systems/SA_H2PO4/03_abinit_optics/nscf_fullbz.abi` | eaf7fe806de962ee18b0225a6ab6cbf6 |
| `systems/SA_H2PO4/03_abinit_optics/nscf_ibz.abi` | 373b6b94fe618b88de8586f8b36ce483 |
| `systems/SA_H2PO4/04_phonons/ph_gamma.in` | 19a8f677f8e002247f13d086b2953f09 |
| `systems/SA_H2PO4/04_phonons/scf_ph.in` | ca7b33f8ea5044aae56591e96f62bbc3 |
| `systems/SA_H2PO4/05_abinit_dfpt_eps/efield_x_hse.abi` | e5a8e479cc50ae7ef589a32297e90838 |
| `systems/SA_H2PO4/05_abinit_dfpt_eps/efield_y_hse.abi` | c64c357f111be9ed3bbf34ef853e745a |
| `systems/SA_H2PO4/05_abinit_dfpt_eps/efield_z_hse.abi` | c2c1b8646e767c8c3ba05d8e4f329cd6 |
| `systems/SA_H2PO4/05_abinit_dfpt_eps/nscf_half.abi` | 416b749649b6d1a84cb6b3fbd1837ffa |
| `systems/SA_NO3/01_qe_relax/relax_fixedcell.in` | fa95c1c90f8f20300242e138f126076d |
| `systems/SA_NO3/02_qe_electronic/bands.in` | b1b6dd09bbbe0f680838ca3d43e8ae68 |
| `systems/SA_NO3/02_qe_electronic/nscf_dos.in` | f508c59c3f932a70a2d6208a2bc09bcc |
| `systems/SA_NO3/02_qe_electronic/nscf_kopt.in` | 71044117ef9314aebe28239e85efbc6e |
| `systems/SA_NO3/02_qe_electronic/projwfc.in` | 9e57105dd9b3ddf2dd911fa1635ce0be |
| `systems/SA_NO3/02_qe_electronic/scf.in` | bbca46b33e92f1e53a633585dbb6a984 |
| `systems/SA_NO3/03_abinit_optics/gs.abi` | 99af1775167546bbe72a35507aedbc78 |
| `systems/SA_NO3/03_abinit_optics/nscf_fullbz.abi` | bddcb3ef83e496e31a286748f0d1a41b |
| `systems/SA_NO3/03_abinit_optics/nscf_ibz.abi` | 6d63d6764e9715a170704686a5ff099d |
| `systems/SA_NO3/04_phonons/ph_gamma.in` | aedbe3406d5e7fb4e9f8bb56b1e0c710 |
| `systems/SA_NO3/04_phonons/scf_ph.in` | 1ca12bbe79d829fca5c75ed32231b527 |
| `systems/SA_NO3/05_abinit_dfpt_eps/efield_x_hse.abi` | 1e1f0cb4a9823d98afc787397a436491 |
| `systems/SA_NO3/05_abinit_dfpt_eps/efield_y_hse.abi` | 4e3043687b35176146dce91f4550b670 |
| `systems/SA_NO3/05_abinit_dfpt_eps/efield_z_hse.abi` | 2368c8c9d768ff6a973de3c098154a9f |
| `systems/SA_NO3/05_abinit_dfpt_eps/nscf_half.abi` | 6f5c9a4439247af42a4f17d734cc8ccb |
| `systems/SA_SO4/01_qe_relax/relax_fixedcell.in` | 35a86c02d48123e9852a925e3d41d528 |
| `systems/SA_SO4/02_qe_electronic/bands.in` | d770a06c4852d8c3a9f9dbe9b751f832 |
| `systems/SA_SO4/02_qe_electronic/nscf_dos.in` | 5756c512fd090ed50cd7c7c30ca644af |
| `systems/SA_SO4/02_qe_electronic/nscf_kopt.in` | ddb48552c0c3a36be1df01965c50602a |
| `systems/SA_SO4/02_qe_electronic/projwfc.in` | 80a771c43d3860fbdafe7f2e34dac89b |
| `systems/SA_SO4/02_qe_electronic/scf.in` | 6ce1a0bf57d3e09e303d900919a25ba2 |
| `systems/SA_SO4/05_abinit_dfpt_eps/efield_x_hse.abi` | 73cccb82b933a818b4a82f67aa7495f3 |
| `systems/SA_SO4/05_abinit_dfpt_eps/efield_y_hse.abi` | 65c38921a0475883caaad2db3d2dcb0d |
| `systems/SA_SO4/05_abinit_dfpt_eps/efield_z_hse.abi` | b1772dc7f88c4fe12c496fc30fc4bc41 |
| `systems/SA_SO4/05_abinit_dfpt_eps/nscf_half.abi` | 39f9acfe64837e6133a01c7fc9377209 |
| `validation/hse_nc_crosscheck/KDP_a_Fdd2/hse_nc_e90.in` | 82369876a09d2b33393b851331b57fa4 |
| `validation/hse_nc_crosscheck/KDP_a_Fdd2/hse_nc_e90.out` | 4a3339dfd70b955c4503122201625f5b |
| `validation/hse_nc_crosscheck/KDP_b_ice/hse_nc_e90.in` | b091f0d0fe3d0f54213e9ed7e0814890 |
| `validation/hse_nc_crosscheck/KDP_b_ice/hse_nc_e90.out` | 7b779d641b5baee79dd246481f2c1811 |
| `validation/hse_nc_crosscheck/KDP_c_midH/hse_nc_e90.in` | 708cd34825098398ccb394c300f6497f |
| `validation/hse_nc_crosscheck/KDP_c_midH/hse_nc_e90.out` | 03a0bada0dd5fc0c7ea8cccde7bbfa88 |
| `validation/hse_nc_crosscheck/SA_Cl/hse_nc_e90.in` | 05c6193e15f9df970f3f56bd7ad9b71e |
| `validation/hse_nc_crosscheck/SA_Cl/hse_nc_e90.restart.in` | da74aa2f75e1ba32c74194d93f2d6010 |
| `validation/hse_nc_crosscheck/SA_Cl/hse_nc_e90.seg0-3.out` | 48cf85b47eb291f9217c127b367d5cc3 |
| `validation/hse_nc_crosscheck/SA_ClO4/hse_nc_e90.in` | 9254648403a6612bc6de95b453bf8f54 |
| `validation/hse_nc_crosscheck/SA_ClO4/hse_nc_e90.out` | 428380a077bc8ec3caa5b164cfaafb3d |
| `validation/hse_nc_crosscheck/SA_H2PO4/hse_nc_e90.in` | df4d0d791876f8ea2475c5b9a47c736c |
| `validation/hse_nc_crosscheck/SA_H2PO4/hse_nc_e90.out` | 456e7e0559a75324a52bc89afbd608eb |
| `validation/hse_nc_crosscheck/SA_NO3/hse_nc_e90.in` | c448f5a735c613057b788ba7c2f274b3 |
| `validation/hse_nc_crosscheck/SA_NO3/hse_nc_e90.out` | 64dd95d58ec8d7609665e526946243d6 |
| `validation/hse_nc_crosscheck/SA_SO4/hse_nc_e90.in` | 81db6c17c0a0d9081c6002b8d9d0fcbd |
| `validation/hse_nc_crosscheck/SA_SO4/hse_nc_e90.restart.in` | 7e2d984ea2d9d7564369c13d067221f3 |
| `validation/hse_nc_crosscheck/SA_SO4/hse_nc_e90.seg0-5.out` | 8c2b942277707d92fd0bff6ee1ac1374 |
| `validation/lf_chi2_pilot/inputs_q3_SA_NO3/ipa/SA_NO3/03_abinit_optics/nscf_ibz.abi` | 652e9568c042806870d0ead386adb507 |
| `validation/lf_chi2_pilot/inputs_q3_SA_NO3/ipa/SA_NO3/03_abinit_optics/optic_ipa_nbs924_g1e-10.in` | 88ed8cf3d6fca9e697871b09ee725258 |
| `validation/lf_chi2_pilot/inputs_q3_SA_NO3/q3_k554.abi` | 4cd3b0299941d25ab80fc1f7f2c8f8f4 |
| `validation/lf_chi2_pilot/inputs_step1/ipa_nscf_ibz.abi` | 486e8defa415f4f018c3434a4a01b377 |
| `validation/lf_chi2_pilot/inputs_step1/optic_ipa_nbs440.in` | a0fd541c6a9845d0f094cd6ec1e2aac9 |
| `validation/lf_chi2_pilot/inputs_step1/step1_k6.abi` | 2ee174268b0e23cb5e58f8aac6f349d7 |
| `validation/v4/SA_Cl/msi_reruns_20261126/inputs/optic_hse.in` | ae5a9d079ce5510647c09daad064efd8 |
| `validation/v4/SA_SO4/msi_reruns_20261129/inputs/optic_hse.in` | e1f4c1dad2d48c89bace86e32336945b |
| `/root/sulfa-nlo-archive/lf_step1_KDPa_20261124/runs/main/dfpt/step1_k6.abi` | 2ee174268b0e23cb5e58f8aac6f349d7 |
| `/root/sulfa-nlo-archive/lf_step1_KDPa_20261124/runs/main/dfpt/step1_k6.abo` | 6296052766148ae0f69c1492af50a2fc |
| `/root/sulfa-nlo-archive/msi/ar1083/SA_H2PO4/production_ar1083/.archive_evk_md5` | 6f0a110c9423b7fc00ead56be1d77aba |
| `/root/sulfa-nlo-archive/msi/ar1083/SA_H2PO4/production_ar1083/optic_hse.in` | cb6ed3f57024b058b729b0879dc5d93a |
| `/root/sulfa-nlo-archive/msi/ar1083/SA_H2PO4/production_ar1083/optic_hse_0001_0001-linopt.out` | e88a76bd03d4a033bebb4e61a949be3c |
| `/root/sulfa-nlo-archive/msi/runs/KDP_a_Fdd2/04_phonons_20261119/ph_gamma.in` | ab1323d595f0105c8ca8761f285cffe3 |
| `/root/sulfa-nlo-archive/msi/runs/KDP_a_Fdd2/04_phonons_20261119/scf_ph.in` | ba9a0c46fd91834aa3717ae478648192 |
| `/root/sulfa-nlo-archive/msi/runs/KDP_a_Fdd2/04_phonons_rescue_20261120/collect/ph_collect.in` | 44a074f46498e04843f2601b3f2ca6c1 |
| `/root/sulfa-nlo-archive/msi/runs/KDP_c_midH/04_phonons_20261120/ph_gamma.in` | 2f22417e69079765927012a98d254255 |
| `/root/sulfa-nlo-archive/msi/runs/KDP_c_midH/04_phonons_20261120/scf_ph.in` | b697fc2d593344d2eb81bf4a7ddc5bc4 |
| `/root/sulfa-nlo-archive/msi/runs/KDP_c_midH/04_phonons_rescue_20261120/collect/ph_collect.in` | 11a4f2321726cf1ca1fe7c00e2bfb9ec |
| `/root/sulfa-nlo-archive/msi/runs/SA_NO3/b5_ownhw_20261124/04_phonons/ph_gamma.in` | aedbe3406d5e7fb4e9f8bb56b1e0c710 |
| `/root/sulfa-nlo-archive/msi/runs/SA_NO3/b5_ownhw_20261124/04_phonons/scf_ph.in` | 1ca12bbe79d829fca5c75ed32231b527 |
| `/root/sulfa-nlo-archive/msi/runs/pyscf_prod_20261126/clusters/SA_Cl/cation_espsc_rc25.json` | b29765bb86034e82fc174da11489538e |
| `/root/sulfa-nlo-archive/msi/runs/pyscf_prod_20261126/clusters/SA_ClO4/cation_espsc_rc25.json` | c2771bc070fdbd8d44703ddfb92b11da |
| `/root/sulfa-nlo-archive/msi/runs/pyscf_prod_20261126/clusters/SA_H2PO4/cation_espsc_rc25.json` | aa8b7b4eaed7f07c6473a024c3d15460 |
| `/root/sulfa-nlo-archive/msi/runs/pyscf_prod_20261126/clusters/SA_NO3/cation_espsc_rc20.json` | 50d39d2bb3f2f347aee2675c38f52435 |
| `/root/sulfa-nlo-archive/msi/runs/pyscf_prod_20261126/clusters/SA_SO4/cation_espsc_rc25.json` | 2a31f3d8d781e90d03cad6975ab61e88 |
| `/root/sulfa-nlo-archive/msi/runs/pyscf_prod_20261126/runs/SA_Cl/P6/results.json` | 3e9d9dd83331fcce392a70badbefaf5d |
| `/root/sulfa-nlo-archive/msi/runs/pyscf_prod_20261126/runs/SA_ClO4/P6/results.json` | 39ef6ed709e827a872c76f7aa1e6f8ac |
| `/root/sulfa-nlo-archive/msi/runs/pyscf_prod_20261126/runs/SA_H2PO4/P6/results.json` | f71276915ee4c18e473657c964b2fa25 |
| `/root/sulfa-nlo-archive/msi/runs/pyscf_prod_20261126/runs/SA_NO3/P1/results.json` | 9e5c626f339724ecd184e342f95bd9b4 |
| `/root/sulfa-nlo-archive/msi/runs/pyscf_prod_20261126/runs/SA_SO4/P6/results.json` | 35d02d390ebf4e953092a96e1cd0dd12 |
| `/root/sulfa-nlo-archive/msi/v4_reruns/SA_Cl/MANIFEST.md5` | 5968fb73c08e675a3d38a50d651bdcb7 |
| `/root/sulfa-nlo-archive/msi/v4_reruns/SA_Cl/run/optic_hse/optic_hse.in` | ae5a9d079ce5510647c09daad064efd8 |
| `/root/sulfa-nlo-archive/msi/v4_reruns/SA_Cl/run/optic_hse/optic_hse_0001_0001-linopt.out` | 31c363a1d2533144a5110cdf736733a2 |
| `/root/sulfa-nlo-archive/msi/v4_reruns/SA_SO4/MANIFEST.md5` | d4ac95406c2038073ce15bc3466f9824 |
| `/root/sulfa-nlo-archive/msi/v4_reruns/SA_SO4/run/optic_hse/optic_hse.in` | e1f4c1dad2d48c89bace86e32336945b |
| `/root/sulfa-nlo-archive/msi/v4_reruns/SA_SO4/run/optic_hse/optic_hse_0001_0001-linopt.out` | b2ff806d8c0c1a640ec177edf6ead14b |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_a_Fdd2/production_ar1083/optic_hse.in` | e8c226df6c48101da4424c1c05b8483f |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_a_Fdd2/production_ar1083/optic_hse_0001_0001-linopt.out` | 30f3dcd3c67a5ec0c7bbf44ed5437686 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin11.in` | 601dce9bb29733c8eb39f2e020378693 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin11_0001_0001-linopt.out` | 652ea8a64c7d66835d43f73bf8270c84 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin12.in` | cd8005450fc25a3b5916e44ab4381a50 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin13.in` | 0b704d4bb6751a265c02a1f0509461fe |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin22.in` | ab461007bc281827bf229049302124cf |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin23.in` | c8c8d4a53145643af778cbadeafd6eaa |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_lin33.in` | 79978acb23312dad2f85f03c170351a7 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_shg123.in` | 7eca323f943c7ec94a0c354bea99d8bd |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_shg213.in` | fbbcc4dd50e7313eca3c470f386fee1a |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/optic_hse_shg312.in` | 172915db3e1a049f6d4a0674c2527936 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_c_midH/production_ar1083/optic_hse.in` | 32975cf599ed409167b8bb7b05820aab |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_c_midH/production_ar1083/optic_hse_0001_0001-linopt.out` | 9fe73097370bb948db7332acbdae72c1 |
| `/root/sulfa-nlo-archive/piserver/ar1083/ref/KDP_a_Fdd2/MD5SUMS.archive` | 89c2c15d3be4f20d403f01960569c4ff |
| `/root/sulfa-nlo-archive/piserver/ar1083/ref/KDP_b_ice/MD5SUMS.archive` | 8972a3f67b49e54e94f8b51e6a04b1a7 |
| `/root/sulfa-nlo-archive/piserver/ar1083/ref/KDP_c_midH/MD5SUMS.archive` | 7a65b3a1f5e4ea2146f710fa897ebc9f |
| `/root/sulfa-nlo-archive/piserver/runs/validation/lf_chi2_pilot/step1/ipa/run/ipa_nscf_ibz.abi` | 486e8defa415f4f018c3434a4a01b377 |
| `/root/sulfa-nlo-archive/piserver/runs/validation/lf_chi2_pilot/step1/ipa/run/optic_ipa_nbs440.in` | a0fd541c6a9845d0f094cd6ec1e2aac9 |
| `/root/sulfa-nlo-archive/r1_c3rit_final/runs/SA_ClO4/04_phonons/ph_gamma.in` | 17706955cc2de9defc25ce406ca167d6 |
| `/root/sulfa-nlo-archive/r1_c3rit_final/runs/SA_ClO4/04_phonons/scf_ph.in` | abef2d7d0124732047594ef08ceef600 |
| `/root/sulfa-nlo-archive/r1_final/runs/KDP_a_Fdd2/01_qe_relax/relax_fixedcell.in` | 6ef8aa645f6fe2d602b47b8ab0ddf739 |
| `/root/sulfa-nlo-archive/r1_final/runs/KDP_a_Fdd2/02_qe_electronic/bands.in` | 263720a386c1e101ea814d2105e0ddcd |
| `/root/sulfa-nlo-archive/r1_final/runs/KDP_a_Fdd2/02_qe_electronic/nscf_dos.in` | 2fc6bbad56d95918e05e2627e0f7a9e5 |
| `/root/sulfa-nlo-archive/r1_final/runs/KDP_a_Fdd2/02_qe_electronic/nscf_kopt.in` | be2b4701226b75378172ba7bb93c30aa |
| `/root/sulfa-nlo-archive/r1_final/runs/KDP_a_Fdd2/02_qe_electronic/projwfc.in` | 0f6614441f802a6323feea3254c5a764 |
| `/root/sulfa-nlo-archive/r1_final/runs/KDP_a_Fdd2/02_qe_electronic/scf.in` | dbcf4e68015b829ffab34f0a9be15afb |
| `/root/sulfa-nlo-archive/r1_final/runs/KDP_b_ice/01_qe_relax/relax_fixedcell.in` | dccf47b16eba766b9a7436837509128a |
| `/root/sulfa-nlo-archive/r1_final/runs/KDP_b_ice/03_abinit_optics/ddk_x.abo` | 764a89bbff559790f81136374307ede0 |
| `/root/sulfa-nlo-archive/r1_final/runs/KDP_b_ice/03_abinit_optics/ddk_y.abo` | 342360e956ef956810d38132a3bcac0c |
| `/root/sulfa-nlo-archive/r1_final/runs/KDP_b_ice/03_abinit_optics/ddk_z.abo` | 8da6e1745413671ff7bba2972826e50a |
| `/root/sulfa-nlo-archive/r1_final/runs/KDP_b_ice/03_abinit_optics/gs.abi` | b0fbf73f69f9b974e8f721e80a790fb8 |
| `/root/sulfa-nlo-archive/r1_final/runs/KDP_b_ice/03_abinit_optics/nscf_fullbz.abi` | 99782fa061d1e27c63ae3775f5afafd6 |
| `/root/sulfa-nlo-archive/r1_final/runs/KDP_b_ice/03_abinit_optics/nscf_fullbz.abo` | 072b124011bbb4bd4787d1591415d2a7 |
| `/root/sulfa-nlo-archive/r1_final/runs/KDP_b_ice/03_abinit_optics/nscf_fullbzo_GSR.nc` | ac23640923c863c0e9476d42a17921ad |
| `/root/sulfa-nlo-archive/r1_final/runs/KDP_b_ice/03_abinit_optics/nscf_ibz.abi` | c82be2bb562f8b2b57942a00e99177f0 |
| `/root/sulfa-nlo-archive/r1_final/runs/KDP_b_ice/04_phonons/ph_gamma.in` | c126f4faa64da68b7963c706cd752d52 |
| `/root/sulfa-nlo-archive/r1_final/runs/KDP_b_ice/04_phonons/scf_ph.in` | a48c0fe667c204193b13a5328642a974 |
| `/root/sulfa-nlo-archive/r1_final/runs/SA_Cl/01_qe_relax/relax_fixedcell.in` | 89bf845acc8ebb9046047c91b57e51a2 |
| `/root/sulfa-nlo-archive/r1_final/runs/SA_ClO4/01_qe_relax/relax_fixedcell.in` | 4e85ee808d96c38137a6388811b6e9ca |
| `/root/sulfa-nlo-archive/r1_final/runs/SA_H2PO4/01_qe_relax/relax_fixedcell.in` | 094d37b58ced179b4ff681e5c5dc5fea |
| `/root/sulfa-nlo-archive/r1_final/runs/SA_H2PO4/02_qe_electronic/bands.in` | cf83fde2fbff3f6a23c3b5417430326c |
| `/root/sulfa-nlo-archive/r1_final/runs/SA_H2PO4/02_qe_electronic/nscf_dos.in` | 85d15d6d2152c33544e5b75387cc38ef |
| `/root/sulfa-nlo-archive/r1_final/runs/SA_H2PO4/02_qe_electronic/nscf_kopt.in` | 396116a0e009ea51b536ec5412a10114 |
| `/root/sulfa-nlo-archive/r1_final/runs/SA_H2PO4/02_qe_electronic/projwfc.in` | 42b37b7ef795bcc0fae8e995348fe6a9 |
| `/root/sulfa-nlo-archive/r1_final/runs/SA_H2PO4/02_qe_electronic/scf.in` | f035de1d2af4aa598d1e13961eb9f315 |
| `/root/sulfa-nlo-archive/r1_final/runs/SA_H2PO4/04_phonons/ph_gamma.in` | 19a8f677f8e002247f13d086b2953f09 |
| `/root/sulfa-nlo-archive/r1_final/runs/SA_H2PO4/04_phonons/scf_ph.in` | ca7b33f8ea5044aae56591e96f62bbc3 |
| `/root/sulfa-nlo-archive/r1_final/runs/SA_NO3/01_qe_relax/relax_fixedcell.in` | fa95c1c90f8f20300242e138f126076d |
| `/root/sulfa-nlo-archive/r1_final/runs/SA_SO4/01_qe_relax/relax_fixedcell.in` | 35a86c02d48123e9852a925e3d41d528 |
| `/root/sulfa-nlo-archive/r1_final/runs/SA_SO4/02_qe_electronic/bands.in` | d770a06c4852d8c3a9f9dbe9b751f832 |
| `/root/sulfa-nlo-archive/r1_final/runs/SA_SO4/02_qe_electronic/nscf_dos.in` | 5756c512fd090ed50cd7c7c30ca644af |
| `/root/sulfa-nlo-archive/r1_final/runs/SA_SO4/02_qe_electronic/nscf_kopt.in` | ddb48552c0c3a36be1df01965c50602a |
| `/root/sulfa-nlo-archive/r1_final/runs/SA_SO4/02_qe_electronic/projwfc.in` | 80a771c43d3860fbdafe7f2e34dac89b |
| `/root/sulfa-nlo-archive/r1_final/runs/SA_SO4/02_qe_electronic/scf.in` | 6ce1a0bf57d3e09e303d900919a25ba2 |
| `/root/sulfa-nlo-archive/r3_final/runs/SA_Cl/02_qe_electronic/bands.in` | ae2e63a931d65586253ce506cbe31804 |
| `/root/sulfa-nlo-archive/rit-final-20261114/r3-final-20261115/data/runs/SA_H2PO4/03_abinit_optics/ddk_x.abo` | 451afaf5fbb62d7c083039c422ddae78 |
| `/root/sulfa-nlo-archive/rit-final-20261114/r3-final-20261115/data/runs/SA_H2PO4/03_abinit_optics/ddk_y.abo` | 6f1a570d271885a7fe8112e593ef560d |
| `/root/sulfa-nlo-archive/rit-final-20261114/r3-final-20261115/data/runs/SA_H2PO4/03_abinit_optics/ddk_z.abo` | e619300d70c129af8d56986033b55573 |
| `/root/sulfa-nlo-archive/rit-final-20261114/r3-final-20261115/data/runs/SA_H2PO4/03_abinit_optics/gs.abi` | 77f05e7e7e49cad2b3d62a1fbbfb6120 |
| `/root/sulfa-nlo-archive/rit-final-20261114/r3-final-20261115/data/runs/SA_H2PO4/03_abinit_optics/nscf_fullbz.abi` | eaf7fe806de962ee18b0225a6ab6cbf6 |
| `/root/sulfa-nlo-archive/rit-final-20261114/r3-final-20261115/data/runs/SA_H2PO4/03_abinit_optics/nscf_fullbz.abo` | 3f644ac1573125e475d5dc0c75c086a8 |
| `/root/sulfa-nlo-archive/rit-final-20261114/r3-final-20261115/data/runs/SA_H2PO4/03_abinit_optics/nscf_fullbzo_GSR.nc` | 6fcb9cffb06749d977b58b96b6b0cf8a |
| `/root/sulfa-nlo-archive/rit-final-20261114/r3-final-20261115/data/runs/SA_H2PO4/03_abinit_optics/nscf_ibz.abi` | 373b6b94fe618b88de8586f8b36ce483 |
| `/root/sulfa-nlo-archive/rit-hpc/runs/SA_ClO4/b5_ownhw_20261124/04_phonons_b5/collect/ph_collect.in` | 41b207b92ea7a80a1ee9a4f357caca1d |
| `/root/sulfa-nlo-archive/rit-hpc/runs/SA_NO3/b5_ownhw_20261124/04_phonons_b5/collect/ph_collect.in` | 1138738552e99a8267dba6fb7b0ee9f5 |
| `/root/sulfa-nlo-archive/rit-hpc/runs/q2_SA_Cl/lanes/dfpt_efield_x_hse/SA_Cl/05_abinit_dfpt_eps/efield_x_hse.abi` | 2d9b803131b0efc5dff34fba859df6fe |
| `/root/sulfa-nlo-archive/rit-hpc/runs/q2_SA_Cl/lanes/dfpt_efield_x_hse/SA_Cl/05_abinit_dfpt_eps/efield_x_hse.abo` | be6ae6a2507ef1d67b9d761b64d9d512 |
| `/root/sulfa-nlo-archive/rit-hpc/runs/q2_SA_SO4/lanes/dfpt_efield_x_hse/SA_SO4/05_abinit_dfpt_eps/efield_x_hse.abi` | 73cccb82b933a818b4a82f67aa7495f3 |
| `/root/sulfa-nlo-archive/rit-hpc/runs/q2_SA_SO4/lanes/dfpt_efield_x_hse/SA_SO4/05_abinit_dfpt_eps/efield_x_hse.abo` | 432c489a3312c7725cb10f6e1d2b2f06 |
| `/root/sulfa-nlo-archive/skdt/s1/ar1083/SA_NO3/production_ar1083/optic_hse.in` | f8e13d8f82a2e7763af8d82fb0398a1d |
| `/root/sulfa-nlo-archive/skdt/s1/ar1083/SA_NO3/production_ar1083/optic_hse_0001_0001-linopt.out` | 5c9dad76aca238ba53c8789884693547 |
| `/root/sulfa-nlo-archive/skdt/s1/predelete_20261124/runs/ar1083/evk/SA_NO3/MD5SUMS.archive` | de39186f472c53612900ad32701f1212 |
| `/root/sulfa-nlo-archive/skdt/s2/runs/SA_ClO4/05_abinit_dfpt_eps_nc/efield_x_hse.abi` | c3841fb195747928b635d5b345e72789 |
| `/root/sulfa-nlo-archive/skdt/s2/runs/SA_ClO4/05_abinit_dfpt_eps_nc/efield_x_hse.abo` | 49814cff64f44720efa2854d31489284 |
| `/root/sulfa-nlo-archive/skdt/s2/runs/SA_H2PO4/05_abinit_dfpt_eps_nc/efield_x_hse.abi` | e5a8e479cc50ae7ef589a32297e90838 |
| `/root/sulfa-nlo-archive/skdt/s2/runs/SA_H2PO4/05_abinit_dfpt_eps_nc/efield_x_hse.abo` | e3d1a5fc8c1f0e161e513867be688844 |
| `/root/sulfa-nlo-archive/skdt/s2/runs/SA_NO3/05_abinit_dfpt_eps_nc/efield_x_hse.abi` | 1e1f0cb4a9823d98afc787397a436491 |
| `/root/sulfa-nlo-archive/skdt/s2/runs/SA_NO3/05_abinit_dfpt_eps_nc/efield_x_hse.abo` | 20461145059141c69b674ef1206611c5 |
| `/root/sulfa-nlo-archive/skdt/s4/hold_20261120/runs/conv/nb22/SA_ClO4/03_abinit_optics/gs.abi` | d996f2803883e610ce693fa801a19532 |
| `/root/sulfa-nlo-archive/skdt/s4/hold_20261120/runs/conv/nb22/SA_ClO4/03_abinit_optics/nscf_ibz.abi` | ce321b99d619c271e84a719517cd7741 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/03_abinit_optics_A4/03_abinit_optics/nscf_fullbz.abi` | c9475a390274fec1606a7957c2e9708f |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/03_abinit_optics_A4/03_abinit_optics/nscf_fullbz.abo` | de205094b003deec2fc50991baa09cb1 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/03_abinit_optics_A4/03_abinit_optics/nscf_fullbzo_GSR.nc` | 1e7e90a71d29fb03af0906fa007ba8f8 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/03_abinit_optics_D2/03_abinit_optics/a2.abi` | 76e9b4f954de7e5da900aa2cd92539f5 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/03_abinit_optics_D2/03_abinit_optics/a2.abo` | c8f667b0d49230b0ee0f62ff36c6e780 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/03_abinit_optics_D2/03_abinit_optics/run_meta_a2.txt` | af3eeecdbe760b4497c7eba6829483b9 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg112_lin22.in` | 7ba67b85a864e830a18f1af7612e2abd |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg123_lin11.in` | 551d466eeb5812f82fbe3f9c2f8295b2 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg123_lin11_0001_0001-linopt.out` | 8187f3eed86bbabbc504295fce1b7de9 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg211_lin33.in` | a5d22e8e075a98162346447e1ae9f541 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg213_lin12.in` | d4b80294651fbad08cd5d8a6249bda00 |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg222_lin23.in` | e3d3a120b67be1582295e3f78c1032bd |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg233_lin13.in` | 5e7b58ae88e6c9d9cb2cf4897cf35ffb |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg312.in` | 8534b0708d99396344a6ec296a39009e |
| `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024/optic_hse_nbs2024_shg323.in` | 9b3cbb91d408d059c974aec6a705c3ce |
| `/root/sulfa-nlo-archive/skdt2/s3/runs/SA_NO3/03_abinit_optics/ddk_x.abo` | 3650df36b8fe3440d730edc5020d2cfc |
| `/root/sulfa-nlo-archive/skdt2/s3/runs/SA_NO3/03_abinit_optics/ddk_y.abo` | bce660438dd4b87c73b06a241c87aeaa |
| `/root/sulfa-nlo-archive/skdt2/s3/runs/SA_NO3/03_abinit_optics/ddk_z.abo` | 691f0a31bb627b3d013b6000e6eda3c8 |
| `/root/sulfa-nlo-archive/skdt2/s3/runs/SA_NO3/03_abinit_optics/gs.abi` | 99af1775167546bbe72a35507aedbc78 |
| `/root/sulfa-nlo-archive/skdt2/s3/runs/SA_NO3/03_abinit_optics/nscf_fullbz.abi` | bddcb3ef83e496e31a286748f0d1a41b |
| `/root/sulfa-nlo-archive/skdt2/s3/runs/SA_NO3/03_abinit_optics/nscf_fullbz.abo` | cd365456a5ca4ae042310f2785a05cf6 |
| `/root/sulfa-nlo-archive/skdt2/s3/runs/SA_NO3/03_abinit_optics/nscf_fullbzo_GSR.nc` | 1b2a73841c6e1ac12e11cb9d8b270b9b |
| `/root/sulfa-nlo-archive/skdt2/s3/runs/SA_NO3/03_abinit_optics/nscf_ibz.abi` | 6d63d6764e9715a170704686a5ff099d |
| `/root/sulfa-nlo-archive/skdt2/s3/runs/conv/nb6/SA_Cl/03_abinit_optics/gs.abi` | 1a455a19b71f979f3fcf6d6ec4995910 |
| `/root/sulfa-nlo-archive/skdt2/s3/runs/conv/nb6/SA_Cl/03_abinit_optics/nscf_ibz.abi` | ec13b3ffe23edbd17f6b7499b78c7dca |
| `/root/sulfa-nlo-archive/skdt2/s3/runs/conv/nb6/SA_Cl/03_abinit_optics/nscf_ibz.abo` | 7eea25a508f4b21377069371582f6029 |
| `/root/sulfa-nlo-archive/skdt2/s3/runs/conv/nb6/SA_Cl/03_abinit_optics/nscf_ibzo_GSR.nc` | a515d53e9aa9da74fa1ab9f83211844f |
| `/root/sulfa-nlo-archive/skdt2/s5/runs/KDP_a_Fdd2/05_abinit_dfpt_eps_nc/efield_x_hse.abi` | d8858ddbbc64f1e2d85e76ebd2107d86 |
| `/root/sulfa-nlo-archive/skdt2/s5/runs/KDP_a_Fdd2/05_abinit_dfpt_eps_nc/efield_x_hse.abo` | 11f16882d29e02ecc7b358af307db646 |
| `/root/sulfa-nlo-archive/skdt2/s5/runs/KDP_b_ice/04_phonons_rescue_20261120/collect/ph_collect.in` | 9c33fc7a88a7e16cb0b29cefb5d5c4b8 |
| `/root/sulfa-nlo-archive/skdt2/s5/runs/KDP_b_ice/05_abinit_dfpt_eps_nc/efield_x_hse.abi` | 7b561ad7aa6535bd588bd8411937bf64 |
| `/root/sulfa-nlo-archive/skdt2/s5/runs/KDP_b_ice/05_abinit_dfpt_eps_nc/efield_x_hse.abo` | d630d73b3a42533109152d360029e160 |
| `/root/sulfa-nlo-archive/skdt2/s5/runs/KDP_c_midH/05_abinit_dfpt_eps_nc/efield_x_hse.abi` | 804ad40edc32849bb2317c383f2eb481 |
| `/root/sulfa-nlo-archive/skdt2/s5/runs/KDP_c_midH/05_abinit_dfpt_eps_nc/efield_x_hse.abo` | abbea480db0d1f69734d2a8aa4887cac |
| `/root/sulfa-nlo-archive/skdt3/s6/q3_SA_NO3/runs/dfpt/main/dfpt/q3_k554.abi` | 4cd3b0299941d25ab80fc1f7f2c8f8f4 |
| `/root/sulfa-nlo-archive/skdt3/s6/q3_SA_NO3/runs/dfpt/main/dfpt/q3_k554.abo` | f37cb8943e1bafb2f5b5b50bad515280 |
| `/root/sulfa-nlo-archive/skdt3/s6/q3_SA_NO3/runs/ipa/SA_NO3/03_abinit_optics/nscf_ibz.abi` | 652e9568c042806870d0ead386adb507 |
| `/root/sulfa-nlo-archive/skdt3/s6/q3_SA_NO3/runs/ipa/SA_NO3/03_abinit_optics/optic_ipa_nbs924_g1e-10.in` | 88ed8cf3d6fca9e697871b09ee725258 |
| `/root/sulfa-nlo-archive/skdt3/s6/runs/conv/nb6/SA_SO4/03_abinit_optics_final/gs.abi` | 5c918425c3f9ae8f7c390279830b5464 |
| `/root/sulfa-nlo-archive/skdt3/s6/runs/conv/nb6/SA_SO4/03_abinit_optics_final/nscf_ibz.abi` | a18b555b8f17321ecc57f070f9370493 |
| `/root/sulfa-nlo-archive/skdt3/s6/runs/conv/nb6/SA_SO4/03_abinit_optics_final/nscf_ibz.abo` | 78a6a581e572e97b1a7f6ddf66f35f91 |
| `/root/sulfa-nlo-archive/skdt3/s6/runs/conv/nb6/SA_SO4/03_abinit_optics_final/nscf_ibzo_GSR.nc` | 43a1eefdd9cbdcbbcc60fef637558332 |
| `/root/sulfa-nlo-archive/skdt3/s7/runs/SA_H2PO4/04_phonons_b5_final/collect/ph_collect.in` | 6597f3e6120b960c0044573d59fe5be6 |
| `/root/sulfa-nlo-archive/v1_final/runs/KDP_a_Fdd2/03_abinit_optics/ddk_x.abo` | 5e2f51904e6ba3548f9c3d7fbc049b2d |
| `/root/sulfa-nlo-archive/v1_final/runs/KDP_a_Fdd2/03_abinit_optics/ddk_y.abo` | 78bfbbfa5dc23dbcc59aab6d63fae1f7 |
| `/root/sulfa-nlo-archive/v1_final/runs/KDP_a_Fdd2/03_abinit_optics/ddk_z.abo` | abfde4fb1b725c59f60c39d9e096569d |
| `/root/sulfa-nlo-archive/v1_final/runs/KDP_a_Fdd2/03_abinit_optics/gs.abi` | e651195c2c98b1999441763bc6ada0df |
| `/root/sulfa-nlo-archive/v1_final/runs/KDP_a_Fdd2/03_abinit_optics/nscf_fullbz.abi` | 661d68b96f1b4a6ae27b50a7321e0f9a |
| `/root/sulfa-nlo-archive/v1_final/runs/KDP_a_Fdd2/03_abinit_optics/nscf_fullbz.abo` | 6f6de747c2a4a6a08c7706138c6d672a |
| `/root/sulfa-nlo-archive/v1_final/runs/KDP_a_Fdd2/03_abinit_optics/nscf_fullbzo_GSR.nc` | 15c0bbc242c1290113d02b7e59dc315d |
| `/root/sulfa-nlo-archive/v1_final/runs/KDP_a_Fdd2/03_abinit_optics/nscf_ibz.abi` | 06fe42c650dffd808e0575195fa778f4 |
| `/root/sulfa-nlo-archive/v1_final/runs/KDP_c_midH/03_abinit_optics/ddk_x.abo` | 976cc371ba47ea136f529a554441abb3 |
| `/root/sulfa-nlo-archive/v1_final/runs/KDP_c_midH/03_abinit_optics/ddk_y.abo` | 5f3485abb4932d3a3dad8f7e68aa324e |
| `/root/sulfa-nlo-archive/v1_final/runs/KDP_c_midH/03_abinit_optics/ddk_z.abo` | 29cd096662041425bf3ee4faf93c8797 |
| `/root/sulfa-nlo-archive/v1_final/runs/KDP_c_midH/03_abinit_optics/gs.abi` | d3c65a728f5b4aab192fb546770f74f7 |
| `/root/sulfa-nlo-archive/v1_final/runs/KDP_c_midH/03_abinit_optics/nscf_fullbz.abi` | 3babbe1799a26f0f442b636a7af6488c |
| `/root/sulfa-nlo-archive/v1_final/runs/KDP_c_midH/03_abinit_optics/nscf_fullbz.abo` | 6b4365445a00d399167c4e879d515a12 |
| `/root/sulfa-nlo-archive/v1_final/runs/KDP_c_midH/03_abinit_optics/nscf_fullbzo_GSR.nc` | 44a4420a484a0c6607a3399202edd12d |
| `/root/sulfa-nlo-archive/v1_final/runs/KDP_c_midH/03_abinit_optics/nscf_ibz.abi` | 1d6fa6d11251daf74a6c691775f55dcc |
| `/root/sulfa-nlo-archive/v1_final/runs/SA_Cl/02_qe_electronic/nscf_dos.in` | 591e2ab88ad7fa0be810540f746cee50 |
| `/root/sulfa-nlo-archive/v1_final/runs/SA_Cl/02_qe_electronic/nscf_kopt.in` | c343e7cec7b3d5fbae2fcebd12e68651 |
| `/root/sulfa-nlo-archive/v1_final/runs/SA_Cl/02_qe_electronic/projwfc.in` | 0a78da450c43ef5a2d2ffcd8be5e905f |
| `/root/sulfa-nlo-archive/v1_final/runs/SA_Cl/02_qe_electronic/scf.in` | bb66984d7415c258e3d0854554dcf6f8 |
| `/root/sulfa-nlo-archive/v1_final/runs/SA_ClO4/02_qe_electronic/bands.in` | 2e2d0aeb46b85c34345ce89055d7836b |
| `/root/sulfa-nlo-archive/v1_final/runs/SA_ClO4/02_qe_electronic/nscf_dos.in` | 422e45bb3ed60e32dc19208f11ef3619 |
| `/root/sulfa-nlo-archive/v1_final/runs/SA_ClO4/02_qe_electronic/nscf_kopt.in` | c0fa7c3ce7ffdf74d27b29bdea155429 |
| `/root/sulfa-nlo-archive/v1_final/runs/SA_ClO4/02_qe_electronic/projwfc.in` | 0c6cd706fbb18a51cae185bcdb16a823 |
| `/root/sulfa-nlo-archive/v1_final/runs/SA_ClO4/02_qe_electronic/scf.in` | 3cba1bf60f8cc48694f34aa8919c466f |
| `/root/sulfa-nlo-archive/v1_final/runs/SA_NO3/02_qe_electronic/bands.in` | b1b6dd09bbbe0f680838ca3d43e8ae68 |
| `/root/sulfa-nlo-archive/v1_final/runs/SA_NO3/02_qe_electronic/nscf_dos.in` | f508c59c3f932a70a2d6208a2bc09bcc |
| `/root/sulfa-nlo-archive/v1_final/runs/SA_NO3/02_qe_electronic/nscf_kopt.in` | 71044117ef9314aebe28239e85efbc6e |
| `/root/sulfa-nlo-archive/v1_final/runs/SA_NO3/02_qe_electronic/projwfc.in` | 9e57105dd9b3ddf2dd911fa1635ce0be |
| `/root/sulfa-nlo-archive/v1_final/runs/SA_NO3/02_qe_electronic/scf.in` | bbca46b33e92f1e53a633585dbb6a984 |
| `/root/sulfa-nlo-archive/v1_runs/KDP_b_ice/02_qe_electronic/bands.in` | 944db0fa03ff11421253a1bf0724407f |
| `/root/sulfa-nlo-archive/v1_runs/KDP_b_ice/02_qe_electronic/nscf_dos.in` | 86580a8f0fdc7ce990718617866aacc3 |
| `/root/sulfa-nlo-archive/v1_runs/KDP_b_ice/02_qe_electronic/nscf_kopt.in` | c8717da6e7048d01d2709d2253c14270 |
| `/root/sulfa-nlo-archive/v1_runs/KDP_b_ice/02_qe_electronic/projwfc.in` | b02974602aacafa7b652289b54309909 |
| `/root/sulfa-nlo-archive/v1_runs/KDP_b_ice/02_qe_electronic/scf.in` | 81119579b71c57e0fdcd3d527dd6b3de |
| `/root/sulfa-nlo-archive/v1_runs/KDP_c_midH/01_qe_relax/relax_fixedcell.in` | c223915b57966d4c23f4dbdf97deddcd |
| `/root/sulfa-nlo-archive/v1_runs/KDP_c_midH/02_qe_electronic/bands.in` | e0c0580b309fee4c02d54a24cb784caf |
| `/root/sulfa-nlo-archive/v1_runs/KDP_c_midH/02_qe_electronic/nscf_dos.in` | ecca5643d47c1941f19e3958db0cd463 |
| `/root/sulfa-nlo-archive/v1_runs/KDP_c_midH/02_qe_electronic/nscf_kopt.in` | 2f5ac902887bb2709703463e51565715 |
| `/root/sulfa-nlo-archive/v1_runs/KDP_c_midH/02_qe_electronic/projwfc.in` | 049eb5450e7215901916eae742dace1a |
| `/root/sulfa-nlo-archive/v1_runs/KDP_c_midH/02_qe_electronic/scf.in` | 5982a6a262740c1a2d75a72500d9bc45 |

<!-- ROWS:END -->

## Run record

piserver, 3 Dec 2026, `~/.venvs/sulfa/bin/python` (Python 3.12.3), one process at a time, in
`/data/work/s2_20261203/inputs/`.

**First build (before VERIFY.md).** 207 repo and 171 archive files staged (md5 both ends); 157 rows, 374 files read;
`--check` OK; checker PASS (2454 checks); candidate_rows.csv md5 c899b65c31c8797253db6911bb5aa4e2. Superseded by the
build below.

**Build after the fixes (record).**

- Staging: the 30 files added by the fixes (7 repo: `scripts/make_inputs.py` and six `nscf_ibz.abi`; 23 archive: six
  archived `nscf_ibz.abi`, the 15 `ddk_x/y/z.abo` of the five DFPT-route chains, the SA_ClO4 `a2.abi` and `a2.abo`)
  and the updated scripts and README were copied with rsync; md5 equal at both ends (33 files). The 378 files of the
  first build were already there with their md5.
- Generator: 166 rows, 404 files read (210 repo, 194 archive), each matching its pin.
- `--check`: OK. The CSV, map, README row block and TableS2_settings.md equal the regeneration.
- `check_input_rows.py`: PASS, 3321 checks, 0 failed; 371 values re-read from the cited files.
- `--commit d4536bd` (on the Pi, in the repo): refused, because the two scripts are not in that commit; every one of
  the 210 pinned repo files is in d4536bd with its pinned md5. Nothing was written.
- Pulled back with rsync and checked by md5. These files are identical to the piserver outputs:

  | file | md5 |
  |---|---|
  | candidate_rows.csv | 7abc51fb8b7e2b1e76659ae71196870a |
  | input_rows_map.json | 97e42340be69ec5dec7d8d7e3676de0c |
  | check_result.json | 09d75e1b2c7870d5519144abaf98ccc8 |
  | paper/tables/TableS2_settings.md | b3a75a68ec284eecdc96c4296d3bdb83 |
  | make_input_rows.py (as run; md5 cited in every row note) | 226764b3a7516631b27e2bd20ba0d581 |
  | check_input_rows.py (as run; md5 cited in every row note) | 59c66262d8b5611f0598763ff6f89d15 |

- results/summary.csv unchanged: 1099 lines, md5 ee8449aa72250c9643583d74a4050959.

Before appending (`tools/append_rows.py`), run `make_input_rows.py --commit <hash>` on the Pi after the commit that
adds this folder. Its rows then cite that commit. summary.csv must still start with the pinned 1099 lines.
