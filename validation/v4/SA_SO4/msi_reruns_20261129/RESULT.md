# SA_SO4 V4: msi ABINIT 10.8.3 optic reruns — result and analysis of record (linear optics)

Written 29 Nov 2026, 12:24–12:40 IST. Nothing was committed, nothing was appended to `results/summary.csv`, and no
queue, VM or pinned file was touched. The rows for the lead are in `rows_candidate.csv`. The analysis follows the SA_Cl
precedent (`../../SA_Cl/msi_reruns_20261126/`); every script difference is in `analysis/DIFFS_vs_SA_Cl.txt`.

## 1. Data of record

- **Archive:** `/root/sulfa-nlo-archive/msi/v4_reruns/SA_SO4/` (original machine path msi:/data/runs/v4_reruns/SA_SO4).
  - `MD5SUMS` md5 fef9a8c7, 199 files. `md5sum -c` passed on the Pi on 29 Nov at ~12:25 IST.
  - `queue/MD5SUMS` md5 8b0ce792, 122 files, also passed.
- **Inputs:** the 11 optic inputs in `run/<leg>/` equal the package's `inputs/INPUTS_MD5.txt`. Each one differs from
  `optic_hse.in` only in `scissor` or `nband_sum`.
- **All 11 legs:** 10.8.3 optic (binary c038e3cd) on 1 rank, rc 0, "Calculation completed" (`run/<leg>/run_meta_<leg>.txt`).

| Leg | nband_sum | scissor (Ha) | wall (m:s) | max RSS (kB) | min SwapFree (kB) |
|---|---|---|---|---|---|
| optic_A3prod_gsr (i) | 456 | 1.0E-10 (guard) | 2:03.86 | 6,291,348 | 3,576,404 |
| optic_hse | 1824 | 0.0512653 | 31:56.63 | 6,362,008 | 4,013,864 |
| optic_pbe | 1824 | 1.0E-10 (guard) | 31:31.74 | 6,406,996 | 4,079,924 |
| optic_hse_plus300meV | 1824 | 0.0622901 | 31:31.05 | 6,390,072 | 4,081,660 |
| optic_hse_minus300meV | 1824 | 0.0402405 | 31:31.86 | 6,409,600 | 4,079,092 |
| optic_hse_nbs1368 | 1368 | 0.0512653 | 17:44.98 | 6,284,932 | 4,081,320 |
| optic_hse_nbs912 | 912 | 0.0512653 | 7:58.23 | 6,319,152 | 4,015,700 |
| optic_hse_nbs732 | 732 | 0.0512653 | 5:07.03 | 6,315,556 | 4,073,176 |
| optic_pbe_nbs1368 | 1368 | 1.0E-10 (guard) | 17:45.18 | 6,337,344 | 4,075,228 |
| optic_pbe_nbs912 | 912 | 1.0E-10 (guard) | 7:55.18 | 6,314,136 | 4,076,244 |
| optic_pbe_nbs732 | 732 | 1.0E-10 (guard) | 5:06.77 | 6,336,620 | 4,072,676 |

The scissors are those of `results/stage2/SA_SO4/scissor_nc.json` (d768d38b): `scissor_Ha` 0.0512653 (1.395 eV),
`scissor_plus300meV_Ha` 0.0622901, `scissor_minus300meV_Ha` 0.0402405. The PBE legs use the 1e-10 Ha guard, because
their scissor of record is 0.

## 2. NaN gate: PASS on every leg

- **`gate_all`** (msi, env py, `--require-nc`): `cmp/nan_gate_all.txt` (0557a7f6) reads `OPTIC_NAN_CHECK PASS 91`. That
  is 78 text files plus 13 OPTIC.nc, read with h5py 3.16.0: the 11 legs plus the 2 VM reference legs.
- **Per leg at run time** (msi, `/usr/bin/python3`, text): `run/<leg>/nan_gate_<leg>.txt` reads `PASS 6` for all 11 legs.
- **Per leg on the Pi archive copies** (`tools/optic_nan_check.py` e0d17c33, aitf-venv h5py 3.16.0, `--require-nc`):
  `PASS 7` for each of the 11 msi legs and each of the 5 guarded VM legs (A3prod_gsr, A3prod_wfk, R, A3ref, A1ref). All
  16 at once: `PASS 112`. Records: `results/stage3/SA_SO4/msi_reruns_ar1083/nan_gate_legs_pi.txt` (5d952377) and
  `nan_gate_all_pi.json` (2c92ea57).
- **Inside the analysis:** each of the 32 optic_analysis and lin_lambda JSONs records its own gate as PASS 7 (6 text, 1 nc).

## 3. Rerun (i): PASS, by the acceptance fixed before the run

The rule is `NC_DECISIVE`: Anantha's full-precision rule of 26 Nov, accepted for SA_SO4 on 29 Nov
(`reports/decisions/2026-11-29_DECISIONS.md`, "New limits" (2)). Comparator record: `cmp/A3prod_1083_vs_vm.{json,txt}`
(a4d60904 / 6603da9e). The comparator is `tools/cmp_a3prod_1083.py` a8e8bdf6, the package's file.

- **OPTIC.nc `linopt_epsilon`** (msi 10.8.3 gsr leg vs s6 10.0.3 guarded wfk leg): max abs diff 6.76e-13, which is
  7.98e-14 of the max; per component the worst is 9.02e-14. The limit is 1.3e-7. ε_23, ε_13, ε_12 are 0.0 in both legs.
- **Text files:** worst 1.18e-7 of the file max (the 22 file). No token is above 1.3e-7, so here the as-written
  `VERDICT` is also PASS. `NC_DECISIVE` is PASS.
- **n and Δn from the comparator's OPTIC.nc:** within 2.6e-8 / 1.5e-8 at 532 nm, and within 4.4e-9 / 2.4e-9 at 1064 nm.
- **The same quantities through optic_analysis from the text files:** worst 1.0e-7 (1.003e-7, at 546 nm) against
  both the s6 gsr and wfk legs (`band_check_linear.json`, `rerun_i_vs_vm`, `rerun_i_vs_vm_wfk`). The V4-C limit is 1e-5.
- **Comparator tests:** 6 passed on the Pi archive on 29 Nov (aitf-venv, pytest basetemp in a scratch folder).

## 4. Analysis of record: method

- **Where it ran:** on msi, in a copy of the Pi archive (`analysis/stage_and_run.sh` → `analysis/run_analysis_msi.sh`)
  under msi:/data/runs/v4_reruns/SA_SO4_ana_20261129 (42 MB). msi was idle: no queued or running job, load 0.05.
  - Before the run, msi checked the data md5 against the archive MD5SUMS (143 msi files + 55 VM files):
    `DATA_MD5_OK 198`.
  - It ran at nice 19 with 1 BLAS thread. Each call took ≤ 0.54 s and ≤ 76,192 kB RSS.
- **Scripts:** `scripts/optic_analysis.py` f0726aba (it runs the NaN gate itself) and `tools/optic_nan_check.py`
  e0d17c33, staged beside it.
- **System info of record:** `stage_v4/nb6/SA_SO4/system_info.json` (c57af2eb), the nb6 tree the V4 inputs were made
  from. The structure is `stage_v4/nb6/SA_SO4/03_abinit_optics/gs.abi` (5c918425), identical to the s6 archive's
  `03_abinit_optics_final/gs.abi`.
- **NSCF of record:** nband 2008 with nbdbuf 184. The final `nscf_ibz_restart.abo` (s6 archive) has residm 9.998e-21,
  under tolwfr 1e-20, so bands 1–1824 are converged.
- **Symmetry:** spglib gives point group mmm (Pbcn), 8 rotations; spglib 2.8.0 on gs.abi gives space group 60
  (`spacegroup_check.txt` 39775566). The
  forbidden ε_23, ε_13, ε_12 are 0.0 of the largest component in every leg and at every point (msi and VM).
- **1550 nm:** comes from `analysis/lin_lambda.py`, byte-identical to SA_Cl's (73eb12e5). It calls optic_analysis.py's
  own `analyse()` with 1550 nm added. Its 1064 nm, 532 nm and static values equal the run of record exactly; the script
  checks this.
- **Independent check** (`analysis/indep_recheck.py`, Pi, numpy 1.26.4): √ of the linearly interpolated Re ε_ii from the
  linopt text reproduces every n and Δn of all 16 legs at the 5 points. The worst difference from optic_analysis is
  0.0, and every off-diagonal Re ε is 0.0. Record: `indep_recheck.{json,txt}` (db9556f8 / 7c99c8c5).
- **Outputs:** `results/stage3/SA_SO4/msi_reruns_ar1083/`, 146 files. `MD5SUMS` (36264de6) covers the other 145.
  - `MD5SUMS.out` (d8a77695) holds the 136 fetched files. Its md5 is the same on both ends.
  - Main files: `optic_hse_analysis.json` c6a6cf81, `optic_hse_lin1550.json` fdd0e08e, `bandscan_hse_compare.json`
    92247c60, `bandscan_pbe_compare.json` 2d374e85, `band_check_linear.{json,txt}` 66cca5a2 / 188d40f8,
    `geometry_label_check.txt` a968e238.

## 5. Linear optics at 6 × nocc (nband_sum 1824)

**Frame:** the Cartesian frame of the conventional cell, x ∥ a, y ∥ b, z ∥ c. The cell is a 9.6543, b 9.7591,
c 18.579 Å, in the CIF's Pbcn setting (space group 60; spglib gives the same standard symbol), point group mmm. Structure
from COD 2237608: Ravikumar, Pandiarajan & Athimoolam, Acta Cryst. E69 (2013) o596. ε is diagonal, so the principal axes
are a, b, c. The order is the same for every msi leg at every point: n_b (y) < n_a (x) < n_c (z).

All values are IPA with no local fields. Δn = n_max − n_min = n_c − n_b.

| Run (scissor) | Point (ħω) | n_b (y) | n_a (x) | n_c (z) | Δn |
|---|---|---|---|---|---|
| **hse, NC 0.0512653 Ha** | 1064 nm (1.16527 eV) | 1.64448 | 1.70375 | 1.78316 | **0.13867** |
| | 532 nm (2.33053 eV) | 1.66484 | 1.72970 | 1.82197 | **0.15714** |
| | 546 nm (2.27077 eV) | 1.66337 | 1.72782 | 1.81911 | **0.15574** |
| | 1550 nm (0.79990 eV) | 1.64116 | 1.69955 | 1.77702 | **0.13586** |
| | static (0.00816 eV) | 1.63826 | 1.69590 | 1.77171 | **0.13345** |

| Variant (nband_sum 1824) | Δn 1064 / 532 / 546 / 1550 nm / static | vs NC scissor at 1064 / 532 nm |
|---|---|---|
| hse −0.3 eV (0.0402405 Ha) | 0.14577 / 0.16776 / 0.16607 / 0.14248 / 0.13968 | +5.12 / +6.76 % |
| hse +0.3 eV (0.0622901 Ha) | 0.13231 / 0.14799 / 0.14681 / 0.12988 / 0.12779 | −4.59 / −5.82 % |
| pbe (guard 1e-10 Ha) | 0.18062 / 0.22829 / 0.22427 / 0.17425 / 0.16893 | +30.25 / +45.28 % |

- **Scissor sensitivity of Δn(1064):** +5.1 / −4.6 % for −/+0.3 eV. At 532 nm it is +6.8 / −5.8 %, and at static it is
  +4.7 / −4.2 %.
- **Re ε at the NC scissor:** at 1064 nm ε_xx 2.90276, ε_yy 2.70433, ε_zz 3.17965. At the lowest ω (ε∞, IPA) ε_xx
  2.87606, ε_yy 2.68388, ε_zz 3.13895. The largest Im ε_ii is 3.9e-3 at 1064 nm and 9.7e-3 at 532 nm.
- **Sources:** `optic_hse_analysis.json`, `optic_hse_lin1550.json`, `optic_hse_{plus,minus}300meV_analysis.json`,
  `optic_pbe_analysis.json` and their `_lin1550.json`, collected in `band_check_linear.json` (`values`).

## 6. Band convergence: PASS by the HANDOVER Stage-3 rule

**The criterion of record.** HANDOVER Stage 3: raise nband by ~1.3× until Re ε at 1064 and 532 nm changes by < 1 %.
This is the rule of Anantha's ruling 2A for SA_Cl (29 Nov 2026), with the last-step change quoted as the band
uncertainty. It is applied here as written, on the last step 1368 → 1824 (× 1.333, 4.5 → 6 × nocc 304), per Cartesian
component Re ε_ii.

| Point | xx | yy | zz | max (limit 1 %) | verdict |
|---|---|---|---|---|---|
| 1064 nm | +0.362 % | +0.427 % | +0.364 % | 0.427 % | PASS |
| 532 nm | +0.352 % | +0.418 % | +0.349 % | 0.418 % | PASS |

For information, the same step gives 0.430 % at static, 0.429 % at 1550 nm and 0.418 % at 546 nm.

**Verdict:** SA_SO4's linear optics are **band-converged at nband_sum 1824** by the HANDOVER rule. SA_SO4 meets the rule,
so ruling 2A's rule is applied, not stretched.

**Band uncertainty** (the change of Δn over 1368 → 1824): −0.00027 at 1064 nm, −0.00030 at 532 nm, −0.00029 at 546 nm,
−0.00026 at 1550 nm and −0.00026 at static. Every n rises by 0.00304–0.00351 over that step.

| nband_sum (× nocc) | n(1064) b / a / c | Δn 1064 | Δn 532 | Δn 1550 | Δn static | ε∞ b / a / c (principal) |
|---|---|---|---|---|---|---|
| 732 (2.4) | 1.61345 / 1.67768 / 1.75768 | 0.14423 | 0.16288 | 0.14139 | 0.13895 | 2.5829 / 2.7881 / 3.0488 |
| 912 (3) | 1.62851 / 1.69052 / 1.77065 | 0.14214 | 0.16068 | 0.13931 | 0.13689 | 2.6317 / 2.8312 / 3.0945 |
| 1368 (4.5) | 1.64098 / 1.70067 / 1.77992 | 0.13894 | 0.15743 | 0.13613 | 0.13371 | 2.6724 / 2.8656 / 3.1274 |
| 1824 (6) | 1.64448 / 1.70375 / 1.78316 | 0.13867 | 0.15714 | 0.13586 | 0.13345 | 2.6839 / 2.8761 / 3.1389 |

**For information only: the V4 draft §5 limits.** These are the limits of `reports/V4_PLAN_DRAFT_2026-11-17.md`,
"proposed, to be confirmed by Anantha". They were never confirmed and were not adopted (ruling 2A). On the last doubling,
912 → 1824, they would fail all 7 checks:

| Point | ΔΔn (limit 0.002) | max \|Δn_i\| (limit 0.003) |
|---|---|---|
| 1064 nm | −0.00346 | 0.01597 |
| 532 nm | −0.00354 | 0.01582 |
| static | −0.00344 | 0.01602 |

ε∞ changes by 1.985 % (limit 0.5 %).

The per-step changes shrink: ΔΔn(1064) is −0.00210 (732 → 912), −0.00319 (912 → 1368) and −0.00027 (1368 → 1824). Δn
falls with bands and every n rises, as for SA_Cl.

**PBE guard scan (information):** Δn(1064) 0.18665 / 0.18430 / 0.18095 / 0.18062 at 732 / 912 / 1368 / 1824. Over
1368 → 1824 the largest change of Re ε_ii is 0.402 % (1064 nm) and 0.386 % (532 nm), also under 1 %.

Source: `band_check_linear.{json,txt}` (66cca5a2 / 188d40f8). optic_analysis.py's own `--compare --series bands` prints
its PLAN 6.3 band verdict as n/a, because that verdict is for χ(2) and SA_SO4 is centrosymmetric
(`bandscan_hse_compare.txt`).

## 7. Comparison with the 10.0.3 VM legs (s6, 456 bands, guard)

- The guarded VM legs A3prod_gsr, A3prod_wfk, A3ref and A1ref give the same n and Δn as the protocol of record R:
  0.0 difference at all 5 points (`vm_routes_vs_R`). Their Re ε_ii text blocks differ from R's by at most 1.0e-6
  (one unit of the last printed digit; `indep_recheck.json`), but not in the rows used at those points.
- The msi (i) leg (10.8.3) differs from them by at most 1.0e-7 (1.003e-7).
- Δn at 456 bands, PBE: 0.19610 (1064 nm), 0.24694 (532), 0.18927 (1550), 0.18358 (static).
- PBE 456 → 1824 (1.5× → 6× nocc, the same 10.8.3 binary): ΔΔn(1064) −0.01548, n_i up to +0.15689. The 456-band V4-C
  point is a route check, not a converged value.
- No earlier SA_SO4 Δn row exists in `results/summary.csv`. Its SA_SO4 rows are gaps, structure, PySCF and NC-recipe
  rows only (checked 29 Nov).

## 8. SHG and the go/no-go table

- **No SHG here.** SA_SO4 is centrosymmetric: Pbcn, point group mmm (HANDOVER role: "gap + birefringence only"). So
  χ(2) ≡ 0 by symmetry; that follows from the point group and is not a computed value. These legs are linear only.
- **Δn(1064) and Δn(532)** are in `rows_candidate.csv` under the names `scripts/gonogo_table.py` reads for SA_SO4:
  `Delta_n_1064nm_v4_ar1083` 0.13867 and `Delta_n_532nm_v4_ar1083` 0.15714.
  - A `--no-write` run of the builder finds both cells as PENDING-APPEND from this file.
  - Its JSON recomputation passes: 0.13867425 and 0.15713830 from `optic_hse_analysis.json` c6a6cf81.
- **Still missing for SA_SO4's table row:** ε∞ with local fields (Q2 on rit-hpc). That is the addendum of decision Q5;
  it does not block the issue.

## 9. Geometry label

`analysis/geometry_label_check.py` (byte-identical to SA_Cl's) compares the optics gs.abi with
`results/stage1/SA_SO4/relax_fixedcell.out`:

- **Cell:** within 1.74e-5 Å (print rounding).
- **Final positions:** within 0 Å.
- **The two vc-relax segment files** (`vc_relax_c2_r5_seg0.out`, `vc_relax_c3_s1_seg0.out`) differ by 0.265 / 0.260 Å
  in the cell, with V ratio 0.978.

The rows therefore say "PBE+D3(BJ) fixed-cell relaxed geometry at the X-ray cell". Record: `geometry_label_check.txt`.

## 10. Candidate rows

`rows_candidate.csv` (8bc9f2a1) holds 6 rows with summary.csv's header and column order, CRLF.

- **git_commit** is 864d6d0, the current HEAD. The date is 2026-11-29.
- **No row is PENDING:** the HANDOVER rule passes, so no owner ruling is needed.
- **No (system, quantity) duplicates,** within the file or against summary.csv (543 lines).
- **Each note** starts "BAND-CONVERGED by the HANDOVER Stage-3 rule ..." and gives the band uncertainty at that row's
  own point.

| quantity | value | unit |
|---|---|---|
| Delta_n_1064nm_v4_ar1083 | 0.13867 | - |
| Delta_n_532nm_v4_ar1083 | 0.15714 | - |
| Delta_n_1550nm_v4_ar1083 | 0.13586 | - |
| Delta_n_static_IPA_v4_ar1083 | 0.13345 | - |
| Delta_n_1064nm_scissor_sensitivity_v4_ar1083 | +5.1/-4.6 | % |
| nband_sum_scan_abs_change_Delta_n_1064nm_912_1824_v4_ar1083 | -0.00346 | - |

`python3 tools/append_rows.py validation/v4/SA_SO4/msi_reruns_20261129/rows_candidate.csv` (dry run) printed
`6 rows OK for append (dry run)`. summary.csv was unchanged (md5 07eabf37 before and after).

The rows were built by `analysis/make_rows_candidate.py` (f3a95f9d) from `band_check_linear.json` 66cca5a2.

**Verifier fix (29 Nov, ~12:50 IST).** The first build (generator d691ed7b, rows 305bca46) put a `;` inside the
parentheses of the band flag. `scripts/gonogo_table.py` reads the flags with `BAND-CONVERGED by[^;]*` and
`band uncertainty [^;]*`, so GONOGO_TABLE.csv showed them cut mid-parenthesis ("... limit 1 %" and
"(1368 -> 1824, 532 nm"). Those two `;` are now `,`. Only the note text changed: values, units, sources, date and
git_commit are byte-identical. The dry run again printed `6 rows OK for append (dry run)`, and summary.csv is
unchanged (07eabf37).
