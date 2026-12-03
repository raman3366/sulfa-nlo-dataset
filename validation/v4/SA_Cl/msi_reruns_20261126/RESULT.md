# SA_Cl V4: msi ABINIT 10.8.3 optic reruns — result and analysis of record (linear optics)

Written 27 Nov 2026 (track B). Nothing was committed, nothing was appended to `results/summary.csv`, and no queue,
VM or pinned file was touched. The rows for the lead are in `rows_candidate.csv`.

## 1. Data of record

- **Archive:** `/root/sulfa-nlo-archive/msi/v4_reruns/SA_Cl/` (original machine path msi:/data/runs/v4_reruns/SA_Cl).
  - `MD5SUMS` md5 ac09f39d, 153 files. `md5sum -c` passed on the Pi on 27 Nov.
  - `queue/MD5SUMS` md5 422ad093, 92 files, also passed.
- **Inputs:** the 8 optic inputs equal the package's `inputs/INPUTS_MD5.txt`. Each one differs from `optic_hse.in` only
  in `scissor` or `nband_sum`.
- **All 8 legs:** 10.8.3 optic (binary c038e3cd) on 1 rank, rc 0, "Calculation completed".

| Leg | nband_sum | scissor (Ha) | wall (m:s) | max RSS (kB) |
|---|---|---|---|---|
| optic_A3prod_gsr (i) | 408 | 1.0E-10 (guard) | 0:48.68 | 2,772,268 |
| optic_hse | 1632 | 0.0512690 | 12:38.11 | 2,772,328 |
| optic_pbe | 1632 | 1.0E-10 (guard) | 12:37.76 | 2,772,664 |
| optic_hse_plus300meV | 1632 | 0.0622938 | 12:37.77 | 2,772,048 |
| optic_hse_minus300meV | 1632 | 0.0402442 | 12:37.77 | 2,772,404 |
| optic_hse_nbs1224 | 1224 | 0.0512690 | 7:07.25 | 2,772,500 |
| optic_hse_nbs816 | 816 | 0.0512690 | 3:10.47 | 2,772,496 |
| optic_hse_nbs656 | 656 | 0.0512690 | 2:03.51 | 2,772,492 |

- **NaN gate:** `cmp/nan_gate_all.txt` reads `OPTIC_NAN_CHECK PASS 70`. Every per-root gate inside the analysis also
  passed: 7 of 7 files, OPTIC.nc read with h5py.

## 2. Rerun (i): PASS, by the acceptance fixed before the run

The rule is `NC_DECISIVE`, chosen by Anantha on 26 Nov at ~11:30 IST (SUBMIT.md, "Acceptance for (i)").

Comparator record: `cmp/A3prod_1083_vs_vm.{json,txt}` (md5 6a27a02b / 0f979e93).

- **OPTIC.nc `linopt_epsilon`:** max abs diff 3.99e-13, which is 5.25e-14 of the max. The limit is 1.3e-7.
- **Text files:** worst 8.93e-7 of the file max. All 5 tokens above 1.3e-7 are within one unit of the last printed
  digit.
  - So `VERDICT` (as written) is FAIL, as SUBMIT.md open question 1 foresaw. It does not decide.
  - `NC_DECISIVE` is PASS.
- **n and Δn, from the comparator's OPTIC.nc:** within 2.5e-8 / 1.7e-8 at 532/1064/1550 nm and static.
- **The same quantities, through optic_analysis from the text files:** within 9.6e-8 (`band_check_linear.json`,
  `rerun_i_vs_vm`).
- Both are inside the V4-C limit of 1e-5.

## 3. Analysis of record: method

- **Where it ran:** on msi, in a copy of the Pi archive (`analysis/stage_and_run.sh` → `analysis/run_analysis_msi.sh`)
  under msi:/data/runs/v4_reruns/SA_Cl_ana_20261127 (31 MB).
  - The data md5 were checked against the archive MD5SUMS on msi before the run: 159 files.
  - It ran at nice 19 with 1 BLAS thread, beside the running PySCF job. Each call took ≤ 1.13 s and ≤ 76 MB RSS.
- **Scripts:** `scripts/optic_analysis.py` f0726aba, which runs the NaN gate itself, with `tools/optic_nan_check.py`
  e0d17c33 staged beside it.
- **System info of record:** `stage_v4/nb6/SA_Cl/system_info.json` (97b2a374), the nb6 tree the V4 inputs were made
  from.
  - Its `frame` block is identical to that of `systems/SA_Cl/system_info.json`.
  - The structure is `stage_v4/nb6/SA_Cl/03_abinit_optics/gs.abi` (1a455a19). It is identical to the s3 archive's gs.abi.
- **Symmetry:** spglib gives point group mmm (Pccn) with 8 rotations. The forbidden ε_23, ε_13, ε_12 are ≤ 1.9e-28 of
  the largest component in every msi leg and ≤ 3.8e-28 in every VM leg.
- **1550 nm:** optic_analysis.py reports n only at 1064, 532 and 546 nm and static. 1550 nm comes from
  `analysis/lin_lambda.py`.
  - It loads the same script (md5 checked), adds 1550 to its `LAMBDA_N` and calls the script's own `analyse()`.
  - Its 1064/532/static values equal the run of record exactly.
- **Check:** an independent recomputation from the linopt text (Pi numpy, √ of the interpolated Re ε_ii at 1064 nm)
  reproduces every n and Δn of the band scan to 5 decimals.
- **Outputs:** `results/stage3/SA_Cl/msi_reruns_ar1083/`, 112 files, `MD5SUMS` md5 2fdaa5d5.
  - `MD5SUMS.out` (581cb9a8) holds the 108 fetched files, and its md5 is the same on both ends.
  - Main files: `optic_hse_analysis.json` e85efcea, `optic_hse_lin1550.json` e63f13d2,
    `bandscan_hse_compare.json` fb1a6c66, `band_check_linear.{json,txt}` 9be6ec74 / 0fd00dbb,
    `geometry_label_check.txt` e8405e61.

## 4. Linear optics at 6 × nocc (nband_sum 1632)

**Frame:** the Cartesian frame of the conventional cell, x ∥ a, y ∥ b, z ∥ c (a 7.4608, b 7.7278, c 31.694 Å: the CIF's
Pbnb setting of space group 56, spglib standard symbol Pccn; mmm). a, b, c are the CIF axes, not the Pccn standard ones.
ε is diagonal, so the principal axes are a, b, c. The order is the same at every wavelength, band count and scissor:
n_b < n_c < n_a.

All values are IPA with no local fields. Δn = n_max − n_min = n_a − n_b.

| Run (scissor) | Point | n_b (y) | n_c (z) | n_a (x) | Δn |
|---|---|---|---|---|---|
| **hse, NC 0.0512690 Ha** | 1064 nm | 1.57898 | 1.75360 | 1.78589 | **0.20690** |
| | 532 nm | 1.59570 | 1.79089 | 1.82413 | **0.22843** |
| | 1550 nm | 1.57622 | 1.74770 | 1.77981 | **0.20359** |
| | static (0.00816 eV) | 1.57380 | 1.74259 | 1.77454 | **0.20073** |
| hse −0.3 eV (0.0402442) | 1064 / 532 / 1550 / static | | | | 0.21585 / 0.24127 / 0.21200 / 0.20871 |
| hse +0.3 eV (0.0622938) | 1064 / 532 / 1550 / static | | | | 0.19879 / 0.21724 / 0.19591 / 0.19343 |
| pbe (guard 1e-10 Ha) | 1064 / 532 / 1550 / static | | | | 0.25869 / 0.31182 / 0.25145 / 0.24540 |

- **Scissor sensitivity of Δn(1064):** +4.3 / −3.9 % for −/+0.3 eV. At 532 nm it is +5.6 / −4.9 %.
- **ε∞ at the NC scissor (lowest ω):** ε_xx 3.14898, ε_yy 2.47686, ε_zz 3.03661.

## 5. Band convergence: FAIL by the plan's criterion

**The criterion.** PLAN §6.2 asks that SA_Cl's Re ε, n and Δn meet §6.3. The band criterion written for SA_Cl's
6 × nocc scan is in `reports/V4_PLAN_DRAFT_2026-11-17.md` §5:
- over the last doubling, 3 × → 6 × nocc (816 → 1632, nocc 272), |ΔΔn| < 0.002 and |Δn_i| < 0.003 at 532 nm,
  1064 nm and static;
- and ε∞ changes by < 0.5 %;
- if it fails, the result is reported, and more bands is Anantha's decision.

The draft marks this criterion "proposed, to be confirmed by Anantha". A grep of PROGRESS.md and reports/ found no
recorded confirmation. It is applied here as written.

The §6.3 band line for SHG (max|d| < 5 %) does not apply, because SA_Cl is centrosymmetric. `optic_analysis.py
--compare --series bands` prints that verdict as n/a.

| nband_sum (× nocc) | n(1064) b / c / a | Δn 1064 | Δn 532 | Δn 1550 | Δn static | ε∞ b / c / a |
|---|---|---|---|---|---|---|
| 656 (2.4) | 1.54296 / 1.72956 / 1.76459 | 0.22163 | 0.24330 | 0.21829 | 0.21542 | 2.3646 / 2.9530 / 3.0735 |
| 816 (3) | 1.56097 / 1.74234 / 1.77641 | 0.21543 | 0.23701 | 0.21211 | 0.20925 | 2.4204 / 2.9973 / 3.1152 |
| 1224 (4.5) | 1.57508 / 1.75102 / 1.78358 | 0.20851 | 0.23005 | 0.20519 | 0.20234 | 2.4645 / 3.0276 / 3.1408 |
| 1632 (6) | 1.57898 / 1.75360 / 1.78589 | 0.20690 | 0.22843 | 0.20359 | 0.20073 | 2.4769 / 3.0366 / 3.1490 |

**Last doubling, 816 → 1632:** all 7 checks fail.

| Point | ΔΔn (limit 0.002) | max \|Δn_i\| (limit 0.003) |
|---|---|---|
| 1064 nm | −0.00853 | 0.01801 |
| 532 nm | −0.00857 | 0.01788 |
| static | −0.00852 | 0.01805 |

ε∞ changes by 2.33 % (limit 0.5 %).

**Verdict:** SA_Cl's linear optics are **not band-converged** at nband_sum 1632 by this criterion.

**For information only:**
- 1224 → 1632, a 1.33× step and not a doubling: ΔΔn −0.00160 / −0.00162 / −0.00160 (1064 / 532 / static), n_i up to
  0.00392, ε∞ (lowest ω) 0.49997 %.
- The per-408-band steps shrink: 816 → 1224 gives ΔΔn(1064) −0.00693 and n_i up to 0.01410; 1224 → 1632 gives −0.00160
  and 0.00391.
- Δn falls monotonically with bands, and every n rises.
- For comparison only (different system and route): SA_H2PO4's PBE nb14 scan from 6 × to 14 × nocc (552 → 1288)
  moved Δn(1064) by −0.0007 and n by ≤ 0.0034 (`results/conv/nb14/SA_H2PO4/compare_bands.json`).

**What follows.** More bands needs a new IBZ NSCF with nband > 1796 plus a wfk_ddk run. The last one took 64.7 h of job
time on s3. Whether to run it is Anantha's decision (V4 draft §5). Nothing was started.

**Not tested by this package:** PLAN §6.2 also asks for SA_Cl's k and ecut convergence. None is on record for SA_Cl;
those tests exist for KDP_c and SA_H2PO4 only.

## 6. Comparison with 10.0.3

- **No earlier SA_Cl 10.0.3 production optics exist.**
  - The 724-band chain of 31 Oct–1 Nov was cancelled during its IBZ NSCF (PROGRESS l.210).
  - `r1_final` and `r3_final` hold only optic inputs.
  - No other SA_Cl linopt file is in the archive.
- **The guarded V4 VM legs (10.0.3, s3, nband_sum 408, scissor 1e-10 Ha)** were analysed the same way (`vm_optic_*`).
  - A3prod_gsr, A3prod_wfk, A3ref and A1ref equal the protocol of record R to ≤ 4.4e-16 in n and Δn.
  - The msi (i) leg (10.8.3) equals them to 9.6e-8.
  - Δn at 408 bands, PBE: 0.27814 (1064 nm), 0.33508 (532), 0.27035 (1550), 0.26383 (static).
- **PBE 408 → 1632 (1.5 × → 6 × nocc, the same 10.8.3 binary):** ΔΔn(1064) −0.01945, n_i up to +0.166. The 408-band
  V4-C point is a route check, not a converged value.

## 7. SHG and the go/no-go table

- **No SHG here.** These legs are linear only.
- **SA_Cl is centrosymmetric.** spglib on gs.abi gives Pccn, point group mmm; HANDOVER calls it Pbnb, and both are
  space group 56 (Pbnb is the CIF's setting, Pccn the standard symbol; the axes a, b, c used here are the CIF's). So
  χ(2) ≡ 0 by symmetry. HANDOVER's role for it is "gap + birefringence only".
  - No SHG record for SA_Cl exists in summary.csv, and none is needed.
  - Its max|d_ij| and powder SHG × KDP entries in the table are zero by symmetry. That is a statement from the point
    group, not a computed value.
- **Δn(1064) and Δn(532):** now in `rows_candidate.csv`, labelled NOT band-converged.
- **Still missing for SA_Cl's table row:**
  1. **The HSE gap in table form.** summary.csv has only the Γ-point NC rows (E_gap_Gamma_PBE_NC 3.7667, HSE06_NC
     5.1618, Delta_HSE_NC 1.3951 eV), the PBE band-edge gap 3.7704 eV (row 58) and scissor_NC. There is no
     `E_gap_HSE06_estimate` row from the 16 Nov §1 recipe (band edges + NC−US at Γ + Δ_HSE^NC).
     - The V4 IBZ NSCF's ABINIT PBE gap on k_opt (a V4 draft by-product) is not recorded either.
  2. **The UV edge.** No UV-edge row exists for any system, so this is presumably the table step.
  3. **The band-convergence decision** of §5: more bands, or report 1632 with the stated band change.

## 8. Reviewer note: "vc-relaxed" label in summary.csv l.133–141

**The label is wrong.** These rows (and the same template elsewhere) say "PBE+D3(BJ) vc-relaxed geometry". The optics
geometry is the **fixed-cell PBE+D3(BJ) relaxation at the X-ray cell** (`results/stage1/<ID>/relax_fixedcell.out`), as
system_info's `geometry_per_stage` says for 03_abinit_optics and 05_abinit_dfpt_eps.

**Check** (`analysis/geometry_label_check.py`, output `results/stage3/SA_Cl/msi_reruns_ar1083/geometry_label_check.txt`).
Each optics gs.abi was compared with both relaxations:

| Salt | gs.abi vs relax_fixedcell.out | gs.abi vs vc_relax.out |
|---|---|---|
| SA_ClO4 | cell within 1.8e-5 Å (print rounding), final positions within 5e-16 Å | cell off by 0.057 Å, V ratio 0.99203 |
| SA_H2PO4 | cell within 3.9e-5 Å, positions within 0 Å | cell off by 0.134 Å, V 0.98496 |
| SA_Cl (V4) | cell within 7.0e-5 Å, positions within 0 Å | cell off by 0.585 Å, V 0.96700 |

- The archived production gs.abi of SA_ClO4 (r1_c3rit_final) and SA_H2PO4 (r3-final-20261115) are identical to the repo
  copies.
- SA_ClO4's option-A gs.abi (`stage_a/nb22`) is the same structure.

**Affected rows:** all 30 rows that carry the label.
- Lines 131–142: SA_ClO4 and SA_H2PO4 production; the reviewer's 133–141 lie inside this range.
- Lines 169–175 and 195–196: SA_H2PO4 production_ar1083.
- Lines 323–331: SA_ClO4 a8_ar1083.

**Source of the label:** the templates in `scripts/salt_production_rows.py` l.80 and `validation/optic1083/a8/w2/a9_rows.py`.

summary.csv was not edited. Under its append-only practice, the correction would be a lead decision, for example a
correction row or note. The SA_Cl candidate rows use the correct label.

## 9. Verifier fixes (27 Nov 2026)

- `analysis/make_rows_candidate.py` (now md5 d8ce3697) and `rows_candidate.csv` regenerated with it (now md5 d553d09d;
  was 23849ee5). Values, units and sources are unchanged. Three text changes:
  - the frame states the cell lengths and the setting: "a 7.4608, b 7.7278, c 31.694 A, the CIF's Pbnb setting of
    space group 56, spglib standard symbol Pccn" (read from the analysis JSON frame and `structures/expected_cells.csv`);
  - rows 1-5 start their note with "NOT BAND-CONVERGED (...)", as the SA_ClO4 option-A rows do;
  - the band-scan row gives the 1224 -> 1632 ε∞ change as 0.49997 %, not "0.50 %".
- `git_commit` is still the placeholder 0e79457: regenerate with `--commit <sha of the commit that adds the outputs>`
  before appending.
