# Independent verification: KDP_b_ice expedge e712 (item 1.9 (d), option A, E_exp 7.12 eV), 25 Nov 2026

**Verdict: PASS.** I recomputed every key number from the raw optic outputs and got the same values. The proposed rows
`final_rows_KDP_b.csv` are byte-identical when regenerated from my own merge and analysis. I found no discrepancy that
affects a reported number. The minor points are listed at the end.

Nothing was appended to `results/summary.csv`, nothing was committed or pushed, and no VM was touched. None of the files of
the first analysis were changed. My own outputs are in `verify_20261125/` (see `verify_20261125/MD5SUMS`).

The work ran on msi in `/data/runs/kdpb_verify_20261124`, with nice 10, one core and `OPENBLAS_NUM_THREADS=1`. Each step
took under 0.3 s and peaked at under 50 MB RSS. It used only the raw archive, not the intermediate files of the first analysis.

## 1. Raw data
- **Source:** `/root/sulfa-nlo-archive/skdt2/s5/final_20261124/runs/ar1083/KDP_b_ice/expedge_ar1083_e712`. It holds
  83 files, and the file set equals the snapshot's MD5SUMS list for that folder.
- **Snapshot checks:** `md5sum -c` passes for all 83 files on the Pi and again for the copies on msi. The snapshot
  `MD5SUMS` equals `MD5SUMS.vm`. The waiter log shows `SNAPSHOT_OK s5 1652 files`.
- **Queue and copy-check records:** the 223 MD5SUMS lines for the 9 queue folders, `OPT1083CHK-s5` and
  `runs/validation/optic1083_s5` also check OK.
- **Inputs:** the 9 inputs, `scissor_expedge.json` and `INPUTS_MD5.txt` are byte-equal to
  `validation/kdpb_expedge_s5/inputs/e712/` and to the copies in `results/stage3/KDP_b_ice/expedge_ar1083/`.
- **Jobs (`queue/*/status.json`):** all 10 have state done, rc 0, 1 attempt and 0 restarts, and the only events are
  submitted, started and ended.
  - `OPT1083CHK-s5` ran 20 Nov 04:32:38-04:51:22Z.
  - lin11/22/33/23/13/12 and shg123 ran 20 Nov 04:51:22-07:20:16Z.
  - shg213 and shg312 ran 24 Nov 05:10:43-07:58:21Z.
- **run_meta:** every file shows optic md5 c038e3cd and the input md5 of `INPUTS_MD5.txt`.
- **Logs:** every log has `.Version 10.8.3 of OPTIC`, scissor 5.30881e-2 Ha, "Calculation completed" once, and no
  WARNING or ERROR. The SHG logs show nkpt,mband 125/968.
- **Output headers:** every ChiTot and linopt header shows scissors shift 5.308810E-02 Ha and broadening 2.0e-3 Ha.
- **Copy check:** `runs/validation/optic1083_s5/compare_s5.txt` ends with `COMPARE_S5 PASS`.
- **EVK files:** the snapshot's `evk/KDP_b_ice/MD5SUMS.archive` lists the same 4 md5 as
  `validation/optic1083/p6/archive_md5_kdpb.txt`, and the snapshot GSR (ac236409) matches. The 3 EVK files themselves
  (>50 MB) stay on the s5 disk. I could not re-hash them, because the VM is stopped and was not touched.

## 2. Scissor and E_exp
- **Plan value:** `validation/kdpb_expedge_s5/README.md` §1 records the lead's decision of 20 Nov: option A, E_exp
  7.12 eV, scissor 0.0530881 Ha (1.4446 eV). PROGRESS 2026-11-20 04:55 IST says the same.
- **Recomputed from the stage-2 sources** (md5 as in the scissor file: `band_edges.json` 8911c0e3, `scissor.json`
  f93f5b26, `scissor_nc.json` 0fc2dfa5):
  - E_g^ABINIT = 5.6511 − (−0.0243) = 5.6754 eV.
  - Scissor = 7.12 − 5.6754 = 1.4446 eV = 0.0530881 Ha (0.05308807 before rounding).
  - US route: 1.7936 + (7.12 − 7.469) = 1.4446 eV.
- **The run used it:** the inputs, logs, output headers and the JSON `optic_parameters.scissor` all show 0.0530881. The
  rows' level_of_theory reads "scissor 0.0530881 Ha (1.4446 eV; optic gap at E_exp 7.12 eV)".

## 3. Recomputation
**(a) Project scripts.** I wrote my own merge (`verify_20261125/verify_merge.sh`, shell `cp -p` plus md5 per file)
instead of using `merge_kdpb_expedge.py`. Then I ran `scripts/optic_analysis.py` (564aafe4) with the same arguments.
- My JSON equals `results/stage3/KDP_b_ice/expedge_ar1083/optic_expedge_analysis.json` field by field. The only
  difference is the `dir` path.
- The text output differs only in its first line, which holds the path.
- Route (R+AR)/2, chi_scale 0.5, optic 10.8.3; point group 222 (P2_12_12_1); nband_sum 880; k 5x5x5.

**(b) My own numpy code.** `verify_20261125/indep_kdpb.py` reads the raw, unmerged per-job files.
- Method: d = 0.5 × chi / 2. Values are linearly interpolated at 1239.84198/λ eV; static is the first row. The unit
  ratio 4π/0.3 is checked. Δn comes from the eigenvalues of Re eps in linopt.
- Results: identical to (a) at every printed digit.

| quantity | recomputed (raw, own code) | final_rows_KDP_b.csv / JSON |
|---|---|---|
| d36, 1064 nm (pm/V) | 0.459458 (+5.09e-3 i) | 0.4595 |
| d36, 1550 nm (pm/V) | 0.441406 | 0.4414 |
| d36, lowest omega 0.008163 eV (pm/V) | 0.426247 | 0.4262 |
| d14 / d25 at 1064 nm | 0.453061 / 0.448423 | 0.4531 / 0.4484 |
| d14 / d25 at 1550 nm | 0.435422 / 0.430893 | 0.4354 / 0.4309 |
| d14 / d25 at the lowest omega | 0.420586 / 0.416151 | 0.4206 / 0.4162 |
| Δn, 1064 nm (n 1.52311 1.56227 1.56234) | 0.039222 | 0.03922 |
| Δn, 532 nm (n 1.53229 1.57226 1.57232) | 0.040023 | 0.04002 |
| \|d36\|/0.39 at 1064 nm | 1.17817 | 1.178 |
| Kleinman spread d14/d25/d36 at the lowest omega | 2.37 % | 2.4 % |

Off-diagonal eps is exactly 0 at both wavelengths.

**(c) Plan §3, |(R+AR) − 2R| / max|2R|.** I computed it from OPTIC.nc with my own h5py code, and the project's
`validation/optic1083/reruns/check_rerun.py` (317c0a9b, run by me on the raw dir) gives the same result. Plan checks
PASS and consistency OK, 3/3.

| job | at omega = 0 (decides; limit 0.4 %) | at E1 = 0.008163 eV | ChiTot text vs OPTIC.nc full |
|---|---|---|---|
| shg123 | 0.0079 % | 0.193 % | 1.1e-7 |
| shg213 | 0.0080 % | 0.194 % | 9.7e-8 |
| shg312 | 0.0080 % | 0.193 % | 1.3e-7 |

In `indep_kdpb.txt`, "w1 0.008163 Ha" is a label slip in my print: wmesh is in eV, and it matches the text energy grid
within 2e-5.

## 4. Rows, format and frame
- **Rows regenerated:** `scripts/expedge_rows.py` (422d1e8c), run on my JSON with the arguments of the first analysis, gives
  `verify_20261125/verify_rows_KDP_b.csv`. Its md5 is 5f46f29d, byte-identical to `final_rows_KDP_b.csv`.
- **Column format against the summary.csv KDP_a/KDP_c `_expedge_RAR2` rows (253-262):**
  - 9 columns, in the header order.
  - The same 5 quantity names, in the same order as KDP_c.
  - Units pm/V and "-"; values to 4 decimals (d) and 5 decimals (Δn).
  - CSV quoting from csv.writer; CRLF line ends, as rows 253-262 (summary.csv ends in CRLF); ASCII only.
  - No (system, quantity) key already exists in summary.csv.
- **Extended script against the original:** the extended script and HEAD (6ef4a442) both regenerate rows 253-262 at
  fab8034 as f3e9924f, byte-equal to summary.csv rows 253-262. The git diff only adds code: the docstring, `kdpb_rows()`
  and one early `continue` for KDP_b_ice.
- **Frame:**
  - The rows say "KDP tetragonal frame = calculation frame (P2_12_12_1 ice-rule model)", the same wording as the KDP_b
    production_ar1083 rows 197-202.
  - `system_info.json` gives calc lattice = conventional lattice = diag(7.4521, 7.4521, 6.974) Å and model frame
    "Cartesian x‖a, y‖b, z‖c of the tetragonal cell".
  - `kdp_models.json` gives KDP_b_ice R = identity; the JSON records R = 1 with `R_matches_kdp_models_json` true, and
    `kdpb_rows()` stops otherwise.
  - With R = 1, d36 = d_zxy, d14 = d_xyz and d25 = d_yxz in that frame.

## 5. Merge bytes
- `MERGE_MAP_optic_expedge.tsv` (45 lines) equals my independent merge map line for line (sorted).
- Every source md5 in it is in the snapshot MD5SUMS.
- The merged files of the first analysis on msi (`/data/runs/kdpb_expedge_20261124/results/stage3/KDP_b_ice/expedge_ar1083`)
  pass `md5sum -c` against the map, read-only. No bytes changed.

## 6. Comparisons in the report (recomputed from the JSONs)
- **Against production_ar1083:** d36 +9.75 / +9.51 / +9.31 % (1064 / 1550 / lowest), Δn +1.89 / +1.98 %.
- **KDP_b / KDP_c d36:** 0.8673 / 0.8682 / 0.8691.
- **KDP_b / KDP_a d36:** 1.2990 / 1.2913 / 1.2849.
- **Δn KDP_b / KDP_c:** 0.7913 / 0.7884 for expedge, and 0.7991 / 0.7968 for production_ar1083.
- **Expedge / P7 −0.3 eV run:** d14, d25 and d36 at the three frequencies are 1.00139-1.00148. Δn is 1.00026 / 1.00028.
- **Scissor difference:** 0.000158 Ha (4.30 meV).
- **Benchmarks:** d36(1064) is 12.06 % above 0.41 (production 2.11 %). Δn(532) is −4.71 % against 0.042.
- **Settings check:** KDP_c has nocc 40, nband_sum 440 and k 6x6x6.

## 7. Minor points (no effect on numbers)
1. **Hostname note is wrong.** The report says the run_meta hostname is the FQDN on 20 Nov and the short name on
   24 Nov. In fact only shg213 has the short name `snlo-s5`. shg312, which also ran on 24 Nov, has the FQDN. This is
   cosmetic.
2. **Stale source status in a row note.** The d36_1064nm note carries the pre-decision `E_exp_source_status` ("Which
   E_exp applies to model (b) is NOT fixed ... Lead/Anantha's choice"). The note does say that this was written before
   the decision. The scissor file's `plan` field still says item 1.9 (a), not (d); it does not reach the rows. The lead
   may want to shorten the note before appending.
3. **Placeholders.** The rows carry `COMMIT_TBD` and the date 2026-11-24. Regenerate them after the commit, as the
   first analysis says.
4. **OPTIC.nc check not inside optic_analysis.** The merged root has no `optic_expedge_OPTIC.nc`, so `optic_analysis.py`
   ran with `optic_nc: null`. The text-vs-OPTIC.nc consistency is therefore covered only per job, by `check_rerun.py`
   (§3c). This matches the SA_NO3 precedent.
5. **EVK not re-hashed.** The 3 EVK files on the s5 disk could not be re-hashed (VM stopped). The evidence that they are
   unchanged is the staging md5 (STAGE_S5_OK), the matching `MD5SUMS.archive`, and the constant expedge / −0.3 eV ratio
   across the 20 Nov and 24 Nov jobs.
