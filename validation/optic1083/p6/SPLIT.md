# P6/P7: KDP_b_ice optic, one job per component (10.8.3, do_antiresonant .FALSE.)

Plan `reports/PLAN_2026-11-16_decisions.md` §2 P6/P7: KDP_b optic_pbe, then hse/±300 at its NC scissor, on piserver,
11.2/12.2 GB peak, run alone, **one job per component** (optic has no checkpoint; piserver power was marginal then — resolved 21 Nov 2026: official 27 W supply, 5 A, stress test passed; all 4 cores may be used). Lead,
16 Nov ~19:20 IST: production component lists. Prepared 16 Nov 2026 ~19:20–20:00 IST.

## Split

- Source inputs: `results/stage3/KDP_b_ice/production/optic_{pbe,hse,hse_plus300meV,hse_minus300meV}.in` (nband_sum 880;
  6 linear 11,22,33,23,13,12; 18 SHG). Generator: `scripts/make_ar1083_inputs.py p6` (pbe, scissor 0) and `p7` (hse
  0.0642709, +300 0.0752957, −300 0.0532461 Ha from `results/stage2/KDP_b_ice/scissor_nc.json`).
- One input per component: `optic_<run>_lin<ij>.in` (num_lin_comp = 1, num_nonlin_comp = 0) and
  `optic_<run>_shg<ijk>.in` (num_lin_comp = 0, num_nonlin_comp = 1). 4 runs × 24 = 96 inputs in
  `results/stage3/KDP_b_ice/production_ar1083/` with `INPUTS_MD5.txt` and `INPUTS_DIFF.txt`.
- Merge for the analysis: drop `_lin<ij>` / `_shg<ijk>` from the output names (e.g.
  `optic_hse_shg123_0001_0002_0003-ChiTotRe.out` → `optic_hse_0001_0002_0003-ChiTotRe.out`). Each job has its own log,
  `_OPTIC.nc` and run_meta; the per-rerun static (R+AR) − 2R check runs per SHG job.

## Point group (queue order only)

`kdpb_split.py` (md5 d5e145f6) on piserver's sulfa venv, output `kdpb_split.json` (md5 1e435eee): optic_analysis
point_group/projector on `systems/KDP_b_ice/03_abinit_optics/gs.abi` (= the r1 production gs.abi, b0fbf73f), symprec
1e-3 Å: **222 (P2₁2₁2₁), 3 independent; allowed 123, 213, 312**; the other 15 are forbidden. In the archived 10.0.3
production outputs (all 18 components, 4 runs) every forbidden component is exactly 0 over the whole spectrum; the
smallest allowed one is 0.90–0.96 of the largest. The queue runs, per run, the 6 linear and 3 allowed jobs first
(phase 1, pbe → hse → +300 → −300), then the 15 forbidden ones (phase 2). Removing the phase-2 rows from
`vm/ar1083_piserver_next.tsv` before they start applies the plan §3 symmetry-subset efficiency; that is the lead's call.

## Equivalence check on the piserver build

`alp_split_test.sh` (piserver ARM64 optic f311c739, AlP k6, nband_sum 38, .FALSE.; output `alp_split_test.out`,
md5 list `alp_split_md5_piserver.txt`): the full input (lin 11 + SHG 123) and the two one-component inputs of the
P6/P7 form. linopt 11 and 123 ChiTotRe/ChiTotIm/ChiRe/ChiIm are **byte-identical** to the full run. A second run of
the lin11 input in the same folder overwrote its outputs and completed (rc 0, same linopt md5), so a job cut by a power
loss can rerun in place. The M1 b3 run (KDP_c 440 bands, `num_lin_comp = 0`, one SHG component) is the x86 precedent.

## EVK/GSR

`archive_md5_kdpb.txt`: r1_final KDP_b EVK x/y/z + full-BZ GSR, md5 on the Pi archive = rclone's stored md5 on R2, and
`rclone check --download` 0 differences (`kdpb_evk_rclone_check_download.log`). Copied to
`piserver:/data/runs/ar1083/ref/KDP_b_ice` (5.67 GB), `md5sum -c MD5SUMS.archive` OK there.

## Memory and time (est.)

- Read peak 96 B·M²·K with M = 968 bands, K = 125 k: 11.24 GB; scaled by the KDP_a ratio (formula 4.86 GB, measured
  max RSS 4,804,076 kB = 4.92 GB, +1.3 %) 11.39 GB = 11.1e6 kB; the plan's bound 12.2 GB. Gate in the runner: no other
  optic process and MemAvailable ≥ 14.0e6 kB (≈ 2.9 GB left at 11.39 GB, ≈ 2.1 GB at 12.2 GB; 16 GB swap behind it).
- Per job, from the KDP_a piserver run (linear 7.6 min, SHG 23.7 min per component at nband_sum 440, K 216) × 2.31
  (nband_sum² · K): linear ~20 min, SHG ~57 min, including the EVK read. Per run ~19 h; phase 1 ~19.5 h, phase 2 ~57 h.
