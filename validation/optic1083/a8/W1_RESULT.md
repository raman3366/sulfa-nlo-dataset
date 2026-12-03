# SA_ClO4 A8 wave 1: §7.2 (a) band check 1012 → 2024, continuity checks G1.5 and per-rerun checks

Analysed 25 Nov 2026, 10:40–10:45 UTC, on msi (py env, nice 10, 1 thread) in the work copy
`msi:/data/runs/validation/optic1083/reruns/analysis_SA_ClO4_a8`. Driver `scripts/run_a8w1_msi.sh`; outputs in `w1/`;
analysis JSON/TXT, inputs and merge maps in `results/stage3/SA_ClO4/a8_ar1083/`.

## Runs

- 24 wave-1 jobs on snlo-s4 (c2d-highmem-32 Spot, gcp-skdt-1), 24 Nov 23:43 – 25 Nov 10:25 UTC. ABINIT 10.8.3 optic
  c038e3cd, 1 rank each through the read gate, on the D2-A2 EVKs (`a8/evk_d2`) and A4's `nscf_fullbzo_GSR.nc`.
  do_antiresonant .FALSE., SHG = (R+AR)/2. Each job: one SHG component, plus one linear component for 6 of 8.
- Roots: `optic_hse_nbs2024` and `optic_hse_nbs1012` (NC scissor 0.0440294 Ha), `optic_hseUS_nbs1012` (US scissor
  0.0439566 Ha, the 10.0.3 production scissor). The inputs differ from `stage_a/nb22/.../optic_hse.in` only in the file
  names, scissor, nband_sum, do_antiresonant and the component lines (`stage_d2/a8/inputs/*/INPUTS_DIFF.txt`).
- Job wall times (measured, `status.json`): nbs2024 with a linear part 4.50–4.53 h, SHG only 3.80–3.93 h;
  nbs1012 1.10–1.12 h, SHG only 0.97 h. The 7 jobs running at the 02:31 UTC preemption restarted from the start.
- Archive: `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/` (360 files, `MD5SUMS.w1` e0c875db,
  equal on s4 and the Pi; equal again on msi after staging).

## Merge

`scripts/merge_a8.py` copies each job's linopt and 7 Chi*.out files with `_shg<ijk>` / `_lin<ij>` dropped, bytes
unchanged (md5 checked per file). It stops unless the 8 jobs per root cover the 8 point-group-2 SHG components and the
6 linear ones exactly once, every log has "Calculation completed", and the inputs differ only in the component lines.
All 3 roots: MERGE_OK, 62 outputs merged + 16 inputs/logs kept (`MERGE_MAP_<root>.tsv`).

## Per-rerun checks (plan §3, `validation/optic1083/RERUN_CHECKS.md`)

`reruns/check_rerun.py` (317c0a9b) per SHG job, 24 jobs; consistency OK in all 24 (10.8.3, `.FALSE.`, AR line,
completed, input = OPTIC.nc components; ChiTot text = OPTIC.nc within 4.7e-7).

**Static (R+AR) − 2R.** check_rerun.py normalises by max|2R| over the components of one run. An A8 job holds one
component, so each job is normalised by itself. The smallest component, 323 (d34, |2R| ~4 % of 222's), then shows
0.56 % (hse 1012), 0.59 % (hseUS 1012) and 1.04 % (hse 2024) at ω = 0, above 0.4 % **as written per job**; the other
21 jobs are ≤ 0.083 %. Over the whole root, normalised by the largest component as for every earlier unsplit run
(P9, M5), nothing new computed (`scripts/static_root.py`, `w1/static_root.{json,txt}`):

| Root | ω = 0 worst | E1 (0.008163 eV) worst | Limit | Verdict |
|---|---|---|---|---|
| hse nbs2024 | 0.0205 % (233) | 0.220 % (233) | 0.4 % | PASS |
| hse nbs1012 | 0.0259 % (233) | 0.290 % (233) | 0.4 % | PASS (= P9: 0.0259 % / 0.290 %, 233) |
| hseUS nbs1012 | 0.0260 % (233) | 0.290 % (233) | 0.4 % | PASS |

## G1.5 continuity (`reports/plan_a_2026-11-17/G1_DRAFT.md`, fixed before any result)

- **(i-a) New-EVK hseUS 1012 vs the archived 10.0.3 production 1012** (r1_c3rit_final, US scissor). R
  (OPTIC.nc shg_chi2tot) vs ChiTotRe/Im, 8 components × 2 = 16 files: worst **4.6e-7** of the file maximum (312).
  Requirement 1e-3 (expected ≲ 1e-5): **PASS**; it also meets check_rerun.py's 1e-6. linopt vs the archive, 6 files
  (`check_linear_job.py` values): worst 1.3e-7 (limit 1e-6), PASS. (check_linear_job.py's "one lin, no nonlin"
  consistency item is N/A for these combined jobs.)
- **(i-b) New-EVK hse 1012 vs P9** (same optic on the archived r1 DFPT EVKs; `scripts/cmp_p9.py`, `w1/cmp_p9.*`):
  22 files: linear worst 1.3e-7 (limit 1e-6), SHG worst 9.4e-7 (limit 1e-5); d at static/1550/1064 nm 1.3e-7 /
  1.3e-7 / 1.0e-7 of max|d| (limit 1e-4); n and Δn at 532/546/1064 nm and lowest ω identical (limit 1e-5).
  **PASS.** The first run of cmp_p9.py also matched P9's folder's nbs253/506/759 files (glob too wide) and reported
  them missing; fixed (root-only filter, 22 files expected) and rerun; the buggy output is kept on msi as
  `out/cmp_p9_v1_globbug.*`.
- Frame cross-check: hse 1012 analysed with the production `systems/SA_ClO4/system_info.json` gives identical tensors.

## §7.2 (a): 1012 → 2024 (hse, NC scissor 0.0440294 Ha)

`scripts/optic_analysis.py` (564aafe4) on the merged roots, `reruns/scan_doubling.py` (4f3c5144), pair 1012:2024.
d in pm/V, calculation frame (x ‖ a, y ‖ b, z = x × y; P2_1, point group 2), max|d| = modulus of the complex d,
step relative to the 2024 value.

| Point | max\|d\| 1012 | max\|d\| 2024 | Change | Limit | Verdict |
|---|---|---|---|---|---|
| static (0.008163 eV) | 0.1902 (d22) | 0.2299 (d22) | +17.24 % | 5 % | **FAIL** |
| 1550 nm | 0.1869 (d22) | 0.2279 (d22) | +18.01 % | 5 % | **FAIL** |
| 1064 nm | 0.1807 (d22) | 0.2235 (d22) | +19.15 % | 5 % | **FAIL** |

- Components, 1012 → 2024 (|Δd| as % of max|d| at 2024), 1064 nm: d21 24.2, d22 19.1, d23 14.1, d36 5.4, d25 1.9,
  d14 1.2, d16 0.8, d34 0.7 (static and 1550 nm within 2.3 points of these; `w1/scan_doubling.txt`). No Re sign
  change. The largest component stays
  d22 (506 → 1012 it changed d23 → d22).
- Δn(1064) 0.13038 → 0.13034 (−0.03 %), Δn(532) 0.14797 → 0.14793: converged.
- Kleinman at the lowest ω (uncertainty, not a criterion): d16/d21 57.1 → 13.0 %, d23/d34 109.5 → 107.8 %,
  d14/d25/d36 59.9 → 59.4 %.
- hseUS 1012 (information): max|d| 0.1905 / 0.1871 / 0.1809 (static / 1550 / 1064), +0.1 % against hse 1012 for the
  0.00007 Ha scissor difference.

**Verdict: SA_ClO4 SHG is not band-converged at nband_sum 2024 under §7.2 (a).** max|d| grows by 17–19 % at all three
points over the doubling. The trend reversed sign: 506 → 1012 was −33 % at 1064 nm, 1012 → 2024 is +19 %, both with
d21/d22/d23 moving most. Δn is converged. Wave 2 (hse 1518, ±300 meV and pbe at 2024) continues as planned (PLAN_A
rule 8); hse 1518 adds a third point on this EVK. How SA_ClO4's SHG enters the go/no-go table and the paper is
Anantha's decision (reported 25 Nov).
