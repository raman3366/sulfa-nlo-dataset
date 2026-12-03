# PySCF CPKS vs finite-field validation (plan 2.1(b) gate), SA_NO3 cation, msi

This is the gate that the plan's review condition requires ("msi order", item 4) before any PySCF α/β production.
`DESIGN.md` holds the design and the acceptance criteria, written before any result. This directory holds no
results itself: they stay on msi until `collect_from_msi.sh` copies them into the archive.

## Result (20 Nov 2026): gate PASS

The production stage ended 12:46:43 UTC on msi. It was collected to
`/root/sulfa-nlo-archive/msi/runs/pyscf_cpks_validation_20261120`: 36 files, md5 identical on msi and the Pi, md5 of
MD5SUMS c6e3cfd7. `VERDICT_prod.json` (md5 735ac12e) gives **PASS**, with production route A (analytic 2n+1,
including k_xc).

| Check | Result |
|---|---|
| G0 | all pass; CPKS residual max 1.2e-9 |
| G1, α | CPKS 109.662 a.u. vs FF 109.662 a.u. (iso rel 2.9e-8) |
| G2, β_A | ‖β_vec‖ 294.024 vs FF 294.013 a.u.; Frobenius rel 2.0e-4 |
| G2, β_B | 294.020 a.u.; Frobenius rel 2.0e-4 |
| Package β without k_xc (information) | 297.523 a.u.; Frobenius rel 1.4e-2 vs FF |

**Embedding diagnostic (not gated, item 7 below).** α_iso is 109.623 a.u. bare and 109.224 a.u. with point charges plus
the Ewald uniform field. ‖β_vec‖ (route A) is 481.6 a.u. bare, 294.0 a.u. with point charges only, and 126.9 a.u. with
point charges plus the uniform field (0.007319, 0.001772, −0.005195) a.u. So the cation's β depends strongly on the
embedding, and the production design must settle the charges, radius and field correction.

These are validation numbers, not paper values. They are logged in `results/summary.csv` (5 rows of 20 Nov).

The msi-busy check in `collect_from_msi.sh` was fixed on 20 Nov. Run over ssh, `pgrep -f 'cpks_ff_validate.py'` also
matched the remote shell that ran it, so it always reported "running". The pattern is now `'[c]pks_ff_validate.py'`.

## BLAS threading A/B (24 Nov 2026): use OPENBLAS_NUM_THREADS=1

msi's conda env `py` links the pthreads OpenBLAS 0.3.34. An earlier test measured a large slowdown when PySCF's
OpenMP kernels call a multithreaded pthreads OpenBLAS (HOLD_2026-11-20.md item 12). Test on msi: smoke cluster,
CAM-B3LYP/def2-SVP, grid 3, pc embedding, SCF0 + CPKS α + β_A, no FF, each setting twice, OMP_NUM_THREADS=4
(script `blas_ab_20261124.sh`; archive `/root/sulfa-nlo-archive/msi/runs/pyscf_blas_ab_20261124`, MD5SUMS identical on
msi).

| OPENBLAS_NUM_THREADS | wall (s) | SCF0 (s) | α (pkg) CPKS (s) | β (pkg) (s) |
|---|---|---|---|---|
| 4 (as in this gate) | 419.2 / 454.8 | 70.8 / 105.3 | 110.2 / 110.6 | 118.4 / 118.5 |
| 1 | 227.7 / 231.8 | 26.6 / 30.8 | 63.5 / 63.4 | 68.0 / 67.9 |

So OPENBLAS=1 is 1.8–2.0× faster on msi. Every CPKS number (114 values: α, β_A, β_A0 tensors and norms) agrees with the
OPENBLAS=4 run to ≤ 1.3e-7 relative, which is the run-to-run spread at these tolerances (7e-8 between the two OPENBLAS=4 runs):
α_iso 91.59967 a.u., ‖β_vec‖ (route A) 369.87866 a.u. in all four. **PySCF production runs use
`OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=<cores>`.** The gate's numbers stand; only its speed was affected.

## Files

| file | what |
|---|---|
| `DESIGN.md` | System choice, geometry, embedding, methods, FF stencil, origin note and acceptance criteria (section 7), with an addendum after the cluster cut |
| `cut_cluster.py` | Cuts the QM cation and the point charges from `results/stage1/SA_NO3/relax_fixedcell.out` (md5 2ce0cff2…), with Löwdin charges from projwfc.out and the Ewald diagnostic (env `py` on msi) |
| `cpks_ff_validate.py` | One run: SCF, CPKS α, β_A0 (pyscf-properties), β_A (+ k_xc term), β_B (FD of CPKS α), FF (43 SCFs), metrics and `verdict.json` (venv `/data/venvs/pyscfprop_20261120`) |
| `run_validation.sh` | msi driver: `smoke`, `prod` or `pcm` (`pcm` is optional) |
| `collect_from_msi.sh` | Pi side: rsync msi → `/root/sulfa-nlo-archive/msi/runs/pyscf_cpks_validation_20261120/` with md5 at both ends, then prints the verdicts. That folder already holds an interim copy made at 13:17 IST (before the production run had results); the final collect updates it in place |
| `verify_tiny_nitrate.py` | Independent verifier's check, not part of the gate. One nitrate from the cluster sits in the QM cation's 20 Löwdin charges (CAM-B3LYP/aug-cc-pVDZ). It compares its own CPKS about a shifted origin, an energy-only FF and finite differences of E_xc with the package and with `kxc_term()`. Output: `verify_tiny/` on msi |

msi layout (`/data/runs/pyscf_cpks_validation_20261120/`):
- `inputs/`: copies with an MD5SUMS file;
- `cluster/`: `cluster_rc15.json`, `_qm.xyz` and `cut_cluster.log`;
- `scripts/`;
- one directory per run, each holding `results.json`, `points.jsonl` (the FF checkpoint) and, for FF runs,
  `verdict.json`;
- `logs/` (`driver.log` and one log per run);
- `VERDICT_prod.json`: a copy of the gate verdict;
- `MD5SUMS`: refreshed at the end of each stage.

## How to judge it

1. **Read `VERDICT_prod.json`.** `gate` is PASS, FAIL or INCONCLUSIVE, under the rules fixed in DESIGN.md section 7.
   `production_route` says which β route production may use: A means analytic 2n+1 including k_xc, so no field SCFs
   are needed; B means finite differences of CPKS α, which costs 6–12 extra SCFs per ion.
2. **G0 (`G0`) checks that the FF reference itself is trustworthy.**
   - Every SCF must be converged and every CPKS residual ≤ 1e-6.
   - The Richardson values from (0.0005, 0.001) and from (0.001, 0.002) must agree: α within 0.1 % and β_ijj within
     1 % of max|β|.
   - The FF β must be permutation-symmetric within 1 %.
   - α_FF must be positive definite.

   If G0 fails, the result is INCONCLUSIVE. The fix lies in the FF settings (step sizes, SCF tolerances), not in CPKS.
3. **G1 (`G1_alpha_cpks_vs_ff`) compares α_CPKS with FF:** diagonal and isotropic values within 0.5 %, and every
   component within 0.5 % of max|α|. A clean CPKS usually agrees to about 1e-4 relative or better. A miss of a few
   tenths of a percent points at FF noise; a miss of percents points at the response kernel (e.g. range-separated
   exchange missing from the response).
4. **G2 compares β with FF**, judged separately for β_A (`G2_beta_A_vs_ff`) and β_B (`G2_beta_B_vs_ff`):
   - Frobenius norm within 2 %;
   - |β_vec| within 2 %, and each β_vec component within 3 % of |β_vec|;
   - every key component (≥ 10 % of max|β|) within 3 % of its own value;
   - every other component within 1 % of max|β|;
   - for β_B only, permutation symmetry within 1 %.
5. **The β_A0 diagnostic (`info_beta_A0_pkg_no_kxc_vs_ff`) has no criterion.** It is the unmodified package value
   (`pyscf.prop.polarizability.rks` reuses the RHF formula). It should match FF for RHF (smoke test) and miss for
   CAM-B3LYP by about E3_xc. `results.json` → `cpks.E3_xc_frob_over_beta_A_frob` gives the size of that term.
   **Do not judge the k_xc term by pass/fail** (verifier note, 20 Nov). E3_xc is small next to the 2 % / 3 % G2
   limits: 0.84 % of ‖β_A‖ in the smoke run and 1.42 % in the production zero-field CPKS. So β_A0 also passes G2 in
   the smoke run (Frobenius 0.84 %), and it will probably pass in production too. DESIGN.md section 5 expected β_A0 to
   fail; that was a prediction, not a criterion, and the criteria are unchanged. The evidence for the k_xc correction
   is the size of the two deviations from FF. In the smoke run, β_A misses FF by 1.9e-4 (Frobenius) and β_A0 by
   8.4e-3. An independent least-squares refit of the raw smoke dipoles gives A0 − FF = 2.530 a.u. against
   E3_xc = 2.527 a.u. (Frobenius), with a correlation of 0.9999. Quote both deviations, not only the verdict.
6. **Origin.** Only origin-free quantities are compared: tensors, β_vec and norms. μ0 and β_∥ in `results.json` are
   for information only (DESIGN.md section 5).
7. **Embedding numbers are not gated.** Compare `prod_bare_*` and `prod_pcEw_*` with the embedded gate run to see the
   embedding and depolarisation-field effects on α and β. They feed the production design (charges, radius, field
   correction), not this verdict. `cluster/cut_cluster.log` gives the cluster-vs-Ewald field difference.
8. **Recording.** If the lead logs rows, the source files are the archived `results.json` / `verdict.json` under
   `/root/sulfa-nlo-archive/msi/runs/pyscf_cpks_validation_20261120/<run>/`, with md5 from its MD5SUMS. They are
   validation numbers, not paper values.

## Timing on msi (measured)

| run | SCF0 | one CPKS solve | one field SCF |
|---|---|---|---|
| smoke, def2-SVP, grid 3 | 71 s | ~115 s | 50 s mean |
| production, aug-cc-pVDZ, grid 5 | 226 s | 449–480 s | 188 s (first point) |

The production gate run makes 42 field SCFs and 12 CPKS on top of SCF0 and 3 zero-field solves: about 4–4.5 h,
started 13:14 IST on 20 Nov. The bare and Ewald-field runs that follow take about 30 min each. Expected times: the
gate verdict by about 17:15–18:15 IST, the whole stage by about 18:15–19:30 IST. Check progress with
`grep -c 'point ' logs/prod_pc_camb3lyp_augccpvdz.log` (out of 42) and `cat logs/driver.log`. The stage is over when
the line `stage prod finished` appears.

A restart is safe: `points.jsonl` keeps every finished field point. Rerunning the same command redoes SCF0 and the
zero-field CPKS (~30 min), then continues the FF points.

## Commands

```bash
# msi (already launched by the gate task; repeat only if needed)
cd /data/runs/pyscf_cpks_validation_20261120
nohup nice -n 10 bash scripts/run_validation.sh prod > logs/prod.nohup 2>&1 < /dev/null &
tail -f logs/prod_pc_camb3lyp_augccpvdz.log          # progress: one "point i/43" line per FF SCF
# Pi
bash analysis/pyscf_cpks_validation_20261120/collect_from_msi.sh [--partial]
```
