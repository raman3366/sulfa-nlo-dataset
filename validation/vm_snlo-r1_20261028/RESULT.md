# Step-0 validation on snlo-r1 (28 Oct 2026, through the runner)

| Test | Result | Key numbers |
|---|---|---|
| QE 7.5 test-suite `pw_vdw/vdw-d3`, `pw_hse/hse-si111`, `pw_hse/hse-si222` (QEF/q-e 770a0b2) | PASS | all three within the testcode tolerances of their benchmarks |
| D3(BJ) `dftd3_version=4`, with and without three-body | PASS | E_D3 = -0.04553253 Ry (3-body) / -0.04848993 Ry (two-body); only the dispersion term changes |
| D3 vs simple-dftd3 1.6.0 (`d3ref` env) | PASS | differences 2.5e-9, -3.5e-9, -4.7e-9 Ry (zero damping, BJ, BJ two-body) |
| ph.x + D3(BJ) via d3hess.x (graphite) vs finite differences of pw.x forces | works | max abs diff 1.9e-4 Ry/bohr^2 (x column), same level as the no-D3 baseline (1.9e-4) |
| ABINIT 10.0.3 toptic_1/2 (abinit f77dbb1), DDK shortcut nstep 1 / nline 0 / prtwf 3 | PASS | all optic outputs byte-identical to the fully converged DDK run; fldiff vs references: no significant difference |
| `abinit IN.abi --dry-run`, all inputs of 8 systems | 184/232 OK | the 48 failures are exactly the `efield_*_hse*.abi` files, whose `dfpt_sciss` is the placeholder `__DFPT_SCISS_HSE_HA__` until Stage 2 |

Source files: the JSON files in this directory (pulled from `/data/validate/*/20261028T13*` and
`/data/calib/a1/abi_dryrun/`). Runner jobs `val-20261028T133127Z-{abinit,qe,d3ref,d3hess}`.
