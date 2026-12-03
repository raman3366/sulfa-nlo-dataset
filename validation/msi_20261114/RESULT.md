# Step-0 build validation on msi (own hardware), 14 Nov 2026

**Verdict: PASS**, the same result as the GCP reference VM (`../vm_snlo-r1_20261028/RESULT.md`). msi's QE 7.5 and
ABINIT 10.0.3 builds, installed from `envs/locks` (identical package by package), reproduce the test-suite
benchmarks.

Run: `NP=2 bash vm/validate/run_all.sh` in tmux on msi, 13 Nov 22:16–22:28 UTC (03:46–03:58 IST 14 Nov), outside
the runner with the runner idle. Intel i3-1115G4, 2 MPI ranks. Log `run_all.log`; JSON in the three subfolders
(from msi `/data/validate/<test>/20261113T22*Z/`).

| Test | msi | Reference VM (snlo-r1, 28 Oct) |
|---|---|---|
| QE test-suite `pw_vdw/vdw-d3`, `pw_hse/hse-si111`, `pw_hse/hse-si222` (QEF/q-e 770a0b2) | PASS, all within the testcode tolerances | PASS |
| D3(BJ) `dftd3_version=4`, with and without three-body | PASS: E_D3 = -0.04553253 / -0.04848993 Ry; only the dispersion term changes | PASS, same values |
| D3 vs simple-dftd3 (`d3ref` env) | not run: the optional `d3ref` env is not installed on msi | PASS |
| ph.x + D3(BJ) via d3hess.x (graphite), DFPT vs finite differences | works: max abs diff 1.94e-4 (x) / 3.1e-5 (z) Ry/bohr², no-D3 baseline 1.94e-4 / 3.1e-5; baseline `c.scf`, `c.phG` PASS | works: 1.94e-4 / 2.9e-5; baseline PASS |
| Γ frequencies, nod3 and d3 | equal to the reference within 0.052 cm⁻¹ (largest on the 9 cm⁻¹ acoustic mode) | — |
| ABINIT toptic_1/2 (abinit f77dbb1), DDK shortcut nstep 1 / nline 0 / prtwf 3 | PASS: all 15 optic outputs byte-identical to the fully converged DDK run; fldiff vs the references: no significant difference | PASS, same |

Also on msi (14 Nov): an `optic` rerun of the KDP_a production run from archived files reproduced all 132 outputs
byte for byte (`../optic_evk_rerun/KDP_a_Fdd2/RESULT.md`).
