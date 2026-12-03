# rit-hpc build validation (25 Nov 2026, 20:42–20:46 IST): PASS

rit-hpc was added for sulfa-nlo on 25 Nov 2026 by Anantha. It is free, and jobs run only between 19:00 and 07:00 IST.
- Operating system: BOSS OS V1 (RHEL 9.5 base), glibc 2.34.
- CPU and memory: 2 × Xeon Gold 6240R (Cascade Lake, AVX-512), 48 cores, 2 NUMA nodes, 187 GiB, no swap.
- `/data` → `~/sulfa-data`. That link and GNU time were added with sudo, with his OK.

## Environments: identical to msi and r1

`setup_and_validate.sh` ran under `night_run.sh`, with a hard stop at 06:55 IST.
- Miniforge 26.7.2-0, sha256 checked.
- `conda create --file envs/locks/<env>.lock.txt`: exact URLs and md5, no solve.

| Env | Explicit-list md5 |
|---|---|
| qe | 11cbcea6 |
| abinit | 86b62fbf |
| py | 425e43c4 |

All three equal the repo locks and msi.

| Binary | md5 |
|---|---|
| abinit | be6b0e90 |
| pw.x | 71930ba6 |
| ph.x | 3f3b50de |

All equal msi's: the builds of record, with no new build.
- Pseudopotentials and the validation cache were copied from msi through the Pi, md5 on both ends (174 files).

## `vm/validate/run_all.sh`, NP=4: exit 0 (2 min 26 s)

Log: `run_all.log`. JSON: `abinit_toptic/`, `qe_testsuite/`, `qe_ph_d3hess/`.

| Part | Result |
|---|---|
| abinit_toptic | PASSED. The fullddk chain is byte-identical to the ref chain, and the ref chain is within the fldiff tolerances of ABINIT's references (toptic_1.abo and the two ChiTot files not byte-identical, as on every machine). |
| qe_testsuite | PASSED. vdw-d3 10 values, hse-si111 and hse-si222 29 values each. D3 consistency: E_D3 −0.04553253 / −0.04848993 Ry. |
| qe_ph_d3hess | "works". c.scf (11 values) and c.phG (63 values) PASS. |

**Value by value against the reference records** (`compare_vs_r1.py`):

| Reference | Numeric leaves | Max \|Δ\| |
|---|---|---|
| r1 (`vm_snlo-r1_20261028`) | 716 | 2.9e-5 (`comparison_vs_r1.json`) |
| n2 (`n2_20261116`) | 716 | 4.4e-4 (`comparison_vs_n2.json`) |

- **Against r1:** every QE test-suite, D3 and baseline value is identical (Δ = 0). The only nonzero leaves are 12
  graphite finite-difference / ph.x frequencies in `d3hess_report.json`, at ≤ 2.9e-5 cm⁻¹. The earlier machines
  showed Γ frequencies within 4.4e-4 cm⁻¹ of r1.
- **Against n2:** n2 itself differs from r1 by up to 4.4e-4.

**Verdict: PASS.** QE 7.5 and ABINIT 10.0.3 numbers from rit-hpc may enter the paper under the same checks as msi and s7.
- ABINIT 10.8.3 (optic) is **not** validated here. The msi binary needs glibc 2.35, so it would have to be rebuilt and
  checked first.
