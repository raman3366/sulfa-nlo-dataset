# Step-0 build validation on piserver (own hardware, ARM64), 14 Nov 2026

**Verdict: PASS with differences.** Every check passes, as on the GCP reference VM (`../vm_snlo-r1_20261028/RESULT.md`)
and msi (`../msi_20261114/RESULT.md`). The QE 7.5 and ABINIT 10.0.3 aarch64 builds reproduce the test-suite
benchmarks. All QE numbers equal the reference VM at the printed precision, except the ph.x frequencies, which differ
by up to 0.0074 cm⁻¹. The ABINIT optic outputs differ from x86 only in the last printed digit (relative ≤ 1e-6).
The DDK shortcut gives optic outputs byte-identical to the fully converged DDK run, as on x86. The differences come
from different builds and are listed below. None of them affects a production number.

Run: `cd ~/sulfa-nlo && NP=4 bash vm/validate/run_all.sh` in tmux session `sulfa-validate` on piserver,
11:03:32–11:10:54 UTC (16:33–16:41 IST), exit 0. Raspberry Pi 5, 4 × Cortex-A76. QE used 4 MPI ranks
(`mpirun -np 4 --bind-to core`, the same as the VM's runner jobs). ABINIT used 2 ranks, capped by the script
(TEST_INFO max_nprocs 2), the same as the VM and msi. msi ran QE with 2 ranks, which explains most of the
msi-vs-VM differences below.
No environment variables were needed besides `NP`: the defaults in `vm/validate/lib/common.sh` (`SULFA_DATA=/data`,
`SULFA_CONDA_PREFIX=/data/miniforge3`) are the piserver layout. **No code was changed.**

Software: Miniforge 26.7.2-0 Linux-aarch64 in `/data/miniforge3`, with envs `qe` (qe 7.5 hc91ee90_1, OpenMPI 5.0.11)
and `abinit` (abinit 10.0.3 hcc374b7_3, MPICH 4.3.1). The locks and every package difference from linux-64 are in
`envs/locks/linux-aarch64/`. Pseudopotentials: `/data/pseudo` was copied from msi through the Pi. All 123 files are
md5-identical to msi, and they also match the pinned md5 values in `vm/setup.sh` (SSSP tarball and json, the eight
PseudoDojo files, `K.psp8 -> K-sp.psp8`). `sssp/` is byte-identical to the 103 files of the md5-verified tarball.

Files here:
- `run_all.log`
- the JSON of the three tests (from piserver `/data/validate/<test>/20261114T11*Z/`)
- `comparison_vs_x86.json`, made by `compare_x86.py`. It compares the testcode JSON with the VM and msi, and the raw
  outputs with msi's raw outputs, which were read from msi `/data/validate/*/20261113T22*Z/`.
- `abinit_vs_refs.txt`, made by `compare_abinit_refs.py`: optic outputs against ABINIT's reference files
- `power_*.txt` and `kernel_undervoltage.txt`

## Results

| Test | piserver | Reference VM (snlo-r1, 28 Oct) | msi (14 Nov) |
|---|---|---|---|
| QE test-suite `pw_vdw/vdw-d3`, `pw_hse/hse-si111`, `pw_hse/hse-si222` (QEF/q-e 770a0b2) | PASS: 10 + 29 + 29 values within the testcode tolerances; **all 68 equal to the VM** | PASS | PASS (9 values differ from the VM, 2 ranks) |
| D3(BJ) `dftd3_version=4`, 3-body / 2-body | PASS: E_D3 = -0.04553253 / -0.04848993 Ry (zero damping -0.02692854 Ry); totals -44.20338959 / -44.20634699 Ry; every energy term equal to the VM | PASS, same | PASS, same E_D3; totals 6e-8 Ry higher |
| D3 vs simple-dftd3 (`d3ref` env) | not run (optional env not installed, as on msi) | PASS | not run |
| ph.x baseline `ph_base` c.scf / c.phG | PASS / PASS (11 + 63 values) | PASS / PASS | PASS / PASS |
| ph.x + D3(BJ) via d3hess.x (graphite), DFPT vs finite differences | works: max abs diff (D3) 1.938e-4 (x) / 2.933e-5 (z) Ry/bohr²; no-D3 baseline 1.946e-4 / 3.006e-5; D3 part DFPT−FD 1.34e-6 / 1.11e-6 (rel 0.0013 / 0.0020); baseline `c.scf`, `c.phG` PASS | works: 1.938e-4 / 2.933e-5; baseline 1.946e-4 / 3.006e-5; D3 part 1.35e-6 / 1.11e-6 | works: 1.929e-4 / 3.045e-5; baseline 1.941e-4 / 3.107e-5 |
| Γ frequencies (graphite), nod3 and d3 | equal to the VM within 4.4e-4 cm⁻¹ (nod3) and 7e-5 cm⁻¹ (d3); fildyn self-check 5.0e-5 cm⁻¹ | — | within 0.052 cm⁻¹ of the VM |
| ABINIT toptic_1/2 (abinit f77dbb1), DDK shortcut nstep 1 / nline 0 / prtwf 3 | PASS: all 15 optic outputs **byte-identical** to the fully converged DDK run; fldiff vs references: no significant difference (4/4) | PASS, same | PASS, same |

Run times on piserver: ABINIT toptic 35 s, QE test-suite 24 s, ph.x/d3hess 2 min 20 s. On msi the same parts took
7 min 24 s, 24 s and about 4 min. The first 4 minutes of the piserver run went into downloading the pinned test
files (see Problems).

## Every difference from the x86 reference

"VM" is snlo-r1 (linux-64, 28 Oct; its JSON in `../vm_snlo-r1_20261028/`). "msi" is the x86 own machine (linux-64
locks; raw outputs read from msi). ABINIT raw outputs exist only for msi. The VM's toptic outputs are not archived,
but its JSON flags equal msi's.

| Quantity | piserver vs x86 | Size | Within tolerance? |
|---|---|---|---|
| QE testcode values vdw-d3 (bands, E_F, energy, force, pressure), hse-si111/222 (bands, E, HOMO/LUMO, pressure) | vs VM: none of the 68 differ. vs msi: 9 differ (band ≤ 8e-4 eV, E_F 7e-4 eV, pressure 0.2 kbar) | 0 vs VM | yes (VM and piserver both use 4 ranks) |
| vdw-d3 energy terms (one-electron, Hartree, xc) | vs VM 0; vs msi up to 3.45e-4 Ry per term, totals 6e-8 Ry | 0 vs VM | yes |
| `ph_base/c.phG` phonon frequencies (testcode `phfreq`) | vs VM: 6 of 63 values. 3 acoustic modes 23.171463 vs 23.178845 cm⁻¹ (no ASR in the test) and 3 optical modes 1282.259326 vs 1282.259917 cm⁻¹ | 7.4e-3 / 5.9e-4 cm⁻¹ | yes; benchmark 23.609391 / 1282.27397 (VM itself 0.43 cm⁻¹ off the benchmark) |
| `ph_base/c.phG` dielectric constant, Born charges | vs VM 0; vs msi ≤ 1.1e-5 | 0 | yes |
| `ph_base/c.scf` energy terms | total equal to msi; terms ≤ 1.1e-5 Ry vs msi; testcode values equal to the VM | 0 vs VM | yes |
| graphite Γ frequencies nod3 / d3 | vs VM ≤ 4.4e-4 / 7e-5 cm⁻¹; vs msi ≤ 0.052 cm⁻¹ | ≤ 4.4e-4 cm⁻¹ | yes |
| graphite force constants (DFPT columns, FD columns) | DFPT vs VM ≤ 1e-8 Ry/bohr², FD vs VM 0 | 1e-8 | yes |
| graphite pw.x total energies / forces (raw, vs msi) | totals equal to 8 decimals; terms ≤ 2e-6 Ry; forces ≤ 3e-8 Ry/bohr; 4 of 10 SCFs take one iteration more or fewer | ≤ 2e-6 Ry | yes |
| HSE si111 / si222 total energy (raw, vs msi) | -15.89918623 equal; -15.84465171 vs -15.84465172 Ry | ≤ 1e-8 Ry | yes |
| ABINIT `toptic_1.abo` etotal (all datasets, ref and fullddk chains) | equal to msi to all 11 printed digits; SCF residuals differ in the 3rd–4th digit near 1e-14 (round-off) | 0 | yes (fldiff: no significant difference) |
| optic linopt (ε, 13 986 numbers) | 1 number differs from msi and from ABINIT's reference: 8.530173E-05 vs 8.530174E-05 | 1e-11 abs, 1.2e-7 rel | yes; on x86 this file is byte-identical to the reference, on piserver not |
| optic χ⁽²⁾ xyz files (ChiTotRe/Im, ChiRe/Im, Dec, Abs; ref and fullddk) | last printed digit; vs ABINIT ref ChiTotRe 3 lines, ChiTotIm 80 lines (x86: 1 and 19 lines) | rel ≤ 9.9e-7 (vs msi); ChiTotIm vs ref 7.6e-7 (x86 4.4e-7) | yes (TEST_INFO tolabs 7e-4 / 4e-4) |
| optic χ⁽²⁾ yyy files (all 7, symmetry-zero component) | byte-identical to msi | 0 | yes |
| DDK shortcut vs fully converged DDK (15 optic files) | byte-identical on piserver, as on x86 | 0 | yes |

Build-related differences (details in `envs/locks/linux-aarch64/README.md`):
- QE build hc91ee90_1 instead of h19104ac_2; all other 49 packages have the same version and build number.
- ABINIT build hcc374b7_3 (gfortran 14.3) instead of h56c00c8_2 (gfortran 13.3), with hdf5 1.14.6 (x86: 1.14.3),
  libnetcdf 4.9.3 (4.9.2), netcdf-fortran 4.6.2 (4.6.1), libpnetcdf 1.14.1 (1.14.0), mpich 4.3.1 (4.3.0) and
  libxc 6.2.2 (4.3.4). The production inputs use `ixc 11` (ABINIT's native PBE), so libxc is not used.

## Power and temperature (15 W charger)

| | Before (11:03:32 UTC) | After (11:10:54 UTC) |
|---|---|---|
| `vcgencmd get_throttled` | 0x0 | **0x50000** (bit 16 under-voltage occurred, bit 18 throttling occurred; bits 0–3 clear: not active at the time of reading) |
| `vcgencmd measure_temp` | 49.9 °C | 60.4 °C (maximum 63.1 °C in the 30 s samples) |
| EXT5V rail (`pmic_read_adc EXT5V_V`) | 5.064 V | 5.107 V (lowest sample 4.900 V) |

The kernel logged **three under-voltage events**: 16:39:15, 16:40:24 and 16:40:43 IST (11:09:15, 11:10:24 and
11:10:43 UTC). Each was "Voltage normalised" after 2 s. All three fell in the 4-rank pw.x/ph.x part of the d3hess
test. They were the first since boot. The samples show the ARM clock at 2.4 GHz under load. A separate job was
building a Python venv on piserver at the same time, so part of the load may have been its own. The results are
unaffected: every check passed and matches the x86 numbers above. The 15 W supply is not enough for sustained
4-core runs. Until the 27 W supply arrives, use at most 3 ranks for long jobs, or accept short throttling.
**Superseded 21 Nov 2026:** piserver has had the official 27 W supply since 21 Nov 2026 (5 A, stress-tested with no throttling); all 4 cores may be used (4 ranks for long jobs are fine).
`get_throttled` keeps the sticky bits until reboot. Later checks should use `journalctl -k | grep -i undervoltage`
(readable by the user account; `dmesg` is not, which is why `power_before.txt` shows "dmesg not readable").

## Problems hit

- **One GitHub raw address does not answer from the local network** (connection stays in SYN-SENT;
  the other three GitHub addresses work). Python's urllib waits the full 60 s timeout on it before
  trying the next address, so `fetch_pinned.py` took ~60 s per file whenever DNS put that address first.
  5 of 30 ABINIT files arrived in 3 min. Fix without code changes: msi's `/data/validate/_cache` was copied
  through the Pi into piserver's cache (`--ignore-existing`). `fetch_pinned.py` then re-verified every file by
  its git blob SHA-1: 30/30 ABINIT and 16/16 QE files verified. The QE test pseudopotentials (fetched by
  `check_pseudo.sh`) have the same md5 as on msi.
- Nothing else. No code changes, and no errors in the run.

## Not set up

- **`sulfa-runner` systemd service** (`vm/setup.sh`): it needs root (unit file, `/etc/sulfa-runner.json`,
  `/etc/profile.d/sulfa.sh`, sudoers rule), and `vm/setup.sh` also refuses non-x86 machines. Jobs can run without
  it:
  1. Run directly in tmux, like this validation: activate `/data/miniforge3/envs/<env>`, export
     `ESPRESSO_PSEUDO=/data/pseudo/sssp ABI_PSPDIR=/data/pseudo/dojo_nc_pbe_standard`.
  2. Run the runner under the user account in tmux, with a user config, e.g. `~/sulfa-runner.json` with `queue_dir` `/data/queue`,
     `require_mount` `""` (`/data` is a directory, not a mount), `deadman_enabled` false, `preempt_watch` `off`,
     `capacity_cores` 4 and `job_env` as above, then
     `python3 -I ~/sulfa-nlo/vm/runner/sulfa_runner.py --config ~/sulfa-runner.json daemon`. Submit with the same
     `--config`. Unlike the systemd unit, this does not restart after a reboot (a systemd `--user` unit would need
     lingering, which needs root).
- `py` env (the validation needs only the system Python 3.14; another job is building `~/.venvs/sulfa`). `d3ref`
  env (optional, as on msi).
- `/etc/profile.d/sulfa.sh` (root); the defaults in `common.sh` already match `/data`.
