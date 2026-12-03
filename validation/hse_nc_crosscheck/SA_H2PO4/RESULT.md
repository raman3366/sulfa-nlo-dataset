# HSE NC cross-check (PLAN §6.2), SA_H2PO4, Γ-point HSE06: norm-conserving vs ultrasoft/PAW, 15 Nov 2026

**Verdict: PASS.** With the PseudoDojo norm-conserving potentials (the ABINIT optics set, as UPF), Δ_HSE of SA_H2PO4
is 1.2225 eV, against 1.2266 eV with SSSP US/PAW: a difference of −0.0041 eV. The criterion is ≤ 0.05 eV (PLAN §6.2);
efficiencies.md QT4 suggested ≤ 0.02 eV, and the result passes that too. One ACE build took 792 s on 2 piserver
ranks, against 7,072 s for the US 90 Ry run on 2 msi ranks. The whole run took 1 h 31 min against 11 h 54 min.

## Inputs

- Reference: `../../hse_gamma_tricks/SA_H2PO4/hse_gap_gamma.in` (md5 4eaeb9437a5baff27d3a21d8e8f8c6a0; made by
  `scripts/make_inputs.py --hse-gamma`), copied here as `ref_us_hse_gap_gamma.in`. US results:
  `../../hse_gamma_tricks/SA_H2PO4/RESULT.md` (70 Ry) and `../../hse_exx_cutoff/SA_H2PO4/RESULT.md` (90 Ry).
- NC inputs were made from it by `../make_nc_input.py` (no hand editing; the `*.make.json` next to each input lists
  every change). Only these change:
  - ATOMIC_SPECIES → `<El>.upf` (PseudoDojo NC-SR v0.4.1 PBE standard; provenance and psp8 equivalence in `../PSEUDOS.md`);
  - ecutwfc → E and ecutrho → 4E;
  - prefix;
  - for the PBE-only runs, the HSE lines are dropped (input_dft, exxdiv_treatment, nqx1-3).
- Unchanged: structure (54 atoms), `K_POINTS gamma`, nbnd 108, Gygi–Baldereschi, q 1×1×1, conv_thr 5.4e-9 Ry,
  mixing, max_seconds 43000. The valence electron count is the same with both sets (184: H1 C4 N5 O6 P5 S6), so
  nbnd stays at 108 (16 empty bands).
- `pseudo_dir` is not in the inputs. The runs set `ESPRESSO_PSEUDO=/data/pseudo/dojo_nc_pbe_standard_upf`.
- md5: `pbe_nc_e80.in` 5cad23ca4409f93a16768601ec239e82, `pbe_nc_e90.in` bed17bd9115d6e3e0fa93397b2c20e50,
  `pbe_nc_e100.in` d4ca0a9d8761051f9440f134acc4563a, `pbe_nc_e110.in` 4e3079d2f25ffcd6efdf39c940363ffe,
  `hse_nc_e90.in` df4d0d791876f8ea2475c5b9a47c736c; `hse_nc_e90.out` 456e7e0559a75324a52bc89afbd608eb.

## Run

- piserver: own hardware, Raspberry Pi 5, 4 × Cortex-A76, 16 GB. QE 7.5 linux-aarch64 build (hc91ee90_1,
  validated in `../../piserver_20261114/RESULT.md`).
- 2 MPI ranks (`taskset -c 2,3 mpirun -np 2 --bind-to none`, OMP_NUM_THREADS=1, `pw.x -nk 1`), one job at a time,
  run by `../run_piserver.sh` inside tmux (`d1-hsenc`). Each rank was wrapped in `/usr/bin/time -v`
  (`../rank_time.sh` → `*.time.r0/r1`).
- Run folder: `piserver:/data/runs/validation/hse_nc_crosscheck/SA_H2PO4`.
- Another 1-rank optic job shared piserver from ~05:03 UTC, on core 1, during the last ~8 min of the HSE
  run. That made 3 ranks in total, within the cap.
- PBE series: 15 Nov 03:19–03:39 UTC. HSE06: 03:39:25–05:10:50 UTC.

## 1. PBE cutoff convergence (NC, Γ)

| ecutwfc / ecutrho (Ry) | HOMO / LUMO (eV) | Γ gap (eV) | Change (eV) | E_tot (Ry) | SCF iterations | Wall | Peak RSS, 2 ranks |
|---|---|---|---|---|---|---|---|
| 80 / 320 | 0.9077 / 5.1412 | 4.2335 | — | −722.50935936 | 12 | 3 m 42 s | 614 MB |
| 90 / 360 | 0.9076 / 5.1410 | 4.2334 | −0.0001 | −722.51116645 | 13 | 4 m 40 s | 790 MB |
| 100 / 400 | 0.9076 / 5.1410 | 4.2334 | 0.0000 | −722.51143982 | 13 | 5 m 28 s | 820 MB |
| 110 / 440 | 0.9076 / 5.1410 | 4.2334 | 0.0000 | −722.51169721 | 13 | 6 m 03 s | 939 MB |

The gap moves by less than 0.005 eV from the first step (80 → 90 Ry, −0.0001 eV). HSE06 was run at **90 Ry**, one
step above the first converged cutoff. 90 Ry is above every element's PseudoDojo "normal" hint (≤ 42 Ha = 84 Ry), and
its exchange grid (4 × ecutwfc = 360 Ry, 206,964 G-vectors, FFT 60×125×120) is the same as the US 90 Ry check's.

## 2. HSE06 (NC, 90 Ry) vs US/PAW

| Quantity (eV), Γ, HSE06 | US/PAW 70 Ry (`hse_gamma_tricks`) | US/PAW 90 Ry (`hse_exx_cutoff`) | **NC 90 Ry (this run)** | NC − US 70 Ry |
|---|---|---|---|---|
| PBE HOMO / LUMO | 0.9070 / 5.1336 | 0.9068 / 5.1335 | 0.9076 / 5.1410 | |
| PBE gap | 4.2266 | 4.2267 | **4.2334** | +0.0068 |
| HSE06 HOMO / LUMO, EXX loops 1–5 | 0.1508/5.5804, 0.1369/5.5874, 0.1357/5.5884, 0.1355/5.5886, 0.1355/5.5887 | …, 0.1355/5.5885 | 0.1500/5.5837, 0.1407/5.5941, 0.1399/5.5954, 0.1397/5.5956, 0.1397/5.5956 | |
| HSE06 gap | 5.4532 | 5.4530 | **5.4559** | +0.0027 |
| **Δ_HSE = E_g(HSE06) − E_g(PBE)** | **1.2266** | 1.2263 | **1.2225** | **−0.0041** |
| ACE builds (aceinit calls); final est. exchange err | 6 | 6; 2.4e-9 Ry | 6; 2.3e-9 Ry | |
| Final total energy `!!` (Ry) | −851.46986918 | — | −714.69405008 (different potentials, not comparable) | |

- **Verdict: |Δ_HSE(NC) − Δ_HSE(US)| = 0.0041 eV ≤ 0.05 eV: PASS.** It is also 0.0038 eV from the US 90 Ry value.
- The two potential sets give the same exchange correction to within 0.3 %. The absolute gaps differ by
  +0.007 eV (PBE) and +0.003 eV (HSE06).
- **Consequence for D1 (approved 14 Nov):** for H C N O P S, NC Γ-HSE06 with these UPFs reproduces the US/PAW
  exchange correction.
  - SA_SO4 contains only these elements.
  - SA_Cl adds Cl, which no test here covers.
  - **Caveat:** KDP_c, the second system on the PLAN list, gives NC − US ≈ −0.07 eV (provisional,
    `../KDP_c_midH/RESULT.md`), likely from the K 3s3p semicore. The SHG ratios to KDP need one protocol, so how to
    combine NC and US scissors is a decision for Anantha (options listed there).

## 3. Cost: wall time per ACE build, memory, power

| | US/PAW 70 Ry, snlo-v1 (c2d-standard-32), 16 ranks | US/PAW 90 Ry, msi, 2 ranks | **NC 90 Ry, piserver, 2 ranks** |
|---|---|---|---|
| vexx (= one ACE build) per build, wall | 655 s | 7,072 s | **792 s** |
| of which US augmentation (addusxx + newdxx) | 98 % | 98 % | none |
| FFTs in vexx (fftc, 59,616 calls) | 52.8 s (1.3 %) | 522 s (1.2 %) | 3,617 s (76 %) |
| SCF parts (electrons) | 46 s | — | 704 s |
| Whole run | 1 h 06 m | 11 h 54 m | **1 h 31 m** |
| Memory | QE estimate 2.66 GB in total | QE estimate 3.29 GB in total | **peak RSS 1.42 + 1.47 = 2.89 GB** (QE estimate 1.37 GB) |

- The per-build time comes from the timing report (aceinit 4,754 s wall over 6 calls). The first build, read from the
  cpu-time stamps, took 837 s.
- On equal ranks, the NC build is 8.9× faster than the US build on msi, although piserver's FFTs are slower: 61 ms per
  fftc call against 8.8 ms on msi, same grid and call count.
- Memory: the per-rank peak (RSS 1,418 MiB, QE's own memory report) is reached inside vexx. After the build, the
  allocation drops to ~680 MiB per rank. The ~740 MiB of build-time temporaries equal one complex array of the local
  EXX grid per band: 450,000 points × 108 bands × 16 B = 742 MiB. The EXX buffer (~nbnd/2 arrays, QE's "Dynamical
  RAM for EXX" 400 MB) and ~280 MiB of everything else make up the rest. The same model is used for the SA_Cl
  estimate (`../RESULT_SA_Cl_estimate.md`).
- Power (15 W supply; `power_samples.txt`, 223 samples every 30 s, 03:19–05:10 UTC; `*.power_before/after.txt`):
  - `vcgencmd get_throttled` stayed 0x0 in every sample;
  - SoC 49–63 °C;
  - EXT5V 5.09–5.21 V;
  - ARM clock 1.8–2.4 GHz;
  - `journalctl -k` showed no under-voltage event, before or after any run.

## Files here

- inputs `*.in` with `*.make.json`; outputs `*.out`, `*.err` (empty);
- per-rank `*.time.r0/r1`; `*.power_before/after.txt`; `power_samples.txt`;
- `runner_pbe.log`, `runner_hse90.log`;
- `ref_us_hse_gap_gamma.in`.

The tools are in `..` (`make_nc_input.py`, `run_piserver.sh`, `rank_time.sh`, `power_sampler.sh`). The QE `tmp/`
(wavefunctions) stays on piserver and is not needed.
