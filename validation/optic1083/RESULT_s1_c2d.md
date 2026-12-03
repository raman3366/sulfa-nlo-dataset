# ABINIT 10.8.3 optic, msi x86 build copied to s1 (c2d-highmem-8): validation, 16 Nov 2026

Plan `reports/PLAN_2026-11-16_decisions.md` §3, "Other machines": on a VM, the msi build copy must reproduce AlP k6 and
KDP_c nb160_T to the printed digit, then pass (e), KDP_a nb160 `.FALSE.` at 1 vs 4 ranks. Prerequisite of S1-8 (SA_NO3
production optic) and of P9 on s1. Runs, outputs and comparison in `s1_c2d/` (MD5SUMS there). On s1:
`/data/runs/validation/optic1083_s1/`.

## The copy (no rebuild needed)

- Binary: `msi:/data/build/abinit1083/abinit-10.8.3/build/src/98_main/optic`, copied byte for byte (via the Pi) to the same
  path on s1, `/data/build/abinit1083/abinit-10.8.3/build/src/98_main/optic`, md5 **c038e3cdad60fb1fe4c3d62fb62951ec**
  (= msi). Its log says "Version 10.8.3 of OPTIC … x86_64_Linux_GNU_15.3.0". RPATH `/data/miniforge3/envs/abinit1083/lib`.
- Libraries: env `s1:/data/miniforge3/envs/abinit1083` created with `conda create --file` from msi's explicit list
  (`build_msi_md5_and_env.txt`, every package pinned by URL and md5; conda checks the md5). Its own
  `conda list --explicit --md5` (`s1_c2d/abinit1083_s1_explicit.txt`) has md5 **ef726c28**, the same file as msi's list
  (98 lines, identical, checked against msi's env at the time of the copy). `ldd` (`s1_c2d/ldd_s1.txt`): 0 not found;
  every library resolves into that env except the system glibc set (libc, libm, libmvec, libdl, libpthread, librt,
  libresolv). Those differ: s1 Ubuntu 24.04.5, glibc 2.39; msi Ubuntu 26.04.1, glibc 2.43.
- CPU: s1 AMD EPYC 7B13 (Milan, Zen 3), 4 cores / 8 vCPU, no AVX-512 (`avx512f` count 0); msi Intel i3-1115G4 (Tiger Lake,
  AVX-512). The binary is compiled for generic x86-64 (conda-forge `-march=nocona`); OpenBLAS picks its kernels at run time.
- Launcher: the env's own `mpiexec` (MPICH 4.3.0, hydra), `OMP_NUM_THREADS=1`, as msi validation 2. The sulfa-queue jobs
  use `$MPIRUN` from the runner's `abinit` env, the same mpich 4.3.0 h1a8bee6_100 build (as on msi for M5).

## Runs (`s1_c2d/run_all_s1.sh`, `run_one_s1.sh`; at most 2 programs at once)

Inputs are the msi files byte for byte (`s1_c2d/runs/inputs.md5`: AlP e17438df / 87719b78; KDP_c v1083_T 2e88a8fe,
v1083_Fn fbef3021; KDP_a `m1/inputs/b2_kdpa_nb160_Fn.in` e7422429). AlP DDK/EVK + WFK copied from
`msi:/data/runs/validation/optic_normalisation/k6/chain` to the same absolute path on s1 (md5 ee4dd9e1 / 38ad6464 /
40c9f87d / 8f9f5569 on both ends), so the AlP inputs need no path edit. KDP_c and KDP_a EVK x/y/z + full-BZ GSR from R2
(`pi-archive/v1_final/...`, presigned GET, `s1_c2d/STAGING_MANIFEST.tsv`), md5 equal to the archive record
(`m1/archive_md5_pi.txt`): KDP_c 122d285e / df57a115 / 6dffc212 / 44a4420a, KDP_a 1db17455 / be86e50e / 07399e1a / 15c0bbc2.

## Result (`s1_c2d/compare_s1.py` → `compare_s1.txt`, `.json`)

| Comparison | Files byte-identical | Wall s1 (msi) | Max RSS per rank |
|---|---|---|---|
| AlP k6 `.TRUE.` (nlinopt + nonlin2), s1 vs msi | **15/15** | 18.5 s (28.7 s) | 180 MB |
| AlP k6 `.FALSE.`, s1 vs msi | **15/15** | 1 min 30 s (2 min 16 s) | 180 MB |
| AlP k6 `.FALSE.` 4 ranks vs s1 1 rank, and vs msi 2 ranks | **15/15**, **15/15** | 22.5 s | 182 MB |
| **KDP_c nb160_T** (d14, d36; nlinopt + nonlin2), s1 vs msi | **28/28** | 8 min 47 s (7 min 26 s) | 4.80 GB |
| KDP_c nb160_Fn (new route), s1 vs msi | **14/14** | 4 min 11 s (3 min 31 s) | 4.80 GB |
| KDP_a nb160 `.FALSE.` (5 components, M1 b2 input), s1 1 rank vs msi 1 rank | **35/35** | 10 min 25 s (8 min 45 s) | 4.80 GB |
| **(e) KDP_a nb160 `.FALSE.`, s1 4 ranks vs s1 1 rank** | **35/35** | 2 min 42.5 s (×3.85 faster) | 4.81 GB |
| KDP_a nb160 `.FALSE.`, s1 4 ranks vs msi 1 rank | **35/35** | | |

157 of 157 output files are byte-identical to their references, including linopt.out (msi vs piserver ARM64 had one
last-digit κ value in AlP linopt). The different CPU (no AVX-512), OpenBLAS kernel and glibc libm change no printed digit.
Wall times: the KDP runs ran two at a time beside the SA_ClO4 EVK download (pd-balanced disk), so per-rank speed vs msi is
not a clean benchmark (AlP, compute-bound and small: s1 1.5× faster; KDP, EVK read and memory traffic: 0.85×).

## Verdict: PASS

The msi build copy on s1 reproduces AlP k6 and KDP_c nb160_T to every printed digit (byte-identical files), and (e) is
byte-identical at 1 vs 4 ranks for KDP_a nb160 `.FALSE.`, the plan's strict criterion. s1 may run the 10.8.3 optic
reruns (S1-8, P9) under the per-rerun checks of plan §3 (`RERUN_CHECKS.md`), as msi and piserver do.

## First use: P9 SA_ClO4 optic_hse, 4 ranks (for S1-8 sizing)

sulfa-queue `AR1083-P9-SA_ClO4-optic_hse` (M = 1116, K 84, nband_sum 1012, 6 linear + 8 SHG components), started
13:52:13 UTC. Per rank: VmHWM 9,847,276 kB = 10.1 GB (the EVK read; the plan's 96 B·M²·K = 10.0 GB), steady
6.43–6.46 million kB = 6.6 GB (plan 6.49 GB); all 4 ranks steady 25,764,084 kB = 26.4 GB, MemAvailable never below
38,883,292 kB = 39.8 GB of MemTotal 67.4 GB (5-s samples from 13:52:39 UTC, `mem5s_optic_hse.txt`), no swap. Time: EVK read 1.3 min, 6 linear components
11.5 min (~2 min each), SHG 14.5 min per component (two measured), so ~2 h 10 min per run (plan: 1.09 h per component on
one c2d core, i.e. 16.4 min on 4).
