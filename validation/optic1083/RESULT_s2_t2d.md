# ABINIT 10.8.3 optic, msi x86 build copied to s2 (t2d-standard-4): validation, 18 Nov 2026

Plan `reports/PLAN_2026-11-16_decisions.md` §3, "Other machines", as done for s1 (`RESULT_s1_c2d.md`): on a VM, the msi
build copy must reproduce AlP k6 and KDP_c nb160_T to the printed digit, then pass (e), the rank-count check. sulfa-queue
job **OPT1083CHK-s2** (lane 2, `vm/s2_lane2.py` group `chk`; `s2_t2d/run_all_s2.sh`, `run_one_s2.sh`,
`compare_s2.sh`). Every s2 optic job of lane 2 (S2L2-SA_NO3-stage_evk, the SA_H2PO4 nb14 group) depends on it.

## Setup

- Machine: snlo-s2 (gcp-skdt-1), t2d-standard-4: AMD EPYC 7B13 (Milan), 4 vCPU (1 thread per core), no AVX-512
  (`avx512f` 0), 15.4 GB MemAvailable at the start; Ubuntu 24.04.5, glibc 2.39 (msi: Intel i3-1115G4 with AVX-512,
  Ubuntu 26.04.1, glibc 2.43).
- Binary: `/data/build/abinit1083/abinit-10.8.3/build/src/98_main/optic`, md5 **c038e3cdad60fb1fe4c3d62fb62951ec**
  (= msi = s1; checked by `run_all_s2.sh` before any run and in every `*.run_meta.txt`). Log: "Version 10.8.3 of OPTIC …
  x86_64_Linux_GNU_15.3.0". Env `abinit1083` from msi's explicit list (`s2_t2d/abinit1083_s2_explicit.txt`, md5
  ef726c28 = s1 = msi list); `s2_t2d/ldd_s2.txt`.
- Launcher: the runner's `$MPIRUN` (`mpirun -np 4 -bind-to core`, `/data/miniforge3/envs/abinit/bin/mpirun`), one optic
  program at a time.
- Inputs = the msi files byte for byte (`s2_t2d/runs/inputs.md5`), AlP chain (`runs/alp_chain.md5`) and the KDP_c /
  KDP_a EVK x/y/z + full-BZ GSR (staged from R2, `s2_t2d/STAGING_MANIFEST.tsv`, md5 = archive record): all `md5sum -c`
  OK on s2 before the runs (`seg0/inputs_md5_check.txt`).

## Run

One attempt (segment 0), 06:41:53 – 07:17:26 UTC 18 Nov (2,133 s), rc 0, no restart. Reference lists `s2_t2d/ref/*.md5`
are the msi outputs (re-checked on the Pi 18 Nov against `AlP_k6/`, `KDP_c_nb160/` and `m1/runs/b2_kdpa_nb160_Fn/`:
15/15, 15/15, 15/15 (np2), 28/28, 14/14, 35/35).

## Result (`seg0/compare_s2.txt`, md5 b44467c0; re-verified on the Pi with `md5sum -c` of the same lists: 171/171 OK)

| Comparison | Files byte-identical | Wall s2 (msi; s1) | Max RSS per rank |
|---|---|---|---|
| AlP k6 `.TRUE.` (nlinopt + nonlin2), s2 vs msi | **15/15** | 19.9 s (28.7 s; 18.5 s) | 178 MB |
| AlP k6 `.FALSE.`, s2 vs msi | **15/15** | 1 min 35.5 s (2 min 16 s; 1 min 30 s) | 178 MB |
| (e) AlP k6 `.FALSE.` 4 ranks vs msi 1 rank (= msi 2 ranks) | **15/15** | 24.2 s | 181 MB |
| **KDP_c nb160_T** (d14, d36; nlinopt + nonlin2), s2 vs msi | **28/28** | 9 min 29 s (7 min 26 s; 8 min 47 s) | 4.80 GB |
| KDP_c nb160_Fn (new route), s2 vs msi | **14/14** | 4 min 28 s (3 min 31 s; 4 min 11 s) | 4.80 GB |
| (e) KDP_c nb160_Fn, s2 2 ranks vs msi 1 rank | **14/14** | 2 min 17.7 s | 4.80 GB |
| KDP_a nb160 `.FALSE.` (5 components, M1 b2 input), s2 1 rank vs msi 1 rank | **35/35** | 10 min 52 s (8 min 45 s; 10 min 25 s) | 4.80 GB |
| **(e) KDP_a nb160 `.FALSE.`, s2 2 ranks vs msi 1 rank** | **35/35** | 5 min 38.7 s (×1.93 faster) | 4.80 GB |

171 of 171 compared output files (`*.out`: ChiTotRe/Im, ChiRe/Im/Dec/Abs, ChiSHG*, linopt) are byte-identical to msi.
The rank check is 1 vs 2 ranks for the KDP runs (4 ranks of KDP nb160 need 4 × 4.8 GB, more than s2's 16 GB; the s1
check used 1 vs 4) and 1 vs 4 ranks for AlP. The different CPU (no AVX-512), OpenBLAS kernel and glibc change no printed
digit, as on s1.

## Verdict: PASS

The msi build copy on s2 reproduces AlP k6 and KDP_c nb160_T to every printed digit (byte-identical files), and (e) is
byte-identical at 1 vs 2 ranks for KDP_a / KDP_c nb160 `.FALSE.` and at 1 vs 4 ranks for AlP. s2 may run the 10.8.3 optic
reruns of lane 2 under the per-rerun checks of plan §3 (`RERUN_CHECKS.md`), as msi, piserver and s1 do. The job's
`success_if` released the queued s2 jobs behind it: the SA_H2PO4 nb14 group (AR1083-H2C-*) is running (7 of its 48
optic jobs done, rc 0, at ~09:30 UTC 18 Nov).

## Files

- Repo: `s2_t2d/seg0/` (run outputs without the `*_OPTIC.nc` files; `seg0/MD5SUMS`, 214 files, md5 54c54660).
- Archive (all 226 files incl. OPTIC.nc, plus the queue record `_queue/OPT1083CHK-s2/`):
  `/root/sulfa-nlo-archive/skdt/s2/validation/optic1083_s2/` (`MD5SUMS` = `MD5SUMS.vm`, 232 files, md5 equal on s2
  and the Pi). On s2: `/data/runs/validation/optic1083_s2/seg0`.
