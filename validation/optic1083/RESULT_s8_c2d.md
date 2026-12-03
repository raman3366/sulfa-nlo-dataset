# ABINIT 10.8.3 optic, msi x86 build copied to s8 (c2d-highmem-32): validation, 29 Nov 2026

Plan `reports/PLAN_2026-11-16_decisions.md` §3, "Other machines", as done for s1, s2, s4 and s5: on a VM, the msi build copy
must reproduce AlP k6 and KDP_c nb160_T to the printed digit, then pass (e), the rank-count check. Item 3.6
(`reports/item36_20261129/DESIGN.md` §10 step B2, verifier note: s8 is a new machine for optic c038e3cd). sulfa-queue job
**OPT1083CHK-s8**; scripts `s8_c2d/chk/` = `stage_d2/a8/chk/` (the OPT1083CHK-s4 set, itself the s5 set) with s4 -> s8
only (comments aside, `diff` after s8 -> s4 is empty); staging `s8_c2d/stage_s8.sh` (trimmed `stage_d2/stage_a8_s4.sh`).

## Setup

- Machine: snlo-s8 (gcp-skdt-1, us-west1-a, Spot), c2d-highmem-32: AMD EPYC 7B13, 16 cores × 2 threads, no AVX-512
  (`avx512f` 0), 251 GiB, 64 GiB swapfile; Ubuntu 24.04.5. Step-0 validation PASS (`../c2d-highmem-32_s8_20261129/`).
- Binary: `/data/build/abinit1083/abinit-10.8.3/build/src/98_main/optic`, md5 **c038e3cdad60fb1fe4c3d62fb62951ec**
  (= msi = s1 = s2 = s4 = s5; checked by `run_all_s8.sh` before any run and in every `*.run_meta.txt`); log "Version 10.8.3
  of OPTIC". Env `abinit1083` created on s8 from msi's explicit list: s8's own list `s8_c2d/abinit1083_s8_explicit.txt` md5
  ef726c28 (= msi); `s8_c2d/ldd_s8.txt`: 0 "not found".
- Staging (`stage_s8.sh`, STAGE_S8_OK 06:46 UTC; log `/root/sulfa-nlo-archive/logs/stage_s8_optic1083_20261129.log`):
  26 files (`s8_c2d/STAGING_MANIFEST.tsv`: KDP_c_midH EVK x/y/z + full-BZ GSR from the Pi archive v1_final, md5 = the s2
  record; optic and AlP k6 chain from the Pi copies, md5 = records; chk bundle; job JSON fca4ef29), Pi md5 = record,
  `md5sum -c` on s8 of the whole manifest OK.
- Launcher: the runner's `$MPIRUN` (`mpirun -np 4 -bind-to core`, `/data/miniforge3/envs/abinit/bin/mpirun`), one optic
  program at a time; queue otherwise empty.

## Run and result

One attempt (segment 0), 06:46:54–07:04:27 UTC 29 Nov (1,053.5 s), rc 0, no restart. `compare_s8.txt` (md5 59651c4b):

| Comparison | Files byte-identical | Wall s8 | Max RSS per rank |
|---|---|---|---|
| AlP k6 `.TRUE.` (nlinopt + nonlin2), s8 vs msi | **15/15** | 18.3 s | 183 MB |
| AlP k6 `.FALSE.`, s8 vs msi | **15/15** | 1 min 29.3 s | 183 MB |
| (e) AlP k6 `.FALSE.` 4 ranks vs msi 1 rank (= msi 2 ranks) | **15/15** | 22.6 s | 185 MB |
| **KDP_c nb160_T** (d14, d36), s8 vs msi | **28/28** | 8 min 48.6 s | 4.81 GB |
| KDP_c nb160_Fn, s8 vs msi | **14/14** | 4 min 11.8 s | 4.81 GB |
| (e) KDP_c nb160_Fn, s8 2 ranks vs msi 1 rank | **14/14** | 2 min 8.8 s | 4.81 GB |

101 of 101 compared output files are byte-identical to msi; re-verified on the Pi from the archive copy with `md5sum -c`
of the same reference lists (`chk/ref/*.md5`): 101/101 OK.

## Verdict: PASS

The msi build copy on s8 reproduces AlP k6 and KDP_c nb160_T to every printed digit, and (e) is byte-identical at 1 vs 4
ranks (AlP) and 1 vs 2 ranks (KDP_c Fn). s8 may run the item-3.6 10.8.3 optic runs O1–O3 under the per-rerun checks of
plan §3 (`RERUN_CHECKS.md`).

## Files

- Repo: `s8_c2d/seg0/` (run outputs without the 6 `*_OPTIC.nc` files and without the 8 EVK/GSR symlinks; `seg0/MD5SUMS`,
  134 files, md5 31ccfd94), `s8_c2d/compare_s8.txt`.
- Archive (all files incl. OPTIC.nc, the queue record `_queue/OPT1083CHK-s8/`, `_jobs/`, env list, ldd, create_env.log):
  `/root/sulfa-nlo-archive/skdt/s8/validation/optic1083_s8/` (`MD5SUMS` = `MD5SUMS.vm`, 151 files, md5 9810316a, equal on s8
  and the Pi). On s8: `/data/runs/validation/optic1083_s8/seg0`.
