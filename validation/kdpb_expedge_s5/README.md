# KDP_b_ice experimental-edge optic on s5 (track kdpb-expedge), prepared 20 Nov 2026 ~04:00 IST

This folder prepares the KDP_b_ice experimental-edge ("expedge") optic run on s5. It is approved as B6 (14 Nov; plan
2026-11-17 item 1.9 (d)) under RESTART_PLAN D5, which reads "KDP (7.12 / ~8.0 eV) if `optic` can rerun from the archived
EVK files". The run follows the P7 recipe:
- ABINIT 10.8.3 with `do_antiresonant .FALSE.`, i.e. route (R+AR)/2;
- nband_sum 880 on the r1_final production EVK x/y/z and the full-BZ GSR (968 bands, k 5×5×5);
- one 1-rank job per component: the 6 linear components plus the point-group-222 allowed 123, 213 and 312.

It is queued on s5 behind the KDP_b QE phonon rescue. Nothing here has been staged, submitted or committed, and no VM
state was changed. The s5 checks below were read-only, over ssh.

## 1. E_exp for KDP_b: the convention does NOT fix it

**Where the other two values were set.** PLAN.md §6.4 item 3 (l.295–298) reads: "KDP model (c) against the measured
7.12 eV (tetragonal); model (a) against ~8.0 eV (ferroelectric); the literature spread is ~7–8 eV". It was applied on
14 Nov (PROGRESS l.262), and the rule is to pair each model with the experimental *phase* it represents. The `phase`
fields of the two scissor files show this:

| Model | `phase` field | E_exp | File |
|---|---|---|---|
| (c) KDP_c_midH | "paraelectric tetragonal (I-42d)" | **7.12 eV** (P-KDP; Dmitriev handbook via Jia 2020) | `results/stage3/KDP_c_midH/expedge/scissor_expedge.json` |
| (a) KDP_a_Fdd2 | "ferroelectric (orthorhombic Fdd2)" | **8.0 eV** (F-KDP; Ogorodnikov 2001, Jia 2020) | `results/stage3/KDP_a_Fdd2/expedge/scissor_expedge.json` |

Both values come from the secondary note `reference/plan_research_2026-10-28/plan_literature_result.json`, and neither
primary source has been read yet.

**Why the rule does not decide KDP_b.** Model (b) has ice-rule ordered H in the 295 K tetragonal cell (Nelmes 1982;
`structures/ordered/README.md`).
- Its space group is P2₁2₁2₁ (point group 222). That is neither I-42d nor Fdd2, and it is non-polar, so it is not the
  ferroelectric mm2 phase either.
- It shares the lattice of (c). Its H order is not (a)'s: every PO4 in (b) has a lateral proton pair, every PO4 in (a) a
  polar one (`structures/ordered/README.md` l.144-145); (b) was chosen non-polar, like the paraelectric phase whose d36
  is the benchmark (l.138).
- §6.4.3 names only (c) and (a). D5 lists "7.12 / ~8.0" without saying which model takes which value.
- The 14 Nov B6 entry (`reference/plan_research_2026-11-14/remaining_work.md` l.79) says: **"Which gap to use is
  undecided"**.

**Options.** All three use the same recipe, `scripts/scissor_expedge_nc.py` (04e722a4): E_exp − E_g^ABINIT(band edges).
For KDP_b, E_g^ABINIT(band edges) is 5.6511 + 0.0243 = 5.6754 eV, and the NC route equals the US route in both cases.

| Option | E_exp | Scissor | Basis | Jobs |
|---|---|---|---|---|
| A | 7.12 eV | 1.4446 eV = 0.0530881 Ha | Same 295 K tetragonal cell as (c). This is the RT crystal that the d36 and Δn benchmarks measure. The (b)−(c) difference then isolates the effect of H order | group `e712` |
| B | 8.0 eV | 2.3246 eV = 0.0854275 Ha | Same edge as (a): isolates the structure effect (a) vs (b) at one edge | group `e800` |
| C | both | as A and B | Brackets the "~7–8 eV" spread of §6.4.3, so the choice moves to reporting | `e712` then `e800`; +~4.7 h |

**Lead's decision (20 Nov 2026 ~04:40 IST): option A, 7.12 eV.** §6.4.3's rule pairs each model with the experimental
phase it represents; (b) is the ordered model of the 295 K paraelectric tetragonal crystal (non-polar, lateral protons,
in the I-42d cell), so it takes that phase's edge, as (c) does. Group `e800` is prepared but not submitted. The scissor
files are in `inputs/e712/` and `inputs/e800/`; their `E_exp_source_status` field (written before the decision) says
the choice is open: the decision is recorded here and in PROGRESS.md.

## 2. s5, read-only (19 Nov 22:20 UTC)

- **Machine:** t2d-standard-4, AMD EPYC 7B13, 4 cores with 1 thread each, so the runner capacity is 4. MemTotal is
  16.37 GB, with **no swap**. /data has 159 GB free (169.3 GB by `df -B1`). The OS is Ubuntu 24.04.5 with glibc 2.39,
  as on s2. conda is 26.7.2, and mpich hydra is 4.3.0.
- **Missing: the optic 10.8.3 build is not on s5.**
  - `/data/build` does not exist.
  - The env list holds only `abinit` (ABINIT/optic 10.0.3), `py` and `qe`.
  - `/data/runs/ar1083` does not exist.
  - conda-forge is reachable (HTTP 200).

  So this track installs the msi build the same way as on s1 and s2:
  - the binary `c038e3cd` is copied msi → Pi → s5;
  - the env `abinit1083` is created from the explicit list `ef726c28`;
  - the plan §3 "Other machines" copy check (`OPT1083CHK-s5`) must pass before any optic job.
- **Peak memory per optic job is 11.04 GB, not 6.8 GB.** The P7 KDP_b runs on piserver (all 36, archive
  `piserver/ar1083/KDP_b_ice/production_ar1083`) show:
  - GNU time max RSS of 11,036,872–11,043,340 kB, which matches SPLIT.md's 11.1e6 kB read-peak estimate;
  - the "6.8 GB" figure is the 60-s RSS sampling in `mem_*.txt`, which misses the EVK-read peak.

  With no swap, two such jobs cannot run together. Each job therefore declares **cores 4** (the whole VM), as the s2
  jobs do. s2 ran 11.97 GB peaks on the same machine type.
- **Queue order (vm/runner/sulfa_runner.py `schedule()`).**
  - Jobs run in submission order (`seq`), and dependencies are respected.
  - At the first ready job that lacks cores, the loop `break`s: strict FIFO, with no backfilling.
  - Live state: `KDP_b_ice-phr_b1` is running on 4 cores, and `b2` is queued with "waiting for cores". `collect` and
    `dynmat` still say "submitted", so the loop never reaches them.
  - Anything submitted later therefore cannot start before b2. When b2 ends, collect starts in the same pass, and then
    dynmat.
  - `retry` keeps a job's `seq`.

## 3. Decision on `depends_on KDP_b_ice-phr_dynmat`

FIFO alone already keeps the rescue first while it succeeds. The **first** job, `OPT1083CHK-s5`, still gets
`depends_on: ["KDP_b_ice-phr_dynmat"]`, for two reasons:
- If the rescue is resubmitted under new job IDs, those IDs get a later `seq` and could fall behind this group.
- If a rescue job fails, this group should block, not take the VM. The s5 dead-man then powers off after 30 min, instead
  of running ~5 h while the rescue is retried.

To run the group anyway after such a failure, repoint the check to any job that is `done`:
`python3 /data/runs/ar1083/tools/s5_queue.py repoint OPT1083CHK-s5 LFC2-KDP0-full --yes`.

Inside each group the jobs form a chain. The first optic job depends on `OPT1083CHK-s5`, which succeeds only on
`COMPARE_S5 PASS`.

## 4. Files (md5 in `MD5SUMS`)

- **`make_kdpb_expedge.py`:** writes the inputs using the helper functions of `scripts/make_ar1083_inputs.py`
  (8495cba8), loaded with ast.
  - Its self-test reproduces the 9 P7 `optic_hse_*` inputs byte for byte (INPUTS_MD5 of `production_ar1083`).
  - Each new input differs from the P7 input for the same component **in the scissor line only**.
  - The source is `results/stage3/KDP_b_ice/production/optic_expedge.in` (ac3bf1ee, which equals the `systems/` copy).
- **`inputs/e712/`, `inputs/e800/`:** 9 inputs each, plus `INPUTS_MD5.txt`, `INPUTS_DIFF.txt` and
  `scissor_expedge.json`.
- **`chk/`:** the s5 copy check. It is s2's check (`validation/optic1083/s2_t2d`) without the KDP_a rows; the plan rule
  needs only AlP k6, KDP_c nb160_T and (e).
  - **Deviation (recorded):** decisions.md l.95 defines (e) on a VM copy as "KDP_a nb160 .FALSE. 1 vs 4 ranks", and s2
    kept the KDP_a rows. s5 leaves them out: every expedge job runs 1 rank, and AlP 1 vs 4 plus KDP_c Fn 1 vs 2 still
    cover the rank count. State this in `RESULT_s5_t2d.md`.
  - `run_all_s5.sh`, `compare_s5.sh` (6 runs, 101 files byte-identical to msi);
  - `run_one_s2.sh` (verbatim, 2ee3b657);
  - `ref/`, `runs/`, and the explicit list `abinit1083_explicit.txt` (ef726c28).
- **`make_jobs.py`:** writes `jobs/{chk,e712,e800}/*.json` and `ORDER.txt` (19 jobs).
  - It validates every job with the runner's own `normalize_job()`, using s5's `/etc/sulfa-runner.json` (copy:
    `s5_sulfa-runner.json`) at capacity 4: **19/19 VALID**.
  - Each optic job gets `MPIRUN 'mpirun -np 1 -bind-to core'`.
  - On s5, `s5_queue.py submit` repeats `sulfa-queue validate` before it submits.
- **`stage_s5.sh`:** stages from the Pi to s5 with md5 checked on both ends. It has `--list` and `--dry-run` (the dry run
  passed: 75 files, 8,293 MB) and `--no-env`.
  - Archive md5 is checked against the records: `p6/archive_md5_kdpb.txt` and the `s2_t2d` manifest.
  - The binary and the AlP chain go msi → Pi, with md5 on both ends.
  - Everything is copied Pi → s5 with `rsync --partial` (5 tries), then one `md5sum -c` runs on s5, and
    `MD5SUMS.archive` is written in each EVK folder.
  - Finally it runs `conda create` for `abinit1083` and checks the env's list md5 and `ldd`.
  - It never touches R2.
- **`s5_queue.py`:** the `submit` and `repoint` functions of `vm/s2_lane2.py`, with s5 paths.

## 5. Exact sequence (from the Pi, repo root; run the staging now, while the rescue runs)

```
cd /root/workspace/R012_sulfa-nlo
python3 -I validation/kdpb_expedge_s5/make_kdpb_expedge.py      # self-test PASS, 18 inputs (idempotent)
python3 -I validation/kdpb_expedge_s5/make_jobs.py              # 19/19 VALID (idempotent)
(cd validation/kdpb_expedge_s5 && md5sum -c --quiet MD5SUMS)
python3 tools/gcp_vm.py status --slot s5                         # RUNNING; window end ~21:28 UTC 21 Nov
validation/kdpb_expedge_s5/stage_s5.sh --dry-run                 # STAGE_S5_OK
validation/kdpb_expedge_s5/stage_s5.sh                           # ~8.3 GB up + env; must end STAGE_S5_OK
Q='python3 /data/runs/ar1083/tools/s5_queue.py submit /data/runs/ar1083/jobs_s5'
python3 tools/gcp_vm.py --slot s5 ssh -- "$Q/chk"                # dry run: validate 1/1 OK
python3 tools/gcp_vm.py --slot s5 ssh -- "$Q/chk --yes"
python3 tools/gcp_vm.py --slot s5 ssh -- "$Q/e712 --yes"         # option A or C (dry run first without --yes)
python3 tools/gcp_vm.py --slot s5 ssh -- "$Q/e800 --yes"         # option B or C
python3 tools/gcp_vm.py --slot s5 ssh -- "sulfa-queue status | tail -25"
#   expect: phr_b1 running, phr_b2 'waiting for cores', the rest 'submitted'
```

Afterwards, once the queue is empty, the dead-man powers s5 off after 30 min. The `watch` command does not restart a
guest poweroff.

Close-out steps:
1. Pull `/data/runs/ar1083/KDP_b_ice/` and `/data/queue/{OPT1083CHK-s5,AR1083-S5X-*}` to
   `/root/sulfa-nlo-archive/skdt2/s5/ar1083/`, with md5 checked on both ends.
2. Pull `chk/seg*/` to the repo, as was done for `s2_t2d/seg0`, and write `RESULT_s5_t2d.md`.
3. Run the plan §3 per-rerun check on every SHG job: static (R+AR) − 2R ≤ 0.4 %
   (`validation/optic1083/reruns/check_rerun.py`). The scissor is new, so there is no archive R comparison.
4. Merge by dropping `_lin<ij>` and `_shg<ijk>` (SPLIT.md, with a MERGE_MAP per group) into
   `results/stage3/KDP_b_ice/expedge_ar1083[_E7p12|_E8p00]/`, and copy that group's `inputs/e712/scissor_expedge.json`
   there too (`expedge_rows.py` reads it from the folder; KDP_b has no `expedge/` fallback). Its "plan" field reads
   "item 1.9 (a)" (hard-coded in `scissor_expedge_nc.py`); KDP_b is item 1.9 (d): cosmetic, left as generated.
5. Run `scripts/optic_analysis.py`, then write the rows.

## 6. Estimates (est.)

Timings are scaled by nband_sum² × K from the same machine type: s2 t2d-standard-4 ran the SA_H2PO4 nb14 jobs at
nbs 1012 and 1288, K 63, giving linear 415 and 685 s and SHG 2,970 and 4,646 s. KDP_b has nbs 880 and K 125. The
piserver P7 times divided by 1.62 (KDP_c nb160 Fn: piserver 7:14 vs s2 4:28) agree.

| Item | Wall time on s5 |
|---|---|
| OPT1083CHK-s5 | ~20 min (s2: 18.6 min for the same runs) |
| One E group (6 linear at ~10.5 min + 3 SHG at ~1.2 h) | ~4.7 h (4.4–5.2) |
| Check + one group (A or B) | ~5.0 h (4.7–5.6) |
| Check + both groups (C) | ~9.7 h (9.1–10.8) |

- **Timing:** the rescue ends ~05–09 UTC 20 Nov (est.). Option A or B would then end ~10–14:30 UTC and option C
  ~15–19:30 UTC, all inside s5's 48-h window.
- **Staging:** 8.29 GB from the Pi. The upload rate is not measured: about 15 min at 10 MB/s, about 70 min at 2 MB/s.
  It is off the critical path if started now.
- **Disk:** about 8.3 GB of files plus about 1–2 GB for the env, against 159 GB free.

## 7. Proposed `results/summary.csv` rows (names only; the lead appends)

The names follow the (R+AR)/2 expedge convention (`scripts/expedge_rows.py`, PLAN_2026-11-16_decisions.md l.101), as
the SA_NO3 and KDP_a/KDP_c expedge rows appended on 20 Nov (commit fab8034). For KDP_b_ice:
- `d36_1064nm_expedge_RAR2`
- `d36_1550nm_expedge_RAR2`
- `d36_lowest_omega_expedge_RAR2`
- `Delta_n_1064nm_expedge_RAR2`
- `Delta_n_532nm_expedge_RAR2`

If group `e800` is ever run, tag both sets: `…_expedge_E7p12_RAR2` and `…_expedge_E8p00_RAR2`.

Put E_exp, the scissor and the open status of the choice in `level_of_theory` and `note`, as the KDP_a and KDP_c
expedge rows do. In the note, give d14 and d25 separately, because point group 222 makes d14, d25 and d36 independent.
`scripts/expedge_rows.py` cannot write these rows: it is hard-coded to KDP_a/c, nband_sum 440, and d14 = d25 for
KDP_c. It needs a KDP_b branch.
