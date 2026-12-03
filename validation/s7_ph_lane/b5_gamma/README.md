# B5: salt Γ phonons (ph.x + D3) on s7 after the E-field lane (20 Nov 2026): prepared, not submitted

Item 3.1 of `reports/PLAN_quality_novelty_2026-11-17.md` (PLAN.md §6.4.2): full QE 7.5 Γ phonons of SA_NO3, SA_H2PO4 and
SA_ClO4 with the Grimme-D3 Hessian, ε∞ and Z\*. They give the stability of the optics geometries, Z\*, IR intensities for the
SI and the lattice term of Δn(1064). They run on s7 (gcp-skdt-3, t2d-standard-4: 4 cores, 16 GiB) behind the queued SA_NO3
E-field set, so s7 does not power off when `SA_NO3-ph_eps_lnoloc` ends (~10–12 UTC 20 Nov, est.).

Nothing has been staged or submitted, and no queue or VM was changed. The only VM access was read-only ssh to s7 (`cat`,
`md5sum`, `ls`, `df`).

## 1. Why this item

**Candidates checked for s7** (16 GiB, 4 cores, approved, not finished):

| Candidate | Approved? | Fits s7? | Verdict |
|---|---|---|---|
| **B5 salt Γ phonons** (3.1) | In scope: PLAN D1 (28 Oct) §6.4.2, D7 ("no imaginary modes"), HANDOVER Stage 5, RESTART item 12 / §4. Timing: after go (D2), "or earlier if credit remains after 2.2 and 2.3" (3.1). See §9 | yes: E-field runs of the same cells peaked at 0.92 / 1.08 GB per rank (GNU time), ~4–4.4 GB for 4 ranks | **chosen** |
| KDP_b expedge option C (e800) | no (option A chosen 20 Nov) | — | no |
| LF χ(2) step 1 IPA side | yes (Q3) | no: 41 GiB | no |
| LF χ(2) step 1 salt part | yes (Q3), after the KDP_a result | not designed | no |
| SA_Cl / SA_SO4 DFPT ε∞ (Q2) | yes | no: SA_Cl uses 29–31 GiB (s6); SA_SO4 is larger | no |
| 1.9 (e) HSE full-k / q-mesh checks | 29 Oct (D5), but the 17 Nov review needs Anantha's OK on the two-cell subset and a new NC 90-Ry route | not designed, RAM unmeasured | not ready |
| 3.6 optB88-geometry SA_NO3 optics | asked of Anantha 20 Nov, no answer yet | no (> 16 GB per optic rank) | no |
| PySCF α/β (Q1) | yes, after a CPKS-vs-finite-field validation (17 Nov review); msi lane | not designed | not ready |

B5 is the only approved item that is ready and fits.
- Its inputs exist: `systems/<ID>/04_phonons/ph_gamma.in`, `dynmat.in`. The md5 equals `system_info.json` and the s7 work
  copies.
- Its pw.x save and D3 Hessian are already on s7 for SA_H2PO4 and SA_ClO4. SA_NO3's are made by the queued SA_NO3 set.
- The E-field-only part ran first, as 3.1 asked: SA_H2PO4 is done and SA_ClO4 is finishing.
- It is required work for the paper: the HANDOVER/D7 stability criterion and the 1064-nm lattice term.

## 2. Procedure

This is the procedure of `validation/ph_rescue_20261119` (README §3 and the rule in §6), using its tools **unchanged**:
`stage_rescue.sh` 35a946d7, `check_fresh.py` a3b6df5d, `assemble_collect.py` 1bced6f9 and `make_rescue_inputs.py` f62e1990.
These are the same md5 as on s7 in `/data/runs/ph_rescue_20261119/tools`.

**No ph.x run recovers.** The only exception is the collect step, which solves nothing.

**Per system**, with prefix `<ID>_ph`. The production folder is `/data/runs/<ID>/04_phonons` on s7, the ph_scf/ph_d3hess
work copy, and is only read. The B5 folders are `/data/runs/<ID>/04_phonons_b5/<tag>`.

- **`<ID>-b5_c01`.** Fresh irreps 1..b with `start_irr = 1`, plus `epsil = .true.`.
  - `start_irr = 1` keeps irrep 0. The code clears it only for `start_irr > 1` (`check_if_partial_dyn.f90:96`).
    `start_irr = last_irr = 0` would only write the patterns and stop (`check_initial_status.f90:160`).
  - So c01 computes dynmat0 (Ewald, US/PAW, NLCC and the D3 Hessian, read from `tmp/<prefix>.hess`, symlinked by
    `stage_rescue.sh`), then solve_e and zstar_eu, then irreps 1..b. This is the start of any normal fresh ph.x run.
  - Steps: (0) a design check plus stage; (1) ph.x; (2) `check_fresh.py fresh --irr 1 b --epsil --patterns-md5` and
    `check_irr0.py`; (3) cleanup.
- **`<ID>-b5_cNN`.** Fresh irreps a..b with `epsil = .false.`. Steps: (0) design check plus stage; (1) ph.x;
  (2) `check_fresh.py fresh --irr a b --patterns-md5`; (3) cleanup.
- **`<ID>-b5_collect`.** Steps:
  - (0) stage `ph_collect.in`, which is the input of record plus `recover = .true.`;
  - (1) `assemble_collect.py`:
    - every partial is checked against the `PARTIALS.md5` that its chunk wrote right after its check passed;
    - irreps must be contiguous from 0 to nirr;
    - `control_ph.xml` and `tensors.xml` come from c01, and `status_run.xml` from the last chunk;
    - every patterns md5 must equal the design;
  - (2) ph.x collect;
  - (3) `check_fresh.py collect --nirr N`: all irreps Done, none solved, no E-field, no dvanqq, and ε and Z\* printed.
- **`<ID>-b5_dynmat`.** `dynmat.x` with `asr = 'crystal'`, using the `dynmat.in` of record.

**Chunk inputs.** Each is the `ph_gamma.in` of record with only `start_irr`, `last_irr`, `recover = .false.` and `epsil`
set. `epsil` is T in c01 only. `max_seconds` is removed, so the QE default of 1e7 s applies. The selftest checks this key
by key against the record.

**Restarts.** Chunks are `restartable: false` and `rerun_on_interrupt: true`. An interrupted step reruns fresh, and the
runner removes stale `<prefix>.EXIT` stop files first. The ph.x step passes only with `JOB DONE.` and without an early-stop
message (`stopped by user request`, `Maximum CPU time exceeded`): ph.x prints `JOB DONE.` after such a stop too, and the
runner's `finished_anyway()` would then move a run cut by a VM shutdown on to the check step (→ failed) instead of
rerunning it (verifier fix, 20 Nov). `timeout_h` counts all segments of a job, so a chunk cut late and rerun can still
reach its timeout; keep window ends at chunk boundaries (§5).

**Design check (step 0 of every chunk).** The patterns md5 in the job must equal the production phsave's
`patterns.1.xml`, which the fresh eps runs wrote. If it does not, the job stops in seconds, before any compute.
- Patterns are deterministic. Each salt's setcheck copy and its production phsave have the same md5: SA_H2PO4 9e168fa6,
  SA_ClO4 d187860e.
- KDP_b's trans=.true. setcheck and its trans=.false. lrpa/lnoloc runs both gave 0472ad2f on s7, so the `trans` flag does
  not change the patterns.

**`check_irr0.py` (new, standard library only).** `check_fresh.py` does not look at irrep 0. This tool passes only if:
- the D3 Hessian was read, not computed;
- dynmat0 shows exactly 1 call;
- `dynmat.1.0.xml` has DONE_IRR true, (3 nat)² finite values that are not all zero, and was written after the ph.x start.

It records the Hessian's size, mtime and md5.

**Cleanup (step 3 of every chunk).** It first checks again that the check passed, then writes `PARTIALS.md5`. It then
deletes only the chunk's own regenerable scratch files:
- the md5-checked copy of the pw.x save;
- ph.x's `_ph0` work files. After a partial run ph.x keeps these (`close_phq(.TRUE.)`). For SA_ClO4 lnoloc they are
  11 GB; est. ≤ 20 GB per chunk.

It keeps `tmp/_ph0/<prefix>.phsave`, all outputs and the Hessian symlink.
- It uses `find -type f -delete`, never `rm -rf`, as the existing `cleanup_wfk` / `cleanup_prev` jobs do. The list is kept
  in `CLEANUP_LIST.txt`.
- Without it, 39 chunks × ~12–20 GB would fill s7's disk (82 GB free) after about 4 chunks. The runner would then start
  nothing (min_free_gb 10), and s7 would idle.

**Dependencies and order** (strict FIFO, `vm/runner/sulfa_runner.py` `schedule`):
- Every c01 depends on `SA_NO3-ph_eps_lnoloc`, the last job now queued on s7.
- cNN depends on its system's c01, so the first chunk validates the design: patterns md5, irrep 0, ε/Z\*.
- collect depends on all of the system's chunks, and dynmat on collect.
- Order: SA_NO3 → SA_H2PO4 → SA_ClO4, smallest first.
- A failed chunk blocks only its own system's collect. A failed c01 blocks only its own system. The next system goes on,
  so s7 does not idle.

**Memory.** The E-field runs peaked at 0.92 GB (SA_ClO4) and 1.08 GB (SA_H2PO4) for the largest rank. Phonon chunks add
the per-irrep arrays, est. ≤ 8 GB in total of 16 GiB. c01 measures the real value (`*.time`).

## 3. Sizing (est.; `sizing.py` → `sizing.json`, `make_b5_jobs.py` → `CHUNKS.md`)

**Measured on s7** (4 ranks, `-nk 1`): `ph_eps_full.seg0.out` for SA_H2PO4 and SA_ClO4.

| | Set-up | T_E (16 / 17 iterations) | zstar_eu |
|---|---|---|---|
| SA_H2PO4 | 1986 s | 6733 s | 6838 s |
| SA_ClO4 | 1732 s | 8919 s | 7530 s |

**Per-irrep ratio.** This is the ratio r = (irrep wall) / (T_E / 3) in the three fresh KDP segments (`ph_timing.py` table):
- mean over irreps: 0.824–0.945;
- largest single irrep: 1.431.

**Per mode, est.** (low / high / bound):
- SA_H2PO4: 1850 / 2121 / 3213 s;
- SA_ClO4: 2450 / 2809 / 4256 s;
- SA_NO3: 1262 / 1446 / 2629 s.

SA_NO3 is scaled from SA_H2PO4 by nk·nbnd·npw of the pw.x estimates, a factor of 0.682. The same scaling predicts
SA_ClO4/SA_H2PO4 = 1.27 against a measured 1.32. SA_NO3's bound carries an extra × 1.2.

**Irreps.** They come from the setcheck `patterns.1.xml` files in `refs/`:
- SA_H2PO4: 161 irreps, 162 modes (irrep 131 has 2 modes);
- SA_ClO4: 149 irreps, 150 modes (irrep 57);
- SA_NO3 (Cc, 48 atoms): **not known until `SA_NO3-ph_setcheck` runs**. Both other salts had one 2-mode irrep, so it may be
  143.

**Chunks.** Each chunk holds equal estimated work, targeting about 8 h at the high mean (`--target-h 8`). c01 also carries
the E-field and zstar_eu. timeout_h is 1.5 × the bound, where the bound uses the largest KDP ratio for every irrep.

| System | Chunks | Est. wall (h) | Bound (h) | Chunk est. / bound / timeout (h) |
|---|---|---|---|---|
| SA_NO3 (draft: 144 × 1 mode assumed) | 8 | 55.9–63.3 | 110.6 | 6.7–8.0 / ≤ 14.3 / ≤ 22 |
| SA_H2PO4 | 14 | 94.8–106.9 | 156.1 | 6.7–7.9 / ≤ 11.3 / ≤ 17 |
| SA_ClO4 | 17 | 114.9–129.7 | 190.1 | 6.6–8.3 / ≤ 12.3 / ≤ 19 |
| **all** | 39 (+ 3 collect + 3 dynmat) | **266–300 h (11–12.5 d)** | **457 h (19 d)** | |

- **Duration.** Starting ~10–12 UTC 20 Nov, B5 ends ~1–3 Dec (est.), or ~9 Dec at the bound. s7's delete_by is 15 Dec.
- **Machine time.** 265.6–299.9 h of s7 at the estimates and ≤ 456.8 h at the bound.
- **Core-hours.** 1,060–1,830, against 3.1's 380–840 (95–210 h on 4 cores, made when RAM was unmeasured). COMPUTE_POLICY
  rule 6 replaces 3.1's "I will ask you for the cost".
- **Window.** s7's 96-h window from its 18 Nov 14:47 UTC start ends ~14:47 UTC 22 Nov. B5 needs about 3–5 renewals
  (§5). Each chunk's bound of ≤ 14.3 h fits well inside a window.

## 4. Submit sequence (lead, from the repo root on the Pi)

```bash
P=validation/s7_ph_lane/b5_gamma
# 0. Repo state (H2PO4 + ClO4 jobs are built; SA_NO3 is a draft in jobs_draft/)
python3 -I $P/make_b5_jobs.py check | tail -3        # ... check: 35 jobs ... PASS
python3 -I $P/make_b5_jobs.py selftest | tail -1     # SELFTEST PASS (10/10)

# 1. Once SA_NO3-ph_setcheck is 'done' on s7 (~05:45-06:30 UTC 20 Nov, est.): pull its patterns and build all three
python3 tools/gcp_vm.py --slot s7 ssh -- "sulfa-queue status | tail -12"
bash $P/pull_patterns.sh SA_NO3                      # PULL_OK; prints nirr / modes / multi-mode irreps
python3 -I $P/make_b5_jobs.py build --systems SA_NO3,SA_H2PO4,SA_ClO4   # all VALID; jobs/ = NO3 -> H2PO4 -> ClO4
python3 -I $P/make_b5_jobs.py check | tail -1 && python3 -I $P/make_b5_jobs.py selftest | tail -1
(cd $P && find . -type f ! -name MD5SUMS ! -path '*/__pycache__/*' | LC_ALL=C sort | xargs md5sum > MD5SUMS)

# 2. Stage Pi -> s7 (tools + inputs + jobs; md5 both ends)
bash $P/stage_b5_s7.sh --dry-run                     # STAGE_B5_S7_OK
bash $P/stage_b5_s7.sh                               # must end STAGE_B5_S7_OK

# 3. Submit on s7: validate every file, then submit in ORDER.txt order (queue_submit.py = kdpb_expedge_s5/s5_queue.py)
Q='python3 /data/runs/b5_gamma/tools/queue_submit.py submit /data/runs/b5_gamma/jobs'
python3 tools/gcp_vm.py --slot s7 ssh -- "$Q"        # validate: N/N OK; dry run
python3 tools/gcp_vm.py --slot s7 ssh -- "$Q --yes"  # submitted N jobs: SA_NO3-b5_c01 ... SA_ClO4-b5_dynmat
python3 tools/gcp_vm.py --slot s7 ssh -- "sulfa-queue status | tail -50"
#    expect the B5 jobs 'waiting for dependencies' behind SA_NO3-ph_eps_lnoloc, none 'blocked'
```

Optional, before step 1's build: if SA_NO3's `ph_eps_full.seg0.out` is already done, pull it to the Pi and run
`python3 -I $P/sizing.py --no3-eps-out FILE`. SA_NO3 is then sized from its own measurement, not the scaling.

**Fallback.** Use it if the SA_NO3 setcheck fails, is late, or the lead cannot be there before the anchor ends.
1. Stage and submit the already-built `jobs/` (SA_H2PO4 and SA_ClO4) now, with steps 2–3. The c01 jobs wait for the anchor.
2. Later, after `pull_patterns.sh SA_NO3`, run `make_b5_jobs.py build --systems SA_NO3`, then steps 2–3 again. SA_NO3 then
   runs last.

## 5. While it runs

- **Poll every ≥ 5 min.** Use `sulfa-queue status`. After c01 of each system, read its `check_c01.json`,
  `check_irr0.json` and `*.time`: the real per-irrep times, RSS, and `CLEANUP_LIST.txt` for the scratch size.
  - If the per-irrep time exceeds the bound, cancel the not-yet-started chunks of that system, rebuild with a smaller
    `--target-h` or measured sizing, and resubmit.
- **Window renewals.** These are between chunks only. Set `python3 tools/gcp_vm.py renew-hold --slot s7 --yes` while the
  last chunk that fits the window runs, then run `renew --slot s7 --yes` once it ends. A chunk that a window end cuts
  reruns fresh; that costs time, not correctness.
- **Anchor fails** (`SA_NO3-ph_eps_lnoloc` not done): all c01 jobs turn 'blocked', and the dead-man powers s7 off 30 min
  later. Repoint at once:
  `python3 tools/gcp_vm.py --slot s7 ssh -- "python3 /data/runs/b5_gamma/tools/queue_submit.py repoint <ID>-b5_c01 SA_NO3-ph_d3hess --yes"`,
  one call per system. For SA_H2PO4 and SA_ClO4, any `done` job works.
- **A chunk fails.**
  - Read its segment log and check json.
  - `sulfa-queue retry <job>` reruns it from step 0, i.e. a fresh run. `stage_rescue.sh` re-verifies a complete staging,
    and ph.x overwrites the partials, which check_fresh requires to be newer than the start.
  - Never use `--resume` on a ph.x step.
  - Same error twice: stop and report.
- **Pause** (e.g. if gcp-skdt-3 is needed for SA_SO4's NSCF): set a hold at a chunk boundary and stop
  s7. Finished chunks stay valid, because each is a fresh, checked partial set. The remaining chunks can run later on s7
  or on any 4-rank T2D VM after the save is copied with md5.

## 6. After each `<ID>-b5_dynmat`: verify and record

1. **Pull to the Pi.** Copy the collect folder and, separately, its phsave, because `pull_dir.sh` skips `tmp/`. This is
   as in the rescue README §8 step 5. Then copy it to msi and check the md5.
2. **Verify on msi:**
   `/data/miniforge3/envs/py/bin/python -I verify_collect.py check <collect> <ID>_ph --fresh-out <archived ph_eps_full.out> --json verify.json`.
   The tool is the same file as in the rescue, md5 9f0b757a. Acceptance follows the rescue README §3 step 5:
   - Hermiticity is at the KDP fresh–fresh level (5.0e-3 / 1.8e-3 Ry/bohr² for KDP_a / KDP_b), and every row's
     acoustic-sum residual is at the KDP fresh-row level (≤ 1.8e-3 / 1.4e-3). The bad recovered collections gave 18.5 /
     3.3e4 and row medians 1.05 / 1457;
   - the rebuild equals the dynG within the symmetrisation (C₂ or Cs: `n_symops_used` should be 2);
   - ε∞ and Z\* in the dynG equal c01's `tensors.xml`, and equal the eps_full printed values to print precision;
   - dynmat.x gives 3 acoustic modes near 0 and a maximum below 3800 cm⁻¹;
   - nothing is below −10 cm⁻¹. A persistent small imaginary mode follows PLAN §6.3 (re-test with tighter settings, then
     report). The acceptance itself is unchanged.
3. **Analyse.** Modes, IR, Z\* and the lattice term ε_ion(1064) → Δn(1064), with
   `validation/ph_rescue_20261119/results/KDP_c_midH/ph_gamma_analysis.py`, as for KDP_c.
4. **Record.** summary.csv rows and PROGRESS go in only after the checks pass, with an independent verifier.

## 7. Checks run on 20 Nov (Pi; s7 read-only)

- **`sizing.py`.** Ran on the archived s7 outputs.
- **Source md5s.** The md5 of every input of record equals `system_info.json` and the s7 work copy: ph_gamma.in,
  dynmat.in, scf_ph.in, d3hess.in and ph_eps_full.in of all three salts.
- **Patterns and runner.**
  - `refs/` patterns are md5-equal to s7's setcheck copies and production phsaves.
  - s7's `/etc/sulfa-runner.json` (feb2a71f) is saved as `s7_sulfa-runner.json`.
  - s7's runner `/data/opt/sulfa-runner/sulfa_runner.py` is identical to `vm/runner/sulfa_runner.py` (c62a3833).
- **`make_b5_jobs.py build`.** SA_H2PO4 + SA_ClO4: 35/35 VALID with the runner's own `normalize_job` (s7 config,
  capacity 4). SA_NO3 draft: 10/10 VALID.
- **`make_b5_jobs.py check`: PASS.**
  - jobs/MD5SUMS;
  - 70 tool md5s pinned in the jobs equal the Pi files;
  - input md5s;
  - each collect joins its chunks contiguously 0..nirr, and each part is bound to its chunk's `PARTIALS.md5`;
  - no DRAFT job.
- **`make_b5_jobs.py selftest`: PASS (10/10).**
  - Inputs against the record, key by key, with coverage and epsil only in c01.
  - `check_irr0.py`: PASS on KCl T2 ref and KDP_c seg1 (fresh); FAIL on T2 r1 (start_irr 3) and KDP_c seg2 (recovered).
  - The generated cleanup on a mock chunk pair keeps only the phsave and the symlink, and refuses when the check is not
    PASS.
  - `assemble_collect.py` with the `PARTIALS.md5` lists checks 7/7 partials, and refuses a partial changed after its check.
- **`stage_b5_s7.sh --pi-only` and `--dry-run`: STAGE_B5_S7_OK.**
  - s7 /data has 82 GB free.
  - The anchor `SA_NO3-ph_eps_lnoloc` is queued.
  - None of the 35 job ids is in the queue.
  - The SA_H2PO4 and SA_ClO4 save, xml and Hessian are present, with production patterns equal to the design.
- **`pull_patterns.sh`.** SA_ClO4 gave PULL_OK, an md5 round trip. SA_NO3 gave PULL_FAIL, correctly, because its setcheck
  has not run yet.

## 8. Files

| File | Purpose |
|---|---|
| `sizing.py`, `sizing.json` | per-irrep estimates from measured files |
| `make_b5_jobs.py` | build / check / selftest: inputs (via `make_rescue_inputs.py`), jobs, chunk table |
| `check_irr0.py` | irrep-0 check of c01 (new tool) |
| `pull_patterns.sh` | read-only pull of a setcheck `patterns.1.xml` from s7 into `refs/` |
| `stage_b5_s7.sh` | staging Pi → s7, md5 both ends (`--list`, `--pi-only`, `--dry-run`) |
| `refs/` | SA_H2PO4 / SA_ClO4 setcheck patterns (SA_NO3 to be pulled) |
| `inputs/<ID>/`, `jobs/` | built set (SA_H2PO4, SA_ClO4 now), ORDER.txt, MD5SUMS |
| `inputs_draft/`, `jobs_draft/`, `CHUNKS_draft.*` | SA_NO3 review-only draft (144 × 1 mode assumed); never staged |
| `CHUNKS.json`, `CHUNKS.md` | chunk table with estimates and timeouts |
| `s7_sulfa-runner.json` | s7's runner config used for validation |
| `MD5SUMS` | every file in this folder |

## 9. For Anantha (scope and timing; the lead decides compute)

1. **May B5 start now, before the go/no-go?**
   - PLAN D2 puts the §6.4 cross-checks after the go. Item 3.1 says "after go/no-go, or earlier if resources remain after
     2.2 and 2.3".
   - Q1 (17 Nov) moved the KDP Γ phonons and the salts' E-field part before the go, but not the salt full phonons.
   - **Recommend yes.** It is approved scope and needed for the D7 stability benchmark and the Δn(1064) lattice term.
     Otherwise s7 idles, against the 20 Nov instruction to use full resources. The go/no-go table and its criteria do not
     change.
2. **gcp-skdt-3 priority** (lead's call; Anantha only if it becomes binding).
   - B5 adds ≈ 266–300 h of s7 time (≤ 457 h at the bound).
   - The 20 Nov SA_SO4 12-vCPU decision found that SA_SO4's NSCF fits gcp-skdt-3's allocation only with s7 stopped.
   - B5 can be paused at any chunk boundary without loss, so SA_SO4 keeps priority.
