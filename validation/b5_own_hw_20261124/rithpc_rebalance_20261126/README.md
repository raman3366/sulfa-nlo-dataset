# B5 rebalancing onto rit-hpc (26 Nov 2026): SA_NO3 (msi) and SA_H2PO4 (s7) — prepared, partly staged, not submitted

Anantha, 26 Nov ~12:45 IST: "rit-hpc is now available for compute. start using maximum cores now untill i say to stop."
This package moves the B5 Γ-phonon chunks of SA_NO3 (msi) and SA_H2PO4 (s7, gcp-skdt-3, paid) that have not started yet
to rit-hpc. The lead commands are in `SUBMIT.md`.

**Status.**
- Nothing was submitted, cancelled, retried, held or repointed, on any machine. No VM was started or stopped. Nothing
  was committed.
- Nothing was deleted, except this package's own scratch copies (rit-hpc `/tmp/b5r_validate_20261126`, a scratch folder on the controller).
- msi and s7 were only read: `sulfa-queue status`, `md5sum`, `ls`, `du`, `lscpu`, plus an rsync *read* of msi's
  SA_NO3 ground state (section 8).
- Staged on rit-hpc (section 8): the phase-A files for both systems, the SA_NO3 merge-path files, the msi SA_NO3
  ground-state copy and the msi c01/c02 imports. All transfers were checked by md5 on both ends.
- **rit-hpc rebooted at 12:59 IST (07:29 UTC)**, not by us, while SA_ClO4 c04–c09 were 12 min in. The lead restarted
  the runner, and c04–c09 reran fresh from 07:39 UTC (seg3). That makes three reboots today (section 9, Q4).
- **HOLD (verifier, 26 Nov):** Anantha, ~13:45 IST (PROGRESS row 13:47 IST, commit 68ee824): "after this task dont
  load rit-hpc. wait for my confirmation." Nothing from this package is submitted on rit-hpc, and nothing is cancelled
  on msi or s7, until he confirms. Q1 (section 9) goes to him in the same message; the merge path needs his yes. The
  timelines in sections 1 and 6 assume a start at ~13:00–14:30 UTC 26 Nov and move with his answer (SUBMIT, HOLD).

## 1. What moves and what stays

| System | Done | Running now (26 Nov 07:27 UTC) | Stays there | Moves to rit-hpc |
|---|---|---|---|---|
| SA_NO3 (msi, 2 ranks) | c01, c02 (irreps 1–37) | c03 (38–59), at irrep 50; ends ~14:30–15:30 UTC (est.) | c03 | **c04–c07 (60–144, 85 modes) = variant A.** Variant B if c04 has started on msi: c05–c07 move, c04 stays |
| SA_H2PO4 (s7, 4 ranks) | c01–c06 (1–66) | c07 (67–78), from ~07:25 UTC; c08 starts ~12:30 UTC, before any gate | c07, c08 | **c09–c14 (91–161, 72 modes) = variant A, only if the gate opens** (it very likely will not, section 2). Variant B (c10–c14) if c09 has started |

**SA_NO3 on msi.** msi's c04 cannot start before the end of c03 plus the V4R-SA_Cl chain (1.1–1.75 h), about 15:30–17:00 UTC.
rit-hpc's gate is expected at about 13:40–14:20 UTC (section 6), so variant A is the expected case.

**SA_H2PO4: recommendation.** If the gate fails (expected), choose between:
- **(i) stay on s7.** It ends ~28 Nov 00:00 UTC and needs about 6 × ~5.1 h more of cloud time on gcp-skdt-3 (c09–c14).
- **(ii) the whole system on rit-hpc** (README rule 1 of the parent folder). It ends ~27 Nov 06:00–12:00 UTC (est.; c01 with the E-field ~3.4–5.3 h, then 10 chunks in ~3 waves behind SA_NO3; later if other packages take lanes) and costs
  34–58 rit-hpc lane-hours. s7 stops after its current chunk.

gcp-skdt-3 also carries s6 SA_SO4, so its machine time is needed there, and **(ii) is recommended if rit-hpc has the lanes** (lead's
call against the other rit-hpc packages, e.g. `validation/q2_SA_Cl_rithpc_20261126`).

## 2. What a merge of two machines needs (assemble_collect.py, stage_rescue.sh, pull_results.sh)

**1. One displacement-pattern file for every partial.**
- `assemble_collect.py` (1bced6f9, unchanged) refuses any part folder whose `patterns.1.xml` md5 differs from
  `--patterns-md5`.
- This is physics, not bookkeeping. Each `dynmat.1.k.xml` holds rows of irrep k **in the pattern basis** (check_fresh
  item 6). The collect rotates the sum with one `u`.

**2. The pins differ between machines, but only at the rounding level.** Numerical comparison of the pinned files
(`compare_patterns.py`, output `PATTERNS_COMPARE.txt`; rit-hpc vs msi SA_ClO4: identical):

| System | Pins compared | max \|Δu\| | Perturbations differing | Sign flips | md5 equal |
|---|---|---|---|---|---|
| SA_NO3 | msi vs s7 | 2.2e-14 | 24 | 0 | no |
| SA_ClO4 | msi vs s7 | 1.9e-15 | 30 | 0 | no |
| SA_H2PO4 | piserver vs s7 | 1.3e-14 | 162 | 0 | no |

**3. Same CPU family, same md5.** rit-hpc's SA_ClO4 pin (8814b84d) **equals msi's** (both Intel AVX-512, same QE build
h19104ac_2). s7 is an AMD EPYC 7B13.
- So rit-hpc will very likely reproduce msi's SA_NO3 pin 800f4e40.
- It will very likely **not** reproduce s7's SA_H2PO4 pin 9e168fa6.
- Accepting a "numerically equal" pin would change the unchanged tool and its acceptance (Q2). Not done.

**4. One ground state per system.**
- `pull_results.sh` fails unless every chunk and the collect staged the same pw.x save (STAGE_OK `save_md5_list_md5`).
- rit-hpc's own pw.x save is parity-equal to the other machine's (ΔE 0, ΔF ~1e-7 Ry/bohr), but its md5 differs.
- So the merge-path chunks, the x-check and the collect stage **the other machine's save, copied byte for byte** to
  `rit-hpc:/data/runs/<ID>/04_phonons_gs_<src>/` (msi: SA_NO3 save md5 list 85c3a5c7; s7: SA_H2PO4 c626ed7d).
- This is the KDP_b precedent: on 20 Nov the s7 save, Hessian and phsave were staged s7 → Pi → s5 with md5 checks. The
  collect on s5 joined s7's partials 0–52 with s5's 53–96, and verify_collect passed (PROGRESS 20 Nov 11:30).
- Then the one-save check of `pull_results.sh` holds unchanged.

**5. Everything else assemble needs.**
- `control_ph.xml` and `tensors.xml` (ε∞, Z\*) come from c01, i.e. the other machine's c01, imported.
- `status_run.xml` comes from the last chunk, which runs on rit-hpc.
- Each partial is checked against its chunk's `PARTIALS.md5`.
- Irreps 0..nirr must be covered exactly once. The record split guarantees this.

## 3. Phase A on rit-hpc (both systems)

Phase A is `make_b5_ownhw.head_jobs(<ID>, 'rit-hpc')`, unchanged: the SA_ClO4 precedent of 25 Nov
(`jobs_head/<ID>/`, = the tool's output, checked).
- `<ID>-b5h_scf`: pw.x on 8 ranks, rit-hpc's own ground state in `/data/runs/<ID>/04_phonons`, then
  check_head_parity scf vs s7's run of record.
- `<ID>-b5h_d3hess`: d3hess.x, then the parity check.
- `<ID>-b5h_setcheck`: `ph_setcheck.sh` (e11aab35), then the pin of rit-hpc's `patterns.1.xml` in
  `/data/runs/<ID>/04_phonons_b5/design/`.

**The gate (`stage_rebalance.sh gate <ID>`, read-only).** It passes when all of these hold:
- setcheck is `done`;
- both parity reports are PASS;
- **rit-hpc's pin = the other machine's pin** (SA_NO3 800f4e40 / SA_H2PO4 9e168fa6);
- the ground-state copy has GS_OK and its md5 checks.

The gate is also built into every merge-path chunk. Its step-0 design check compares the pinned design with the other
machine's md5, and its check_fresh `--patterns-md5` compares its own patterns. A design mismatch stops it at step 0,
in seconds. The check of the chunk's own patterns runs only after its ph.x run (hours); `<ID>-b5r_x<k>` (0.5–1.2 h)
gives the early warning for that, but the moved chunks start beside it, not after it (verifier, 26 Nov).

Phase A doubles as the whole-system phase A (section 5), so no second phase A is needed if the gate fails.

## 4. Merge path (per system; `merge/<ID>_<V>/`)

The inputs are built by `make_rebalance.py merge` (section 7). They are **byte-identical to the record machine's
inputs** for every chunk and the collect (8 / 15 files, checked).

**m1, submitted after GATE_PASS.**
- `<ID>-b5r_x<k>` (SA_NO3 k = 17, SA_H2PO4 k = 7) is the merge gate on real data.
  - rit-hpc recomputes, fresh, one irrep that the other machine already solved: irrep 17 is in msi c02, irrep 7 in
    s7 c02. It uses the same copied ground state and the same pin. It is the unchanged chunk template, with
    check_fresh `--irr k k`.
- `<ID>-b5r_xcmp` (env py) runs `verify_collect.py partial` (9f0b757a, unchanged) on that partial vs the archived one.
  - It needs n = 2·(3nat)² numbers and rel ≤ 1e-6, the proof-T1 target (ph_rescue README §4; T1 measured 1.8e-10
    across rank counts).
  - Selftest: 0 on identical files, FAIL on a 1e-5 change.
- The chunks `<ID>-b5_cNN` (moved tags) are the tool's jobs with the record split. They depend on `<ID>-b5h_setcheck`.
  - Their only change is SRC_04 → the ground-state copy.

**m2, submitted after the last import.**
- `<ID>-b5r_import` checks the imported chunk folders and the ground-state copy (list in `import_job`):
  - IMPORT.md5 (= the Pi archive MD5SUMS lines), the check JSONs PASS, CLEANUP_OK, PARTIALS.md5;
  - the patterns md5 = the pin, STAGE_OK save md5 list = the copy's;
  - GS.md5 and the save md5 list of the copy.
- `<ID>-b5_collect` is the tool's collect, SRC_04 → the copy. It depends on the rit-hpc chunks, `b5r_import` and
  `b5r_xcmp`.
- `<ID>-b5_dynmat` is unchanged.

**Layout on rit-hpc.**
- `/data/runs/<ID>/04_phonons_b5/` holds the imported `c01..` (with IMPORTED_FROM.txt), the rit-hpc chunk folders,
  `x<k>`, `import`, `collect` and `design`.
- `/data/runs/<ID>/04_phonons_gs_<src>/` holds `tmp/<ID>_ph.save`, `.xml` and `.hess`, plus GS.md5, GS_SOURCE.txt and
  GS_OK.
- `/data/runs/<ID>/04_phonons` is rit-hpc's phase-A folder.
- The `.hess` is staged only so that stage_rescue's symlink resolves. Chunks with start_irr > 1 and the collect never
  read it.

**Pull and verify.**
- `pull_results.sh rit-hpc <ID> DEST` (parent tool, unchanged) pulls every 04_phonons_b5 folder: the imported ones,
  rit-hpc's, x-check, collect and design. Its one-save check covers both machines' folders and passes by construction.
- Then `verify_collect.py check …/collect <ID>_ph --fresh-out …/c01/ph_rescue_c01.out`: c01's own output, i.e. the
  other machine's fresh E-field run, as in parent SUBMIT §7.
- The acceptance is unchanged: Hermiticity and row ASR at the fresh–fresh level (KDP_b s7 + s5 merge: 3.35e-3),
  rebuild = dynG, ε/Z\* = c01, the frequency criteria.

## 5. When the gate fails

**Whole-system path (parent README rule 1: "restart from phase A on the other machine, with every chunk rerun").**
- Phase A has already run.
- `pull_design.sh rit-hpc <ID>` (parent, unchanged), then `make_rebalance.py whole --system <ID>`, which is
  `make_b5_ownhw build --machine rit-hpc --target-h 5.5` written into `whole/<ID>/`, so that the SA_ClO4 record in
  `jobs/rit-hpc` is not overwritten. Then `stage_rebalance.sh whole <ID>` and submit.
- The drafts `whole/<ID>_draft` (s7/msi patterns assumed, md5 PENDING, never staged) show the set:

| System | Chunks | Lane-h (SPEED 0.36/0.55/0.80 × s7 sizing) | Bound |
|---|---|---|---|
| SA_H2PO4 | 11 (c01 1–9 + ε; c02–c11 ~15 irreps) | 33.5–57.9 | 123.5 |
| SA_NO3 | 8 | 23.4–40.5 | 87.2 |

- The other machine keeps its started chunk. Its not-started chunks are cancelled after rit-hpc's epscheck PASS. They
  are rerun on rit-hpc, so the partials never move.
- For SA_NO3 this path is very unlikely on the gate (section 2), but it is the path if Anantha says no to Q1. The merge
  inputs are already in `$B/inputs/SA_NO3/` with the same names, and the imported msi c01/c02 sit in the folders the
  whole-path c01/c02 would run in. So first rename both aside (rename, not delete; keep `record/` and `design/`; the
  commands are in SUBMIT §2). `stage_rebalance.sh whole` refuses while a whole-set work folder already exists
  (verifier, 26 Nov).

**Or stay.** The system finishes where it is (SA_H2PO4 on s7 ~28 Nov 00:00 UTC; SA_NO3 on msi ~29 Nov).

## 6. Estimates on rit-hpc (8 ranks per job)

**Measured on rit-hpc, SA_ClO4** (`make_b5_ownhw.py speed` on the archived outputs):

| Lanes | Chunks | Per mode | Set-up | E-field part |
|---|---|---|---|---|
| 1 | c01 | 869 s | 1,079 s | 4,195 s |
| 2 | c02 / c03 | 1,016 / 1,006 s | 1,650 / 1,657 s | — |

**6 lanes, measured on the SA_ClO4 c04–c09 rerun** (first irreps, 26 Nov 08:39 UTC, DFPT iteration times in the
seg3 outputs):

| Quantity | 6 lanes | 2 lanes (c02/c03) | Factor |
|---|---|---|---|
| Mean DFPT iteration | 113–129 s | 84.6–84.7 s | 1.34–1.53 |
| Set-up (first iteration ends) | 2,550–2,740 s | — | about 1.5 |

The box also carried other load at the time:
- the load was 50–52 on 48 cores;
- other users' processes were running (nyx `node` and `python`, admin `script` ~90 %);
- a post-reboot RAID resync (`md126_resync`) was running.

The estimates below use **lo = 2 lanes busy (factor 1.0) and hi = 6 lanes busy (factor 1.55)**. The job JSONs were
built before this measurement, with SPEED hi 0.55 (a factor 1.35), so the "est." in their notes is ~15 % low at 6
lanes. Their timeouts use the bound factor 0.80 and are 3× or more the hi estimate.

**Scaling to the other systems.** The rates are scaled by each system's s7-sizing per-mode ratio to SA_ClO4 (T_E-based,
measured on s7): SA_NO3 0.611, SA_H2PO4 0.755. This gives 617–957 s / mode for SA_NO3 and 763–1,183 s for SA_H2PO4,
2 to 6 lanes (`ESTIMATES.json`).

**Independent cross-check, 1 lane.** The other machine's measured ph.x rate times the pw.x `electrons` wall per SCF
iteration ratio of the same-input head runs (s7 29.9 s, rit-hpc 13.4 s for SA_ClO4; s7 16.8 s, msi 38.8 s for
SA_NO3):

| System | Via the T_E ratio | Via the other machine's measured ph.x rate |
|---|---|---|
| SA_NO3 | 531 s | 522 s (msi 2,689 s/mode) |
| SA_H2PO4 | 656 s | 620 s (s7 1,386 s/mode) |

| Job | Irreps | Modes | Est. wall (h), 2–6 lanes | timeout_h (tool: 1.5 × bound) |
|---|---|---|---|---|
| SA_NO3-b5r_x17 | 17 | 1 | 0.47–0.74 | 6 |
| SA_NO3-b5_c04 | 60–80 | 21 | 3.9–6.1 | 19 |
| SA_NO3-b5_c05 | 81–101 | 21 | 3.9–6.1 | 19 |
| SA_NO3-b5_c06 | 102–123 | 22 | 4.1–6.3 | 20 |
| SA_NO3-b5_c07 | 124–144 | 21 | 3.9–6.1 | 19 |
| SA_H2PO4-b5r_x7 | 7 | 1 | 0.74–1.15 | 6 |
| SA_H2PO4-b5_c09…c14 | 91–161 | 12 each | 3.1–4.8 each | 17–18 |

**Lane-hours.**
- SA_NO3 merge: ~16–25 lane-h (+0.5–0.7 x-check).
- SA_H2PO4 merge: ~18–29 lane-h (+0.7–1.2).
- SA_H2PO4 whole: 34–58 lane-h (`make_b5_ownhw` sizing with SPEED; about 40–65 at the measured 6-lane factor).

**Expected timeline, SA_NO3 variant A** (UTC; est.):

| When | What |
|---|---|
| ~13:00–13:40 | SA_ClO4 c04–c09 end (seg3 from 07:39: set-up ~2,600 s + 12 irreps × ~12.4 iterations × 113–129 s). c10–c13 take 4 lanes; the 5th and 6th freed lanes run the phase-A heads (strict FIFO) |
| ~13:40–14:20 | gate |
| from ~13:45–14:30 | m1 starts. x17 + c04 on 2 lanes, then c05 |
| ~14:45 | msi c03 ends (irrep 50 at 07:27, 2,650 s per irrep; est.). Then pull TAG c03, import c03, submit m2 |
| ~15:50–16:30 | earliest start of c04 on msi (after the V4R-SA_Cl chain), so the cancel must come before this |
| ~17:30–19:10 | SA_ClO4 c10–c13 end; c06 and c07 start |
| ~23:30 26 Nov – 01:30 27 Nov | c06/c07 end, then collect + dynmat (minutes) |

On msi alone, SA_NO3 would end ~29 Nov (4 × 16.4 h after the V4R chain). **Saving: ~2.3 days.**

**Memory and disk on rit-hpc.**
- 8-rank SA_ClO4 chunks peaked at 0.64–0.93 GB per rank.
- The SA_NO3 / SA_H2PO4 E-field-free chunks are ≲ 1.1 GB per rank (s7 / msi .time). 6 lanes are about 50 GB of 187 GiB.
- Scratch is ≤ 20 GB per chunk (12 TB free).

## 7. Tools (this folder) and what they reuse

- **`make_rebalance.py`**: `heads`, `merge`, `whole`, `estimate`, `check`, `selftest`.
  - It imports the parent `make_b5_ownhw.py` (0c4453ff, = git a054463) and calls `head_jobs()` and `system_jobs()`
    unchanged.
  - The record split is injected by replacing `split()` for the call, and the inputs go into a scratch copy of the
    folder. Nothing in the parent folder is written.
  - Post-processing is listed in its header. The selftest proves the merge jobs = the tool's jobs except SRC_04,
    depends_on and the appended note.
- **`stage_rebalance.sh`**: `heads`, `merge`, `gs`, `import`, `gate`, `whole`. Pi ↔ rit-hpc by rsync, md5 both ends;
  never deletes.
- **Unchanged tools**, md5 on rit-hpc = the Pi files (checked by the stage script):

| Tool | md5 |
|---|---|
| stage_rescue.sh | 35a946d7 |
| check_fresh.py | a3b6df5d |
| assemble_collect.py | 1bced6f9 |
| check_irr0.py | ee371d3e |
| check_head_parity.py | 44e29e8d |
| ph_setcheck | e11aab35 |
| queue_submit.py | cc6c6fc3 |
| verify_collect.py | 9f0b757a (newly staged to `$B/tools`) |
| runner sulfa_runner.py | c62a3833 |
| config | 252e1deb = `../rit-hpc_sulfa-runner.json` |

**Checks run (26 Nov).**
- `make_rebalance.py check`: PASS.
- `selftest`: PASS (20/20).
  - The archived source chunks carry the pin and one save.
  - The inputs are byte-identical to the record.
  - x inputs: only start/last_irr, recover and epsil differ.
  - The merge jobs = `system_jobs`.
  - x-job template.
  - The import job on a mock built from the real archive copies accepts, and refuses a changed partial.
  - The merged collect's assemble command (variant A, unchanged assemble_collect.py) joins the real archived source
    chunks (msi c01–c02; s7 c01–c05) with stand-ins for the rest: irreps 0..nirr, tensors.xml from the source c01,
    RECOVER_CODE 20.
  - xcmp on real partials.
- **rit-hpc `sulfa-queue validate` on copies: 69/69 VALID** (`VALIDATE_rit-hpc.txt`). These are every JSON here: heads,
  the four merge sets and both whole drafts.

## 8. Staged on rit-hpc (md5 both ends; logs in `logs/`)

| What | Where | Log |
|---|---|---|
| Phase A, both systems: inputs of record, s7 refs, head jobs, verify_collect.py | `$B/inputs/<ID>/record`, `$B/refs_s7/<ID>`, `$B/jobs_rebalance_20261126/head_<ID>/`, `$B/tools/verify_collect.py` | `stage_heads_20261126.log` (31 files) |
| SA_NO3 merge files: inputs, x-check reference, m1/m2 for variants A and B | `$B/inputs/SA_NO3/`, `$B/refs_rebalance/SA_NO3/`, `$B/jobs_rebalance_20261126/merge_SA_NO3_{A,B}_{m1,m2}/` | `stage_merge_SA_NO3_20261126.log` |
| SA_NO3 ground-state copy | msi → Pi `/root/sulfa-nlo-archive/msi/runs/SA_NO3/gs_copy_20261126/` → rit-hpc `/data/runs/SA_NO3/04_phonons_gs_msi/` | `stage_gs_SA_NO3_20261126.log` |
| SA_NO3 imports c01, c02 (Pi archive) | `/data/runs/SA_NO3/04_phonons_b5/c01`, `c02` | `stage_import_SA_NO3_20261126.log` |

`$B` = `/data/runs/b5_gamma`.

**Results.**
- Heads: 31 files.
- Merge A: 29 files. Merge B: 28 files.
- Ground state: 20 files, 2,618,651,536 B.
  - The save md5 list is 85c3a5c7, equal on msi, the Pi and rit-hpc.
  - GS.md5 md5 f7e8830d. The Pi copy is kept as the record of the ground state rit-hpc uses.
- Imports: c01 36 files (17 partials) and c02 36 files (21 partials).
- The `SA_NO3-b5r_import` command was also run on these staged data in a rit-hpc `/tmp` folder (08:35 UTC): it
  reported ground state OK, c01 OK and c02 OK (rc 0). c03 is still to come.
- The heads were not run through `queue_submit.py submit` (dry run): that step was not run.
  The runner's own validate passed instead (69/69).

**Not staged:**
- SA_H2PO4 merge files: their inputs would collide with a whole-path build;
- the s7 ground-state copy: ~2.4 GB of GCP egress, needed only after GATE_PASS;
- msi c03: still running.

## 9. Open questions

**For Anantha:**
- **Q1 (method/procedure).** May the dynamical matrix of one system join partials solved on two machines?
  - The conditions: the same QE build, the same copied ground state, identical patterns md5, and an x-check ≤ 1e-6. This
    is the KDP_b s7 + s5 precedent of 20 Nov.
  - The parent README (24 Nov) says "only whole systems move … partials never move". If he says no,
    SA_NO3 takes the whole-system path on rit-hpc. That costs 23–41 lane-h (tool sizing) instead of 16–25 and still ends ~27 Nov.
  - Verifier, 26 Nov: ask it together with the confirmation the HOLD (Status) waits for; submit the merge path only
    after his yes (SUBMIT, HOLD). The whole path cannot follow a submitted merge path (same job ids).
- **Q2.** If the SA_H2PO4 gate fails on md5 only, may a pin that agrees numerically (≤ 1e-13, same irreps, no sign
  flips) count as identical? That would change assemble_collect's acceptance. **Not proposed:** the whole-system path
  avoids it.

**For the lead:**
- **Q3.** SA_H2PO4: (i) stay on s7, or (ii) whole system on rit-hpc (section 1)? A compute matter.
- **Q4.** rit-hpc rebooted three times today; each reboot reruns every running chunk fresh, losing up to ~5 h × 6
  lanes. Ask Anantha whether reboots are planned. An automatic restart of the runner after a reboot, as the parent
  SUBMIT §5 proposes for piserver, would avoid this; the night guard is no longer wanted.
  - **Answered** (verifier, 26 Nov): Anantha, 13:13 IST: "2 reboots were intentional and 1 was unexpected. here after
    there wont be any reboots." The @reboot question is withdrawn (PROGRESS 13:13 IST row); after a reboot the lead
    reruns start_runner.sh by hand.
- **Q5.** Other rit-hpc packages (e.g. Q2 SA_Cl) compete for the same strict-FIFO lanes. The order of submission decides.
  - Verifier, 26 Nov: the runner stops its scan at the first READY job that does not fit (jobs still waiting for a
    dependency are skipped). A ready 12-core Q2 job ahead of this package therefore holds back every 8-core and 1-core
    job behind it, even phase A's 1-core d3hess, until 12 cores are free; with 8-core lanes ending one at a time that can
    leave 4–8 cores idle for hours. Q2's three DDKs take 36 cores, leaving one 8-core lane for SA_NO3. The section 6
    timeline holds only if this package's jobs are ahead of Q2's 12-core jobs (or Q2 is not queued).
