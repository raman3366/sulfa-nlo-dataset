# B5 salt Γ phonons on own hardware (piserver + msi), 24 Nov 2026: prepared, not submitted

Anantha decided on 24 Nov 2026 to run B5 now on piserver and msi, at zero credit. B5 is item 3.1 of
`reports/PLAN_quality_novelty_2026-11-17.md`: full QE 7.5 Γ phonons of SA_NO3, SA_H2PO4 and SA_ClO4 with the Grimme-D3
Hessian, ε∞ and Z\*. This folder adapts the s7 preparation (`validation/s7_ph_lane/b5_gamma`) to the two machines with
as few changes as possible.

The procedure is unchanged. It is the `validation/ph_rescue_20261119` procedure, and its tools are used unchanged:

| Tool | md5 |
|---|---|
| `stage_rescue.sh` | 35a946d7 |
| `check_fresh.py` | a3b6df5d |
| `assemble_collect.py` | 1bced6f9 |
| `make_rescue_inputs.py` | f62e1990 |
| `b5_gamma/check_irr0.py` | ee371d3e |
| `vm/ph_setcheck.sh` | e11aab35 |
| `vm/runner/sulfa_runner.py` | c62a3833 |

The run is split into fresh start_irr/last_irr chunks, then one collect run that solves nothing, then dynmat.x. **No ph.x
run recovers.** `check_fresh.py` must PASS before any ph.x result is used. The commands to run are in `SUBMIT.md`.

**What was done.**
- Nothing has been staged or submitted, and no queue or machine was changed.
- msi and piserver were only read over ssh: `ls`, `cat`, `df`, `free`, `md5sum`, `conda list`, `ps`, `pgrep`,
  `systemctl is-active` and `sulfa-queue status`. The `stage_b5_ownhw.sh … head --dry-run` checks gave STAGE_OWNHW_OK on
  both machines.
- No VM was touched and `tools/gcp_vm.py` was not run.

## 1. Assignment and estimated wall times

**Whole systems per machine.** One system's dynamical matrix, including its ground state and D3 Hessian, never mixes
machines or builds.

| Machine (layout) | Systems, in order | Chunks | Est. wall (low to high) | Bound |
|---|---|---|---|---|
| **piserver**: 4 ranks, `-nk 1`, ARM64 build hc91ee90_1 | **SA_H2PO4** | 16 | **240–378 h (10.0–15.8 d)** | 707 h |
| **msi**: 2 ranks, `-nk 1`, x86 build of record h19104ac_2 | **SA_NO3**, then **SA_ClO4** | 7 + 12 | **342–448 h (14.2–18.7 d)**: SA_NO3 125–164 h, SA_ClO4 217–284 h | 770 h |

- **Extra time per system.** Add phase A (pw.x, d3hess.x and the set-up check: about 1 h on msi, about 1.5 h on
  piserver, est.), the ε check (seconds), and collect plus dynmat (minutes).
- **When B5 ends.** If it starts on 24–25 Nov, it ends about 9–14 Dec (est.). msi is the long pole.
- **Comparison with s7.** The s7 plan was 266–300 h on a cloud machine. This plan uses only the authors' own machines.
- **Where the tables are.** The chunk tables are `CHUNKS_draft_msi.md` and `CHUNKS_draft_piserver.md`. They are review
  drafts that assume s7's patterns. The real tables are written by `make_b5_ownhw.py build` after phase A.

**Why this split.** The estimated cost of each system on each machine (from `make_b5_ownhw.py build --draft`) is:

| System | msi | piserver |
|---|---|---|
| SA_NO3 | 125–164 h | 165–261 h |
| SA_H2PO4 | 179–234 h | 240–378 h |
| SA_ClO4 | 217–284 h | 291–459 h |

Only two splits come close:

| Split | Makespan | Bound |
|---|---|---|
| **chosen**: piserver SA_H2PO4; msi SA_NO3 + SA_ClO4 | 342–448 h | 770 h |
| alternative: piserver SA_ClO4; msi SA_NO3 + SA_H2PO4 | 303–459 h | 862 h |

The two are within about 5 % at the central estimate. The chosen split wins for three reasons:
- **Less work on the uncertain machine.** piserver's speed is an estimate, not a measurement (section 2). The chosen
  split puts the least work there, so the end date is set by msi, whose factor is measured. Its worst case is also
  better: 448 h against 459 h at the high estimate, and 770 h against 862 h at the bound.
- **Memory.** SA_H2PO4 has the largest ph.x footprint (1.08 GB per rank at 4 ranks on s7). It goes to the 16 GB
  piserver. msi (7 GiB) gets the two lighter systems: SA_NO3 at 1.06 GB per rank and SA_ClO4 at 0.92 GB per rank.
- **Order on msi.** SA_NO3 runs first, the smallest system. It gives msi's measured speed and a complete system after
  about 5–7 days.

**Rebalancing rule** (details in SUBMIT.md section 6):
1. **Only whole systems move.** A system that has started on a machine finishes there. Otherwise it restarts from phase
   A on the other machine, with every chunk rerun. Partials never move.
2. **The only planned decision point** is msi's second system, SA_ClO4, before its c01 starts. Run
   `make_b5_ownhw.py speed` on the finished chunks of both machines. Move SA_ClO4 to piserver only if piserver's
   projected end for it, from the end of SA_H2PO4 plus phase A, is at least 24 h earlier than msi's. With the present
   estimates it stays on msi in every case: piserver frees at ≥ 240 h and needs ≥ 291 h more.
3. **If a machine is taken away**, for example by another project or the PySCF lane, its not-yet-started system moves to
   the other machine. A started system is finished later on the same machine, or restarted from scratch.

## 2. Throughput and memory (est. unless marked measured)

**The s7 basis.** The `b5_gamma/sizing.py` method is reused unchanged: the KDP per-irrep ratios times T_E/3 of each salt's
own fresh s7 E-field run (4 ranks).
- **SA_NO3 is now measured.** Its `ph_eps_full.seg0.out` was archived in the s7 hold snapshot on 20 Nov.
  - Measured: set-up 1142 s, T_E 5446 s (17 iterations), zstar_eu 3607 s.
  - The old scaled estimate was 1354 s, 4592 s and 4146 s.
  - Per mode: 1496 / 1715 / 2598 s (low / high / bound).
- `sizing_ownhw.json` holds the full table.

**msi time factor vs s7: 1.93 / 2.23 / 2.60 (measured basis).**
- The comparison is the same input, KDP_b `scf_ph.in` (md5 a48c0fe6): pw.x on msi with 2 ranks (probe of 18 Nov) and on
  s7 with 4 ranks.
  - Electrons per SCF iteration: 20.88 / 10.84 s = 1.93.
  - h_psi per call: 0.3073 / 0.1378 s = 2.23.
  - Total wall: 454.6 / 227.1 s.
- The bound adds a 1.165× margin for sustained load on a laptop. That margin is not measured.
- ph.x's per-irrep work uses the same kernels: h_psi, FFTs and the ZGEMMs of US/PAW.
- Every earlier msi ph.x run used this layout (KDP_a and KDP_c phonons, the rescue).

**msi ranks: 2, not 4 with hyperthreading.**
- msi has 2 physical cores, and 2 ranks use both of them.
- **The only measured hyperthreading data argue against 4.** The 19 Nov rescue proof T1 (rescue README §4) ran 1 rank on
  the hyperthread sibling of the 2-rank KDP_c lrpa job.
  - lrpa iterations went from about 190 s to 330–390 s, so lrpa ran at 0.53 of its speed.
  - T1 itself took 57:58, about 0.6 of an undisturbed 1-rank run. An undisturbed run is about 2030 s: about 2 × the
    333 s set-up plus 2 × the 680 s 2-rank irrep mean.
  - Total throughput was therefore about 0.53 + 0.6 × 0.5 ≈ 0.8 of the 2-rank job alone, a loss.
- 4 ranks would also add the replicated US/PAW arrays (int1/int2/int4/int5, about 0.1–0.15 GB per rank) on a 7 GiB
  machine.
- The runner allows 4 (SMT layout), so a later A/B test is possible. It is not needed for B5.

**piserver time factor vs s7: 2.5 / 3.5 / 4.5 (ESTIMATE).** No same-input QE run exists on piserver; the 16 Nov KDP_a
NC-HSE was stopped before its first SCF iteration. The inputs to the estimate are:
- **ABINIT optic per rank: 2.0 × msi** (`optic1083/RESULT_piserver_arm64.md`: KDP_c 14:31 vs 7:26, 7:14 vs 3:31). With an
  msi core ≈ an s7 core (above), 4 piserver ranks ≈ 2 s7 cores for memory-bound loops.
- **BLAS3 is weaker still.** The 27 W stress test gave DGEMM 20.1 GFLOP/s on all 4 cores. BLAS3 is about 35 % of the s7
  ph.x clock: calbec 3752 s, s_psi 1162 s and add_vuspsi 563 s of 15,560 s for SA_H2PO4 eps_full. That part is about
  4–7× slower than on 4 Zen3 cores.
- **The graphite ph.x validation (0.5 × msi) is an upper bound only:** a 4-atom cell is dominated by overheads.
- The weighted estimate is 0.35 × 5 + 0.65 × 2–2.5 ≈ 3.0–3.4. Take 2.5 (low) / 3.5 (high) / 4.5 (bound).
- **SA_H2PO4's c01 and c02 measure it** (`make_b5_ownhw.py speed`).

**Memory.**
- **s7 measurements (4 ranks).**
  - ph.x E-field runs: largest rank 0.92 GB (SA_ClO4), 1.06 GB (SA_NO3), 1.08 GB (SA_H2PO4) by GNU time. The summed
    RSS was 4.22 GB in the SA_NO3 set-up check.
  - pw.x probe sums: 3.58 / 4.10 / 4.08 GB.
- **Totals barely depend on the rank count.** KDP_b pw.x: msi 2 ranks summed 2.61 GB, s7 4 ranks 4 × 0.70 GB.
- **The E-field part sets the peak.** KDP_a on msi: 531 MB per rank in the E-field part, about 295 MB per rank during
  irreps. So the cNN chunks need less than c01.
- **msi, 2 ranks:** about 4.3–4.6 GB at the c01 peak (est.). That fits 7.0 GiB: 5.8 GB was available at 11:02 IST
  with a PySCF test running, and about 6.4 GB is available idle. The msi lane gate passes: 1.15 × 4.6 = 5.3 ≤ 6.0 GB.
  Nothing else may run on msi while B5 runs (risk 1).
- **piserver, 4 ranks:** as on s7, about 4.3 GB of 15.6 GiB.
- **The D3 Hessian in c01 (verifier, 24 Nov).** The s7 eps_full runs have trans = .false., so dynmat0 never ran in
  them and their RSS does not include the D3 Hessian. In c01, `d2ionq_dispd3` (QE 7.5 `PHonon/PH/d2ionq_disp.f90`,
  called from dynmat0_new at the end of phq_init) allocates the whole Hessian on the root rank only, then frees it:
  (3 nat)² × N_cells doubles = 0.72 GB for SA_NO3 (89.9 M), 0.58 GB for SA_H2PO4 (73.0 M), 0.59 GB for SA_ClO4
  (74.0 M). On KDP_c (msi, 2 ranks) the 0.17 GB Hessian did not raise the largest-rank RSS (seg1 529 MB vs lrpa
  531 MB), so it probably sits below the later peak here too. Worst case, rank 0 adds it: msi c01 about 5.0–5.3 GB
  for SA_NO3 (est.). That is still below the about 6.4–6.5 GB available idle, and the 4 GiB swap covers the short
  dynmat0 phase, but the 1.15× lane margin is not met at the top of that range. Check `free -m` on msi when c01's
  output first shows `Grimme-D3 Hessian read` (end of the set-up, est. 1–1.5 h after c01 starts).
- `*.time` of every chunk records the real peak.

**Disk.**
- **Per chunk:** the copy of the pw.x save plus `_ph0` scratch, ≤ 20 GB (est.; SA_ClO4 lnoloc left 11 GB). The chunk's
  own cleanup step deletes it (`find -type f -delete`; phsave kept).
- **Per system:** the save, about 0.5 / 0.7 / 0.9 GB, and the Hessian stay in `04_phonons/tmp`. The partials are
  about 0.2 GB. The Hessian file is formatted text, about 24 B per number (KDP_c: 21.3 M numbers, 513 MB on msi), so
  it is about 2.2 / 1.75 / 1.8 GB on disk for SA_NO3 / SA_H2PO4 / SA_ClO4 (verifier, 24 Nov). The 0.6–0.7 GB figure is
  the in-memory array. The setcheck copies the file once and the pin deletes the copy.
- **Free space** (staging dry runs, 24 Nov): msi 105 GB, piserver 896 GB (10⁹ B). The stage script requires ≥ 35 GB.
  The runner starts nothing below 10 GB.

## 3. Inputs: option (b) on both machines (recompute pw.x + d3hess.x on the target)

- **Option (b), recommended for msi and piserver.** Phase A runs `scf_ph.in` and `d3hess.in` of record on the target.
  - It uses the s7 commands unchanged except for the rank count.
  - The md5 of the 4 inputs (scf_ph, d3hess, ph_gamma, dynmat) equals `system_info.json` and the s7 work copies (checked
    today).
  - The pseudopotentials on msi and piserver equal the Pi archive copies by md5.
  - **`check_head_parity.py`** then compares the new ground state with the archived s7 outputs.
    - It requires identical nat, bands, k points, symmetry operations, FFT grids and G-vectors.
    - It requires |ΔE_total| ≤ 1e-5 Ry, |ΔE_D3| ≤ 1e-7 Ry and |ΔF| ≤ 1e-5 Ry/bohr.
    - For the D3 Hessian it requires the same displacement sequence and |G(force)| equal to a relative 1e-6.
  - The reference pair on file passes with margin. KDP_b, msi 2 ranks vs s7 4 ranks: ΔE 0 at the printed 1e-8 Ry,
    ΔF 1.7e-7 Ry/bohr, and the D3 |G| values identical.
- **Why (b):**
  - Each system's whole chain runs on one machine and one build: pw.x, d3hess.x, ph.x and dynmat.x.
  - piserver avoids reading x86-written save files with an ARM ph.x. HDF5 and little-endian data are portable, but
    this is untested in this project.
  - s7 is not started. That means no credit, no egress, and no lead time.
  - It costs about 1–1.5 h of machine time per system, < 1 % of B5.
  - The parity and ε checks double as a cross-machine reproducibility test.
- **Option (a), not prepared.** Copy from s7's data disk: the s7 hold snapshot (`/root/sulfa-nlo-archive/skdt3/s7/hold_20261120`)
  excluded `*.save` and `_ph0`. Per system on s7, the paths and sizes would be:

  | Path on s7 | Size (est.) |
  |---|---|
  | `/data/runs/<ID>/04_phonons/tmp/<ID>_ph.save/` (pw.x save) | 0.48 / 0.71 / 0.90 GB for SA_NO3 / SA_H2PO4 / SA_ClO4 (k × bands × PW × 16 B) |
  | `/data/runs/<ID>/04_phonons/tmp/<ID>_ph.xml` | small |
  | `/data/runs/<ID>/04_phonons/tmp/<ID>_ph.hess` (D3 Hessian) | about 0.72 / 0.58 / 0.59 GB (89.9 / 73.0 / 74.0 M doubles) |
  | `/data/runs/<ID>/04_phonons/tmp/_ph0/<ID>_ph.phsave/patterns.1.xml` | small |

  - In total about 3.9 GB, plus a 0.5–1 h s7 start and about 4 GB of internet egress.
  - It would need an s7 → Pi → target staging script with md5 at each hop.
  - **piserver would still need its own design pin** (below).
  - No script was written, because (b) is recommended for both machines.
- **The patterns across builds.** `patterns.1.xml` comes from diagonalising a random symmetric matrix. randy uses a fixed
  seed, but the result goes through the build's LAPACK/BLAS. SA_ClO4's s7 set-up shows "Eigenvectors exchange needed".
  - So an ARM build, and possibly the msi CPU, may write a different md5 than s7, and in principle a different grouping
    of accidentally degenerate modes (SA_H2PO4 irrep 131 and SA_ClO4 irrep 57 are 2-mode).
  - **Handling (the only design deviation).** `<ID>-b5h_setcheck` runs `vm/ph_setcheck.sh` unchanged on this machine's
    ground state. This is the tool that made the s7 references.
    - Its FFT/symmetry check must PASS.
    - Its `patterns.1.xml` is then pinned in `/data/runs/<ID>/04_phonons_b5/design/`. A rerun must reproduce the md5,
      otherwise exit 5.
    - `pull_design.sh` brings it to the Pi, and `make_b5_ownhw.py build` takes nirr, the modes per irrep and the md5
      from it.
    - Every chunk's step-0 design check, every `check_fresh --patterns-md5` and `assemble_collect --patterns-md5` then
      use that md5.
  - `pull_design.sh` reports whether the file equals s7's (66ea75e2 / 9e168fa6 / d187860e). A different file is
    expected on ARM, and the physics is the same: the Cartesian dynamical matrix does not depend on the pattern basis.

## 4. Deviations from the s7 lane (complete list)

1. **Phase A per system, new jobs:**
   - `<ID>-b5h_scf`: stage the 4 inputs of record (md5) into `/data/runs/<ID>/04_phonons`, run pw.x (the s7 command),
     then the parity check vs s7.
   - `<ID>-b5h_d3hess`: d3hess.x (the s7 command), then the parity check.
   - `<ID>-b5h_setcheck`: `vm/ph_setcheck.sh` (e11aab35) for ≤ 1200 s, then pin the design patterns and delete the
     setcheck's scratch copy (`find -delete`, phsave kept).
   - The s7 ph_scf job was restartable with a pw.x restart path. Here it reruns fresh on interrupt, because it is a
     15–45 min run.
2. **The chunk step-0 design check** reads `/data/runs/<ID>/04_phonons_b5/design/patterns.1.xml`, pinned on this machine.
   The s7 lane read the production phsave patterns from the s7 eps runs, which do not exist on the target.
3. **New job `<ID>-b5h_epscheck`** after c01. It compares c01's printed ε∞ and Z\* (no ASR) with s7's fresh
   `ph_eps_full.seg0.out`, within |Δε| ≤ 1e-4 and |ΔZ\*| ≤ 1e-3 e. c02…cNN depend on it, not on c01. This is a
   cross-machine gate on the production system itself.
   - In the verification (s7 README §6 step 2), `verify_collect.py --fresh-out` takes **c01's own output**, the fresh
     E-field run of this chain. The s7 eps_full was computed on s7's ground state, so the "print precision" criterion
     is applied within one machine. The s7 comparison is the epscheck.
4. **Per-machine settings.** cores/ranks 4 (piserver) or 2 (msi); d3hess.x and dynmat.x serial, as on s7.
   - Chunks target 24 h at the high estimate (s7: 8 h, set by VM windows; own hardware has none).
   - timeout_h = 1.5 × the bound with the machine's bound factor: 52–70 h here, 2.6–2.9× the high estimate.
   - collect timeout 2 h (s7: 1 h).
   - Lane text in the notes.
5. **piserver runs the same runner** (`vm/runner/sulfa_runner.py` c62a3833 = msi = s7) under the user account, in tmux.
   - The config `piserver_sulfa-runner.json` is msi's plus `capacity_cores 4`.
   - The `sulfa-queue` wrapper is `sulfa-queue.piserver`.
   - The daemon is started by `start_runner_piserver.sh`. No sudo, no systemd. After a reboot the lead restarts it, and
     the interrupted step reruns fresh.

**Unchanged:**
- the chunk, collect and dynmat commands, success_if and the early-stop guard;
- `restartable: false` and `rerun_on_interrupt: true`;
- the cleanup and PARTIALS.md5;
- check_fresh, check_irr0 and assemble_collect;
- the inputs: each chunk input differs from `ph_gamma.in` of record only in start_irr, last_irr, recover and epsil, and
  max_seconds is removed. The selftest checks this key by key.

## 5. Runner per machine

**msi.** The existing systemd `sulfa-runner`:
- config `/etc/sulfa-runner.json`, md5 193dbb66, saved here as `msi_sulfa-runner.json`;
- capacity 2 (physical cores), no dead-man;
- runner md5 c62a3833, `/usr/local/bin/sulfa-queue`, Python 3.14.4, QE `qe-7.5-h19104ac_2`.

Jobs run 2 ranks with `mpirun -np 2 --map-by core --bind-to core`.

**piserver.** No runner and no `/data/queue` yet. Python 3.14.4 (the same as msi, which runs the runner), QE
`qe-7.5-hc91ee90_1`, `/usr/bin/time` and `conda.sh` present.
- **Install, by staging only:** `/data/opt/sulfa-runner/{sulfa_runner.py, sulfa-runner.json, start_runner.sh}` and
  `/data/runs/b5_gamma/tools/bin/sulfa-queue`.
- **Start:** `start_runner.sh` refuses a second daemon and logs to `/data/queue/runner.log`.
- Jobs run 4 ranks with `mpirun -np 4 --map-by core --bind-to core`, as on s7.
- **Why the runner, not a new bash driver.** It is the same job semantics as s7 and msi: dependencies, FIFO, cumulative
  timeouts, stop files, rerun on interrupt, `success_if`, the segment logs. Its md5 is the same file, and it is
  stdlib-only.

## 6. Checks run on 24 Nov (Pi; machines read-only)

- **`make_b5_ownhw.py check`: PASS.**
  - jobs_head MD5SUMS;
  - runner `normalize_job` under each machine's config and capacity;
  - 9 pinned tool md5 = the Pi files;
  - the record and reference md5 lists.
- **`make_b5_ownhw.py selftest`: PASS (30/30).** It covers:
  - the record copies = `system_info.json`, and the s7 refs = archive MD5SUMS;
  - the draft chunk inputs vs the record, key by key: coverage 1..nirr once, epsil only in c01, collect = record +
    recover, max_seconds removed;
  - runner validation of the 9 head jobs and the 44 draft jobs;
  - `check_head_parity.py` on 8 real cases:
    - 3 cross-machine pairs PASS: KDP_b scf and d3hess msi vs s7, and ε/Z\* of the s5 b1 chunk vs s7 seg0;
    - wrong system FAIL ×3;
    - E_total + 2e-5 Ry FAIL;
  - `check_irr0.py` on 4 archived runs;
  - the head stage step on a mock tree: copies, refuses a foreign `tmp/` (3), refuses a changed input (4);
  - the setcheck pin on a mock folder:
    - pins and deletes the scratch;
    - a rerun with the same md5 is accepted;
    - refuses a changed md5 (5), a setcheck FAIL (3) and a foreign input (4);
  - the chunk step-0 design check: accept, refuse;
  - the cleanup, keep or refuse;
  - `assemble_collect` with the PARTIALS lists, which refuses a tampered partial;
  - the epscheck dependency chain.
- **A full non-draft phase B build** was also simulated in a scratch mirror with stand-in pulled patterns. For
  piserver the patterns file had one digit changed, as an ARM build might give.
  - build: 25 + 19 jobs VALID;
  - check: PASS, with the collect joining 0..nirr and the dependencies OK;
  - selftest: 35/35;
  - `stage_b5_ownhw.sh msi chunks --pi-only`: OK.
- **`stage_b5_ownhw.sh msi head --dry-run` and `piserver head --dry-run`: STAGE_OWNHW_OK.**
  - reachable;
  - free disk;
  - QE binaries and build;
  - pseudopotential md5s;
  - no job id in the queue;
  - production folders absent.
- **Machine state at 11:00–11:20 IST.**
  - piserver: idle, load 0.00, `get_throttled` 0x0, 5 A supply.
  - **msi: busy.** `/data/runs/pyscf_blas_ab_20261124` (PySCF BLAS A/B, OMP 4 threads, outside sulfa-queue, started
    10:55 IST) was running. The msi queue had no running job. Its `driver.log` said ALL_DONE at 11:17 IST, and msi
    was idle at 11:36 IST (load 0.02).

## 7. Files

| File | Purpose |
|---|---|
| `make_b5_ownhw.py` | sizing / head / build / check / selftest / speed (adapted from `b5_gamma/make_b5_jobs.py`) |
| `check_head_parity.py` | new: scf / d3hess / eps parity against the s7 runs of record (stdlib) |
| `stage_b5_ownhw.sh` | staging Pi → msi or piserver, md5 both ends (`head` / `chunks`; `--list`, `--pi-only`, `--dry-run`) |
| `pull_design.sh` | read-only pull of the pinned design patterns and the head reports into `refs/<M>/` |
| `pull_results.sh` | read-only pull of one system's small outputs and phsaves to the Pi archive, md5 both ends |
| `start_runner_piserver.sh`, `sulfa-queue.piserver`, `piserver_sulfa-runner.json` | runner on piserver |
| `msi_sulfa-runner.json` | msi's `/etc/sulfa-runner.json` (read today; used for validation) |
| `sizing_ownhw.json` | s7 sizing (SA_NO3 measured) × machine factors |
| `inputs_record/<ID>/` | the 4 inputs of record (md5 = system_info.json) |
| `refs_s7/<ID>/` | archived s7 `scf_ph.seg0.out`, `d3hess.seg0.out`, `ph_eps_full.seg0.out` (md5 = archive MD5SUMS) and s7 production `patterns.1.xml` (see the note below) |
| `jobs_head/{msi,piserver}/` | phase A jobs (ORDER.txt, MD5SUMS) |
| `jobs_draft/`, `inputs_draft/`, `CHUNKS_draft_*` | phase B review drafts (s7 patterns assumed, md5 PENDING); never staged |
| `MD5SUMS` | every file in this folder |

**Provenance of the patterns.**
- **SA_H2PO4 and SA_ClO4** are copies of `b5_gamma/refs/` (9e168fa6, d187860e).
- **SA_NO3** (66ea75e2) is the s7 production patterns file that the 20 Nov B5 verifier pulled (PROGRESS 20 Nov 10:40,
  "md5 66ea75e2 = production"). It came from a scratch copy, because `b5_gamma/refs/` never received it.
- **Use.** These files serve only as the expected design for the drafts and for the "same as s7" report.

## 8. Open risks

1. **msi availability.**
   - msi was running the PySCF BLAS A/B at 11:02 IST, outside the queue. Submit msi jobs only after its `driver.log`
     says ALL_DONE.
   - The PySCF lane (Q1) and B5 cannot share msi: CPU, and memory with 4.3–4.6 GB for B5. While B5 runs, msi is B5's.
   - If PySCF needs msi, SA_ClO4 can move to piserver under the rebalancing rule. That costs 291–459 h (12–19 days) on
     piserver after SA_H2PO4.
2. **piserver speed is not measured.** The range 2.5–4.5× s7 rests on optic, DGEMM and graphite data.
   - SA_H2PO4 c01 and c02 measure it. If it is beyond 4.5, timeouts could approach (SUBMIT.md section 4).
   - Chunks longer than planned are otherwise harmless.
3. **No auto-restart on piserver.** After a power cut or reboot the runner stays down until the lead runs
   `start_runner.sh`. The running chunk then reruns fresh and loses up to one chunk (est. ≤ 24 h, ≤ 47 h at the bound).
   piserver has no UPS since the 27 W supply was plugged in directly.
   - The verifier (24 Nov) recommends it: the time lost after an outage is the time until someone notices, which can
     be far more than one chunk. The exact line is in SUBMIT.md section 5. Also, `timeout_h` counts every segment, so
     a chunk cut late can reach its timeout on the rerun. SUBMIT.md section 5 has the retime-and-retry recipe.
4. **ARM cross-build.** The ARM build passed validation: ph.x frequencies within 0.0074 cm⁻¹ of x86. The SA_H2PO4 chain is
   still the first production ph.x with US/PAW + D3 on ARM.
   - The head parity checks and the epscheck gate it before most of the compute.
   - The final verify (Hermiticity, row ASR, ε/Z\*, frequencies) is as on s7.
5. **Other projects on piserver.** It hosts the folders of other projects and was released to another project
   until 24 Nov. B5 takes all 4 cores for 10–16 days, so other work there would slow both.
6. **Long tail.** At the bound, B5 takes up to 32 days on msi. The rebalancing rule cannot split a system.
7. **Go/no-go.** The 20 Nov question ("May B5 start before the go/no-go?") is taken as answered by Anantha's 24 Nov
   decision. The go/no-go table and its criteria do not change.
