# LF χ(2) pilot step 1, IPA side on piserver: ARM check, job chain, placement (24 Nov 2026)

Prepared on the Pi on 24 Nov 2026, 07:10–09:00 UTC, for the resume plan's own-hardware lane. It answers verifier
item M5: A1 (`wfk_optics_fullbz`) on piserver's ARM ABINIT 10.0.3 is outside the ARM build validation.

**Status.** Nothing is staged, submitted or committed. No VM was touched. The only writes outside this folder are:
- one read-only copy of msi's T1 reference outputs into the Pi archive (`fetch_t1_refs.sh`, section 1.1);
- test files in a scratch folder on the controller.

The commands are in `RUN.md`; `MD5SUMS` covers this folder.

**Contents**
- **ARM check, 4 jobs, first.** This is the D2 test T1 (reduced KDP_a, A1 + optic) rerun on piserver and compared with
  msi's x86 outputs to print precision. It also runs one LDA ground state that exercises libxc (section 1.2). The
  pass rule is fixed in section 1.3. A FAIL blocks the IPA chain.
- **IPA chain, 5 jobs.**
  - The jobs: ipa_gs (4 ranks) → ipa_nscf_ibz (4) → ipa_a1 (1 rank) → optic nbs440/330/220 (3 ranks) → ipa_check.
  - The inputs are those of record: `inputs_step1/`, md5 9c2d2cbe (DESIGN_step1.md §2–§5, unchanged).
  - Every job requires the ARM-check verdict PASS and placement GO.
- **Two findings that change the plan's assumptions:**
  - A1 at 1 rank needs about 25.6 M kB: about 10 GiB of swap on piserver (section 2.2).
  - piserver's pw.x ran **13.8× slower** than s7 on the B5 head today (section 3.1). The plan assumed 2.5–4.5×. So
    the IPA chain's duration on piserver is not known until the ARM check measures ABINIT there. A speed rule
    (placement GO/HOLD) is therefore part of the gate.

## 1. ARM check of the A1 route (jobs `ARMCHK-T1A1-gs`, `-a1`, `-optic`, `-cmp`)

### 1.1 Case and references

**The T1 case** is `validation/optic_wfk_route/T1_KDP_a/inputs`:
- `gs.abi` 244710df, `nscf_ibz.abi` 80f0ffa5, `a1.abi` 80e95773, `optic_A1.in` bb2bac3e (= T1 `runs/inputs.md5`);
- KDP_a, PBE PseudoDojo (`$ABI_PSPDIR`), ecut 42 Ha, k 3³ (8 IBZ / 27 full-BZ k), 108 bands (nbdbuf 12), default FFT
  90³;
- optic: nband_sum 96, scissor 0.0680757 Ha, 6 linear + 18 SHG components.

msi ran it on 15 Nov with 2 ranks (RESULT.md §T1): gs 330 s, nscf_ibz 436 s, A1 47 s, optic 28 s.

**References** were copied from `msi:/data/runs/validation/optic_wfk_route/T1_KDP_a/` to
`/root/sulfa-nlo-archive/msi/validation/optic_wfk_route/T1_KDP_a_refs_20261124/` on 24 Nov ~08:25 UTC.
- The script is `fetch_t1_refs.sh`, which only reads on msi.
- It copied 162 files, 312,687,366 B. Every file equals msi's own md5 record of 15 Nov (`T1_KDP_a/runs/outputs.md5`).
  The folder's `MD5SUMS` has md5 7f5a9c55.
- `a1o_WFK` (782 MB) was not copied. Its recorded md5 ace2f70b is used as information only.

**The LDA reference** is the s2 x86 dry run's DS1:
- file `/root/sulfa-nlo-archive/skdt/s2/hold_20261120/runs/validation/lf_chi2_pilot/step1/dry/dfpt/step1_k3.abo`,
  md5 edc0dd5a (= the archive's MD5SUMS);
- E(DS1) = −208.60044745683 Ha (last ETOT line, converged at SCF step 21, vres2 1.47e-19);
- mpw 16661, nfft 884736, nkpt 8.

### 1.2 Legs (what runs on piserver)

| Leg | Steps (ranks) | Purpose |
|---|---|---|
| **L** | `lda_k3_ds1.abi` SCF (4) | LDA (`ixc -1012`) uses **libxc, which differs between the builds: 6.2.2 on aarch64, 4.3.4 on x86** (`envs/locks/linux-aarch64/README.md` l.56). The production PBE inputs (`ixc 11`) never exercised it ("libxc does not enter the sulfa-nlo results", same file l.66). The IPA chain is LDA, and G5 compares its GS energy with main's x86 DS1 at 1e-8 Ha, so this is tested first. The input is DS1 of `inputs_step1/step1_k3.abi` (c58f5737) as a single dataset (`make_ipa_piserver.py` docstring; selftest: same variable set as DS1, every other line unchanged). |
| **F** | gs (4), nscf_ibz (4), A1 (1), optic (3), all on ARM | The whole chain as the IPA side will run it: the IPA rank layout, and the swap-aware wrapper for A1/optic. |
| **I** | A1 (1) on msi's x86 `nscf_ibzo_WFK` (symlink), optic (3) | A1 + optic in isolation from the NSCF round-off. Element-wise matrix elements are meaningful here. An x86 WFK read on ARM has a precedent: the 16 Nov ARM optic validation read msi's WFK/EVK. |

Estimated time: about 0.5 h at 2× msi per core (the 16 Nov ARM optic ratio). It could be up to ~3 h if ABINIT is as slow
as pw.x was today (section 3.1); the job timeouts allow that.

### 1.3 Pass rule (fixed before the run; `tools/cmp_t1_arm.py`, constants `LIM`)

The verdict is PASS only if every item below holds. Otherwise it is FAIL: `ARMCHK-T1A1-cmp` exits 3, and every
`LFC2-KDPa1-ipa_*` job is then blocked.

| # | Check | Limit |
|---|---|---|
| A | Every `.abo` (L, F gs/nscf/a1, I a1) has "Calculation completed."; both optic logs are complete; no `*.memkill`; 133 `optic_A1_*` files per leg (= msi) | – |
| B | Leg L: ΔE against s2 DS1; SCF converged; mpw/nfft/nkpt equal; the echoed input variables acell ecut ixc kpt natom nband ngfft nkpt nsym rprim tolvrs typat xred znucl are equal to DS1's. Other echoed variables are compared and reported, not gated. | \|ΔE\| ≤ **1e-8 Ha** (G5's limit; one unit of the printed etotal) |
| C | Leg F gs: ΔE against msi; NSCF: residm ≤ 1e-20, eigenvalues of bands ≤ 96 | \|ΔE\| ≤ 1e-8 Ha; **1e-10 Ha** (D2 eigenvalue limit) |
| D | A1 EVK, three directions, legs I and F: k list; eigenvalues of bands ≤ 96; gauge-invariant block norms ‖h1[I,J]‖ over degenerate groups (cmp_routes.py `--match` definition). Leg I also element by element. | k exact (≤ 1e-12); 1e-10 Ha; block norms and elements ≤ **1e-6** of the maximum (the T2 EVK limit) |
| E | **Optic text outputs to print precision**, all 132 files, legs I and F: same rows and blocks, energy column identical as printed. Every value column (and linopt block): max\|Δ\| ≤ 1e-6 × the column's max\|y_msi\|, i.e. within one unit of the 7th printed digit at the column maximum (the 14 Nov ARM-validation criterion). Components that are zero by symmetry (max < 1e-6 of the largest component of that file type) use 1e-6 × that largest value. | ratio ≤ 1 |
| F | OPTIC.nc at full precision (via ncdump): linopt_epsilon, shg_inter2w/1w, shg_intra2w/1w/1wS, shg_chi2tot: max\|Δ\|/max\|ref\|; wmesh and component lists equal | ≤ **1e-6** (10× tighter than the approved D2 SHG limit; expected ~1e-7 from the single-precision matrix elements, A1 vs A4 in T1) |
| H | The ncdump port of starspread.py (`tools/starspread_nc.py`, used for G6) reproduces starspread.py on msi's `ddk_xo_EVK.nc`: "nk 27, stars 8, … (bands <= 96) 5.41e-09 Ha" | exact text |

**Information only (not gated):**
- `a1o_WFK` md5 against ace2f70b;
- wall times;
- A1 1-rank memory against the model (section 2.2);
- `vcgencmd get_throttled`;
- the IPA speed projection (section 3.2).

**Tests run on the Pi.**
- `cmp_t1_arm.py selftest` on the references: identity passes, and every in-memory perturbation fails. The
  perturbations are: etotal +2e-8 Ha; h1 element +3e-6; eigenvalue +5e-10 Ha; block norm 1e-5; SHG text +2.5e-6; a
  NaN in an SHG text value (added by the verifier, 24 Nov: before, a NaN passed check E because max() skips it); a
  symmetry-zero component +2e-6; OPTIC.nc +2e-6. ncdump output came through a shim serving ncdump text captured on msi.
- Verifier, 24 Nov: the ncdump parser (`ncvars`, `read_evk`, `read_optic_nc`, `cmp_evk`, `cmp_optic_nc`) also ran on
  piserver itself with its real ARM `ncdump` (netCDF 4.9.3) and the venv's numpy 2.5.4, on the existing
  `optic1083_arm64/AlP_k6/chain/optic_chain_k6o_DS4_EVK.nc` and `optic1083/p6/alp_split/alp_OPTIC.nc` (read-only,
  stdin script, 25 s on one core): all arrays parsed with the right shapes and finite values.
- Verifier, 24 Nov: margin of check E. msi's own T1 A1 against A4 (same unfolded states, single- against
  double-precision matrix elements; A4 text outputs read from msi, md5 = `T1_KDP_a/runs/outputs.md5`), judged by this
  rule, gives worst ratio 0.853 (ChiImDec 113, column 3: max |Δ| 1.0e-06 against a column maximum of 1.171982, i.e.
  one last-digit flip); 94 of 132 files are identical as printed, and the OPTIC.nc arrays differ by ≤ 4.6e-8
  (`T1_KDP_a/runs/cmp/optic_A1_vs_A4.json`). Cross-build noise of that size passes; a difference of two last digits at
  a column maximum whose mantissa is below 2 would not.
- `full` on an identity tree: 15/15 PASS.
- The cmp job repeats the selftest on piserver before judging.

**If FAIL.** Do not run the IPA side on piserver. M5's alternative is A1 (or the whole IPA chain) on x86 (section 3.3).
The same failure twice means stop and report the exact text (project rules).

## 2. IPA chain jobs (`jobs/piserver/`, made by `make_ipa_piserver.py build`)

### 2.1 Jobs

Workdir `/data/runs/validation/lf_chi2_pilot/step1/ipa`, rundir `run/`; the file names are those `analyse_step1.py` reads.

| Job | Command(s) | Ranks / cores reserved | Timeout | Est. on piserver |
|---|---|---|---|---|
| `LFC2-KDPa1-ipa_gs` | `step1.sh abinit ipa_gs.abi` (MEMLIMIT 14 GB), then `g5_early.py check` | 4 / 4 | 8 h | 0.4–0.7 h* |
| `LFC2-KDPa1-ipa_nscf_ibz` | `step1.sh abinit ipa_nscf_ibz.abi` (46 k, 484 bands, nbdbuf 44) | 4 / 4 | 60 h | 6.6–12 h* |
| `LFC2-KDPa1-ipa_a1` | memory pre-check (MemAvailable and SwapFree ≥ 12,000,000 kB), then `ipa_swapguard.sh abinit ipa_a1.abi` (MEMLIMIT **28,000,000 kB RSS+swap**) | 1 / 4 | 30 h | 2–5 h*, plus swap |
| `LFC2-KDPa1-ipa_optic` | `ipa_swapguard.sh optic optic_ipa_nbs{440,330,220}.in` (MEMLIMIT 26,000,000 kB) | 3 / 4 | 30 h | 2.2–4.1 h* |
| `LFC2-KDPa1-ipa_check` | `ipa_check.py run`: completion; `starspread_A1.txt` (G6 input, 440 bands); `IPA_SMALL_MD5SUMS`; `IPA_CHECK.json` | 0 / 1 | 2 h | minutes |

\* At 1.1–2.0× an n2 core, the plan's basis. Section 3 explains why this may be far too optimistic.

**Common to all jobs.**
- `rerun_on_interrupt true`, `restartable false`, env `abinit`.
- First command:
  - md5 pins of `step1.sh` (39d9ac6b) and the 5 tools;
  - `inputs_step1/MD5SUMS.txt` 9c2d2cbe and the LDA psp `MD5SUMS.txt` a2d2abd8, then `md5sum -c` of both folders;
  - `ARMCHK_VERDICT.json` must say `"verdict": "PASS"` and `"placement": "GO"`.
- The chain is `depends_on` throughout, ARMCHK-T1A1-gs → … → LFC2-KDPa1-ipa_check. All 9 jobs validate with the
  runner's own `normalize_job` under `validation/b5_own_hw_20261124/piserver_sulfa-runner.json` at capacity 4, with
  MPIRUN `mpirun -np N -bind-to core`.
- A1 and optic reserve all 4 cores, so nothing else (no B5 chunk) runs beside them.

**`tools/ipa_swapguard.sh`** is `step1.sh` with only the memory guard changed:
- it sums VmRSS + VmSwap, because piserver has swap and RSS alone never reaches a limit while a run swaps;
- it also stops the run if MemAvailable + SwapFree < 1.5 GB;
- it writes a 60-s log (`INPUT.mem`: RSS, swap, MemAvailable, SwapFree, pswpin/out) and three peak lines;
- the message text that analyse_step1 G7 counts is unchanged.

It was tested on the Pi with a 200 MB dummy: peaks were recorded, and with MEMLIMIT 100,000 kB the run was stopped
with exit 4.

**Early G5 (`tools/g5_early.py`).** If `g5_ref_main_DS1.json` is staged, ipa_gs stops the chain at once when its energy
differs from main's DS1 by more than 1e-8 Ha. The reference is made from main's `step1_k6.abo` once DS2 has begun
(RUN.md step 3). Without it, the step prints `G5_EARLY PENDING` and G5 stays with analyse_step1 on msi, as designed.

**Not on piserver.** `analyse_step1.py` (G1–G11, R1–R8) runs on msi after the pull, as in the README ("Pull and
analysis"). It needs h5py only for the LDA gap from `nscf_ibzo_GSR.nc`.
- m5 is solved for this track without any install: the ARM check and the G6 star spread read netCDF through the
  `ncdump` of env `abinit` (present on piserver) with numpy from `~/.venvs/sulfa`.
- A `pip install h5py` into piserver's venv is therefore not needed. It stays the lead's option for running
  analyse_step1 there instead of on msi.

### 2.2 A1 memory at 1 rank (a model; the guard is what protects the machine)

**What the source shows.** ABINIT 10.0.3 source (tree f77dbb1, a scratch copy `abisrc/`):
- `wfk_optics_fullbz` unfolds the IBZ WFK on the master only (`m_wfk_analyze.F90` l.320–331).
- It then runs `compute_ddk` on the full-BZ file (l.334–339).
- `compute_ddk` splits the (b, b′, k) pairs over the ranks in contiguous blocks (`xmpi_distab`, `m_xmpi.F90`
  l.2570–2610). Each rank therefore loads all bands of its own k block.
- `dipoles` and `vmat` are allocated in full on every rank (`m_ddk.F90` l.377–383).
- The outer loop runs over k (l.393–394).

**Calibration from the two A1 runs on record:**

| Run | Ranks | Peak RSS (largest rank) | Wavefunction store u(G) on rank 0 | Rest |
|---|---|---|---|---|
| T2 (s3) | 6 | 14,206,912 kB | 2216.7 MiB = 2,269,901 kB | 11,937,011 kB, ≈ 0.24 kB per (b, b′, k) element: the per-rank arrays |
| T1 (msi) | 2 | 342,168 kB | 192.2 MiB | – |

Sources: T2 `a1.abi.time` and `a1.abi.log` l.902/924; T1 the same files.

**Projection for the IPA A1 at 1 rank:** 11,937,011 + 6 × 2,269,901 ≈ **25.6 M kB (24.4 GiB)**.
- piserver has 15,968 MiB RAM + 16,384 MiB swap, so about 10–11 GiB goes to swap.
- The k-outer loop touches those pages k by k, so heavy swap thrashing is not expected (inferred, not measured).
- **The plan's stop rule ("RSS + swap > 26 GB") would very likely stop A1 near its expected peak.** The job therefore
  uses the plan's MEMLIMIT cap of 28,000,000 kB instead (within "≤ 28 GB", 9.6 % above the projection). That leaves
  ~5 M kB of RAM + swap for the OS, plus the 1.5 GB free-memory guard.
- ARMCHK reports the T1 A1 1-rank peak against this model's prediction (538,981 kB). If the ratio is far from 1, treat
  the projection as unconfirmed before ipa_a1 starts.
- Optic at 3 ranks is about 3 × 4.58 GiB = 13.7 GiB (T2 per rank). That fits, with little margin; 2 ranks would be
  the safe variant, at about 1.5× the time.

**Disk:** about 37 GB (a1o_WFK 27.9, EVK 2.5, NSCF WFK ~5.9, GS ~0.6 GB). The ARM check uses ~2.5 GB. piserver /data
had 890 GB free (24 Nov, 08:4x UTC).

## 3. Placement in piserver's FIFO, and the B5 delay

### 3.1 State at 08:43 UTC (read-only)

**The B5 head of SA_H2PO4 on piserver (runner up since 06:35 UTC):**
- `b5h_scf` is done (1.89 h), `b5h_d3hess` is done (0.13 h), and `b5h_setcheck` was running (≤ 1200 s).
- No B5 phase-B chunk was queued yet. The current build makes c02…c16 depend only on `b5h_epscheck` (not chained;
  `jobs_draft/piserver`).
- Load was ~4, `get_throttled` 0x0, 2.4 GHz, 13,565 MiB available, swap unused.

**Measured speed (new; affects B5 and this chain).** The same input `scf_ph.in` (md5 = record) on 4 ranks:

| Timer | piserver | s7 | Ratio |
|---|---|---|---|
| pw.x wall | **1:52:38** | 8:09 | **13.8×** |
| fftw | 2940.6 s | 136.2 s | 21.6× |
| vloc_psi | 3159.4 s | 131.1 s | 24.1× |
| calbec | 528.6 s | 49.0 s | 10.8× |
| s_psi | 309.2 s | 33.4 s | 9.2× |
| cdiaghg | 17.5 s | 8.6 s | 2.0× |

Sources: piserver `/data/runs/SA_H2PO4/04_phonons/scf_ph.out` and `scf_ph.seg1.time`; archive
`skdt3/s7/runs/SA_H2PO4/04_phonons_20261120/scf_ph.seg0.{out,time}`.

**What this means.**
- The B5 README assumed 2.5 / 3.5 / 4.5×.
- The FFT-bound parts are the slow ones. A memory-bandwidth limit of the Pi 5 on large FFTs is a plausible cause
  (inferred, not tested).
- Verifier, 24 Nov: the cause is open. Other readings of the same two files: dense linear algebra (cdiaghg) is only
  2.0× slower, while every grid/communication part is 10–24× slower (`fft` 40.75 vs 2.61 s, `v_of_rho` 40.59 vs
  4.27 s, `h_psi:calbec` 392.21 vs 35.16 s). GNU time shows 2,995,242 involuntary context switches and 733 s of system
  time on piserver, against 14,561 and 190 s on s7. Both runs were `mpirun -np 4 --map-by core --bind-to core pw.x
  -nk 1`, so QE parallelised over G-vectors, with an all-to-all inside every FFT, through OpenMPI 5 (env `qe`). An
  MPI or runtime cause is therefore as plausible as a hardware one. ABINIT here uses MPICH (env `abinit`), and the IPA
  GS/NSCF parallelise over k-points, so this factor need not carry over. The ARM check measures it directly. A short
  diagnostic (for example the same scf with `-nk 4`) is worth doing before B5's piserver plan is judged on 13.8×;
  that is outside this track.
- If ph.x scales like this, B5 SA_H2PO4 on piserver is ~1,300–1,500 h (55–62 d; est.: the README's s7-equivalent
  96–108 h × 13.8), not 240–378 h. **The lead should look at this before submitting B5 phase B.**
- The ABINIT GS/NSCF of the IPA chain are FFT-heavy too, which is why the ARM check measures the speed and gates on it.

### 3.2 The placement rule (in `ARMCHK-T1A1-cmp`)

**The projection.** From the measured ARM/msi core-time ratios of the same T1 step types (gs, nscf, A1, optic) and T2's
n2 walls (gs 852 s, nscf 14,370 s, A1 1,238 s incl. a 231-s master-only unfold, optic 2,572 s), the cmp job projects the
IPA chain's wall on piserver.
- It assumes msi-core / n2-core time c = 0.6 / 0.7 / 0.8 (est.; no common job).
- The 3 optic runs count as 1.45 of one 18-component run (est.).

**The rule.**
- **GO** if the verdict is PASS and the projection at c = 0.8 is ≤ 48 h. 48 h is 2× the plan's upper estimate, and
  still gives R_LF(KDP_a) by ~26 Nov, the plan's need.
- **HOLD** otherwise. ipa_gs then fails at its first command; with S2 the guard restores the B5 jobs (section 3.3). Under
  S1 nothing waits on the IPA jobs, so the B5 chunks run.
- Lead override, with a dated record: `cmp_t1_arm.py placement --set GO|HOLD --reason …`, then
  `sulfa-queue retry LFC2-KDPa1-ipa_gs --from-step 0` (RUN.md step 6).

On the identity test (piserver speed = msi speed, the 2-ranks-vs-4 artefact aside) the projection gives 10–13 h. A
pw.x-like 13.8× per core gives ~110 h at c = 0.8, which is HOLD.

### 3.3 Where the jobs go

**S1 (recommended): submit the 9 jobs before any B5 phase-B job.**
- The runner is strict FIFO by submission order, and a job waiting for its dependencies does not block later ones
  (`vm/runner/sulfa_runner.py` `schedule`).
- So the ARM check starts right after `SA_H2PO4-b5h_setcheck`, and the IPA chain follows if GO.
- B5 phase B (pull_design, build, verifier, stage, submit: hours of lead work anyway) queues behind it and starts by
  itself when the chain ends, whether it ends done, failed or HOLD.
- No repoint is needed, and there is no way for B5 to stall.

**S2 (only if B5 chunks were already submitted first):** `s2_insert.sh insert <every queued B5 chunk> --yes`, then
`s2_insert.sh guard` in tmux.
- `insert` records each chunk's `depends_on` and adds `LFC2-KDPa1-ipa_check`.
- `guard` restores the recorded dependencies as soon as any ARMCHK/IPA job is failed, timed out, cancelled,
  interrupted or blocked, so B5 never waits on a dead chain.
- With the current unchained build, every queued chunk must be named. With chained chunks only the next one.
- Insert at a chunk boundary: the running chunk is never touched.

**B5 delay.**

| Case | Delay | Note |
|---|---|---|
| GO | ARM check (0.5–3 h) + IPA chain (projected ≤ 48 h; 12–25 h at 2× msi per core) = **0.5–2.1 d** | Before 3.1 this was 0.5–1.3 d of a 10–16 d lane. With the measured pw.x factor, B5 itself is likely several weeks, so the relative delay is smaller. |
| HOLD or FAIL | ARM check only, 0.5–3 h | |

**If HOLD or FAIL, the x86 alternatives (the lead's choice, none needs Anantha):**
- **s3's spare cores**, DESIGN_step1 §7's original placement. Needs the SA_Cl lane's consent and a memory cap (verifier
  m9). A1 at 3 ranks: DESIGN's ~41 GiB; the section 2.2 model gives ~47 GiB (3 × (11.94 M + 13.62 M/3) kB).
- **s7 resized to n2-highmem-4 (32 GiB)**: A1 must then run on 1 rank (24.4 GiB fits);
  2 ranks (~36 GiB by the model) do not fit.
- **msi: no.** It has 7 GiB, and A1 alone needs ≥ 14 GiB per rank.

## 4. Files

| File | Purpose |
|---|---|
| `fetch_t1_refs.sh` | read-only copy of msi's T1 outputs to the Pi archive, md5 against msi's record (run once, FETCH_T1_REFS_OK) |
| `make_ipa_piserver.py` | build / check / selftest: ARM-check inputs, the 9 jobs, runner validation, MD5SUMS |
| `armchk/inputs/` | T1 gs/nscf_ibz/a1/optic_A1 (byte copies), `lda_k3_ds1.abi`, `MD5SUMS.txt` |
| `armchk/REFS_MSI_MD5SUMS`, `REFS_S2_MD5SUMS` | md5 lists of the staged references (= the archive's) |
| `jobs/piserver/` | 9 job JSON, `ORDER.txt` (ARM check first), `MD5SUMS` |
| `tools/cmp_t1_arm.py` | the pass rule, selftest, placement projection and override |
| `tools/ipa_swapguard.sh` | step1.sh with the RSS+swap guard |
| `tools/starspread_nc.py` | starspread.py via ncdump (G6 on piserver) |
| `tools/g5_early.py` | early G5 (ref / check) |
| `tools/ipa_check.py` | end-of-chain checks, star spread, manifest |
| `stage_ipa_piserver.sh` | Pi → piserver staging, md5 both ends (`--list`, `--pi-only`, `--dry-run`, `--g5ref`); the dry run passed on 24 Nov 08:45 UTC (read-only) |
| `s2_insert.sh` | placement S2: insert / guard / restore |
| `RUN.md` | the lead's commands |
