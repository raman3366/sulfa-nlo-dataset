# msi QE ph.x lane: KDP Γ phonons + D3 Hessian + lrpa/lnoloc (lane 2 item 5), 18 Nov 2026

This is approved work (Q1; reports/PLAN_quality_novelty_2026-11-17.md item 1.9 (c)). It was prepared for s2 as
`vm/s2_lane2_ph.py kdp` and is moved here to msi, which was idle. Item 6, the salts, is not run on msi.

## Set-up on msi

- **Inputs.** The inputs are `systems/<ID>/04_phonons/*.in`, made by `scripts/make_inputs.py` (md5 in system_info.json).
  - The msi repo mirror `~/sulfa-nlo` was synced from the Pi by rsync (vm/, systems/, scripts/; checked by
    checksum).
  - The work copies `/data/runs/{KDP_a_Fdd2,KDP_c_midH,KDP_b_ice}/` (68 inputs each) were written by
    `vm/submit_system.py`'s own `sync_work_copy()`.
  - No coordinate was typed.
- **Job files.** They come from `vm/submit_system.py ID --stage 4 --cores 2 --ranks 2 --nk 1 --timeout-h 12`, with
  `--step-timeout-h` set as follows (in hours, cumulative over segments): ph_scf 3, ph_d3hess 3, ph_gamma 48,
  ph_dynmat 1, ph_eps_lrpa 12, ph_eps_lnoloc 12. The `--dry-run` output is in `dryrun_<ID>.txt`.
  - `vm/msi_ph_lane.py` (md5 8259c42c) turns that output into the job files. It imports load/wrap/emit from
    `vm/s2_lane2_ph.py` unchanged, and adds only the GNU time wrapper and the dependencies.
  - Layout for msi's 2 physical cores (the runner's capacity): 2 ranks, `-nk 1` for pw.x and ph.x. d3hess.x and
    dynmat.x stay serial.
  - The probes used the same layout, so the gate measures the chain's own layout.
- **Probe and code.** The probe is `vm/ph_ramprobe.sh` (md5 58086eb1), staged as `/data/runs/ar1083/tools/ph_ramprobe.sh`.
  It runs a 15-min pw.x run of `scf_ph.in` in `/data/runs/phE_probe/<ID>/seg0/`; production tmp is not touched.
  - QE 7.5 is msi's conda env `qe`, installed from envs/locks (validation/msi_20261114: PASS, including ph.x + d3hess).
  - Pseudopotentials: `/data/pseudo/sssp`.

## RAM gate (lead, 18 Nov)

The rule: predicted ph.x peak = 3 × the probe's measured pw.x peak RSS sum. The factor 3 is the ph.x/pw.x ratio of
`vm/ph_ramprobe.sh` until KDP_a measures it. A chain is submitted only if 1.15 × that ≤ 6.0 GB (GB = 1e6 kB).

| System | k (IBZ) | bands | pw.x SCF (2 ranks) | pw.x estimate (total) | measured pw.x peak | 3 × peak × 1.15 | Gate |
|---|---|---|---|---|---|---|---|
| KDP_a_Fdd2 (16 atoms) | 18 | 40 | 20 iter., 3:15 wall | 1.28 GB | 1.351 GB | 4.66 GB | PASS: submitted |
| KDP_c_midH (16 atoms) | 13 | 40 | 17 iter., 2:03 wall | 1.26 GB | 1.332 GB | 4.59 GB | PASS: submitted |
| KDP_b_ice (32 atoms) | 8 | 80 | 21 iter., 7:36 wall | 2.79 GB | 2.607 GB | 8.99 GB | FAIL: prepared, held |

Every probe's SCF converged within the 15 min (rc 0, "convergence has been achieved", JOB DONE). The 5-s samples
therefore cover a complete pw.x run. During the SCF the summed RSS swings between about 0.6 and 1.35 GB (KDP_a/c) and
about 0.9 and 2.6 GB (KDP_b).

- **KDP_b.** Its job files are in `jobs_chain_b_HOLD/` (validated with `sulfa-queue validate`, not submitted).
  - Its inputs are all on msi. The stage-4 chain starts from scratch with its own SCF, so it does not need s5's KDP_b
    data.
  - It fits msi only if the measured ph.x/pw.x ratio is ≤ 6.0 / (1.15 × 2.607) = 2.0. That ratio now comes from
    KDP_c's ph_gamma, because KDP_a stopped at set-up (below).
  - Otherwise run it on a 16-GB VM (s5 or s2) after their queues. Re-read the gate when KDP_c's ph_gamma ends.

## KDP_a ph.x stopped at set-up: FFT grid incompatible with symmetry (18 Nov, 13:40 UTC)

`KDP_a_Fdd2-ph_scf` converged (20 iterations, 3:17 wall, JOB DONE) and `-ph_d3hess` finished (29 s, JOB DONE).
`-ph_gamma` then stopped in phq_setup within seconds (rc 1). The exact text is:

```
     warning: symmetry operation #  2 not compatible with FFT grid.
     warning: symmetry operation #  3 not compatible with FFT grid.
     warning: symmetry operation #  4 not compatible with FFT grid.
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
     Error in routine phq_setup (1):
     FFT grid incompatible with symmetry
```

(The outputs are in `KDP_a_ph_gamma_fail/`.)

- **Cause.** It is the root cause of the 29 Oct KDP_a HSE failure (PROGRESS.md 29 Oct, `scale_sym_ops: incompatible
  FFT grid`). The Fdd2 F-centred primitive cell has symmetry operations that mix calculation-cell axes of unequal
  length, while the default FFT grid is 96 × 96 × 108 (smooth 64 × 64 × 80). pw.x accepts this, but ph.x does not.
  `scripts/make_inputs.py` `hse_nosym()` flags this cell, and only this one of the 8 systems. KDP_c and KDP_b are not
  affected (hse nosym False).
- **The KDP_a stage-4 inputs as generated cannot run ph.x,** on s2 or anywhere. The same holds for
  `ph_eps_lrpa`/`ph_eps_lnoloc`, because phq_setup is common to all ph.x runs.
- **Not tried here** (the rules allow no variations, and the fix is an input change made through make_inputs.py):
  apply the HSE rule to stage 4, i.e. `nosym = .true.` in `scf_ph.in`/`scf_ph.restart.in` when `hse_nosym()` is true.
  - That is the project's validated route for this cell (KDP_a HSE, 29 Oct: 36 k instead of 18).
  - Expected cost: about 2 × the k-points of KDP_a's ph.x, with no symmetry reduction of the 48 modes.
  - It needs regenerated inputs (make_inputs.py, then system_info md5s), then `--update-inputs` on msi's work copy,
    then a rerun of ph_scf → … → ph_eps_lnoloc.
- **Queue state.** The KDP_a jobs are left as they are: ph_gamma failed, and dynmat/eps_lrpa/eps_lnoloc are blocked
  behind it. `KDP_c_midH-ph_scf` was repointed with `vm/s2_lane2.py repoint`, an atomic job.json rewrite plus
  `sulfa-queue validate`. Its depends_on changed from [KDP_c_midH-ph_ramprobe, KDP_a_Fdd2-ph_eps_lnoloc] to
  [KDP_c_midH-ph_ramprobe, KDP_b_ice-ph_ramprobe], so KDP_c runs now. `jobs_chain_ac/` holds the files as first submitted.

## KDP_c ph.x stopped with the same error (18 Nov, 13:47 UTC): lane stopped

`KDP_c_midH-ph_scf` converged (17 iterations, 2:01 wall, JOB DONE) and `-ph_d3hess` finished (JOB DONE).
`-ph_gamma` then stopped in phq_setup (35 irreps found; rc 1):

```
     warning: symmetry operation #  2 not compatible with FFT grid.
     (the same warning for operations 3, 4, 5, 7 and 8)
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
     Error in routine phq_setup (1):
     FFT grid incompatible with symmetry
```

(The outputs are in `KDP_c_ph_gamma_fail/`.)

- **Cause.** The KDP_c calculation cell is the body-centred primitive cell, three vectors of equal length
  (±3.726, ±3.726, ±3.487 Å). Its −42m operations mix all three axes (rows such as −1 −1 −1). The default dense FFT
  grid is 96 × 96 × 90, unequal on the mixed axes; the smooth grid is 64³.
- **hse_nosym() does not flag this cell,** because it compares direct-axis lengths, which are equal here. The FFT
  sizes follow from the reciprocal vectors.
- **This is the second identical error in a row,** so the lane stops here (project rules), and no variation was tried.
- **Queue state.** The KDP_a and KDP_c remaining jobs (dynmat, eps_lrpa, eps_lnoloc) stay queued, blocked behind
  their failed ph_gamma. KDP_b was never submitted, because of the RAM gate. msi has no running job.
- **KDP_b.** Its cell is primitive orthorhombic (7.452, 7.452, 6.974 Å), so every operation maps each axis onto
  itself and this check should not stop it. Only its RAM gate holds it.

Options for the lead. Each is an input change made through `scripts/make_inputs.py`, so it needs regenerated
systems/ inputs and `--update-inputs` on the work copies:

1. **nosym = .true. in scf_ph.in / scf_ph.restart.in for KDP_a and KDP_c.** This is the route validated for KDP_a
   HSE on 29 Oct. Symmetry only saves cost here, so Γ frequencies, ε∞ and Z* are unchanged. The cost rises with the
   k-points: 4×4×4 with time reversal gives about 36 k, against 18 (KDP_a) and 13 (KDP_c). That is roughly 2× and
   2.8×. ph.x's acoustic-sum and degeneracy symmetrisation is lost; dynmat.x asr = 'crystal' still applies the ASR.
2. **Equal FFT sizes on the mixed axes:** nr1 = nr2 = nr3 = 96 for KDP_c (the smooth grid is already 64³). It costs
   +7 % grid points and keeps the symmetry. It is untested for ph.x. For KDP_a the same move failed at pw.x set-up on
   29 Oct (`sym_rho_init_shell: lone vector`), so option 1 stays the route there.
3. **Add a one-minute ph.x set-up check before any ph.x production run.** The cheapest form is the probe running
   ph.x up to phq_setup. For lane 2 item 6 (the salts), SA_NO3 (Cc, C-centred primitive cell) is the one cell with an axis-mixing
   operation. Its mirror swaps two equal-length axes (a1 ↔ a2), so it is probably compatible, but it is unverified.

## Rerun with nosym (lead's route decision, 18 Nov ~19:25 IST): option 1

### Inputs
- `scripts/make_inputs.py` (md5 777e0ba9) has new options:
  - `--ph-nosym`: `nosym = .true.` in scf_ph.in and its twin.
  - `--only-ph-scf`: in-place mode modelled on `--only-optb88`. It first checks that the system's recorded
    `--from-relaxed` command, without nosym, reproduces the recorded scf_ph.in and twin byte for byte. Then it writes
    only those two files and updates system_info.json: files md5, `phonons.nosym` (+ reason) and a history entry
    `only_ph_scf`.
- It was tested on a scratch copy first. Only the two inputs and system_info.json changed, and the inputs gained only
  the line `nosym = .true.` in &SYSTEM.
- It was run on the Pi venv (`~/.venvs/sulfa`: ase 3.29.0, spglib 2.8.0, numpy 2.5.4, as the recorded generator):
  - KDP_a_Fdd2 (the 31 Oct command, `--scissor-ha 0.0680757`): scf_ph.in 8399ec1d → ba9a0c46, twin 2362e3d7 → 78221bfe.
  - KDP_c_midH (`--scissor-ha 0.0669227`): scf_ph.in f951bccf → b697fc2d, twin 2ce928c4 → fef92377.
- Work copies on msi were updated through vm/submit_system.py's own `sync_work_copy(update=True)`, the code path of
  `--update-inputs`, with the busy check from the queue. Three inputs were replaced per system: scf_ph.in, its twin
  and system_info.json. This came after the six blocked jobs were cancelled and the msi repo mirror was synced and
  checked by checksum.

### Queue changes (under `sulfa-queue hold`)
- sulfa-queue cannot retry done jobs (retry works on failed/timeout/interrupted/cancelled only). So the done steps
  got new ids, made by `vm/msi_ph_lane.py nosym-probes` / `nosym-head` from new dry runs (`dry_nosym/`):
  `<ID>-ph_ramprobe_nosym`, `<ID>-ph_scf_nosym` and `<ID>-ph_d3hess_nosym`.
- `<ID>-ph_gamma` was retried and repointed to `<ID>-ph_d3hess_nosym`. `ph_dynmat`, `ph_eps_lrpa` and `ph_eps_lnoloc`
  were retried with their dependencies unchanged.
- KDP_c's `ph_scf_nosym` waits for KDP_a's `ph_eps_lnoloc`.
- The old probe folders were moved (not deleted) to `/data/runs/phE_probe/<ID>/seg0_sym_20261118`.
- Job files: `jobs_nosym_probes/` (MD5SUMS 4cfaff7c), `jobs_nosym_head/` (e115da40). Probe outputs: `probes_nosym/`.

### RAM gate with nosym (36 k each; "No symmetry found")

| System | pw.x SCF (2 ranks) | pw.x estimate | measured pw.x peak (sum) | 3 × peak × 1.15 | Gate |
|---|---|---|---|---|---|
| KDP_a_Fdd2 | 19 iter., 5:16 wall | 1.41 GB | 1.477 GB | 5.09 GB | PASS |
| KDP_c_midH | 16 iter., 4:05 wall | 1.43 GB | 1.464 GB | 5.05 GB | PASS |

### ph.x set-up check: KDP_a passes phq_setup
- `KDP_a_Fdd2-ph_scf_nosym` converged (19 iterations, 5:18 wall, largest rank 0.75 GB). `-ph_d3hess_nosym` gave
  JOB DONE. `-ph_gamma` (segment 1) started 14:15:16 UTC.
- It printed "2 Sym.Ops. (with q -> -q+G)" and "Mode symmetry, C_1 (1) point group", then:

```
     Number and degeneracy of irreps per q-point
       N         xq(1)         xq(2)         xq(3)   N irreps
       1   0.000000000   0.000000000   0.000000000      48
     No degeneracy
     Calculation of q =    0.0000000   0.0000000   0.0000000
     Representation     1      1 modes -  To be done
     ... (48 representations, 1 mode each)
     Electric Fields Calculation
      iter #   1 total cpu time :   792.0 secs   av.it.:   7.0
```

- There was no FFT warning and no error block, so the job was left running. The first 380 lines are in
  `setup_check/KDP_a_Fdd2/`.
- **KDP_c (nosym) and KDP_b (with symmetry)** were checked the same way before their chains reach ph.x. The check
  ran d3hess.x and then 150 s of serial ph.x (nice 10) in the probe scratch folders
  `/data/runs/phE_probe/<ID>/seg0/phsetup/`, on the probes' converged pw.x saves; production tmp was not touched.
  - KDP_c: "2 Sym.Ops.", C_1, 48 irreps, FFT 90³, no warning.
  - KDP_b: "5 Sym.Ops.", D_2 (222), 96 irreps, FFT 108 × 108 × 100, no warning.
  - So KDP_b needs no nosym. Outputs are in `setup_check/<ID>/`.

### Measured ph.x / pw.x memory (KDP_a nosym, 2 ranks, -nk 1) and the KDP_b decision

- **ph.x:** VmHWM per rank 531,196 / 529,440 kB, sum 1.061 GB. This was set in the E-field part and unchanged
  during phonon representation 1, where the RSS is about 295 MB per rank.
- **pw.x:**
  - ph_scf_nosym largest rank: 745,748 kB (GNU time).
  - probe peak RSS sum: 1,476,580 kB.
- **Ratio** ph.x/pw.x = 0.71 (largest rank) / 0.72 (sum). The ×3 assumed by `vm/ph_ramprobe.sh` was very
  conservative.
- **KDP_b:** 0.72 × 2.607 GB × 1.15 = **2.16 GB ≤ 6.0 GB: fits.**
  - Its chain was submitted at 15:26 UTC (`jobs_chain_b/`, MD5SUMS e992ee5c; dry run in `dry_kdpb/`), then cancelled
    before it started (15:27 UTC). KDP_b already runs on s7: the s7 lane, `vm/s7_ph_lane.py` and
    `validation/s7_ph_lane/`, has KDP_b_ice-ph_scf/-d3hess/-setcheck done and ph_gamma running since about 15:05 UTC on
    4 ranks. A second copy on msi would only repeat it, about 30 h later.
  - The cancelled jobs can be revived with `sulfa-queue retry KDP_b_ice-<step>` if s7 fails.
  - Timeouts: ph_gamma 96 h and eps_lrpa/lnoloc 24 h (cumulative), because it has 96 irreps on 8 k with 80 bands.
  - It would have waited for `KDP_c_midH-ph_eps_lnoloc`.

### Timing and ETA (estimates, from KDP_a's own ph.x output)

- **KDP_a ph_gamma so far:**
  - E-field (3 perturbations): 11 iterations of about 216 s each, ended at 3,167 s CPU. ε∞ (QE, no scissor)
    2.3995 / 2.4305 / 2.2704, against ABINIT DFPT sciss0 2.3882 / 2.4183 / 2.2622.
  - Phonon representation 1: about 66 s per iteration.
- **Estimate per chain** (about 11 iterations and about 0.23 h per representation):
  - KDP_a: ph_gamma about 12 h, ending about 02:30 UTC 19 Nov ±1.5 h, with one max_seconds (28,000 s) recover
    segment. Then dynmat, eps_lrpa (about 1 h) and eps_lnoloc (≤ 1 h). **Chain done about 04:00–06:30 UTC 19 Nov.**
  - KDP_c: the same size (36 k, 48 representations), about 13–16 h. **Done about 18:00–23:00 UTC 19 Nov.**
  - KDP_b (not on msi; on s7): on msi it would have taken about 25–40 h for ph_gamma (99 perturbations;
    per-iteration cost about 1.4 × KDP_a's, from the pw.x SCF times 7:36 vs 5:16).
  - msi is free again after KDP_c, about 20 Nov.

## Queue (msi sulfa-queue; state at 15:26 UTC 18 Nov)

- Done: the probes (`*-ph_ramprobe` and `*-ph_ramprobe_nosym`), the symmetric KDP_a/KDP_c ph_scf and ph_d3hess
  (superseded), and `KDP_a_Fdd2-ph_scf_nosym` → `-ph_d3hess_nosym`.
- Running: `KDP_a_Fdd2-ph_gamma` (segment 1).
- Queued, in order:
  1. KDP_a: `-ph_dynmat` → `-ph_eps_lrpa` → `-ph_eps_lnoloc`.
  2. KDP_c: `KDP_c_midH-ph_scf_nosym` → `-ph_d3hess_nosym` → `-ph_gamma` → `-ph_dynmat` → `-ph_eps_lrpa` →
     `-ph_eps_lnoloc`.
  3. KDP_b: the six jobs were cancelled before they started (they duplicate s7's KDP_b chain).

Job files:
- First submission: `jobs_probes/` (MD5SUMS 350cf618) and `jobs_chain_ac/` (83a4697c; KDP_c_midH-ph_scf later
  repointed, then superseded).
- Superseded: `jobs_chain_b_HOLD/` (4f20899c).
- nosym rerun: `jobs_nosym_probes/` (4cfaff7c) and `jobs_nosym_head/` (e115da40).
- KDP_b: `jobs_chain_b/` (e992ee5c), submitted and then cancelled.

Probe outputs: `probes/<ID>/` (symmetric) and `probes_nosym/<ID>/`.

Every finished step's outputs stay in `msi:/data/runs/<ID>/04_phonons` (no backup there): copy the small ones (out,
time, dyn, ir) back to the Pi archive as each chain ends.
