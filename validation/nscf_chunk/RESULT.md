# Chunked ABINIT NSCF (nstep N + restart from the written WFK) — validation, 1 Nov 2026

**Why.** ABINIT 10's k-by-k NSCF checks `abinit.exit` only when the whole NSCF ends, so a Spot preemption or a
max-run-duration stop restarted every NSCF from scratch (SA_H2PO4@nb14 full-zone NSCF: 19 attempts lost on r2;
SA_Cl IBZ NSCF: a 10.3-h run lost on r3 on 1 Nov). With `scripts/make_inputs.py --nscf-nstep N` each run stops after
N iterations per k-point, writes its WFK, and `abinit_restart.py` (unchanged) resumes from `<step>_prev_WFK`.

**Test.** `conv/nscfstep3/KDP_a_Fdd2` (`make_conv_series.py --tags nscfstep3`): the production KDP_a inputs except
`nstep 3` in the four NSCF files. Job `KDP_a_Fdd2@nscfstep3-ab_nscf_ibz` on snlo-v1 (16 ranks), IBZ NSCF (46 k, 484
bands, nbdbuf 44, tolwfr 1e-20) from the production `gso_WFK`/`gso_DEN` (linked), compared with the production
one-shot run `/data/runs/KDP_a_Fdd2/03_abinit_optics/nscf_ibzo_EIG.nc` (nstep 200, 66 min).

| Segment | Max residual, first → last iteration (rank 0, k 1) |
|---|---|
| 0 (START) | 2.03e+00 → 3.86e-03 |
| 1 (RESTART) | 8.74e-05 → 1.38e-07 |
| 2 | 6.54e-09 → 1.05e-11 |
| 3 | 3.66e-13 → 6.18e-16 |
| 4 | 2.90e-17 → 4.95e-20 |
| 5 | 9.91e-21 (converged; helper: DONE) |

Each restart continued from the previous residual. Final residm 9.994e-21 in both runs.

**Result (eigenvalues, `Eigenvalues` of the two `nscf_ibzo_EIG.nc`, 46 k x 484 bands):**
- bands 1-440 (all bands outside nbdbuf, i.e. everything optic uses): max |Δε| = **7.2e-14 Ha**;
- bands 441-484 (nbdbuf buffer, not converged by design): max |Δε| = 6.9e-4 Ha.
- Wall time 1.19 h vs 66 min one-shot (+8 %: one WFK write/read per segment).

**Verdict: PASS, quality-neutral.** The chunked NSCF reproduces the one-shot wavefunctions' eigenvalues to machine
precision; only the stopping points differ. Used for SA_Cl on snlo-r3 from 1 Nov (`vm/nscf_chunk_apply.py`, nstep 3).
