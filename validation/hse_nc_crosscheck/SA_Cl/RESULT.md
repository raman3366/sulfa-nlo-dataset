# SA_Cl, Γ-point HSE06 with norm-conserving potentials (D1 option b, plan S1-2), s1, 16 Nov 2026

**Result:** NC Δ_HSE(Γ) = 5.1618 − 3.7667 = **1.3951 eV** (HSE06 gap at Γ 5.1618 eV; NC PBE gap at Γ 3.7667 eV).

## Run
- Input `hse_nc_e90.in` (md5 05c6193e15f9df970f3f56bd7ad9b71e), made by `../make_nc_input.py --ecutwfc 90` from the production US Γ-tricks input.
  - Only the potentials (PseudoDojo NC-SR v0.4.1 PBE standard, `<El>.upf`), ecutwfc 90 / ecutrho 360 Ry and the prefix change (`*.make.json`).
  - nat 168, nbnd 288. The twin `hse_nc_e90.restart.in` (da74aa2f…) differs only in `restart_mode`.
- Machine and job:
  - snlo-s1 (gcp-skdt-1, c2d-highmem-8 Spot), 4 MPI ranks, QE 7.5.
  - Job `SA_Cl-nc_hse90` (`stage2_nc/make_s1_jobs.py`), max_seconds 1800 with checkpoint/restart.
  - 16 Nov 03:10–06:00 UTC.
  - The pw.x-printed NC UPF md5 values match `../pseudos/MD5SUMS_upf`.

| Segment | Wall | EXX loops (dexx, Ry) | HOMO / LUMO at Γ (eV) |
|---|---|---|---|
| seg0 | 30 min 14 s | PBE SCF + first ACE build | 0.6626 / 4.4293 (PBE: gap 3.7667) |
| seg1 | 51 min 52 s | 1.48e-2, 2.59e-4 | −0.2765 / 4.8833 |
| seg2 | 45 min 30 s | 9.0e-6, 4.4e-7 | −0.2772 / 4.8845 |
| seg3 | 40 min 03 s | 3e-8, **1.4e-9**: "EXX self-consistency reached", `!!`, JOB DONE | **−0.2773 / 4.8845 (gap 5.1618)** |
| seg4 | 25 min 34 s, crashed | none | −0.2773 / 4.8845 (restart SCF), then `DPOTRF … Cholesky failed in MatChol` in the ACE build |

- **The result is seg3.** It converged in that segment, but ran past max_seconds (2398 s > 1800 s), so QE also printed "Maximum CPU time exceeded".
- **Why seg4 ran at all:** the runner tested `continue_if` before `success_if` and restarted the converged run.
  - seg4 restarted from converged orbitals and died in the Cholesky step of the next ACE build (rc 1, job state "failed").
  - The converged seg3 output is complete and unaffected.
  - The `continue_if` rule was fixed the same day (`vm/submit_system.py` `qe_continue_if`; PROGRESS 11:50 IST), so later jobs stop after convergence.
- **Cost:** about 3 h 13 min of 4 c2d cores (about 13 core-h, seg4 included). Peak RSS 6.3–6.4 GB per rank, against QE's estimate of 2.82 GB (×2.27); 25 of 62 GB used.
- **Files:** all outputs are in this folder (`MD5SUMS`; seg0–seg4 identical to `/root/sulfa-nlo-archive/skdt/s1/runs/stage2_nc/SA_Cl`, md5-checked against s1).

## Comparison and use
- **US vs NC at the PBE level:** the US/PAW Γ PBE gap (first SCF of the 13 Nov US Γ-HSE run, `v1_c3_final/runs/SA_Cl/02_qe_electronic/hse_gap.seg0.out`) is 4.4246 − 0.6661 = 3.7585 eV; NC − US is +0.0082 eV.
- **No US HSE gap for SA_Cl:** that run never finished, because its account was discarded on 15 Nov. Under D1 (b) the NC Δ is the protocol for every system anyway.
- **The Cl potential is validated** by the SA_ClO4 test (NC − US Δ_HSE −0.0031 eV, `../SA_ClO4/RESULT.md`).
- **Scissor still open:** the SA_Cl scissor also needs δ_NC (ABINIT vs QE NC-PBE gap on the same k-set, `scripts/scissor.py --nc`). That comes once SA_Cl's ABINIT ground state exists (its linear optics, V4); until then, only Δ_HSE^NC is recorded.
