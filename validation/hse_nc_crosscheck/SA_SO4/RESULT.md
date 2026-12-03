# SA_SO4, Γ-point HSE06 with norm-conserving potentials (D1 option b, plan S1-3) and US Γ-only PBE SCF (S1-5), s1, 16 Nov 2026

**Result:** NC Δ_HSE(Γ) = 5.2378 − 3.8428 = **1.3950 eV** (HSE06 gap at Γ 5.2378 eV; NC PBE gap at Γ 3.8428 eV).
US Γ-only PBE gap 3.8238 eV, so NC − US at the PBE level is **+0.0190 eV**.

## Runs
- **NC HSE06:** `hse_nc_e90.in` (md5 81db6c17…), made by `../make_nc_input.py --ecutwfc 90` from the production US Γ-tricks input.
  The twin `hse_nc_e90.restart.in` (7e2d984e…) differs only in `restart_mode`. nat 180, nbnd 320, `K_POINTS gamma`,
  PseudoDojo NC-SR v0.4.1 PBE standard (`<El>.upf`), 90 / 360 Ry, nqx 1 1 1, Gygi–Baldereschi.
- **US PBE SCF:** `scf_us_pbe_gamma.in` (dfe52565…). It has the same geometry, nbnd and `K_POINTS gamma`. Only the prefix, the US/PAW SSSP 1.3
  potentials and 70 / 560 Ry differ, and there are no HSE lines (`diff` checked).
- **Machine and jobs:** snlo-s1 (gcp-skdt-1, c2d-highmem-8 Spot), 4 MPI ranks, QE 7.5.
  - `SA_SO4-nc_hse90`: max_seconds 1800 with checkpoint/restart, 06:26–09:59 UTC.
  - `SA_SO4-us_pbe_gamma`: 09:59–10:04 UTC.
  - Both from `stage2_nc/make_s1_jobs.py`. QE's own RAM estimate was 2.97 GB per rank.

| Segment | Wall | dexx (Ry) at segment end | HOMO / LUMO at Γ (eV) |
|---|---|---|---|
| seg0 | 31 min 49 s | PBE SCF + first ACE build | 1.2135 / 5.0563 (PBE: gap 3.8428) |
| seg1 | 31 min 28 s | 1.89e-2 | 0.2525 / 5.4766 |
| seg2 | 30 min 59 s | 3.65e-4 | 0.2472 / 5.4833 |
| seg3 | 31 min 39 s | 1.33e-5 | 0.2465 / 5.4840 |
| seg4 | 58 min 38 s | 6.4e-7, then 4e-8 | 0.2463 / 5.4841 |
| seg5 | 25 min 31 s | **3.1e-9**: "EXX self-consistency reached", JOB DONE | **0.2463 / 5.4841 (gap 5.2378)** |
| US PBE SCF | 4 min 55 s | converged in 15 iterations | 1.2256 / 5.0494 (gap 3.8238) |

- **The fixed `continue_if` rule worked** (PROGRESS 11:50 IST): the job stopped after convergence in seg5, and there was no extra restart.
- **Cost:** 3 h 30 min of 4 c2d cores, about 14 core-h. The US SCF added 5 min.
- **Files:** all outputs are in this folder (`MD5SUMS`), identical to `/root/sulfa-nlo-archive/skdt/s1/runs/stage2_nc/SA_SO4`
  (md5 checked against s1). Queue records are in `/root/sulfa-nlo-archive/skdt/s1/queue/`.

## Use
- **Gap recipe (plan §1):** SA_SO4 has no ABINIT ground state until V4, so its gap is
  E_g^US(band edges) + [E_g^QE-NC − E_g^QE-US](Γ) + Δ_HSE^NC = 3.8252 + 0.0190 + 1.3950 = 5.2392 eV.
  The band-edge PBE gap is direct at Γ (summary.csv row 73), so no indirect-gap caveat applies.
- **Compared with SA_Cl:** SA_Cl gave Δ 1.3951 eV and NC − US +0.0082 eV (`../SA_Cl/RESULT.md`).
- **Scissor still open:** as with SA_Cl, the optic scissor also needs δ_NC from SA_SO4's ABINIT ground state (V4).
  Until then only Δ_HSE^NC is recorded.
