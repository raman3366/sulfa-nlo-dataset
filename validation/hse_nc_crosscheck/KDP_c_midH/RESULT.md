# HSE NC cross-check (PLAN §6.2), KDP_c (tetragonal, midH), HSE06 at the production k-mesh: NC vs US/PAW

**Decision (Anantha, 16 Nov 2026): option 2 below (NC Δ_HSE for every system, KDP included).**

**Verdict: FAIL (final, run finished 17:12 UTC 15 Nov).** Δ_HSE(NC) = 1.7781 eV against Δ_HSE(US) = 1.8499 eV, a
difference of −0.0718 eV against the 0.05 eV criterion (PLAN §6.2). Restated three ways (the review's request):
- **Δ_HSE** (HSE gap − PBE gap, same potentials, same 13 k): NC − US = **−0.072 eV** (fails 0.05 eV).
- **HSE gap** on the 13 k: NC 7.5599 eV vs US 7.6020 eV, **−0.042 eV**. The PBE gaps differ by +0.030 eV the other way,
  the known SSSP-vs-psp8 PBE offset.
- **Optic scissor** (corrected 16 Nov 2026). The production US scissor is Δ_HSE(US) + (QE US − ABINIT psp8 PBE gap at
  k_opt) = 1.8499 − 0.0288 = **1.8211 eV** (results/stage2/KDP_c_midH/scissor.json). Under the NC protocol that Anantha chose
  on 16 Nov (D1 option b), QE and ABINIT use the same potentials, so the QE−ABINIT offset δ_NC is ≈ 0 (≤ 0.0005 eV,
  `../abinit_upf_vs_psp8/RESULT.md`), and the NC scissor is Δ_HSE(NC) + δ_NC = **1.7781 eV**, i.e. **−0.043 eV** against
  production. That is about **+1.5 % in d36** (linear interpolation of the ±0.3 eV sensitivity; not computed). The first
  version of this file wrongly kept the US offset and gave 1.7493 eV (−0.072 eV, +2.5 %).

The first attempt died in the 16:50 IST power loss (`aborted/powerloss_20261115/`); this is the restart from scratch with
the same input (md5 708cd348...), 16:58–22:42 IST.

## Inputs

- Reference: the production US input `systems/KDP_c_midH/02_qe_electronic/hse_gap.in` (md5
  85ee6b6150898af7aeb1504aad4960d8). Its output is `results/stage2/KDP_c_midH/hse_gap.out` (snlo-v1, 29 Oct, 16 ranks,
  4 pools). Settings: k 4×4×4 automatic (13 k), nqx 1×1×1, Gygi–Baldereschi, nbnd 56, conv_thr 1.6e-9,
  max_seconds 28000.
- This is "the same way" as SA_H2PO4: the validated US input with only the potentials, the cutoff and the prefix
  changed (`../make_nc_input.py`, `*.make.json`). nbnd stays at 56, because both sets give 80 valence electrons
  (H1 O6 P5 K9; US K is the 3s3p semicore PAW, NC is `K-sp`).
- The US reference for KDP_c is the production k-mesh run, not a Γ-only run. Comparing at the same k-mesh tests the
  setting that sets the KDP scissor, and needs no new US run.
- md5: `pbe_nc_e80.in` 748862aa5a723803ed38628715e45fea, `pbe_nc_e90.in` e4ff1fcc6f1c613f73b0057c975a8c65,
  `hse_nc_e90.in` 708cd34825098398ccb394c300f6497f.

## PBE cutoff convergence (NC, same 13 k)

| ecutwfc (Ry) | HOMO / LUMO (eV) | gap on the 13 k (eV) | E_tot (Ry) | wall | peak RSS (2 ranks) |
|---|---|---|---|---|---|
| 80 | 2.0115 / 7.7934 | 5.7819 | −418.06271994 | 11 m 34 s | 492 MB |
| 90 | 2.0116 / 7.7934 | 5.7818 | −418.06325920 | 19 m 47 s | 578 MB |

The 80 → 90 Ry change is −0.0001 eV (< 0.005 eV), so the series was stopped there. The 100 Ry run was stopped after
30 s (`aborted/`), and 110 Ry was not run. HSE06 runs at 90 Ry, as for SA_H2PO4.

## HSE06 (NC, 90 Ry) vs US/PAW (70 Ry), same 13 k

| EXX loop | US HOMO / LUMO (eV) | US gap | NC HOMO / LUMO (eV) | NC gap | NC − US gap | Δ_HSE US / NC | NC − US Δ_HSE |
|---|---|---|---|---|---|---|---|
| PBE | 2.0349 / 7.7870 | 5.7521 | 2.0116 / 7.7934 | 5.7818 | +0.0297 | | |
| 1 | 0.8618 / 8.4195 | 7.5577 | 0.7660 / 8.2898 | 7.5238 | −0.0339 | 1.8056 / 1.7420 | −0.0636 |
| 2 | 0.8466 / 8.4443 | 7.5977 | 0.7550 / 8.3107 | 7.5557 | −0.0420 | 1.8456 / 1.7739 | −0.0717 |
| 3 | 0.8454 / 8.4470 | 7.6016 | 0.7536 / 8.3129 | 7.5593 | −0.0423 | 1.8495 / 1.7775 | −0.0720 |
| 4 | | | 0.7534 / 8.3132 | 7.5598 | | | |
| final | 0.8453 / 8.4473 | 7.6020 | 0.7533 / 8.3132 | 7.5599 | −0.0421 | 1.8499 / 1.7781 | −0.0718 |

- After loop 2 the US gap moved by +0.0043 eV in all.
- NC: after loop 2 the gap moved by +0.0042 eV in all, as estimated. dexx at the end 2.2e-10 Ry; total energy −413.51504990 Ry.
- Single band edges are not compared, because their absolute energies have a different reference in each potential
  set. Only gaps and Δ_HSE are compared.
- SA_H2PO4 passes (−0.004 eV) and shares H, O and P with KDP. **The only element KDP adds is K**, whose 3s3p semicore
  states are in the valence of both potentials. A semicore exchange difference between NC pseudo-orbitals and PAW
  reconstruction is the likely cause (inference, not tested).

## What it means for D1 (for the lead and Anantha)

- SA_SO4 (H C N O S) is made of elements that all passed in SA_H2PO4 (−0.004 eV). For SA_SO4, NC-HSE has the same
  support as for SA_H2PO4.
- SA_Cl adds Cl, which no test here covers. Cl has no semicore states in either set (NC 3s3p; GBRV US). A small
  Cl-containing check from a CIF would close this.
- The SHG ratios to KDP must use one protocol (project rules). If SA_Cl/SA_SO4 take NC Δ_HSE while KDP keeps US, the KDP
  gap corrections differ by ≈ 0.07 eV in Δ_HSE (≈ 0.043 eV in the optic scissor, ≈ 1.5 % in d36; corrected 16 Nov).
- Options (method decisions for Anantha):
  1. NC for SA_Cl/SA_SO4 only, with the KDP NC−US 0.07 eV in the error budget.
  2. Redo every Δ_HSE with NC, for one consistent protocol, using the same potentials as the optics. Cost on own
     hardware: SA_H2PO4 is done; SA_NO3 and SA_ClO4 take ~1.5 h each on 2 piserver ranks; KDP_a/b/c take ~6 h each
     on piserver, faster on msi/x86.
  3. Keep US everywhere and leave SA_Cl/SA_SO4 HSE pending.

## Cost

2 piserver ranks (cores 2–3), with the D5 1-rank optic job alongside: 5 h 44 m wall (restart run), peak RSS 3.81 GB per
rank (QE estimate 1.98 GB per rank, of which 1.79 GB EXX). The US run took 2 h 19 min on 16 ranks with 4 pools. Power:
`get_throttled` 0x0 in all 687 samples, no voltage events in `journalctl -k`, 60 °C at the end.

## Files

Pulled from piserver:/data/runs/validation/hse_nc_crosscheck/KDP_c_midH/ (without tmp/) on 15 Nov 22:50 IST: hse_nc_e90.out,
time.r0/r1, power_before/after, power_samples.txt, runner_hse90.log. tmux `d1-kdpc` closed afterwards.
