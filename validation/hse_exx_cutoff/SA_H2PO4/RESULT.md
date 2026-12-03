# HSE exact-exchange cutoff check via ecutwfc (replaces the ecutfock test; approved by Anantha 14 Nov 2026) — PASS

**Verdict: PASS.** Raising ecutwfc from 70 to 90 Ry (ecutrho 560 → 720 Ry, dual 8) moves the exact-exchange grid from
280 to 360 Ry (4 × ecutwfc; QE 7.5 ignores ecutfock with US/PAW, `../../hse_ecutfock/SA_H2PO4/RESULT.md`) and changes
Δ_HSE of SA_H2PO4 by 0.0003 eV, against the 0.02 eV criterion of PLAN §6.2.

| Quantity (eV), Γ-point, HSE06, SSSP | 70 Ry (`../../hse_gamma_tricks/SA_H2PO4/hse_gap_gamma.out`) | 90 Ry (`hse_gap_gamma_e90.out`) | Difference |
|---|---|---|---|
| PBE HOMO / LUMO | 0.9070 / 5.1336 | 0.9068 / 5.1335 | |
| PBE gap | 4.2266 | 4.2267 | +0.0001 |
| HSE06 HOMO / LUMO (final EXX loop) | 0.1355 / 5.5887 | 0.1355 / 5.5885 | |
| HSE06 gap | 5.4532 | 5.4530 | −0.0002 |
| **Δ_HSE = E_g(HSE06) − E_g(PBE)** | **1.2266** | **1.2263** | **−0.0003** |
| EXX loops (est. exchange err at the end) | 5 builds | 5 builds (2.4e-9 Ry) | |
| EXX grid (G-vectors) | 141,924 (280 Ry) | 206,964 (360 Ry) | |

- Run: job `SA_H2PO4-test_hse_ecutwfc90` on msi (own hardware, i3-1115G4, 2 MPI ranks, QE 7.5 from envs/locks, validated
  `../../msi_20261114/RESULT.md`), 13 Nov 22:33 UTC to 14 Nov 10:27 UTC, 11 h 54 min wall.
- Input `hse_gap_gamma_e90.in` (md5 ae228aac3153f76c4e640759ba625516): the validated Γ-HSE input of
  `../../hse_gamma_tricks/SA_H2PO4/` with only ecutwfc 70 → 90 and ecutrho 560 → 720 changed.
  Output `hse_gap_gamma_e90.out` (md5 5580b45b1bb63ab7bc4f6e817a3ddb86).
- Consequence: the 70 Ry exchange grid used for every salt's Γ-HSE (SA_NO3, SA_ClO4, SA_H2PO4) is converged to well below
  the scissor's other uncertainties. methods_v1 §2.3's ecutfock bullet must say this (not "ecutfock 280 vs 560 Ry").
