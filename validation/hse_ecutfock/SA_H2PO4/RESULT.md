# HSE ecutfock 280 → 560 Ry check (PLAN 6.2) — not possible with US/PAW in QE 7.5 (14 Nov 2026)

**Verdict: NOT APPLICABLE.** QE 7.5 ignores `ecutfock` when the pseudopotentials are ultrasoft or PAW (SSSP):

```
     Message from routine setup:
     Warning: ecutfock not valid for US/PAW, ignored
...
     Dense  grid:   401419 G-vectors     FFT dimensions: (  72, 160, 150)
     Smooth grid:   141924 G-vectors     FFT dimensions: (  50, 120, 108)
     EXX grid:   141924 G-vectors     FFT dimensions: (  50, 120, 108)
```

(`hse_gap_gamma_ef560.out`, job `SA_H2PO4-test_hse_ecutfock560` on msi, 2 ranks, cancelled after 2.5 min once the
header showed this.) The input (`hse_gap_gamma_ef560.in`, md5 1f1e7bea2e15eb57c3b0d7c93adf6916) was the validated
Γ-HSE input of `../../hse_gamma_tricks/SA_H2PO4/` with `ecutfock = 560` added. The exact-exchange grid stayed the
smooth grid (4 × ecutwfc = 280 Ry), so the run would only have repeated the 280 Ry result.

This confirms what PLAN.md §6.2 flagged from INPUT_PW ("not implemented for US/PAW") and what every production
output shows (EXX grid = smooth grid; PROGRESS 13 Nov correction rows). With these potentials the exchange cutoff
can be raised only through ecutwfc.

**Replacement (proposed, needs Anantha's OK before the paper uses it):** `../../hse_exx_cutoff/SA_H2PO4/`. It is the
same Γ-HSE input with ecutwfc 70 → 90 Ry and ecutrho 560 → 720 Ry (dual 8 kept), so exchange runs on a 360 Ry grid.
It compares Δ_HSE with the 70 Ry value of 1.2266 eV (criterion ≤ 0.02 eV). The norm-conserving HSE check (PLAN
6.2, still to be set up) is the other route: with NC potentials ecutfock can be varied directly.
