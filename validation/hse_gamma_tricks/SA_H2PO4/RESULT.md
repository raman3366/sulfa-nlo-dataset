# Γ-point algorithms (`K_POINTS gamma`) vs `K_POINTS automatic 1 1 1` for HSE06 — SA_H2PO4, 13 Nov 2026

**Verdict: PASS.** Same physics, same numbers, 2.3× faster. Production Γ-HSE06 inputs may use `K_POINTS gamma`
(`scripts/make_inputs.py --hse-gamma`).

## Inputs
- Reference: `results/stage2/SA_H2PO4/hse_gap.in` (md5 5b717be1e4d3f3f0a6cf4b914d7a8e1e), output
  `results/stage2/SA_H2PO4/hse_gap.out` (snlo-r4, 31 Oct 2026, 16 MPI ranks).
- Test: `hse_gap_gamma.in` (md5 4eaeb9437a5baff27d3a21d8e8f8c6a0): the reference input with only two changes,
  `K_POINTS gamma` instead of `automatic 1 1 1 0 0 0` and prefix `SA_H2PO4_hseg`. Output `hse_gap_gamma.out`
  (snlo-v1, c2d-standard-32, 16 MPI ranks, QE 7.5, job `SA_H2PO4-test_hse_gamma`, `job.json`).
- Both: HSE06, ecutwfc 70 / ecutrho 560 Ry, EXX on the smooth grid (283,847 G-vectors), nbnd 108, Gygi–Baldereschi,
  q 1×1×1, conv_thr 5.4e-9 Ry.

## Results

| | automatic 1 1 1 (reference) | gamma (test) |
|---|---|---|
| PBE HOMO / LUMO (eV), printed first | 0.9070 / 5.1336 | 0.9070 / 5.1336 |
| HOMO / LUMO after EXX loops 1–5 (eV) | 0.1508/5.5804, 0.1369/5.5874, 0.1357/5.5884, 0.1355/5.5886, 0.1355/5.5887 | identical at every loop |
| Γ gap PBE → HSE06 (eV) | 4.2266 → 5.4532 | 4.2266 → 5.4532 |
| Δ_HSE (eV) | 1.2266 | 1.2266 |
| Final total energy `!!` (Ry) | −851.46986919 | −851.46986918 |
| ACE builds (aceinit calls) | 6 | 6 |
| ACE build time (vexx, s per build) | 1,527 | 655 |
| Wall time | 2 h 34 m | 1 h 06 m |

Eigenvalues agree to the printed 0.1 meV and the total energy to 1e-8 Ry. The speed-up (2.33× per ACE build) comes
from real wavefunctions at Γ: half the FFTs and real pair densities in vexx and in the ultrasoft/PAW augmentation.
The two runs used the same CPU family (AMD EPYC, c2d) but different VMs (r4 and v1); the identical eigenvalue
trajectories show the method is unchanged, and the timing ratio is indicative.

## Use
- SA_Cl Γ-HSE06 regenerated with `--hse-gamma --hse-max-seconds 1800` on 13 Nov (system_info.json qe.hse.k_points_card).
- SA_SO4 Γ-HSE06: the same, after its vc-relax.
- SA_H2PO4, SA_NO3 and SA_ClO4 Δ_HSE were computed with `automatic 1 1 1`; by this test the values are the same.
