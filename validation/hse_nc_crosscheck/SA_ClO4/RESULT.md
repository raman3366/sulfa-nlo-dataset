# HSE NC cross-check (PLAN §6.2), SA_ClO4, Γ-point HSE06: norm-conserving vs ultrasoft/PAW, 15-16 Nov 2026 (Cl test)

**Verdict: PASS.** With the PseudoDojo norm-conserving (NC) potentials, Δ_HSE of SA_ClO4 at Γ is 1.1981 eV, against
1.2012 eV with SSSP US/PAW: a difference of −0.0031 eV (criterion ≤ 0.05 eV; also within the 0.02 eV of
efficiencies.md QT4). This closes the D1 review's open point that Cl was untested: SA_ClO4 contains Cl (perchlorate,
Cl 3s3p valence in both sets; NC `Cl.upf`, US GBRV `cl_pbe_v1.4.uspp.F.UPF`). The chloride of SA_Cl is a different
chemical environment, but the potential is the same.

## Inputs

- Reference: the production US input `systems/SA_ClO4/02_qe_electronic/hse_gap.in` (md5 0abf04959e95fb5cfeec41ffb6f4190d;
  `K_POINTS automatic 1 1 1 0 0 0`, 50 atoms, nbnd 108, ecutwfc 70 Ry), copied here as `ref_us_hse_gap.in`. Its output is
  `results/stage2/SA_ClO4/hse_gap.out` (snlo-v1, 30 Oct, 16 cores, 2 h 49 min).
- NC inputs made from it by `../make_nc_input.py` on piserver (no hand editing; `*.make.json` lists every change): only
  the potentials (`<El>.upf`, PseudoDojo NC-SR v0.4.1 PBE standard), ecutwfc 90/100 Ry with ecutrho 4×, and the prefix
  change. The valence electron count is 184 with both sets, so nbnd stays 108.
- md5: `hse_nc_e90.in` 9254648403a6612bc6de95b453bf8f54, `pbe_nc_e90.in` 14d15c7b85a3bbc9ebb1b51406b2ab10,
  `pbe_nc_e100.in` bc9caf4aec43f2fa232b1be3243ed2c6.

## Results (gaps at Γ, eV)

| Run | HOMO / LUMO | gap |
|---|---|---|
| NC PBE 90 Ry | 0.9643 / 5.1014 | 4.1371 |
| NC PBE 100 Ry | 0.9642 / 5.1014 | 4.1372 (90 → 100 Ry: +0.0001, converged) |
| NC HSE06 90 Ry, EXX loops 1-6 | … / … | 5.3139, 5.3326, 5.3348, 5.3350, 5.3352, 5.3352 |
| NC HSE06 final (dexx 5.4e-10 Ry) | 0.2017 / 5.5369 | **5.3352** |
| US PBE 70 Ry (reference) | 0.9632 / 5.0959 | 4.1327 |
| US HSE06 70 Ry final (reference) | 0.1999 / 5.5338 | 5.3339 |

- Δ_HSE: NC 5.3352 − 4.1371 = **1.1981 eV**; US 5.3339 − 4.1327 = **1.2012 eV**; NC − US = **−0.0031 eV**.
- HSE gap NC − US = +0.0013 eV; PBE gap NC − US = +0.0044 eV.
- The NC PBE gap is the first HOMO/LUMO line of the HSE run and equals the separate `pbe_nc_e90` run.

## Summary of D1 (norm-conserving Δ_HSE vs US/PAW)

| System | Elements | NC − US Δ_HSE | Verdict |
|---|---|---|---|
| SA_H2PO4 (Γ) | H C N O P S | −0.0041 eV | PASS |
| SA_ClO4 (Γ) | H C N O S Cl | −0.0031 eV | PASS |
| KDP_c_midH (13 k) | H O P K | −0.0718 eV | FAIL (K 3s3p semicore, inference) |

So every element of SA_Cl (H C N O S Cl) and SA_SO4 (H C N O S) passes; only K, i.e. the KDP reference, differs.

## Cost

2 piserver ranks (cores 2-3), with the D5 1-rank optic job alongside: PBE 9 min (90 Ry) and 8 min (100 Ry); HSE
3 h 23 min wall, peak RSS 2.79 GB per rank. Power: `throttled=0x0` in all 440 samples, no kernel voltage lines.
Run 22:47 IST 15 Nov – 02:28 IST 16 Nov (tmux `d1-clo4`, ended by itself).
