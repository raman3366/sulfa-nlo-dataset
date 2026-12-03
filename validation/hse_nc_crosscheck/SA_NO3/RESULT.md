# HSE NC, SA_NO3, Γ-point HSE06: norm-conserving vs ultrasoft/PAW, 16 Nov 2026 (D1 option b, production NC scissor)

**Verdict: PASS.** With the PseudoDojo norm-conserving (NC) potentials, Δ_HSE of SA_NO3 at Γ is **1.6259 eV**, against
1.6403 eV with the production SSSP US/PAW run: a difference of **−0.0144 eV** (criterion ≤ 0.05 eV, PLAN §6.2; also
within the 0.02 eV of efficiencies.md QT4). It is the largest NC − US difference of the three salts (SA_H2PO4 −0.0041,
SA_ClO4 −0.0031 eV), all with the same elements apart from P/Cl.

**NC optic/DFPT scissor (PLAN 2026-11-16 §1): 1.6259 eV = 0.0597507 Ha** (±0.3 eV variants 0.0707755 / 0.0487259 Ha),
`results/stage2/SA_NO3/scissor_nc.json`. δ_NC = E_g(PBE, QE NC) − E_g(PBE, ABINIT psp8) at Γ is −0.000061 eV, which is 0
under the |δ| < 0.0005 eV rule. The US production scissor was 1.6461 eV (0.0604938 Ha: Δ_HSE^US 1.6403 + QE−ABINIT
+0.0058 eV), so NC − US = **−0.0202 eV**.

## Inputs

- Reference: the production US input `systems/SA_NO3/02_qe_electronic/hse_gap.in` (md5 15d56668faf3b2d7a7c94231420b1f37;
  `K_POINTS automatic 1 1 1 0 0 0`, 48 atoms, nbnd 100, ecutwfc 70 / ecutrho 560 Ry), copied here as `ref_us_hse_gap.in`.
  Its output is `results/stage2/SA_NO3/hse_gap.out`.
- NC input `hse_nc_e90.in` (md5 c448f5a735c613057b788ba7c2f274b3) made from it by `../make_nc_input.py` on piserver
  (no hand editing; `hse_nc_e90.make.json` lists every change): only the potentials (`<El>.upf`, PseudoDojo NC-SR v0.4.1
  PBE standard), ecutwfc 90 / ecutrho 360 Ry and the prefix. The valence electron count is 168 with both sets, so
  nbnd stays 100. Unchanged: structure, Γ k-point, nqx 1×1×1, Gygi–Baldereschi, conv_thr 4.8e-9 Ry, max_seconds 28000.
- No separate NC PBE cutoff series was run for SA_NO3. Its elements (H C N O S) are covered by the SA_H2PO4 series
  (80 → 110 Ry: Γ gap moves ≤ 0.0001 eV, `../SA_H2PO4/RESULT.md` §1) and SA_ClO4 (90 → 100 Ry: +0.0001 eV).

## Results (gaps at Γ, eV)

| Run | HOMO / LUMO | gap |
|---|---|---|
| NC PBE 90 Ry (first SCF of the HSE run) | 0.9419 / 4.6565 | 3.7146 |
| NC HSE06 90 Ry, EXX loops 1–6 | … / … | 5.3027, 5.3342, 5.3392, 5.3403, 5.3404, 5.3405 |
| NC HSE06 final (dexx 3.5e-10 Ry, "EXX self-consistency reached") | −0.1319 / 5.2086 | **5.3405** |
| US PBE 70 Ry (reference) | 0.9503 / 4.6712 | 3.7209 |
| US HSE06 70 Ry, loops 1–6 (reference) | … / … | 5.3226, 5.3549, 5.3600, 5.3610, 5.3612, 5.3612 |
| US HSE06 final (reference) | −0.1421 / 5.2191 | 5.3612 |

- Δ_HSE: NC 5.3405 − 3.7146 = **1.6259 eV**; US 5.3612 − 3.7209 = **1.6403 eV**; NC − US = **−0.0144 eV**.
- HSE gap NC − US = −0.0207 eV; PBE gap NC − US = −0.0063 eV (for SA_H2PO4 and SA_ClO4 the PBE offset was positive,
  +0.0068 / +0.0044 eV).
- δ_NC (P4, `../delta_nc/SA_NO3/`): ABINIT 10.0.3, psp8, 42 Ha, Γ-only SCF on msi (1 rank, 364 s):
  HOMO −0.4754700 / LUMO 3.2391913 eV from the GSR (full precision; `gamma_pbeo_GSR_eigenvalues.txt`), gap 3.714661 eV;
  the _EIG text (1e-5 Ha) gives 3.714626 eV. QE NC 3.7146 − 3.714661 = −0.000061 eV → 0.
- Reported HSE gap by the band-edge recipe of PLAN 2026-11-16 §1: E_g^US(band edges) 3.6674
  (`results/stage2/SA_NO3/band_edges.json`, indirect) + [E_g^ABINIT − E_g^QE-US](k_opt) −0.0058 + Δ_HSE^NC 1.6259
  = **5.2875 eV**.

## Cost

piserver (Raspberry Pi 5, QE 7.5 linux-aarch64, validated in `../../piserver_20261114/RESULT.md`), 2 MPI ranks on
cores 2–3 (`../run_piserver.sh` via `stage2_nc/nc_chain.sh`), 16 Nov 00:01:07–03:37:11 UTC: **3 h 36 min wall**
(12,964 s; PWSCF 3h26m CPU), 6 EXX loops. Peak RSS 2.79 / 2.79 GB per rank (`hse_nc_e90.time.r0/r1`, 2,720,332 /
2,721,076 KiB = 2.59 GiB), against QE's "Estimated max dynamical RAM per process > 1.08 GB": peak/estimate **2.58**, above the 2.35
used for the plan's T1 keep rule (SA_ClO4 2.34). Power: `throttled=0x0` in all 431 samples, no kernel voltage lines,
67.0 °C at the end. `hse_nc_e90.err` holds only the IEEE_UNDERFLOW note.

## Files

Pulled from piserver:/data/runs/stage2_nc/SA_NO3/ on 16 Nov 03:43 UTC (read-only; `tmp/` and `us_pseudo/` not copied),
md5 checked against `MD5SUMS` (made on piserver): `hse_nc_e90.{in,out,err,make.json,time.r0,time.r1,power_before.txt,
power_after.txt}`, `power_samples.txt`, `ref_us_hse_gap.in`, `runner.log`. `hse_nc_e90.out` md5
in `MD5SUMS` and in `results/stage2/SA_NO3/scissor_nc.json`.
