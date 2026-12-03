# KDP_b_ice: QE 7.5 Γ-phonon rescue, results (20 Nov 2026)

Rescue of 19 Nov (README §3), on s5 (gcp-skdt-2, t2d-standard-4, 4 ranks; the lane moved from s7 on 20 Nov). Chunk
`KDP_b_ice-phr_b1` re-solved irreps 53–74 plus the E-field part fresh. Chunk `-phr_b2` re-solved irreps 75–96 fresh.
Then `-phr_collect` ran (recover, nothing solved) and `-phr_dynmat` (asr = 'crystal'). The good partials 0–52 came from
the original fresh segment seg0 (s7 phsave, copied s7 → Pi → s5 with md5), each checked against
`refs/KDP_b_ice_good_partials_0-52.md5`.

- **Queue (s5 `/data/queue/<id>/status.json`, read 05:10 UTC).** All four jobs are `done`, rc 0, `restarts` 0.
  - **b1.** Its ph.x step started fresh four times. Segments 1–3 were stopped at 19:49 and 20:36 UTC by Spot
    preemptions, then at 21:27 UTC by the shutdown for the switch to on-demand (PROGRESS, 20 Nov 03:00 IST).
    - Each rerun was fresh (`restart: false`, no recover), as README §6 requires.
    - None of segments 1–3 got past the E-field part: their outputs show no converged irrep.
    - The run used here is segment 4. ph.x ran 21:29:46–01:28:57 UTC: wall 3:59:15 (estimate 4.1–6.2 h), max RSS
      562 MB.
    - `ph_rescue_b1.out` is byte-identical to `ph_rescue_b1.seg4.out` (md5 004172cb).
  - **b2.** One segment. ph.x ran 01:29:25–04:31:30 UTC: wall 3:02:07 (estimate 3.1–5.2 h), max RSS 563 MB.
  - **collect.** Assembled 101 phsave files at 04:31:58. ph.x took 7.3 s wall, 04:32:09–04:32:15 UTC.
  - **dynmat.** 04:32:28–04:32:38 UTC.
- **Work folders.** `snlo-s5:/data/runs/KDP_b_ice/04_phonons_rescue/{b1,b2,collect}`.
- **Frame.** Orthorhombic P2₁2₁2₁ (ice-rule ordered H in the I-4̄2d cell), x‖a, y‖b, z‖c; a = b = 7.4521 Å, c/a 0.935844.
  The run used symmetry: ph.x found D_2 (222), "5 Sym.Ops. (with q → −q+G)". The analysis found the same 4 operations
  of the structure itself (mismatch 1.4e-9 bohr).

## 1. Checks (README §6.3 and §8.5; run on msi at nice 10, 20 Nov ~10:45–10:55 IST)

- **Where the checks ran.** On md5-checked copies of the archive: `msi:/data/runs/ph_rescue_20261119/verify_KDP_b_{b1,b2,collect}`,
  41/34/118 files, `md5sum -c` OK.
- **Tools.** `check_fresh.py` a3b6df5d and `verify_collect.py` 9f0b757a, identical to the repo copies.
- **TZ=UTC for check_fresh.** check_fresh ran with `TZ=UTC`. Its "written after the start" test compares partial
  mtimes (kept by rsync -a) with the start time printed in the .out, and the VM prints that time in UTC.

| Check | Result |
|---|---|
| `check_fresh.py fresh` on b1 (`--irr 53 74 --epsil --patterns-md5 0472ad2f…`) | **PASS**. recover F; none listed Done; dvanqq, solve_e and zstar_eu 1 call each; irreps 53–74 solved once each; 22 partials DONE_IRR, own rows only, written after the start; patterns md5 0472ad2f. Identical to the job's own `check_b1.json` (apart from the `out` path). |
| `check_fresh.py fresh` on b2 (`--irr 75 96 --patterns-md5 0472ad2f…`) | **PASS**. recover F; none Done; dvanqq 1 call, no E-field; irreps 75–96 solved once each; 22 partials OK. Identical to `check_b2.json`. |
| `check_fresh.py collect` (`--nirr 96`) | **PASS**. 96 Done, 0 solved, no E-field, no dvanqq/solve_e/zstar_eu; ε and Z* printed; diagonalised; JOB DONE. Identical to `check_collect.json`. |
| Manifest cross-check (Pi, from the archive) | Every one of the 97 collected partials has the md5 of its source: 0–52 = `refs/` list; 53–74 = b1 phsave and `check_b1.json`; 75–96 = b2 phsave and `check_b2.json`. control_ph.xml, tensors.xml and patterns.1.xml are b1's. Save copies = sources (15 files each). |
| `verify_collect.py check` (README §8.5 command; `--fresh-tensors` = preserved seg0 tensors.xml 597d4bb3, `--fresh-out` = seg0 copy of ph_gamma.seg0.out 1fcfdebb) | See the rows below (`verify.json`, md5 640f16d6) |
| Hermiticity of the raw rebuild, max \|D − D^H\| | **Cartesian 3.35e-3 Ry/bohr²** (verify). This is a diagonal element, atom 16 (O) zz, so it is twice an imaginary part. Bad collections gave 18.5 and 3.3e4. In the pattern basis (as in the forensics; `extra_checks.txt`): seg0×seg0 **1.83e-3** (reproduces the forensic 1.8e-3), rescue×rescue 1.37e-3 (b1 1.16e-3, b2 2.4e-4), seg0×rescue **2.86e-3** (the maximum, at irreps (4, 76)). Split by part, real parts are symmetric to 4.0e-4 (seg0), 3.6e-4 (rescue) and 4.6e-4 (cross), all at one level. The excess sits in the **imaginary** parts: \|Im T\| up to 5.3e-3 in seg0 rows, 6e-5 in b2 rows. The patterns are real, so the exact matrix is real; ph.x's time-reversal symmetrisation drops these parts, and the dynG imaginary part is 0. **PASS (with a note):** the cross-block maximum is 1.6× README's KDP_b seg0 figure but below the fresh levels of KDP_a (5.0e-3) and KDP_c (5.3e-3). The real (kept) part is at the within-run level. |
| Row acoustic-sum residual (pattern basis) | max **1.77e-3** (irrep 78, a b2 row), median 3.0e-4. By block: seg0 max 1.37e-3 (irrep 19; reproduces the forensic 1.4e-3), median 3.3e-4; b1 max 1.17e-3, median 2.8e-4; b2 max 1.77e-3, median 2.7e-4. Recovered rows of the bad collection had a median of 1457. The rescue maximum is 1.3× KDP_b's seg0 maximum, within KDP_a's fresh maximum 1.8e-3, and the rescue median is lower than seg0's. After symmetrisation (Cartesian): max 3.3e-4. **PASS (at the fresh level)** |
| Rebuild vs dynG | Raw (verify `rebuild_vs_dynG`): 7.5e-3. Symmetrised with the 4 D2 operations (`rebuild_sym_vs_dynG`): 7.2e-5. All of that is the imaginary part of the symmetrised rebuild (7.17e-5); ph.x's time reversal removes it, and the dynG is real. **Re(symmetrised rebuild) vs dynG: 5.0e-9 (rel 4.0e-9), i.e. print precision.** **PASS** |
| ε∞ and Z*: dynG vs tensors.xml / preserved fresh seg0 tensors.xml / seg0 printed | ε 2.4e-13 / **8.9e-16** / 4.7e-10; Z* 4.9e-13 / **1.3e-14** / 5.0e-6 (print precision). b1's fresh solve_e/zstar_eu on s5 reproduces seg0's tensors (s7) to machine precision. **PASS** |
| dynmat.x frequencies: 3 acoustic near 0; none < −10 cm⁻¹; max < 3800 cm⁻¹ | 3 acoustic at 0.00 (raw ph.x 3.9, 5.5, 7.5 before the ASR); **none below −10 cm⁻¹**; lowest optical 50.4; max 2282.9. **PASS** |

**Integrity verdict: PASS.**
- Every check holds at the fresh-data level.
- The two figures above README's KDP_b-specific numbers have two causes:
  - the complex-Hermiticity maximum of the cross block comes from imaginary noise, mostly in the original seg0 rows,
    and ph.x discards that noise;
  - one rescue row-ASR value is 1.77e-3.
- Both stay inside the fresh range of the 19 Nov forensics and are 4–7 orders of magnitude below the bad collection.
- So the collected dynamical matrix, ε∞ and Z* are usable.

## 2. Γ frequencies and stability

Full table: `KDP_b_ice_modes.csv`, with columns frequency, D2 irrep, ph.x label, IR intensity, H weight and |Z_m|.

- **Irreps.** The 96 modes are 24A + 24B1 + 24B2 + 24B3, the count for P2₁2₁2₁ with 8 atoms in general positions.
  - Acoustic: B1 + B2 + B3.
  - Optical: **24A + 23B1 + 23B2 + 23B3**.
  - Characters of the 93 optical modes match the D2 table to ≤ 3e-15. The JSON's `character_maxdev_from_table`
    (0.017) comes from acoustic mode 3, which was labelled on its own inside the degenerate zero-frequency triplet
    (the run used `--degen-tol 0`, see section 7). Taken as a whole, the acoustic triplet has characters (E, C2x,
    C2y, C2z) = (3, −1, −1, −1) = B1 + B2 + B3 (verifier, 20 Nov).
- **Labels.** They follow Mulliken: B1‖z, B2‖y, B3‖x. Every B mode with |Z_m| > 1e-3 is polarised along exactly its
  own axis.
- **ph.x's own labels.**
  - They agree for all 24 A and 23 optical B1 modes.
  - For all 46 in-plane modes ph.x names the x-polarised ones B_2 and the y-polarised ones B_3. That is its own naming
    of the two in-plane C₂ axes, swapped against the Mulliken convention.
  - The 3 acoustic modes differ only by ordering at 0 cm⁻¹.
- **Cross-checks.**
  - The simple ASR on the dynG reproduces dynmat.x's frequencies to 0.58 cm⁻¹.
  - IR intensities recomputed from Z* and the modes equal dynmat.x's × 23.071 (median, = 4.8032²; all within 1.3 %
    for IR > 1e-3).
- **Imaginary modes: none.** 3 acoustic modes at 0.00 after the ASR. Nothing below −10 cm⁻¹; the lowest optical mode is
  A at 50.4 cm⁻¹.
- **Stability verdict (HANDOVER "no imaginary modes"): MET.** KDP_b_ice, the ordered model, is dynamically stable at Γ.
  KDP_c_midH, the midpoint-H saddle, has 3 imaginary proton modes near −540 cm⁻¹. The ordered H removes them.
- **Mode ranges.**
  - The lowest IR-active mode is B2 at 77.1 cm⁻¹ (weak, 0.03).
  - O–H stretches: 8 modes, 2069.4–2282.9 cm⁻¹, H weight 0.88–0.93.
  - In-plane O–H bends: 8 modes, 1294.8–1310.3 cm⁻¹, H weight 0.92–0.95.
  - 1038–1124 cm⁻¹: 13 modes with H weight 0.13–0.91 (A 1039.6 has 0.13; the other 12 have 0.37–0.91). From the H
    weight, these are O–H out-of-plane bends mixed with P–O modes.
  - H-bond geometry: d(O–H) 1.0622/1.0626 Å, H…O 1.4279/1.4278 Å, O…O 2.4899/2.4903 Å (two H orbits).
  - These are harmonic PBE-D3(BJ) frequencies. There is no experimental comparison here: the O–H stretch of KDP is
    strongly anharmonic and broad.
- **IR-active modes.** By symmetry these are the 23 B1 + 23 B2 + 23 B3 optical modes (69). 63 of them have intensity
  > 0.01. The A modes have IR 0.0 (inactive, as required).
  - Strongest, in (D/Å)²/amu: B2 2084.6 (401.3), B3 2084.0 (397.3), B2 996.0 (61.3), B1 924.9 (41.4), B3 927.0 (32.2),
    B1 2088.0 (25.9), B1 1107.2 (22.7), B3 1123.6 (22.4), B3 401.9 (22.2), B2 404.2 (20.8).

## 3. Born effective charges (e; rows E, columns displacement, as ph.x prints them; without ASR)

One row per symmetry orbit. Within an orbit, the D2 operations only change the signs of off-diagonal elements. The
equivariance Z*(Sa) = R Z*(a) R^T holds exactly (max deviation 0.0), and the diagonals are identical. The values equal
the ph.x print in `ph_collect.out` (max deviation 0.0).

| Orbit (atoms) | Cartesian diagonal xx / yy / zz | Mean | Principal values (symmetric part) | Note |
|---|---|---|---|---|
| K (1–4) | 1.15380 / 1.15624 / 1.34087 | 1.21697 | 1.14965, 1.15620, 1.34505 | off-diagonal ≤ 0.034 |
| P (5–8) | 3.05556 / 3.07018 / 3.04376 | 3.05650 | 2.97347, 3.07242, 3.12362 | xy −0.48584, yx +0.49936 (near-antisymmetric) |
| O donor, y-bond (9, 15, 18, 24) | −1.34418 / −2.06428 / −1.12319 | −1.51055 | −2.44066, −1.22390, −0.86709 | P–O–H oxygen of the H-bonds along y |
| O donor, x-bond (11, 14, 20, 21) | −2.03632 / −1.35235 / −1.14246 | −1.51037 | −2.39915, −1.28103, −0.85094 | the same, H-bonds along x |
| O acceptor, y-bond (10, 16, 17, 23) | −1.38836 / −1.91372 / −1.35108 | −1.55105 | −2.28863, −1.40256, −0.96197 | P=O…H oxygen, H-bonds along y |
| O acceptor, x-bond (12, 13, 19, 22) | −1.92910 / −1.39419 / −1.32626 | −1.54985 | −2.31607, −1.35284, −0.98064 | the same, along x |
| H, y-bond (25, 26, 29, 30) | 0.27667 / 2.21719 / 0.28001 | 0.92462 | 0.23222, 0.28120, 2.26044 | **along O…O 2.21079**; yz 0.09173, zy 0.49332 |
| H, x-bond (27, 28, 31, 32) | 2.20994 / 0.27889 / 0.27611 | 0.92164 | 0.23489, 0.27942, 2.25063 | **along O…O 2.20020**; xz −0.07948, zx −0.48739 |

- **H along its O…O bond: 2.21 / 2.20.** This is 16 % below the 2.63 of KDP_c's centred H. The ordered (off-centre)
  proton carries a smaller, but still anomalous, dynamical charge.
- **x- and y-bond orbits.** They are nearly each other's xx↔yy images, a remnant of the S₄ of the parent I-4̄2d cell.
  The in-plane anisotropy shows only in the third decimal: Z*_xx K 1.15380 vs Z*_yy 1.15624.
- **Sum rule.** Σ Z* = diag(−0.00797, −0.00815, −0.00893); off-diagonals 0 at print precision. That is 0.29 % of
  max |Z*| (3.070, P yy). ph.x: "Effective charges Sum: Mean −0.00835". dynmat.x: ‖Z*(ASR) − Z*‖ = 2.56e-3.

## 4. ε∞ (no new row; the existing row is confirmed)

- **QE value.** The collected ε∞ is xx 2.388885, yy 2.390046, zz 2.253025 (off-diagonals 0). It equals the summary.csv
  row `eps_inf_QE_ph_full_xx_yy_zz` (2.38889/2.39005/2.25302; seg0, commit 8141392). b1's fresh solve_e reproduces
  seg0's tensors.xml to 8.9e-16.
- **Against ABINIT DFPT sciss0** (2.37748/2.37860/2.24490): +0.48 % / +0.48 % / +0.36 %.
- **Other QE runs.** The lrpa and lnoloc rows are unchanged.

## 5. Lattice (ionic) contribution at optical frequencies

- **Method.** The same as KDP_c (PLAN §6.4.2): ε_ion,ab(ω) = (4π/Ω) Σ_m Z_m,a Z_m,b / (ω_m² − ω²), over the 93 optical
  modes.
  - Z* has the simple ASR. Ω = 2613.58 bohr³ (387.29 Å³).
  - The mass-weighted eigenvectors are orthonormal to 6e-6.
  - The simple-ASR eigenvectors of the dynG give the same ε_ion to ≤ 1e-6.
  - Off-diagonals are 1e-19, as point group 222 requires.
- **Analysis script.** `ph_gamma_analysis_v2.py` = v1 (f02c24e1) plus D2, per-orbit Z* and three-index n shifts.
  - Control: v2 on the KDP_c collection reproduces all 29 output keys of `KDP_c_midH_ph_gamma_analysis.json`
    (883282a5) **identically**.

| λ (nm) | ε_ion xx | ε_ion yy | ε_ion zz | f-sum limit −(4π/Ωω²) Σ Z*Z*ᵀ/M (xx / yy / zz) |
|---|---|---|---|---|
| 1064 | **−0.03623** | **−0.03649** | **−0.00849** | −0.034853 / −0.035105 / −0.008340 |
| 532 | −0.00880 | −0.00886 | −0.00209 | −0.008713 / −0.008776 / −0.002085 |
| 1550 | −0.08051 | −0.08111 | −0.01839 | −0.073964 / −0.074499 / −0.017699 |

- **f-sum limit.** At 1064 nm the term is 3.9 % (xx, yy) and 1.8 % (zz) larger in magnitude than the f-sum limit. The
  strong O–H stretch modes at 2085 cm⁻¹ have ω_m²/ω² = 4.9 %; for KDP_c the gap was 0.1 %, because its H is centred and
  it has no high stretch. So the term is set mainly by Z*/M, with a small correction from the O–H stretch frequencies.
- **H share of the f-sum:** 81 % (xx, yy) and 44 % (zz).
- **Effect on n.** Electronic IPA indices are taken from the optic analysis JSONs (n_i = √Re ε_ii), with
  n_i → √(n_i² + ε_ion,ii). Δn = n_max − n_min (shifts quoted at the 6 decimals of the JSON):

| Electronic indices (source) | n_x / n_y / n_z | δn_x / δn_y / δn_z | Δn: electronic → with lattice term | δΔn |
|---|---|---|---|---|
| 1064 nm production, ABINIT 10.0.3, US scissor (`results/stage3/KDP_b_ice/production/optic_hse_analysis.json` 5b9ecc80; row Delta_n_1064nm_production) | 1.55140 / 1.55147 / 1.51308 | −0.011720 / −0.011805 / −0.002807 | 0.03839 (n_y − n_z) → **0.029415** (n_x − n_z) | **−0.00898** |
| 1064 nm production_ar1083, NC scissor (`…/production_ar1083/optic_hse_analysis.json` eeae75c7; row Delta_n_1064nm_production_ar1083) | 1.55277 / 1.55283 / 1.51434 | −0.011709 / −0.011795 / −0.002805 | 0.03850 → 0.02953 | −0.00897 |
| 532 nm production (10.0.3) | 1.56062 / 1.56068 / 1.52155 | −0.002821 / −0.002841 / −0.000688 | 0.03914 → **0.03698** | **−0.00215** |
| 532 nm production_ar1083 | 1.56208 / 1.56214 / 1.52289 | −0.002818 / −0.002838 / −0.000688 | 0.03925 → 0.03710 | −0.00215 |

- **In-plane order.** n_x and n_y differ electronically by 6e-5, and the lattice term swaps their order, by 2e-5 at
  1064 nm. Δn is therefore quoted as n_max − n_min with the axes named.
- **Against PLAN §6.6.**
  - **1064 nm.** Δn with the lattice term is 0.0294 (0.0295 ar1083). That is inside the window 0.024–0.044 (target
    0.034; −13.5 %).
  - **The lattice shift itself.** δΔn = −0.0090 at 1064 nm agrees with PLAN's Sellmeier-split estimate of ~0.009. At
    532 nm it is −0.0022, against PLAN's ~0.002.
  - **532 nm primary test** (0.042 ± 30 %): 0.0370 with the lattice term, −11.9 % (ar1083 0.0371, −11.7 %). PASS.
    The electronic-only value is −6.6 % (row 201).
- **Caveats.**
  - These are IPA indices without local fields. DFPT local fields change the static Δn of KDP_b by +2.8 % (row
    Delta_n_static_DFPT_hse).
  - Unlike KDP_c, the term here comes from a dynamically stable model, with no imaginary modes. KDP_c's RESULT named
    the KDP_a and KDP_b rescue values as the ones to set against the benchmark; this is the KDP_b one.

**Static ε0 (information only; no row proposed, as for KDP_c).**
- Value: ε0 = ε∞ + ε_ion(0) = 7.645 / 7.484 / 5.181 (ε_ion(0) = 5.256 / 5.094 / 2.928).
- This is the harmonic 0 K value of the ordered model.
- Largest contributors: B2 128.2 cm⁻¹ (yy 1.39), B3 127.1 (xx 1.30), B3 238.5 (xx 1.12), B1 156.2 (zz 1.05), B2 225.2
  (yy 0.98), B1 237.7 (zz 0.91).

## 6. OPT1083CHK-s5 (read-only; KDP_b expedge track)

- **Run.** s5 `/data/queue/OPT1083CHK-s5/status.json` says `done`, rc 0, `restarts` 0. It ran 04:32:38–04:51:22 UTC
  (1124 s) after `-phr_dynmat`. Workdir `snlo-s5:/data/runs/validation/optic1083_s5`.
- **Its own check output.** `compare_s5.txt` (md5 a86594b8) reports **101 of 101 output files byte-identical** and ends
  `COMPARE_S5 PASS`:
  - AlP k6 .TRUE. np1 15/15;
  - .FALSE. np1 15/15;
  - (e) .FALSE. np4 vs msi np1 15/15;
  - KDP_c nb160 _T np1 28/28;
  - _Fn np1 14/14;
  - (e) _Fn np2 vs msi np1 14/14.
- **Peak RSS.** KDP_c np1 4.8 GB (largest rank).
- **Verdict: PASS.** The 10.8.3 optic build copied to s5 (c038e3cd) reproduces msi byte for byte, so the e712 expedge
  optic jobs behind it could start (they are running).
- **Archive.** Its queue folder and `compare_s5.{txt,sh}` + `run_all_s5.sh` are archived with the rescue (below). The
  full check folder (2.4 GB, 166 files) is left to the expedge track.

## 7. Archive and files

- **Archive.** `/root/sulfa-nlo-archive/skdt2/s5/runs/KDP_b_ice/04_phonons_rescue_20261120`: 279 files, 65 MB. It holds:
  - b1/, b2/ and collect/: *.in, *.out (all segments), *.time, dynG, dynmat.*, check JSONs, STAGE/ASSEMBLE markers,
    save md5 lists, COLLECT_MANIFEST.json;
  - the three phsaves' XML (`*/tmp/_ph0/KDP_b_ice_ph.phsave/`, 11 + 11 + 43 MB). These are the raw partials, kept so
    that verify_collect can be rerun from the archive. They are not save/ or wfc files;
  - `_queue/`: job.json, status.json, logs and run scripts of the 4 rescue jobs and of OPT1083CHK-s5;
  - `_OPT1083CHK-s5/`;
  - `_msi_checks/`: the msi rechecks, verify.json/stdout, the analysis scripts, inputs and outputs, and the KDP_c
    control JSON.
- **MD5 check.** The s5 part: `MD5SUMS` (md5 b1b037e5) is identical to `MD5SUMS.s5`, computed on s5 from the source
  files: **MD5 MATCH, 263 files**. `_msi_checks/MD5SUMS` (90fb6bef) = `_msi_checks/MD5SUMS.msi`: **MD5 MATCH, 12 files**.
  Pull script: `pull_kdpb.sh` with `pull_list.txt`.
- **Files in this folder.**
  - `ph_gamma_analysis_v2.py` (md5 99b42c95; run on msi with the py env at nice 10; copy in
    `msi:/data/runs/ph_rescue_20261119/analysis_KDP_b/`) → `KDP_b_ice_ph_gamma_analysis.json` (b867ad48),
    `KDP_b_ice_modes.csv` (e93d818a).
    - The command was not recorded. The verifier reproduced both files byte for byte (apart from the `dir` key) with:
      `ph_gamma_analysis_v2.py <collect> KDP_b_ice_ph --json … --modes-csv … --optic-json optic_hse_analysis_production.json --optic-json optic_hse_analysis_production_ar1083.json --degen-tol 0`.
    - `--degen-tol 0` stops the grouping of degenerate modes. For D2, which has only 1-D irreps, that is harmless for
      the optical modes. With the default 0.06, only the acoustic triplet changes: it groups to degeneracy 3 with
      label `?`. Every count, label, Z* and lattice-term number is unchanged.
  - `verifier_indep_kdpb.py` (f67395f5) → `verifier_indep_kdpb.json` (2c05f2f7): the verifier's own parsers (dynG,
    dynmat.out, ph_collect.out), symmetry search, simple-ASR eigenproblem and lattice term. They reproduce every number
    in `proposed_rows.csv`.
    - They ran on msi from an md5-checked copy of the archive, `msi:/data/runs/ph_rescue_20261119/verifier2_KDP_b_20261120`
      (193 files, `md5sum -c` OK).
    - On that copy, `check_fresh.py` (b1, b2, collect; TZ=UTC), `verify_collect.py` and `herm_blocks_kdpb.py` were also
      rerun. Each gave output identical to the files here (verify.json md5 640f16d6).
    - The static ε0 with simple-ASR eigenvectors is 7.649 / 7.497 / 5.184, against 7.645 / 7.484 / 5.181 from
      dynmat.x's asr = 'crystal' modes. That is an ASR sensitivity of ≤ 0.2 % (information only; no row).
  - `verify.json` (md5 640f16d6), `check_b1.recheck_20261120.json` (3acf4a01), `check_b2.recheck_20261120.json`
    (21da1471), `check_collect.recheck_20261120.json` (562f4357).
  - `herm_blocks_kdpb.py` (393efe6d) → `extra_checks.txt`.
- **Key source md5s.**
  - `collect/dynmat.out` e6b59f0b
  - `collect/ph_collect.out` d422a734
  - `collect/KDP_b_ice_ph.dynG` 74582d71
  - `collect/KDP_b_ice_ir.out` c0dba506
  - `collect/COLLECT_MANIFEST.json` b07c7077
  - `b1/ph_rescue_b1.out` 004172cb
  - `b2/ph_rescue_b2.out` 8b27b042
  - inputs b1 df064853, b2 ded9ef8d, collect 9c33fc7a, dynmat 11bed420 (= the job notes and `inputs/`)
- **msi working copies (left in place, no deletions).** `/data/runs/ph_rescue_20261119/verify_KDP_b_{b1,b2,collect}`
  and `analysis_KDP_b/`, about 70 MB.
- **Proposed summary.csv rows:** `proposed_rows.csv`, 15 rows. Not appended; the lead appends them. summary.csv,
  PROGRESS.md and git were not touched.
