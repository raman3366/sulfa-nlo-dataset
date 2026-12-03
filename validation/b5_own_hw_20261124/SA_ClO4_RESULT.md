# SA_ClO4: B5 Γ phonons, verification and analysis (27 Nov 2026, Pi)

The record is the archive `/root/sulfa-nlo-archive/rit-hpc/runs/SA_ClO4/b5_ownhw_20261124`: 896 files, MD5SUMS
81ef83bc, `md5sum -c` OK on the Pi on 27 Nov. The phase-A ground state and D3 Hessian are in
`/root/sulfa-nlo-archive/rit-hpc/runs/SA_ClO4/04_phonons`: MD5SUMS d2763956, OK; `SA_ClO4_ph.hess` 031d793b.

- **Machine.** All on rit-hpc, 8 ranks per chunk, with x86-64 QE 7.5 build h19104ac_2. That is the build of record;
  the rit-hpc build validation passed on 25 Nov (`validation/rit-hpc_20261125/RESULT.md`).
- **Runs.** Chunks c01 (irreps 0–6 + E-field) to c13 (138–149), then the collect (149 irreps Done, 0 solved), then
  dynmat.x (asr = 'crystal').
- **Power cut.** c04–c09 were rerun fresh after the 26 Nov 12:59 IST power cut, with `retry --from-step 0`. Their
  `.seg3.out` is the run used here.
- **Frame.** x‖a, y‖b, z = x × y (P2₁, point group 2). This is the same frame as the optic and DFPT rows.
- **Where it ran.** Everything here ran on the Pi as light Python at nice 19, on the archive copies. Nothing ran on
  rit-hpc. msi was only read: one `cat` of its `verify.json`.
- **Not done.** No queue action, no summary.csv append and no commit.

## 1. Acceptance (SUBMIT.md §7 = s7 README §6 = rescue README §3 step 5), verdict per item

**KDP fresh–fresh reference levels from the rescue records:**

| Source | Hermiticity, max \|D − D^H\| (Ry/bohr²) | Row-ASR (Ry/bohr²) |
|---|---|---|
| rescue README §3.5 (19 Nov forensics), KDP_a seg1 / KDP_b seg0 | 5.0e-3 / 1.8e-3 | fresh-row maxima 1.8e-3 / 1.4e-3 |
| rescue README §3.5, bad recovered collections, for scale | 18.5 / 3.3e4 | medians 1.05 / 1457 |
| recorded rescue `verify.json` files, KDP_c / KDP_a / KDP_b | 5.29e-3 / 4.96e-3 / 3.35e-3 | 1.61e-3 / 1.83e-3 / 1.77e-3 |

The rebalance README cites the KDP_b s7 + s5 merge, 3.35e-3. KDP_b's 3.35e-3 was accepted on 20 Nov "with a note",
because it was below the KDP_a and KDP_c levels.

| # | Criterion | SA_ClO4 | Verdict |
|---|---|---|---|
| 1 | Hermiticity of the raw rebuild u(ΣD)u^H at the KDP fresh–fresh level | **4.07e-2** (8.1× KDP_a's 5.0e-3, 7.7× the largest recorded 5.29e-3) | **NOT MET as written** |
| 2 | Every row-ASR residual at the KDP fresh-row level | **max 1.95e-2** (irrep 28; 10.6× KDP_a's 1.83e-3); median 8.1e-4 (KDP 3.0e-4–4.2e-4) | **NOT MET as written** |
| 3 | Symmetrised rebuild = dynG; n_symops_used 2 | 2.59e-8 abs, **1.55e-8 rel**; n_symops_used 2 (E, C2∥y; ph.x "3 Sym.Ops. (with q → −q+G)") | PASS |
| 4a | ε∞ and Z\* in the dynG = c01 tensors.xml | ε 1.66e-13 rel, Z\* 1.36e-13 rel | PASS |
| 4b | = c01 printed values to print precision | ε 8.4e-9, Z\* 4.9e-6 abs | PASS |
| 4c | ≈ s7 eps_full within the epscheck (check_eps_parity of c01) | ε 1.4e-7 (tol 1e-4), Z\* 1.0e-5 e (tol 1e-3), 150 rows | PASS |
| 5 | 3 acoustic modes near 0; max < 3800 cm⁻¹; nothing < −10 cm⁻¹ | 3 × 0.00 after asr crystal (raw ph.x −6.38 / 3.40 / 7.51); max 3405.78; 0 below −10 | PASS (no PLAN §6.3 retest case) |

- **Sources.** `verify_collect.py` 9f0b757a was run again on the Pi on the archive copy
  (`results/stage4/SA_ClO4/b5_gamma/SA_ClO4_verify_pi.json`). It equals msi's `verify.json` (37149b0a): 23 keys,
  6 floats differ by ≤ 1.3e-13 relative.

**Overall: NOT ACCEPTED as written. Items 1 and 2 fail; 3–5 pass.** The candidate rows are written, but every note
starts with a `[PENDING: …]` marker. Accepting the decomposition below in place of the literal complex-modulus
criterion is a change to the acceptance. That change is for the lead and the independent verifier, and for Anantha if
it counts as a criteria change. It was not made here.

**Decomposition** (`integrity_diag.py` on the same files, with verify_collect's readers and definitions; the same
script on the three KDP collections as controls). Units: Ry/bohr².

| Quantity | SA_ClO4 | KDP_a | KDP_b | KDP_c |
|---|---|---|---|---|
| Hermiticity, complex (= verify) | 4.07e-2 | 4.96e-3 | 3.35e-3 | 5.29e-3 |
| — imaginary part, max \|Im φ + Im φᵀ\| | 4.07e-2 | 4.96e-3 | 3.35e-3 | 5.29e-3 |
| — real part, max \|Re φ − Re φᵀ\| | **1.60e-3** | 1.08e-4 | 3.71e-4 | 1.20e-4 |
| — of which irrep 0 (dynmat0) real | 1.58e-3 | 2.1e-5 | 2.6e-5 | 7.7e-5 |
| — of which linear response (irreps ≥ 1) real | **2.03e-4** | 1.08e-4 | 3.71e-4 | 1.20e-4 |
| max \|Im T\| (pattern basis) | 9.8e-2 | 6.7e-3 | 5.3e-3 | 6.3e-3 |
| Row-ASR, complex (= verify) | 1.95e-2 | 1.83e-3 | 1.77e-3 | 1.61e-3 |
| — real part only | **2.43e-4** (irrep 80) | 4.0e-5 | 9.4e-4 | 5.1e-5 |
| Row-ASR, Cartesian after symmetrisation (verify `rowASR_cart_sym_max`) | 2.28e-3 | 8.38e-3 | 3.33e-4 | 6.53e-3 |
| Frequency spread, upper- vs lower-triangle real matrix (simple ASR) | ≤ 0.90 cm⁻¹ (at 53.5 cm⁻¹, 1.7 %); median 0.10 | ≤ 0.36 | ≤ 0.26 | ≤ 0.15 |

What the decomposition shows:

- **Imaginary part.** The excess over KDP is all in the imaginary part.
  - The patterns are real (max \|Im u\| = 0), so the exact Γ matrix is real.
  - The Hermitian average plus the two structure operations, as verify_collect and ph.x do, removes it: the
    symmetrised rebuild is real to 2.6e-8. The dynG has an imaginary part of 0.
  - In the pattern basis, the within-chunk blocks are Hermitian in their imaginary part to ≤ 1e-7 in 10 of the 13
    chunks. c06, c07 and c12 reach 6.4e-3, 8.5e-3 and 2.4e-3. The cross-chunk maximum is 4.3e-2, at irreps 28 × 129.
  - The KDP collections are imaginary-dominated in the same way. What sets the 18× larger imaginary part here was not
    identified.
  - **Verifier, 27 Nov** (`results/stage4/SA_ClO4/b5_gamma/verifier_20261127/`, `verify_symblocks.py` 7f18d8e6,
    `SA_ClO4_symblocks.json` 1eb185e5): the whole imaginary part lies in the **C2-forbidden A–B pattern blocks**
    (75 A + 75 B patterns; \|Im T\| ≤ 9.8e-2 there, ≤ 5.1e-8 in the A–A and B–B blocks). ph.x's C2 symmetrisation sets
    those blocks to zero. On the allowed blocks alone, Hermiticity is 1.37e-3 Cartesian (linear response 2.03e-4,
    irrep 0 1.36e-3) and the row-ASR maximum is 2.43e-4 (irrep 80). KDP_b, the only symmetry-adapted KDP control,
    shows the same pattern: forbidden-block \|Im T\| ≤ 5.3e-3, allowed-block Hermiticity 1.4e-4, row-ASR 8.6e-5
    (`control_KDP_b_ice_symblocks.json`). The size of the forbidden-block term is still not explained.
  - Like for like, SA_ClO4's allowed-block values are above KDP_b's: Hermiticity 10× (linear response 1.5×; the rest is
    the D3 Hessian), row-ASR 2.8× (and 5–6× the real-part row-ASR of KDP_a/KDP_c, 4.0e-5/5.1e-5, which run without
    symmetry). So the "real row-ASR inside the KDP range" above rests on KDP_b's full real part (9.4e-4), which is
    itself forbidden-block. The allowed-block values are below the literal KDP levels (5.0e-3 / 1.8e-3 and 1.8e-3 /
    1.4e-3) and far below the bad collections (18.5 and 3.3e4; row medians 1.05 and 1457). Using the allowed-block
    measure would change the acceptance, so it is not applied here.
- **Real part of irrep 0 is the D3 Hessian.** It is the asymmetry of the d3hess.x D3 Hessian's Γ sum
  (`d3hess_gamma_asym.py`; 3289 cells, file 031d793b):
  - The asymmetry is 1.58e-3, at C4 y – S50 z (H_ij 1.73e-3 vs H_ji 1.51e-4). The largest \|H\| is 3.5e-3.
  - Subtracting the Hessian as stored leaves irrep 0 symmetric to 2.1e-14.
  - Its row sums are 1.2e-12, so it does not enter the raw row-ASR residual. Its column sums reach 2.1e-3, so the
    Hermitian average carries up to 1.06e-3 of ASR violation into the dynG, which dynmat.x's asr removes (verifier,
    `SA_ClO4_d3hess_check.json` 9c64b9b4).
  - The d3hess.x run reproduced s7's printed G values exactly (`check_d3hess_parity.json`, g_max_rel_diff 0.0).
- **Linear-response parts.** The real Hermiticity, 2.0e-4, and the real row-ASR, 2.4e-4, are at the KDP levels.
- **Effect on frequencies.** The whole real asymmetry spreads the frequencies by at most 0.90 cm⁻¹ with the simple ASR.
  With dynmat.x's crystal ASR (P Φ P), the same test gives at most 1.71 cm⁻¹, at the lowest optical mode: 37.59 /
  39.30 / 40.65 cm⁻¹ for the upper triangle, the average and the lower triangle (KDP_b 0.40; verifier,
  `SA_ClO4_symblocks.json`).

## 2. Process checks (Pi, archive copies)

- **check_fresh.py (a3b6df5d), run again with TZ=Asia/Kolkata.** c01–c13 `fresh` (c01 with `--epsil`, all with
  `--patterns-md5 8814b84d`) and collect `--nirr 149` give **PASS ×14**. Every JSON equals the job's own check JSON
  apart from the `out` path (`results/stage4/SA_ClO4/b5_gamma/recheck_pi/`).
- **check_irr0.json PASS.** The D3 Hessian was read from file, dynmat0 ran once, there are 45,000 finite values, and
  the files were written after the start.
- **Collected partials.** All 150 collected partials (0–149) equal their chunk's `PARTIALS.md5`, and every chunk
  phsave equals its own list. control_ph.xml and tensors.xml are c01's. patterns.1.xml is 8814b84d in the collect,
  c01, c13 and design. One pw.x save was used for all 14 folders (save_copy.md5 cb70f721).
- **Queue.** All 19 jobs are `done`: 13 chunks, collect, dynmat, epscheck and the 3 head jobs. restarts 0.
- **Peak RSS and wall.** c01: 930 MB, 4:02:06 wall. c02–c13: 0.630–0.637 GB, 3:48–6:24 wall (GNU time).

## 3. Γ frequencies and stability (`SA_ClO4_modes.csv`)

- **Irreps.** Γ = 75 A + 75 B (P2₁, 25 atoms in general positions). Acoustic modes are A + 2B. Optical modes are
  **74 A + 73 B**.
  - The C2 axis is y = b, found from the structure itself (mismatch 9e-10 bohr).
  - The optical characters match the table to 1.6e-15.
  - ph.x's C_2 labels agree for all 147 optical modes. Modes 2 and 3 differ only inside the zero-frequency acoustic
    triplet.
- **Stability: HANDOVER "no imaginary modes" MET.** Nothing is below −10 cm⁻¹. The lowest optical mode is A 39.30
  cm⁻¹ (IR 0.046), a lattice mode: eigenvector weight 0.22 on perchlorate O. The maximum is 3405.78 cm⁻¹.
- **High-frequency modes.** They are assigned from the eigenvector weight on the H atoms of each donor:

  | Modes | Range (cm⁻¹) | Count | H weight |
  |---|---|---|---|
  | NH3⁺ N–H stretches | 3115.79–3247.95 | 6 | 0.85–0.94 |
  | aromatic C–H stretches | 3121.75–3159.04 | 8 | — |
  | SO2NH2 N–H stretches | 3291.92–3405.78 | 4 | — |

- **IR.** In point group 2 every optical mode is IR- and Raman-active ("I+R"). A is polarised along y, B in the xz
  plane. 140 of 147 modes are above 0.01 (D/Å)²/amu.
- **Strongest IR modes,** in (D/Å)²/amu:

  | Mode | IR | Character, from eigenvector weight |
  |---|---|---|
  | B 725.42 | 34.5 | SO2NH2 H 0.42, N 0.31 |
  | B 1054.31 | 32.2 | ClO4: O 0.44, Cl 0.34 |
  | B 3118.90 | 27.8 | NH3⁺ stretch |
  | A 3213.97 | 25.0 | NH3⁺ stretch |
  | B 3405.78 | 24.4 | SO2NH2 stretch |
  | A 1002.53 | 21.6 | ClO4 |

- **Cross-checks.** dynmat.x IR = recomputed Z\*·e × 4.8032² (median 23.071; range 22.93–23.61). The simple ASR on
  the dynG reproduces the dynmat.x frequencies to 0.81 cm⁻¹ (KDP_b 0.58). These are harmonic PBE-D3(BJ)
  frequencies.

## 4. Born effective charges

Values are in e. Rows are E, columns displacement, without ASR, in the frame above. Atoms come in C2 pairs: the
diagonal and xz/zx are equal, and xy/yx/yz/zy change sign. The equivariance holds to 0.0.

| Group | Cartesian diagonal xx / yy / zz | Isotropic mean | Note |
|---|---|---|---|
| Cl (39/40) | 3.21144 / 3.33426 / 3.68259 | 3.40943 | xz −0.41059, zx 0.04117 |
| S (49/50) | 2.84902 / 2.87718 / 3.13638 | 2.95419 | |
| O perchlorate (4 orbits) | −1.19251 / −1.22351 / −1.25997 | −1.22533 | orbits −1.297 to −1.159 |
| O sulfonyl (2 orbits) | −1.38901 / −1.33279 / −1.00306 | −1.24162 | |
| N of NH3⁺ (23/24) | −0.47759 / −0.55067 / −0.79051 | −0.60625 | |
| N of SO2NH2 (21/22) | −1.05045 / −1.00327 / −1.64578 | −1.23317 | |
| H of NH3⁺ (3 orbits) | 0.53684 / 0.61487 / 0.48842 | 0.54671 | along N–H 0.91 (0.75–1.10); H33…O(Cl) 1.863 Å gives 1.10 |
| H of SO2NH2 (2 orbits) | 0.58634 / 0.39211 / 0.39083 | 0.45643 | along N–H 0.73 (0.66–0.81) |
| aromatic H (4 orbits) | 0.16909 / 0.18144 / 0.13649 | 0.16234 | along C–H 0.18 (0.02–0.37) |
| ring C (12 atoms) | −0.07065 / −0.07207 / −0.01819 | −0.05364 | C–N +0.419 (zz 0.859); C–S −0.298; C–H −0.111 |

**Sum rule.** ΣZ\* = diag(0.040055, 0.040064, 0.040869), with xz −0.001342 and zx −0.001115. That is 1.11 % of max
\|Z\*\|; KDP_b is 0.29 %. ph.x prints "Effective charges Sum: Mean 0.04033". dynmat.x gives ‖Z\*(ASR) − Z\*‖ =
9.88e-3.

## 5. ε∞ (no new row; the existing row is confirmed)

- **c01 value.** c01 (rit-hpc ground state) gives xx 2.54565197, yy 2.556434889, zz 2.873573665, xz −0.179544463 /
  zx −0.179544471. That is within 1.4e-7 of s7's eps_full, which is the row `eps_inf_QE_ph_full_xx_yy_zz_xz`
  2.54565/2.55644/2.87357/−0.17954.
- **Rounding of yy.** Rounded on its own, yy gives 2.55643, because 2.556434889 sits 1.4e-7 below the s7 value
  2.556435029. The row stays as it is: s7's eps_full was itself one fresh segment, check_fresh `--eps-only` PASS.
- **Principal values.** 2.46647 / 2.55644 / 2.95276.

## 6. Lattice term and Δn (PLAN §6.4.2)

- **Method.** ε_ion(ω) = (4π/Ω) Σ_m Z_m Z_mᵀ/(ω_m² − ω²), over the 147 optical modes, with Z\* simple ASR.
  Ω = 3415.79 bohr³ (506.17 Å³). The full tensor has xz ≠ 0 and xy = yz = 0.
- **Cross-checks.** The simple-ASR dynG eigenvectors give the same diagonal to 6 decimals. The mass-weighted
  eigenvectors are orthonormal to 6.1e-6.

| λ (nm) | xx | yy | zz | xz | f-sum limit xx / yy / zz / xz |
|---|---|---|---|---|---|
| 1064 | **−0.008259** | **−0.008162** | **−0.007066** | **0.000876** | −0.007692 / −0.007647 / −0.006814 / 0.000832 |
| 532 | −0.001955 | −0.001941 | −0.001718 | 0.000210 | |
| 1550 | −0.019302 | −0.018931 | −0.015751 | 0.001994 | |

- **Against the f-sum limit.** At 1064 nm the term is 7.4 / 6.7 / 3.7 % larger in magnitude, from the N–H/C–H
  stretches at 3116–3406 cm⁻¹. The H share of the f-sum is 60 / 58 / 45 %.
- **Effect on n and Δn.** n is the principal index of the full ε_el + ε_ion (including xz), as in the SA_ClO4 Δn rows.

  | Optic JSON | λ (nm) | Δn without → with lattice term | Change |
  |---|---|---|---|
  | production (c7911a3d) | 1064 | 0.130418 → 0.130384 | **−0.000034** |
  | production | 532 | 0.148031 → 0.148022 | **−0.000009** |
  | production_ar1083 (5a7d2991) | 1064 | | −0.000034 |
  | production_ar1083 | 532 | | −0.000009 |
  | A8 nbs2024 (ae795c50) | 1064 | | −0.000034 |
  | A8 nbs2024 | 532 | | −0.000009 |

  - The principal n shifts by −0.0022 / −0.0024 / −0.0022 at 1064 nm, i.e. nearly isotropically. That is why Δn
    barely moves: −0.03 %, against −0.0090 for KDP_b.
  - The ε_max axis turns by 0.13°.
- **Static ε0** = ε∞ + ε_ion(0) (no imaginary modes). The principal values are 4.347 / 4.639 / 5.963. The ionic
  diagonal is 1.887 / 3.407 / 1.679; the yy part comes from the A modes at 53, 128 and 153 cm⁻¹. Informative only;
  no row.

## 7. Analysis script (salt version of the analysis of record)

- **Why a new version.** No salt Γ-phonon row existed yet. The script of record (`KDP_c_midH/ph_gamma_analysis.py`
  f02c24e1) and its D2 extension (`KDP_b_ice/ph_gamma_analysis_v2.py` 99b42c95) are K/P/O/H-specific.
  `results/stage4/SA_ClO4/b5_gamma/ph_gamma_analysis_v3.py` (66c8f42b) is v2 with only these additions:
  - point groups C2 and Cs;
  - bonding roles from covalent radii;
  - D–H…A H-bond data;
  - Z\* per orbit and per role group;
  - full-tensor ε_ion and principal-index Δn;
  - per-mode role weights.
  The K/P/O/H-specific keys are written only for KDP.
- **Control** (`control/CONTROL_v3_vs_records.json`). v3 run on the Pi on the KDP_c and KDP_b archives reproduces
  every key of their v1/v2 JSONs (883282a5 and b867ad48) and the KDP_b modes csv byte for byte.
  - All non-float values are equal.
  - 7 of 567 and 9 of 1160 floats differ, by ≤ 6e-12 relative: unrounded values, aarch64 vs x86 numpy.
  - The new principal-index Δn equals v2's three-index Δn for KDP_b exactly (orthorhombic case).
- **Run command:**

  ```bash
  ph_gamma_analysis_v3.py <collect> SA_ClO4_ph \
      --optic-json results/stage3/SA_ClO4/{production,production_ar1083}/optic_hse_analysis.json \
      --optic-json results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json \
      --degen-tol 0
  ```

## 8. Files (md5)

**`results/stage4/SA_ClO4/b5_gamma/`:**

| File | md5 |
|---|---|
| `ph_gamma_analysis_v3.py` | 66c8f42b |
| `SA_ClO4_ph_gamma_analysis.json` | c9535555 |
| `SA_ClO4_modes.csv` | 49d01795 |
| `integrity_diag.py` | e9332385 |
| `SA_ClO4_integrity_diag.json` | f8413fa8 |
| `d3hess_gamma_asym.py` | 020f9178 |
| `SA_ClO4_d3hess_gamma_asym.json` | fa43091b |
| `SA_ClO4_verify_pi.json` | 30fd2d78 |
| `make_rows_SA_ClO4.py` | 79de6f6e (verifier, 27 Nov: row-1 note extended; was 1c9334e7) |
| `control/` | 7 files: CONTROL_v3_vs_records.json 65823c62, KDP v3 runs, KDP integrity controls |
| `recheck_pi/` | 14 check_fresh JSONs |
| `verifier_20261127/` | independent verifier: `verify_symblocks.py` 7f18d8e6, `d3hess_check.py` 38bec02b, `recompute_rows.py` ee8864a6; `SA_ClO4_symblocks.json` 1eb185e5, `SA_ClO4_d3hess_check.json` 9c64b9b4, `SA_ClO4_recompute_rows.json` 47e27e3a (all 17 values reproduced), 3 KDP `control_*_symblocks.json` |

**Candidate rows:** `validation/b5_own_hw_20261124/SA_ClO4_rows_candidate.csv` (755c0275; was 256c41c8 before the
verifier's row-1 note fix), 17 rows, with the
summary.csv header and `\r\n` line endings:
- Gamma_imaginary_modes / freq_lowest_real_optical_max / IR_active_modes;
- 10 Zstar_QE_ph_\* rows;
- Zstar_sum_rule;
- eps_ion_1064nm_QE_ph_xx_yy_zz_xz;
- Delta_n_lattice_term_1064nm / 532nm.

Every note starts with the `[PENDING: …]` marker. Strip it only after a ruling on items 1–2.
