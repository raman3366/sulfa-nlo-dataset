# SA_H2PO4: B5 Γ phonons, verification and analysis (29 Nov 2026, Pi + msi)

The record is on the Pi in two parts, both `md5sum -c` OK on the Pi and on the msi copy (29 Nov):
- c01–c10: `/root/sulfa-nlo-archive/skdt3/s7/runs/SA_H2PO4/04_phonons_b5/cNN` with `MD5SUMS.cNN` (25 + 9 × 27 files;
  0e4bc65e / a2b999f9 / 455f1fed / 00ac2095 / 3495d17f / 2305f2eb / 2189abe3 / d8431625 / 22a3efec / afac00b3);
- c11–c14 + collect: `/root/sulfa-nlo-archive/skdt3/s7/runs/SA_H2PO4/04_phonons_b5_final` (295 files, MD5SUMS.pull
  ce9d7a17).

**Phase A (ground state, D3 Hessian, E-field reference).** The B5 chunks staged s7's lane-2 phase A of 19–20 Nov
(`/data/runs/SA_H2PO4/04_phonons`, STAGE_OK of every chunk and the collect): archive
`/root/sulfa-nlo-archive/skdt3/s7/runs/SA_H2PO4/04_phonons_20261120` (29 files, MD5SUMS 8db758d9, `md5sum -c` OK):
`scf_ph.out` 46bf31bf (E_tot −905.15370858 Ry, E_D3 −0.32577668 Ry), `d3hess.out` 8d21363f (19 Nov 10:49 UTC),
`ph_eps_full.out` ff727a62 (the eps_full row). Save md5 list c626ed7d in every STAGE_OK; the D3 Hessian c01 read is
`SA_H2PO4_ph.hess` 4bd85abd (1,753,470,998 B, mtime 19 Nov 10:49:37 UTC = that d3hess run; check_irr0.json). The .hess
is **not on the Pi** (only on s7's data disk), so its share of the irrep-0 asymmetry could not be checked (§1).

- **Machine.** All on snlo-s7 (gcp-skdt-3), 4 ranks per chunk, QE 7.5 build of record (conda env qe). The piserver
  attempt of 24 Nov was cancelled before any irrep (PROGRESS 24 Nov 19:20 IST); nothing of it is used.
- **Runs.** c01 (irreps 0–6 + E-field) to c14 (150–161), each one fresh segment (seg1), then the collect (161 irreps
  Done, 0 solved), then dynmat.x (asr = 'crystal'). 161 irreps for 162 modes: irrep 131 has 2 modes.
- **Frame.** x‖a, y‖b, z = x × y (Pc, point group m; c in the xz plane). This is the frame of the optic and DFPT rows.
  The mirror (glide c) is normal to y.
- **Where it ran.** verify_collect on msi (nice 10) on an md5-checked copy (`msi:/data/runs/b5_ownhw_verify/SA_H2PO4`);
  everything else on the Pi as light Python at nice 19. s7 was not started; no queue or VM action, no summary.csv
  append, no commit.

## 1. Acceptance (SUBMIT.md §7 = s7 README §6 = rescue README §3 step 5) with ruling 1A, verdict per item

> **Ruling R1 (Anantha, 29 Nov 2026, `reports/decisions/2026-11-29_DECISIONS.md`; option A of `reports/decisions/2026-11-29_rulings_phonons_pyscf_lf.md`): ACCEPTED.** Items 1–2 are judged on the real part of the symmetry-allowed blocks: Hermiticity 2.59e-4, row-ASR 1.82e-4 Ry/bohr², at or below the largest recorded KDP fresh levels (5.29e-3 / 1.83e-3). The literal values (9.04e-2 / 4.01e-2) and the lowest-mode bracket (40.36 ± 0.35 cm⁻¹) are stated in every row note. Item 3 passes on the real part by the KDP_a precedent of 20 Nov (R1 does not restate it). The verdicts below are the record before R1; the candidate rows now start with `[Accepted, Anantha ruling R1 …]` and carry no `[PENDING` marker (note added by the independent verifier, 29 Nov).

KDP fresh levels and ruling 1A as in `SA_NO3_RESULT.md` §1: Hermiticity 4.96e-3 / 3.35e-3 / 5.29e-3, row-ASR 1.83e-3 /
1.77e-3 / 1.61e-3 Ry/bohr² (KDP_a / b / c recorded verify.json).

| # | Criterion | SA_H2PO4 | Verdict |
|---|---|---|---|
| 1 | Hermiticity of the raw rebuild at the KDP fresh–fresh level | literal **9.04e-2** (17× the largest recorded 5.29e-3); **allowed blocks (1A) 9.04e-2** (17×) | **NOT MET under 1A** |
| 2 | Every row-ASR residual at the KDP fresh-row level | literal **4.01e-2** (irrep 20; also 3.96e-2 irrep 38; median 7.4e-4); **allowed blocks (1A) 4.01e-2** (22× 1.83e-3) | **NOT MET under 1A** |
| 3 | Symmetrised rebuild = dynG; n_symops_used 2 | as verify_collect computes it (complex): **0.120 rel** (0.206 abs); n_symops_used 2 (E, mirror ⊥ y; ph.x "3 Sym.Ops. (with q → −q+G)"). **Re(symmetrised rebuild) = dynG to 2.9e-9 rel (5.0e-9 abs, print precision)**; dynG max \|Im\| 0 | FAIL as computed; **PASS on the real part** (KDP_a precedent, 20 Nov) |
| 4a | ε∞ and Z\* in the dynG = c01 tensors.xml | ε 1.51e-13 rel, Z\* 1.44e-13 rel | PASS |
| 4b | = c01 printed values to print precision | ε 1.7e-8, Z\* 5.0e-6 abs | PASS |
| 4c | ≈ s7 eps_full within the epscheck | `check_head_parity.py eps` c01 vs `ph_eps_full.seg0.out` (run here; no epscheck job on s7): ε 0.0, Z\* 0.0, 162 rows (same machine, same ground state: identical print) | PASS |
| 5 | 3 acoustic modes near 0; max < 3800 cm⁻¹; nothing < −10 cm⁻¹ | 3 × 0.00 after asr crystal (raw ph.x 6.47 / 7.91 / 9.83); max 3427.03; 0 below −10 | PASS (no PLAN §6.3 retest case) |

- `verify_collect.py` 9f0b757a on msi (`verify.json` a6957234; with `--fresh-out ph_eps_full.out` identical,
  a6957234) = the Pi run (`SA_H2PO4_verify_pi.json` 4ac60216): floats equal to 6e-16 relative.

**Overall: NOT ACCEPTED under ruling 1A. Items 1–2 fail by 17–22×, item 3 fails as verify_collect computes it and
passes on the real part; items 4–5 pass.** The candidate rows carry a `[PENDING: …]` marker. Owner question Q1 below.

**Decomposition** (`integrity_diag.py` e9332385, `verify_symblocks.py` 7f18d8e6, unchanged; Ry/bohr²):

| Quantity | SA_H2PO4 | SA_NO3 | SA_ClO4 | KDP_b |
|---|---|---|---|---|
| Hermiticity, complex (= verify) | 9.04e-2 | 6.15e-3 | 4.07e-2 | 3.35e-3 |
| — imaginary part | 9.04e-2 | 6.11e-3 | 4.07e-2 | 3.35e-3 |
| — real part | **3.71e-4** | 3.39e-3 | 1.60e-3 | 3.71e-4 |
| — real, irrep 0 (dynmat0 + D3) | 3.28e-4 | 1.25e-3 | 1.58e-3 | 2.6e-5 |
| — real, linear response | 1.75e-4 | 3.39e-3 | 2.03e-4 | 3.71e-4 |
| allowed blocks: Hermiticity complex / real | **9.04e-2** / 2.59e-4 | 5.72e-3 / 1.26e-3 | 1.37e-3 / 1.37e-3 | 1.38e-4 / 1.38e-4 |
| allowed blocks max \|Im T\| (pattern basis) | **0.274** | 1.14e-2 | 5.1e-8 | 7.2e-5 |
| forbidden blocks max \|Im T\| / \|Re T\| | 8.0e-9 / 1.29e-4 | 4.79e-3 / 7.56e-3 | 9.76e-2 / 4.1e-4 | 5.32e-3 / 3.07e-3 |
| Row-ASR complex (= verify) | 4.01e-2 | 2.29e-3 | 1.95e-2 | 1.77e-3 |
| — real part | **1.82e-4** (irrep 134) | 1.60e-3 | 2.43e-4 | 9.4e-4 |
| allowed blocks: row-ASR complex / real | **4.01e-2** / 1.82e-4 | 2.29e-3 / 1.36e-4 | 2.43e-4 / 2.43e-4 | 8.6e-5 / 8.6e-5 |
| dynG row sums (real, before dynmat.x asr) | 1.28e-3 | 1.13e-3 | 2.28e-3 | 3.32e-4 |

What the decomposition shows:

- **All of the imaginary part is in the mirror-allowed blocks** (max \|Im T\| 0.274 there, 8.0e-9 in the forbidden
  blocks). The mirror symmetrisation therefore removes none of it, ruling 1A's block split changes nothing here
  (allowed = literal), and item 3 fails as verify_collect computes it. ph.x clears it with its time-reversal operation
  (q → −q+G): the dynG is real and equals the real part of the symmetrised rebuild to 2.9e-9 relative, the same 5.0e-9
  print-precision level as KDP_a, KDP_b, KDP_c, SA_ClO4 and SA_NO3 (`results/stage4/SA_NO3/b5_gamma/control/`). This is
  the KDP_a precedent of 20 Nov for item 3.
- **Size.** The imaginary part is large: \|Im T\| up to 0.274 against max \|T\| 1.73 (pattern 38 × 80: T₃₈,₈₀ =
  0.0471 + 0.173i, T₈₀,₃₈ = 0.0471 − 0.274i; the real parts agree to 1.5e-5). It is in every chunk (within-chunk
  imaginary non-Hermiticity 8.2e-3–4.2e-2; cross-chunk max 0.101), on one machine. Its cause was not identified. It
  does not reach the frequencies (the dynG is real), but it is 17–22× the KDP levels, which is why Q1 asks Anantha.
- **Real part: the smallest of the three salts.** Hermiticity 3.71e-4 (allowed blocks 2.59e-4: irrep 0 2.79e-4,
  linear response 1.75e-4), row-ASR 1.82e-4: at KDP_b's level (3.71e-4 / real-part row-ASR 9.4e-4) and below the
  SA_ClO4 values ruling 1A accepted (1.37e-3 / 2.43e-4). The irrep-0 real asymmetry (3.28e-4) is most likely the D3
  Hessian, as for SA_ClO4 and SA_NO3, but the .hess file is not on the Pi, so this was not checked.
- **Effect on frequencies** (the ruling-1A test, `lowest_mode_bracket.py`): at most 0.62 cm⁻¹ with the simple ASR (at
  116.33 cm⁻¹) and 0.73 cm⁻¹ with the crystal ASR (at 53.38 cm⁻¹). **Lowest optical mode: 40.01 / 40.36 / 40.67 cm⁻¹
  (upper / average / lower triangle, crystal ASR), bracket ±0.35 cm⁻¹.**

## 2. Process checks (Pi, archive copies)

- **check_fresh.py (a3b6df5d), run again with TZ=UTC** (s7): c01–c14 `fresh` (c01 with `--epsil`, all with
  `--patterns-md5 9e168fa6`) and the collect (`--nirr 161`) give **PASS ×15**. Every JSON equals the job's own check JSON
  apart from the `out` path (`results/stage4/SA_H2PO4/b5_gamma/recheck_pi/`). Solved: 1–6, 7–18, …, 127–137 (11 irreps,
  12 modes), …, 150–161; no_convergence [] everywhere; recover false.
- **check_irr0.json PASS** (c01): Hessian read from file (4bd85abd), dynmat0 once, 52,488 finite values, written after
  the start.
- **Collected partials** (`partials_check.py` → `SA_H2PO4_partials_check.json` dfb99f94): all 162 partials (0–161)
  equal their chunk's `PARTIALS.md5`, each irrep once; every chunk's phsave equals its own list; control_ph.xml and
  tensors.xml (ced8713c) are c01's; patterns.1.xml 9e168fa6 in the collect and c01–c14. **One pw.x save** for all 15
  folders (save_copy.md5 c626ed7d everywhere).
- **Queue.** s7's queue folders are not in the archive. PROGRESS records c01–c10 `done 4/4` (25–27 Nov rows) and c11–c14
  + collect + dynmat done (29 Nov 06:40 IST); the archived check JSONs, CLEANUP_OK files and dynmat.out agree.
- **Wall and peak RSS** (`SA_H2PO4_walls.txt`): c01 6:54:03 (1.07 GB, 4 ranks); c02–c14 4:54:52–5:28:23 (1.07 GB);
  collect 15 s.

## 3. Γ frequencies and stability (`SA_H2PO4_modes.csv`)

- **Irreps.** Γ = 81 A′ + 81 A″ (Cs, 54 atoms in general positions); optical **79 A′ + 80 A″**. The mirror normal to
  y = b is found from the structure (mismatch 9.1e-10 bohr); optical characters match the table to 1.1e-15; ph.x's C_s
  labels agree for 159 of 162 modes, the 3 that differ are the zero-frequency acoustic triplet.
- **Stability: HANDOVER "no imaginary modes" MET.** Nothing below −10 cm⁻¹. **Lowest optical mode A″ 40.36 cm⁻¹
  (bracket ±0.35)**, IR 0.027, a lattice mode (weight O[S] 0.25, S 0.23, ring C 0.15). Max 3427.03 cm⁻¹.
- **High-frequency modes** (H weight by donor; a mode is assigned when one donor carries > 0.7):

  | Modes | Range (cm⁻¹) | Count | H weight |
  |---|---|---|---|
  | P–O–H stretch (H53, H…O(P) 1.476 Å, O…O 2.492 Å) | 2480.56–2482.08 | 2 | 0.89 |
  | NH3⁺ N–H stretches | 2752.22–2961.89 | 6 | 0.88–0.94 |
  | aromatic C–H stretches | 3123.77–3169.25 | 8 | 0.91–0.92 |
  | mixed P–O–H (H51) / SO2NH2 N–H | 3296.63–3325.72 | 4 | 0.49–0.65 on one donor |
  | SO2NH2 N–H stretches | 3425.87–3427.03 | 2 | 0.90 |

- **IR.** Every optical mode is IR- and Raman-active; A′ polarised in xz, A″ along y. 154 of 159 above 0.01
  (D/Å)²/amu. Strongest: A′ 2482.08 (208.1, P–O–H stretch), A′ 2752.22 (125.0, NH3⁺), A′ 2836.99 (72.1, NH3⁺), A″
  2961.89 (52.2, NH3⁺), A′ 3296.63 (40.0, mixed).
- **Cross-checks.** dynmat.x IR = recomputed (median 23.071; range 22.96–23.25). Simple ASR on the dynG reproduces
  dynmat.x to 1.47 cm⁻¹. Eigenvectors orthonormal to 5.5e-6. Harmonic PBE-D3(BJ).

## 4. Born effective charges (e; rows E, columns displacement; no ASR; frame above)

| Group (role) | xx / yy / zz | Isotropic mean | Note |
|---|---|---|---|
| P (P[O,O,O,O]) | 3.22723 / 3.43389 / 3.18764 | 3.28292 | |
| O phosphate terminal (O[P], 2 orbits) | −1.96721 / −1.43113 / −1.68494 | −1.69443 | orbits −1.751 / −1.638 |
| O phosphate hydroxyl (O[H,P], 2 orbits) | −1.73291 / −1.45898 / −1.24165 | −1.47785 | orbits −1.583 / −1.373 |
| H of P–O–H (2 orbits) | 1.45439 / 0.51114 / 0.50732 | 0.82428 | along O–H 1.72 (1.29 / 2.16); H53 (H…O 1.476 Å) gives 2.16 |
| S | 2.81987 / 2.95219 / 2.94095 | 2.90434 | |
| O sulfonyl (2 orbits) | −1.50606 / −0.95454 / −1.32157 | −1.26072 | |
| N of NH3⁺ | −0.73011 / −0.89731 / −1.06900 | −0.89881 | |
| N of SO2NH2 | −1.00581 / −1.60443 / −0.88072 | −1.16365 | |
| H of NH3⁺ (3 orbits) | 0.67226 / 0.45898 / 0.71875 | 0.61666 | along N–H 1.44 (1.29–1.65) |
| H of SO2NH2 (2 orbits) | 0.55015 / 0.45539 / 0.36904 | 0.45820 | along N–H 0.74 (0.72–0.77) |
| aromatic H (4 orbits) | 0.12767 / 0.13553 / 0.18899 | 0.15073 | along C–H 0.13 (0.06–0.25) |
| ring C (12 atoms) | −0.06866 / −0.00435 / −0.05439 | −0.04246 | C–N +0.456; C–S −0.295; C–H −0.104 |

**Sum rule.** ΣZ\* = diag(0.046874, 0.042113, 0.042302), xz 0.001387, zx 0.001441: 1.37 % of max \|Z\*\|. dynmat.x
‖Z\*(ASR) − Z\*‖ = 1.03e-2.

## 5. ε∞ (no new row; the existing row is confirmed)

The dynG/c01 tensor 2.553792535 / 2.704646797 / 2.628536238, xz 0.185923312 (zx 0.185923329) rounds to the row
`eps_inf_QE_ph_full_xx_yy_zz_xz` 2.55379 / 2.70465 / 2.62854 / 0.18592; c01 prints exactly the s7 eps_full values.
Principal 2.40152 / 2.70465 / 2.78081.

## 6. Lattice term and Δn (PLAN §6.4.2)

- 159 optical modes, Z\* simple ASR, Ω = 3587.56 bohr³ (531.62 Å³); full tensor, xy = yz = 0.

| λ (nm) | xx | yy | zz | xz | f-sum limit xx / yy / zz / xz |
|---|---|---|---|---|---|
| 1064 | **−0.023728** | **−0.010724** | **−0.013846** | **−0.002763** | −0.022133 / −0.010086 / −0.012937 / −0.002426 |
| 532 | −0.005626 | −0.002558 | −0.003287 | −0.000626 | |
| 1550 | −0.055054 | −0.024701 | −0.032103 | −0.006942 | |

- 7.2 / 6.3 / 7.0 % larger in magnitude than the f-sum limit at 1064 nm; the H share of the f-sum is 81 / 64 / 72 %
  (the P–O–H H53 has its largest Z\* along x: xx 2.18).
- **Δn** (principal indices of the full ε_el + ε_ion):

  | Optic JSON | λ (nm) | Δn without → with | Change |
  |---|---|---|---|
  | production (57c55aa9; row 0.14305) | 1064 | 0.143050 → 0.142555 | **−0.000495** (−0.35 %) |
  | production | 532 | 0.156260 → 0.156178 | **−0.000082** |
  | production_ar1083 (0c13fb5e) | 1064 / 532 | 0.143035 → 0.142540 / 0.156240 → 0.156157 | −0.000495 / −0.000082 |
  | nb14_ar1083 nbs1288 (ec3120ca) | 1064 / 532 | 0.142963 → 0.142468 / 0.156167 → 0.156085 | −0.000495 / −0.000082 |

  Principal n shifts −0.0054 / −0.0032 / −0.0058 at 1064 nm; the ε_max axis turns by 0.65° (39.07 → 38.42° from z).
- **Static ε0**: principal 4.098 / 4.504 / 5.132 (ionic diagonal 2.390 / 1.799 / 1.657). Informative, no row.

## 7. Scripts and files

Scripts: as in `SA_NO3_RESULT.md` §7 (the same files and md5s; v3 run with `--optic-json` production,
production_ar1083 and nb14_ar1083/optic_hse_nbs1288, `--degen-tol 0`). Not run for SA_H2PO4: `d3hess_gamma_asym.py`
(no .hess on the Pi).

`results/stage4/SA_H2PO4/b5_gamma/` (md5):

| File | md5 |
|---|---|
| `SA_H2PO4_verify_msi.json` (= msi `verify.json`) / `_verify_msi_epsfull.json` | a6957234 / a6957234 |
| `SA_H2PO4_verify_pi.json` | 4ac60216 |
| `SA_H2PO4_integrity_diag.json` | ce4a5b9a |
| `SA_H2PO4_symblocks.json` | e9b57c3a |
| `SA_H2PO4_rebuild_real_sym.json` | 19be170f |
| `SA_H2PO4_lowest_mode_bracket.json` | f1c605eb |
| `SA_H2PO4_ph_gamma_analysis.json` | 89df86ee |
| `SA_H2PO4_modes.csv` | 75fcee4d |
| `SA_H2PO4_partials_check.json` | dfb99f94 |
| `SA_H2PO4_walls.txt` | f5ace97f |
| `make_rows_b5_salt.py` | da097820 (= SA_NO3 copy) |
| `recheck_pi/` | 15 check_fresh JSONs + `check_eps_parity.pi.json` 92bf38e8 |

Archive inputs: collect `dynmat.out` 83e4e63c, `SA_H2PO4_ph.dynG` 319b0f3c, `SA_H2PO4_ir.out` 172f7726,
`ph_collect.out` 32a9b088, patterns 9e168fa6, tensors.xml ced8713c.

**Candidate rows:** `validation/b5_own_hw_20261124/SA_H2PO4_rows_candidate.csv`, 19 rows, summary.csv header, `\r\n`.
Quantities as for SA_ClO4, with the phosphate names: Zstar_QE_ph_{P, S, N_ammonium, N_sulfonamide,
O_phosphate_terminal, O_phosphate_hydroxyl, O_sulfonyl, H_phosphate, H_ammonium, H_sulfonamide, H_aromatic,
C_ring_mean}_xx_yy_zz, plus the 3 Gamma rows, Zstar_sum_rule, eps_ion_1064nm and the two Delta_n_lattice_term rows.
Every note starts with `[PENDING: …]`.

## 8. Questions

- **Q1 (Anantha: acceptance).** Under ruling 1A, items 1–2 fail by 17× / 22×: the allowed-block Hermiticity is 9.04e-2
  and the row-ASR 4.01e-2 Ry/bohr², all of it imaginary and all in the mirror-allowed blocks, so the block split of 1A
  does not apply. ph.x removes it with its time-reversal operation (dynG real; Re(symmetrised rebuild) = dynG to
  2.9e-9). The real parts are the smallest of the three salts: 2.59e-4 / 1.82e-4, at the KDP_b level. The frequency
  effect is ≤ 0.73 cm⁻¹; the lowest mode is 40.36 ± 0.35. Options: (A) judge items 1–2 on the real part (the part ph.x
  keeps; an extension of 1A, the same one SA_NO3 needs); (B) keep the literal criterion and hold the rows until the
  imaginary part is understood (e.g. a single-irrep x-check on s7 or rit-hpc against an archived partial, which tests
  reproducibility, not the imaginary part's origin); (C) not accepted. Item 3 is passed here on the real part by the
  KDP_a precedent; please confirm that too.
- **Lead.** (i) The D3 Hessian 4bd85abd is on s7's disk only; pulling it (1.75 GB) would allow the D3 share of the
  irrep-0 real asymmetry (3.28e-4) to be checked. That needs an s7 start, so it is not done here. (ii) Independent
  verifier before any append.
