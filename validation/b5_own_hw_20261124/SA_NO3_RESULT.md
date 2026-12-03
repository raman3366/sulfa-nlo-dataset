# SA_NO3: B5 Γ phonons, verification and analysis (29 Nov 2026, Pi + msi)

The record is the archive `/root/sulfa-nlo-archive/rit-hpc/runs/SA_NO3/b5_ownhw_20261124`: 637 files, MD5SUMS
f1a99005, `md5sum -c` OK on the Pi and on the msi copy (29 Nov). Its c01–c03 are the msi chunks imported byte for byte:
the msi archive `/root/sulfa-nlo-archive/msi/runs/SA_NO3/b5_ownhw_20261124` (125 files, MD5SUMS 9e3fff6d, `md5sum -c`
OK) has the same files as the imported c01/c02/c03 (every file compared, IMPORT.md5 d3db8e3c / 55f15a3e / 1651608a).
The ground state and D3 Hessian of all chunks are msi's: `/root/sulfa-nlo-archive/msi/runs/SA_NO3/gs_copy_20261126`
(GS.md5 f7e8830d, `md5sum -c` OK; save md5 list 85c3a5c7; `SA_NO3_ph.hess` 6d5a7c5c, the file c01's dynmat0 read,
check_irr0.json).

- **Machines.** c01–c03 on msi (2 ranks), c04–c07, the x17 cross-check, the collect and dynmat.x on rit-hpc (8 ranks),
  both x86-64 QE 7.5 build h19104ac_2 (the build of record). The merge of the two machines' partials was approved by
  Anantha on 26 Nov (PROGRESS 19:34 IST). Conditions, all met: one ground state copied byte for byte (save md5 list
  85c3a5c7 in every chunk's and the collect's STAGE_OK), one pattern set (800f4e40 in c01–c07, x17, collect, design),
  x17 = irrep 17 recomputed fresh on rit-hpc vs msi c02: 41,472 elements, rel 4.7e-13 (tol 1e-6; check_xcmp.json PASS).
- **Runs.** c01 (irreps 0–16 + E-field) to c07 (124–144), then the collect (144 irreps Done, 0 solved), then dynmat.x
  (asr = 'crystal'). c04 ran twice: seg1 was cut by the 27 Nov rit-hpc outage (requeued at 0.80 h); `retry --from-step 0`
  gave the fresh seg3 used here (PROGRESS 27 Nov 09:20 IST).
- **Frame.** x‖a, y‖b, z = x × y (Cc, point group m; primitive 48-atom cell: a1/a2 = (a/2, ∓b/2, 0), c in the xz plane).
  This is the frame of the optic and DFPT rows. The mirror (glide c) is normal to y.
- **Where it ran.** verify_collect on msi (nice 10) on an md5-checked copy (`msi:/data/runs/b5_ownhw_verify/SA_NO3`);
  everything else on the Pi as light Python at nice 19 on the archive copies. Nothing ran on rit-hpc; no queue action,
  no VM action, no summary.csv append, no commit.

## 1. Acceptance (SUBMIT.md §7 = s7 README §6 = rescue README §3 step 5) with ruling 1A, verdict per item

> **Ruling R1 (Anantha, 29 Nov 2026, `reports/decisions/2026-11-29_DECISIONS.md`; option A of `reports/decisions/2026-11-29_rulings_phonons_pyscf_lf.md`): ACCEPTED.** Items 1–2 are judged on the real part of the symmetry-allowed blocks: Hermiticity 1.26e-3, row-ASR 1.36e-4 Ry/bohr², at or below the largest recorded KDP fresh levels (5.29e-3 / 1.83e-3). The literal values (6.15e-3 / 2.29e-3) and the lowest-mode bracket (31.59 ± 0.65 cm⁻¹) are stated in every row note. Item 3 passes on the real part by the KDP_a precedent of 20 Nov (R1 does not restate it). The verdicts below are the record before R1; the candidate rows now start with `[Accepted, Anantha ruling R1 …]` and carry no `[PENDING` marker (note added by the independent verifier, 29 Nov).

**KDP fresh–fresh reference levels** (recorded rescue `verify.json`, `validation/ph_rescue_20261119/results/KDP_*/`):
Hermiticity KDP_a / KDP_b / KDP_c 4.96e-3 / 3.35e-3 / 5.29e-3, row-ASR 1.83e-3 / 1.77e-3 / 1.61e-3 Ry/bohr² (rescue
README §3.5: 5.0e-3 / 1.8e-3 and 1.8e-3 / 1.4e-3). Ruling 1A (Anantha, 29 Nov; the PROGRESS row of 06:44 IST records that the same
rule applies to SA_NO3 and SA_H2PO4): items 1–2 judged on the symmetry-allowed pattern blocks, the literal values reported
too, and the lowest optical mode carries the frequency bracket of the same test.

| # | Criterion | SA_NO3 | Verdict |
|---|---|---|---|
| 1 | Hermiticity of the raw rebuild at the KDP fresh–fresh level | literal **6.15e-3** (1.16× the largest recorded 5.29e-3); **allowed blocks (1A) 5.72e-3** (1.08×) | **NOT MET under 1A (marginal)** |
| 2 | Every row-ASR residual at the KDP fresh-row level | literal **2.29e-3** (irrep 56; median 3.3e-4); **allowed blocks (1A) 2.29e-3** (same row; 1.25× the largest recorded 1.83e-3) | **NOT MET under 1A (marginal)** |
| 3 | Symmetrised rebuild = dynG; n_symops_used 2 | as verify_collect computes it (complex): 6.17e-3 rel (1.02e-2 abs); n_symops_used 2 (E, mirror ⊥ y; ph.x "3 Sym.Ops. (with q → −q+G)"). **Re(symmetrised rebuild) = dynG to 3.0e-9 rel (5.0e-9 abs, print precision)**; dynG max \|Im\| 0 | FAIL as computed; **PASS on the real part** (KDP_a precedent, 20 Nov) |
| 4a | ε∞ and Z\* in the dynG = c01 tensors.xml | ε 1.49e-13 rel, Z\* 1.54e-13 rel | PASS |
| 4b | = c01 printed values to print precision | ε 1.3e-8, Z\* 5.0e-6 abs | PASS |
| 4c | ≈ s7 eps_full within the epscheck | ε 1.55e-7 (tol 1e-4), Z\* 1.0e-5 e (tol 1e-3), 144 rows (c01 job JSON = Pi recheck) | PASS |
| 5 | 3 acoustic modes near 0; max < 3800 cm⁻¹; nothing < −10 cm⁻¹ | 3 × 0.00 after asr crystal (raw ph.x −4.61 / 2.17 / 4.66); max 3424.36; 0 below −10 | PASS (no PLAN §6.3 retest case) |

- `verify_collect.py` 9f0b757a on msi (`verify.json` 1c12b011) = the Pi run (`SA_NO3_verify_pi.json` abae6d7b): 23 keys,
  floats equal to 3e-15 relative.

**Overall: NOT ACCEPTED under ruling 1A. Items 1–2 fail marginally (1.08× / 1.25× the KDP fresh levels), item 3
fails as verify_collect computes it and passes on the real part; items 4–5 pass.** The candidate rows carry a
`[PENDING: …]` marker. Owner question Q1 below.

**Decomposition** (`integrity_diag.py` e9332385 and the verifier's `verify_symblocks.py` 7f18d8e6, unchanged; Ry/bohr²):

| Quantity | SA_NO3 | SA_ClO4 | KDP_b |
|---|---|---|---|
| Hermiticity, complex (= verify) | 6.15e-3 | 4.07e-2 | 3.35e-3 |
| — imaginary part | 6.11e-3 | 4.07e-2 | 3.35e-3 |
| — real part | 3.39e-3 | 1.60e-3 | 3.71e-4 |
| — real, irrep 0 (dynmat0 + D3) | 1.25e-3 | 1.58e-3 | 2.6e-5 |
| — real, linear response | 3.39e-3 | 2.03e-4 | 3.71e-4 |
| allowed blocks: Hermiticity complex / real | **5.72e-3** / 1.26e-3 | 1.37e-3 / 1.37e-3 | 1.38e-4 / 1.38e-4 |
| allowed blocks: linear response real | 2.48e-4 | 2.03e-4 | 1.38e-4 |
| allowed blocks max \|Im T\| (pattern basis) | **1.14e-2** | 5.1e-8 | 7.2e-5 |
| forbidden blocks max \|Im T\| / \|Re T\| | 4.79e-3 / 7.56e-3 | 9.76e-2 / 4.1e-4 | 5.32e-3 / 3.07e-3 |
| Row-ASR complex (= verify) | 2.29e-3 | 1.95e-2 | 1.77e-3 |
| — real part | 1.60e-3 (irrep 138) | 2.43e-4 | 9.4e-4 |
| allowed blocks: row-ASR complex / real | **2.29e-3** / 1.36e-4 | 2.43e-4 / 2.43e-4 | 8.6e-5 / 8.6e-5 |
| dynG row sums (real, before dynmat.x asr) | 1.13e-3 | 2.28e-3 | 3.32e-4 |

(SA_ClO4 and KDP_b from `results/stage4/SA_ClO4/b5_gamma/`; dynG row sums from `dyng_asr.py` → `dyng_asr_salts_kdp.json`.)

What the decomposition shows:

- **The imaginary part sits mostly in the mirror-allowed blocks.** Max \|Im T\| is 1.14e-2 in the allowed (A′–A′,
  A″–A″) blocks and 4.79e-3 in the forbidden ones. This is unlike SA_ClO4, where all of it was in the C2-forbidden
  blocks (5.1e-8 allowed). The mirror symmetrisation removes the forbidden part only; ph.x removes the rest with its
  time-reversal operation (q → −q+G), which keeps the real part for real patterns. So ruling 1A's block split does not
  remove the excess here, and item 3 fails as verify_collect computes it (it applies the Hermitian average and the
  spatial operations, not the time reversal). The real part of the symmetrised rebuild equals the dynG to 3.0e-9
  relative, the same 5.0e-9 print-precision level as KDP_a, KDP_b, KDP_c and SA_ClO4 (controls in `control/`).
  The KDP_a precedent (20 Nov, `validation/ph_rescue_20261119/results/KDP_a_Fdd2/RESULT.md`: "Rebuild vs dynG … all of
  it is the imaginary part, which the time-reversal symmetrisation drops … Re(rebuild) vs dynG: 5.0e-9") is the basis
  for "PASS on the real part" in item 3. What sets the size and the block location of the imaginary part was not
  identified. (Not tested: an imaginary part odd under k → −k would be even under the mirror and odd under C2 = I·σ,
  which matches both patterns.)
- **Not a merge artefact.** The within-chunk imaginary non-Hermiticity is 1.6e-3–4.8e-3 in every chunk, msi (c01–c03)
  and rit-hpc (c04–c07) alike. The largest cross-chunk value (3.95e-3) is below the largest within-chunk value (4.78e-3,
  c01).
- **Real part.** Irrep 0's real asymmetry 1.25e-3 is the D3 Hessian: `d3hess_gamma_asym.py` 020f9178 on hess 6d5a7c5c
  (4335 blocks) gives a Γ-sum asymmetry of 1.247e-3 (H_ij 1.47e-3 vs H_ji 2.25e-4 at row 53 / column 100); subtracting
  it as stored leaves irrep 0 symmetric to 2.5e-14; its row sums are 1.3e-12. The linear-response real asymmetry is
  3.39e-3 in all blocks but 2.48e-4 in the allowed blocks: the rest is the real part of the mirror-forbidden couplings
  (max 7.56e-3 in the pattern basis), which ph.x zeroes.
- **Real parts against the KDP levels.** Allowed blocks: Hermiticity 1.26e-3, row-ASR 1.36e-4, below the KDP fresh
  levels and at the SA_ClO4 values that ruling 1A accepted (1.37e-3 / 2.43e-4).
- **Effect on frequencies** (same test as ruling 1A; `lowest_mode_bracket.py` reproduces the verifier's SA_ClO4 numbers
  37.59 / 39.30 / 40.65, `control/control_SA_ClO4_lowest_mode_bracket.json`): the whole real asymmetry moves the
  frequencies by at most 1.16 cm⁻¹ (simple ASR, at the lowest optical mode) and 1.08 cm⁻¹ (crystal ASR, at 67.34 cm⁻¹).
  **Lowest optical mode: 30.95 / 31.59 / 32.15 cm⁻¹ (upper / average / lower triangle, crystal ASR), bracket ±0.65 cm⁻¹.**
  The imaginary part does not enter the frequencies (the dynG is real).

## 2. Process checks (Pi, archive copies)

- **check_fresh.py (a3b6df5d), run again with TZ=Asia/Kolkata** (msi and rit-hpc are both IST): c01–c07 `fresh` (c01
  with `--epsil`, all with `--patterns-md5 800f4e40`), x17 (`--irr 17 17`) and the collect (`--nirr 144`) give **PASS
  ×9**. Every JSON equals the job's own check JSON apart from the `out` path (`results/stage4/SA_NO3/b5_gamma/recheck_pi/`).
  Solved irreps: 1–16, 17–37, 38–59, 60–80, 81–101, 102–123, 124–144; no_convergence [] everywhere; recover false.
- **check_irr0.json PASS** (c01, msi): Hessian read from file (md5 6d5a7c5c), dynmat0 once, 41,472 finite values,
  written after the start.
- **Head parity (msi vs s7, 24 Nov):** scf ΔE_tot 0, ΔE_D3 0, max ΔF 4.8e-7 Ry/bohr (check_scf_parity.json 83125daa);
  d3hess |G| max rel diff 0.0 (check_d3hess_parity.json ad53a1aa).
- **Collected partials** (`partials_check.py` → `SA_NO3_partials_check.json` e69b682e): all 145 partials (0–144) equal
  their chunk's `PARTIALS.md5`, each irrep listed exactly once; every chunk's phsave equals its own list; control_ph.xml
  and tensors.xml (d42681ce) are c01's; patterns.1.xml 800f4e40 in the collect, c01–c07, x17 and design. **One pw.x
  save** for all 9 folders (save_copy.md5 85c3a5c7 everywhere = save md5 list 85c3a5c7).
- **Queue.** All 12 rit-hpc jobs `done` (c04–c07, collect, dynmat, 3 heads, import, x17, xcmp), restarts 0; msi c01–c03
  done 4/4 (PROGRESS 25 Nov 10:19, 26 Nov 06:50 and 20:11 IST).
- **Wall and peak RSS** (GNU time of the segment used; `SA_NO3_walls.txt`): msi c01 18:10:42 (1.84 GB, 2 ranks), c02
  16:30:07, c03 17:12:52; rit-hpc c04 4:52:24 (seg3), c05–c07 6:23:34–6:26:53 (0.68 GB, 8 ranks); x17 31:49; collect 12 s.

## 3. Γ frequencies and stability (`SA_NO3_modes.csv`)

- **Irreps.** Γ = 72 A′ + 72 A″ (Cs, 48 atoms in general positions). Acoustic A′ (x, z) + A″ (y). Optical **70 A′ +
  71 A″**. The mirror normal to y = b is found from the structure itself (mismatch 9.8e-9 bohr); the optical characters
  match the table to 1.2e-15; ph.x's C_s labels agree for 141 of 144 modes, the 3 that differ are the zero-frequency
  acoustic triplet.
- **Stability: HANDOVER "no imaginary modes" MET.** Nothing below −10 cm⁻¹. **Lowest optical mode A″ 31.59 cm⁻¹
  (bracket ±0.65)**, IR 0.0059, a lattice mode (eigenvector weight O[S] 0.37, O[N] 0.18, ring C 0.15). Max 3424.36 cm⁻¹.
- **High-frequency modes** (eigenvector weight on the H atoms of each donor):

  | Modes | Range (cm⁻¹) | Count | H weight |
  |---|---|---|---|
  | NH3⁺ N–H stretches | 2699.23–3220.85 | 6 | 0.88–0.92 |
  | aromatic C–H stretches | 3130.97–3145.49 | 8 | 0.91–0.92 |
  | SO2NH2 N–H stretches | 3188.11–3424.36 | 4 | 0.87–0.92 |

  The A′ 2699.23 / A″ 2730.18 pair is the N–H stretch of H25/26, the shortest H-bond (H…O(nitrate) 1.672 Å, 175°).
- **IR.** Point group m: every optical mode is IR- and Raman-active. A′ is polarised in the xz plane, A″ along y.
  133 of 141 modes are above 0.01 (D/Å)²/amu. Strongest, (D/Å)²/amu: A′ 2699.23 (109.6, NH3⁺ stretch), A′ 3220.85
  (51.7, NH3⁺), A′ 3188.11 (47.4, SO2NH2), A′ 1271.41 (43.6; O[S] 0.34, S 0.30), A″ 3173.38 (37.9, NH3⁺).
- **Cross-checks.** dynmat.x IR = recomputed Z\*·e × 4.8032² (median 23.071; range 22.77–23.54). The simple ASR on the
  dynG reproduces the dynmat.x frequencies to 1.17 cm⁻¹ (SA_ClO4 0.81, KDP_b 0.58). Mass-weighted eigenvectors
  orthonormal to 7.6e-6. Harmonic PBE-D3(BJ).

## 4. Born effective charges (e; rows E, columns displacement; no ASR; frame above)

Mirror partners: the diagonal and xz/zx are equal, xy/yx/yz/zy change sign (equivariance 0.0).

| Group (role) | xx / yy / zz | Isotropic mean | Note |
|---|---|---|---|
| N nitrate (N[O,O,O]) | 1.31809 / 1.25818 / 2.72718 | 1.76781 | xz 0.55907, zx 0.48204 |
| O nitrate (O[N], 3 orbits) | −0.81081 / −0.89704 / −1.50129 | −1.06971 | orbits −1.220 to −0.899 |
| S (S[C,N,O,O]) | 2.84043 / 3.24420 / 2.97055 | 3.01840 | |
| O sulfonyl (O[S], 2 orbits) | −1.55697 / −1.34422 / −0.98644 | −1.29588 | |
| N of NH3⁺ | −0.58633 / −0.97879 / −0.84926 | −0.80479 | |
| N of SO2NH2 | −0.89274 / −1.17010 / −1.72315 | −1.26200 | |
| H of NH3⁺ (3 orbits) | 0.52992 / 0.52550 / 0.73267 | 0.59603 | along N–H 1.20 (0.90–1.66); H25…O(N) 1.672 Å gives 1.66 |
| H of SO2NH2 (2 orbits) | 0.41740 / 0.53019 / 0.50964 | 0.48575 | along N–H 0.82 (0.60–1.05) |
| aromatic H (4 orbits) | 0.16848 / 0.12754 / 0.17148 | 0.15583 | along C–H 0.12 (0.04–0.19) |
| ring C (12 atoms) | −0.03402 / −0.01560 / −0.08748 | −0.04570 | C–N +0.463; C–S −0.305; C–H −0.108 |

**Sum rule.** ΣZ\* = diag(0.054843, 0.054733, 0.053830), xz 0.002379, zx 0.002545: 1.69 % of max \|Z\*\| (SA_ClO4
1.11 %, KDP_b 0.29 %). dynmat.x ‖Z\*(ASR) − Z\*‖ = 1.36e-2.

## 5. ε∞ (no new row; the existing row is confirmed)

The dynG/c01 tensor xx 2.543400337, yy 2.810140153, zz 2.552097328, xz 0.269702591 / zx 0.269702604 rounds to the row
`eps_inf_QE_ph_full_xx_yy_zz_xz` 2.54340 / 2.81014 / 2.55210 / 0.26970 (s7 eps_full; c01 vs s7 max \|Δε\| 1.55e-7).
Principal values 2.27801 / 2.81014 / 2.81749.

## 6. Lattice term and Δn (PLAN §6.4.2)

- ε_ion(ω) = (4π/Ω) Σ_m Z_m Z_mᵀ/(ω_m² − ω²) over the 141 optical modes, Z\* simple ASR, Ω = 3253.59 bohr³
  (482.13 Å³); full tensor, xy = yz = 0. The simple-ASR dynG eigenvectors give the same diagonal to 6 decimals.

| λ (nm) | xx | yy | zz | xz | f-sum limit xx / yy / zz / xz |
|---|---|---|---|---|---|
| 1064 | **−0.007926** | **−0.009007** | **−0.014535** | **−0.001012** | −0.007385 / −0.008467 / −0.013619 / −0.000962 |
| 532 | −0.001877 | −0.002148 | −0.003458 | −0.000244 | |
| 1550 | −0.018504 | −0.020758 | −0.033550 | −0.002296 | |

- 7.3 / 6.4 / 6.7 % larger in magnitude than the f-sum limit at 1064 nm; the H share of the f-sum is 63 / 65 / 70 %.
- **Δn** (principal indices of the full ε_el + ε_ion, as in the SA_NO3 Δn rows):

  | Optic JSON | λ (nm) | Δn without → with | Change |
  |---|---|---|---|
  | production_ar1083 (81730d4e; row 0.18783) | 1064 | 0.187831 → 0.187630 | **−0.000201** (−0.11 %) |
  | production_ar1083 | 532 | 0.204989 → 0.204947 | **−0.000043** |
  | expedge_ar1083 RAR2 (2b694b84) | 1064 | 0.207767 → 0.207603 | −0.000164 |
  | expedge_ar1083 RAR2 | 532 | 0.232961 → 0.232931 | −0.000031 |

  Principal n shifts −0.0033 / −0.0026 / −0.0035 at 1064 nm, nearly isotropic, so Δn barely moves (KDP_b −0.0090).
  The ε_max axis turns by 0.30° (45.23 → 45.54° from z).
- **Static ε0** = ε∞ + ε_ion(0): principal 3.756 / 4.309 / 4.511 (ionic diagonal 1.389 / 1.499 / 1.783). Informative, no row.

## 7. Scripts

Unchanged scripts of record (md5): `ph_gamma_analysis_v3.py` 66c8f42b, `integrity_diag.py` e9332385,
`d3hess_gamma_asym.py` 020f9178 (all `results/stage4/SA_ClO4/b5_gamma/`), `verify_symblocks.py` 7f18d8e6 (its
`verifier_20261127/`), `verify_collect.py` 9f0b757a, `check_fresh.py` a3b6df5d, `check_head_parity.py` 44e29e8d.
v3 run command (as for SA_ClO4, `--degen-tol 0`): `ph_gamma_analysis_v3.py <collect> SA_NO3_ph --optic-json
results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json --optic-json
results/stage3/SA_NO3/expedge_ar1083/optic_expedge_analysis.json --degen-tol 0`.

New here (`results/stage4/SA_NO3/b5_gamma/`, also used for SA_H2PO4):
- `rebuild_real_sym.py` 0ddde9a4: verify_collect's own rebuild + symmetrisation, and Re(…) vs dynG (KDP_a precedent);
  controls KDP_a/b/c and SA_ClO4 in `control/` all give 5.0e-9 abs.
- `lowest_mode_bracket.py` f46880a5: imports verify_symblocks.py unchanged and reports the bracket per low mode;
  reproduces the SA_ClO4 1A bracket.
- `dyng_asr.py` 0f0198bb: row sums of the dynG (`dyng_asr_salts_kdp.json` 75bda788).
- `recheck_pi.py` dafea444, `partials_check.py` 91c83135, `walls.py` a5a8c6f7: the process checks of §2.
- `make_rows_b5_salt.py` da097820: candidate rows (the same file in the SA_H2PO4 folder).

## 8. Files (md5, `results/stage4/SA_NO3/b5_gamma/`)

| File | md5 |
|---|---|
| `SA_NO3_verify_msi.json` (= msi `/data/runs/b5_ownhw_verify/SA_NO3/verify.json`) | 1c12b011 |
| `SA_NO3_verify_pi.json` | abae6d7b |
| `SA_NO3_integrity_diag.json` | 78642934 |
| `SA_NO3_symblocks.json` | ab2b989c |
| `SA_NO3_rebuild_real_sym.json` | 201a5dec |
| `SA_NO3_lowest_mode_bracket.json` | eefec32b |
| `SA_NO3_d3hess_gamma_asym.json` | 645cdd4a |
| `SA_NO3_ph_gamma_analysis.json` | 2bd41199 |
| `SA_NO3_modes.csv` | f7e813f0 |
| `SA_NO3_partials_check.json` | e69b682e |
| `SA_NO3_walls.txt` | a11a74c0 |
| `dyng_asr_salts_kdp.json` | 75bda788 |
| `recheck_pi/` | 9 check_fresh JSONs + `check_eps_parity.recheck_pi.json` 75c339e3 |
| `control/` | `control_{KDP_a_Fdd2,KDP_b_ice,KDP_c_midH,SA_ClO4}_rebuild_real_sym.json`, `control_SA_ClO4_lowest_mode_bracket.json` c2510b17 |

Archive inputs: collect `dynmat.out` 355ccd2e, `SA_NO3_ph.dynG` 3ee2babf, `SA_NO3_ir.out` 4d08196f, `ph_collect.out`
fb2977a9, patterns 800f4e40, tensors.xml d42681ce.

**Candidate rows:** `validation/b5_own_hw_20261124/SA_NO3_rows_candidate.csv`, 17 rows, summary.csv header, `\r\n`,
git_commit = HEAD at generation. Quantities as for SA_ClO4: Gamma_imaginary_modes / freq_lowest_real_optical_max /
IR_active_modes; Zstar_QE_ph_{N_nitrate, S, N_ammonium, N_sulfonamide, O_nitrate, O_sulfonyl, H_ammonium,
H_sulfonamide, H_aromatic, C_ring_mean}_xx_yy_zz (N_nitrate / O_nitrate in place of Cl / O_perchlorate);
Zstar_sum_rule; eps_ion_1064nm_QE_ph_xx_yy_zz_xz; Delta_n_lattice_term_1064nm / 532nm. Every note starts with
`[PENDING: …]`; strip it only after a ruling on Q1.

## 9. Questions

- **Q1 (Anantha: acceptance).** Under ruling 1A, items 1–2 fail marginally: allowed-block Hermiticity 5.72e-3 and
  row-ASR 2.29e-3, 1.08× and 1.25× the largest recorded KDP fresh levels (5.29e-3 / 1.83e-3). The excess is imaginary
  and sits in the mirror-allowed blocks, which ph.x clears with its time-reversal operation. The real parts are 1.26e-3
  / 1.36e-4, at the SA_ClO4 values 1A accepted. The frequency effect is ≤ 1.16 cm⁻¹; the lowest mode is 31.59 ± 0.65.
  Options: (A) judge items 1–2 on the real part of the allowed blocks (an extension of 1A); (B) read "at the KDP
  level" as including 1.1–1.25× (no new measure); (C) keep 1A literal: SA_NO3 is not accepted, and the phonon rows stay
  out. Item 3 is passed here on the real part by the KDP_a precedent; please confirm that too.
- **Lead.** Independent verifier before any append (SUBMIT §7).
