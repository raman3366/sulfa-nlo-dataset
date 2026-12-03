# KDP_c_midH: QE 7.5 Γ-phonon rescue, results (20 Nov 2026)

Rescue of 19 Nov (README §3): chunk `KDP_c_midH-phr_c1` re-solved irreps 37–48 plus the E-field part fresh, then
`-phr_collect` (recover, nothing solved) and `-phr_dynmat` (asr = 'crystal') ran on msi. The good partials 0–36
came from the md5-checked seg1 snapshot.

- **Queue (msi `/data/queue`).** c1 ran one fresh segment per step, with no restart (`restarts` 0).
  ph.x took 19:23:42–21:58:40 UTC on 19 Nov, wall 2:34:48 (estimate 3.3–4.5 h), max RSS 531 MB.
  collect and dynmat ended at 21:59:30 and 21:59:40 UTC. All rc 0.
- **Work folders.** `msi:/data/runs/KDP_c_midH/04_phonons_rescue/{c1,collect}`.
- **Frame.** Tetragonal: x‖a, y‖b, z‖c. The run is nosym (C1). The structure's own 8 operations of D2d were found from
  the geometry (mismatch 8e-9 bohr) and used for the mode labels.

## 1. Checks (README §6.3 and §8.5; run on msi at nice 10, 20 Nov ~06:50 IST)

| Check | Result |
|---|---|
| `check_fresh.py fresh` on c1 (`--irr 37 48 --epsil --patterns-md5 2ab43057…`) | **PASS**. recover F; none listed Done; dvanqq, solve_e and zstar_eu 1 call each; irreps 37–48 solved once each; partials DONE_IRR, own rows only, written after the start; patterns md5 2ab43057. Identical to the job's own `check_c1.json`. |
| `check_fresh.py collect` (`--nirr 48`) | **PASS**. 48 Done, 0 solved, no E-field, no dvanqq/solve_e/zstar_eu; ε and Z* printed; diagonalised; JOB DONE |
| `verify_collect.py check` (README §8.5 command, with `--fresh-tensors` = snapshot tensors.xml and `--fresh-out` = ph_gamma.seg1.out) | see the rows below |
| Hermiticity of the raw rebuild, max \|D − D^H\| | 5.29e-3 Ry/bohr² (bad collections: 18.5 and 3.3e4). The maximum is a diagonal element of the **original fresh seg1 block** (row 19, Im 2.6e-3). By block: seg1×seg1 5.29e-3, rescue×rescue 9.8e-5, seg1×rescue 1.0e-3 (`extra_checks.txt`). So it is at the fresh level; the README quotes 5.0e-3 for KDP_a's seg1 and has no KDP_c figure. **PASS** |
| Row acoustic-sum residual (pattern basis) | max 1.61e-3 (irrep 13, a seg1 row), median 4.2e-4. Rescue rows 37–48 are not among the worst 6 (≤ 8.3e-4). Fresh-row maxima: 1.8e-3 (KDP_a), 1.4e-3 (KDP_b); recovered-row medians 1.05 and 1457. **PASS** |
| Rebuild vs dynG | max 5.1e-3, all of it the imaginary part, which the time-reversal symmetrisation drops (the dynG is real). Re(rebuild) vs dynG: 5.0e-9 (rel 4.0e-9), i.e. print precision. **PASS** |
| ε∞ and Z*: dynG vs tensors.xml / snapshot tensors.xml / seg1 printed | ε 1.6e-13 / **0.0** / 4.2e-10; Z* 1.6e-13 / **0.0** / 5.0e-6 (print precision). c1 reproduces seg1's tensors bit for bit. **PASS** |
| dynmat.x frequencies: 3 acoustic near 0; none < −10 cm⁻¹; max < 3800 cm⁻¹ | 3 acoustic at 0.00 (raw ph.x −5.7, 3.4, 3.4 before the ASR); max 1355.1; but **3 modes below −10 cm⁻¹**: −561.8, −535.6, −535.6. This is not corruption (section 2). It is the physical instability of the midpoint-H geometry. |

**Integrity verdict.** Every integrity check is at the level of fresh data. The rescued block is cleaner than the
original fresh block. So the collected dynamical matrix, ε∞ and Z* are usable. The only failed line, "nothing below
−10 cm⁻¹", is a stability result, not a data fault.

## 2. Γ frequencies and stability

Full table: `KDP_c_midH_modes.csv` (frequency, D2d irrep, IR intensity, H weight, |Z_m|).

- **Optical modes.** The 45 optical modes are 4A1 + 5A2 + 6B1 + 6B2 + 12E, the decomposition expected for I-42d with
  2 formula units. The acoustic modes are B2 + E.
- **Degeneracy and cross-checks.**
  - E pairs are degenerate to ≤ 0.02 cm⁻¹ although the run used no symmetry.
  - The simple ASR applied to the dynG reproduces dynmat.x's frequencies to 0.19 cm⁻¹.
  - The raw ph.x frequencies give the same imaginary modes.
- **Imaginary modes: 3, far beyond acoustic noise.**
  - Mode 1 is **B2 at −561.8 cm⁻¹**, polar along z, IR 58.2 (D/Å)²/amu.
  - Modes 2–3 are an **E pair at −535.6 cm⁻¹**, polar in xy, IR 275.7 each.
- **Character.** All three are O…H…O proton modes: H carries 97 % of the displacement norm and 61 % of the
  mass-weighted eigenvector, with P/O counter-motion. The geometry is the midpoint-H saddle: each H sits 1.2066 Å
  from both O atoms, with O…O 2.4129 Å. The B2 mode is the ferroelectric-type proton-ordering mode, polar along c,
  i.e. the direction towards the ordered-H Fdd2 phase (KDP_a). The size of the instability (≈ 540–560 cm⁻¹) rules out
  numerical noise: the PLAN §6.3 retest applies to *small* imaginary modes.
- **Lowest real optical mode:** 96.8 cm⁻¹ (E). Highest: 1355.1 cm⁻¹ (E, H bend). There is no O–H stretch, because
  H is centred.
- **Stability verdict (HANDOVER "no imaginary modes"): NOT MET.** KDP_c_midH is dynamically unstable at Γ: it is a
  saddle point, as expected for the paraelectric midpoint-H model (PLAN §6.6 model (c), a pipeline check against Jia
  2020). How to report this is the lead's and Anantha's call. It does not affect KDP_a or KDP_b.
- **IR-active modes.** By symmetry these are the 6 B2 + 12 E modes (30 modes); 29 of them have intensity > 0.01.
  Strongest, in (D/Å)²/amu: E −535.6 (275.7), B2 −561.8 (58.2), E 1181.2 (56.5), E 528.2 (20.8), E 1055.5 (11.5),
  B2 1274.3 (10.1), E 388.0 (9.8).

## 3. Born effective charges (e; rows E, columns displacement, as ph.x prints them; without ASR)

| Atom (count) | Cartesian diagonal xx / yy / zz | Off-diagonal | Mean | Principal values (symmetric part) |
|---|---|---|---|---|
| K (2) | 1.15071 / 1.15071 / 1.34144 | xy ±0.01471 (antisymmetric) | 1.21428 | 1.15071, 1.15071, 1.34144 |
| P (2) | 3.11148 / 3.11148 / 3.10528 | xy ±0.58565 (antisymmetric) | 3.10942 | 3.10528, 3.11148, 3.11148 |
| O (8; atom 5) | −1.35870 / −2.22893 / −1.24518 | up to 0.53 | −1.61094 | −2.57153, −1.34665, −0.91463 |
| H (4; atom 13) | 0.26889 / 2.64212 / 0.26583 | yz 0.09163, zy 0.58954 | 1.05895 | 0.21798, 0.26889, 2.68997 |

- **H along its O…O bond:** 2.63182 for all four H. This is the anomalously large proton charge of a centred H-bond.
- **Equivalence.** The mean Z* of symmetry-equivalent atoms agree to ≤ 6e-6.
- **Sum rule.** Σ Z* = diag(−0.00417, −0.00417, −0.00472); off-diagonals ≤ 1.2e-5. That is 0.15 % of max |Z*|.
  dynmat.x reports ‖Z*(ASR) − Z*‖ = 1.89e-3. ph.x's simple ASR raises every diagonal entry by 0.00026–0.00030.

## 4. ε∞ (no new row; the existing row is confirmed)

- **QE value.** The collected ε∞ is xx = yy = 2.422626, zz = 2.251830 (off-diagonal ≤ 1.3e-6). It equals the
  summary.csv row `eps_inf_QE_ph_full_xx_yy_zz` (2.42263/2.42263/2.25183; seg1, commit 4339bcf) **exactly**: c1's
  fresh solve_e reproduces seg1 bit for bit.
- **Against ABINIT DFPT sciss0** (2.40966/2.24342): +0.54 % / +0.37 %.
- **Other QE runs.** lrpa 2.30557/2.13931 and lnoloc 2.62318/2.44547 are unchanged rows.

## 5. Lattice (ionic) contribution at optical frequencies

**Method.** PLAN §6.4.2 asks for "the lattice contribution to n". The research note (`q_beyond_ipa_result.json`)
says: compute Δε_ion(ω) from Z* and the modes, then add it to the electronic n. Formula used, in Hartree atomic units:

  ε_ion,ab(ω) = (4π/Ω) Σ_m Z_m,a Z_m,b / (ω_m² − ω²),  with Z_m,a = Σ_κβ Z*_κ,aβ e_m,κβ / √M_κ

- The sum runs over the 45 optical modes. Z* has the simple ASR; e_m are the dynmat.x modes converted to mass-weighted
  eigenvectors (orthonormal to 3e-6).
- Ω = 1306.79 bohr³ (193.65 Å³).
- IR intensities recomputed this way equal dynmat.x's within a factor of 23.071 = 4.8032² ((D/Å)²/amu).
- The simple-ASR eigenvectors of the dynG give the same ε_ion to 1e-6.

| λ (nm) | ε_ion xx = yy | ε_ion zz | f-sum limit −(4π/Ωω²) Σ Z*Z*ᵀ/M (xx / zz) | Share from the 3 imaginary modes |
|---|---|---|---|---|
| 1064 | **−0.04770** | **−0.00967** | −0.04766 / −0.00967 | 72 % / 75 % |
| 532 | −0.01192 | −0.00242 | −0.01192 / −0.00242 | |
| 1550 | −0.10132 | −0.02052 | −0.10114 / −0.02052 | |

- **Frequency independence.** At these frequencies (ω_m²/ω² ≤ 2.1 % at 1064 nm), the term equals the high-frequency
  f-sum limit to 0.1 %. So it depends on Z*/M and hardly on the mode frequencies, including the sign of ω_m² of the
  3 unstable modes.
- **H share of the f-sum:** 85 % (xx) and 49 % (zz).
- **Static ε0 is not defined here** (unstable modes). The sum over real modes only, 4.31/2.91, is not a physical ε0
  and is not proposed.
- **Effect on n** (n_i → √(n_i² + ε_ion,ii), electronic IPA indices from summary.csv):

| Electronic indices | δn_o | δn_e | δΔn | Δn: electronic → with lattice term |
|---|---|---|---|---|
| 1064 nm production (n_o 1.55833, n_e 1.51029) | −0.01538 | −0.00320 | **−0.01218** | 0.04804 → **0.03586** |
| 1064 nm expedge (1.57345, 1.52389) | −0.01523 | −0.00318 | −0.01206 | 0.04956 → 0.03750 |
| 532 nm production (1.56772, 1.51860) | −0.00381 | −0.00080 | **−0.00301** | 0.04911 → 0.04611 |

- **Against PLAN §6.6.** The 1064-nm Δn with the lattice term (0.0359) is inside the window 0.024–0.044 (target
  0.034). PLAN's estimates were −0.009 (1064 nm, Sellmeier split) and ~0.002 (532 nm); this model gives −0.012 and
  −0.003.
- **Caveat.** The term is dominated by the H charges of the **centred-H** model (Z*_H along the bond 2.63), so it is
  specific to KDP_c. The KDP_a and KDP_b values, from their rescues, are the ones to set against the benchmark.
  The indices are IPA, with no local fields.

## 6. Archive and files

- **Archive.** `/root/sulfa-nlo-archive/msi/runs/KDP_c_midH/04_phonons_rescue_20261120`: 136 files, 7.7 MB. It holds:
  - c1/ and collect/: *.in, *.out, *.time, dynG, dynmat.*, check and verify JSONs, STAGE/ASSEMBLE markers, save md5
    lists, COLLECT_MANIFEST.json;
  - both phsaves' XML (`*/tmp/_ph0/KDP_c_midH_ph.phsave/`, 1.5 + 5.6 MB). These are the raw partials, kept so that
    verify_collect can be rerun from the archive. They are not save/ or wfc files;
  - `_queue/` (job.json, status.json, logs, run scripts of the 3 jobs).
- **MD5 check.** `MD5SUMS` (md5 bcb27c68) is identical to `MD5SUMS.msi`, computed on msi from the source files:
  **MD5 MATCH, 136 files**.
- **Files in this folder.**
  - `ph_gamma_analysis.py` (md5 f02c24e1; run on msi with the py env at nice 10; copy in
    `msi:/data/runs/ph_rescue_20261119/analysis/`) → `KDP_c_midH_ph_gamma_analysis.json`, `KDP_c_midH_modes.csv`.
  - `verify.json` (md5 1216d191), `check_c1.recheck_20261120.json`, `check_collect.recheck_20261120.json`.
  - `herm_blocks.py` and `rebuild_real.py` → `extra_checks.txt`.
- **Key source md5s.**
  - `collect/dynmat.out` 0483344c
  - `collect/ph_collect.out` 4b3b22ac
  - `collect/KDP_c_midH_ph.dynG` e617013b
  - `collect/KDP_c_midH_ir.out` 68529e5a
  - `c1/ph_rescue_c1.out` 7ea45ddb
- **Proposed summary.csv rows:** `proposed_rows.csv`. Not appended; the lead appends them.
