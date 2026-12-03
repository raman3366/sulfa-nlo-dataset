# KDP_a_Fdd2: QE 7.5 Γ-phonon rescue, results (20 Nov 2026)

Rescue of 19 Nov (README §3). Two chunks re-solved irreps 31–48 fresh on msi:
- `KDP_a_Fdd2-phr_a1`: irreps 31–39 plus the E-field part;
- `KDP_a_Fdd2-phr_a2`: irreps 40–48.

Then `-phr_collect` (recover, nothing solved) and `-phr_dynmat` (asr = 'crystal') ran. The good partials 0–30 came
from the md5-checked production phsave (seg1, fresh).

- **Queue (msi `/data/queue`).** Every step ran one fresh segment, with no restart (`restarts` 0 for all 4 jobs). All
  rc 0.
  - a1: ph.x ran 21:59:50 UTC (19 Nov) to 00:46:20 UTC, wall 2:46:22 (estimate 3.2–3.4 h), max RSS 531,012 kB (GNU time kbytes).
  - a2: ph.x ran 00:46:41–02:40:41 UTC, wall 1:53:59 (estimate 2.1–2.3 h), max RSS 531,308 kB.
  - collect ended at 02:41:32 UTC (ph.x 4.8 s) and dynmat at 02:41:42 UTC.
  - msi has been idle since then.
- **Work folders.** `msi:/data/runs/KDP_a_Fdd2/04_phonons_rescue/{a1,a2,collect}`.
- **Frame.** The Fdd2 calculation frame: x‖a, y‖b, z‖c of the orthorhombic cell (a_o, b_o lie along the tetragonal
  [110] and [−110]). This is the same frame as the existing KDP_a ε∞ rows.
  - The dynG cell is the F-centred primitive cell of a = 10.530, b = 10.440, c = 6.900 Å.
  - The run is nosym (C1). The structure's own 4 operations of mm2 (E, C2z, m_x, m_y) were found from the geometry
    (mismatch 4e-9 bohr) and used for the mode labels.

## 1. Checks (README §6.3 and §8.5; run on msi at nice 10, 20 Nov ~10:40 IST)

| Check | Result |
|---|---|
| `check_fresh.py fresh` on a1 (`--irr 31 39 --epsil --patterns-md5 2ab43057…`) | **PASS**. recover F; none listed Done; dvanqq, solve_e and zstar_eu 1 call each; irreps 31–39 solved once each; partials DONE_IRR, own rows only, written after the start; patterns md5 2ab43057. Identical to the job's own `check_a1.json`. |
| `check_fresh.py fresh` on a2 (`--irr 40 48 --patterns-md5 2ab43057…`) | **PASS**. recover F; none listed Done; dvanqq 1 call; no E-field; irreps 40–48 solved once each; partials OK; patterns md5 2ab43057. Identical to `check_a2.json`. |
| `check_fresh.py collect` (`--nirr 48`) | **PASS**. 48 listed Done, 0 solved; no E-field and no dvanqq/solve_e/zstar_eu; ε and Z* printed; diagonalised; JOB DONE. Identical to `check_collect.json`. |
| `verify_collect.py check` (README §8.5 KDP_a command: `--fresh-out` = production `ph_gamma.seg1.out`, md5 4ac53b26; there is no preserved fresh tensors.xml for KDP_a) | see the rows below |
| Hermiticity of the raw rebuild, max \|D − D^H\| | **PASS**. 4.96e-3 Ry/bohr² (the bad collections gave 18.5 and 3.3e4). The maximum is in the **original fresh seg1 block** (rows 23/24). By block (`extra_checks.txt`): seg1×seg1 4.96e-3, rescue×rescue 1.18e-3 (a1×a1 1.3e-4, a2×a2 1.2e-3, a1×a2 4.6e-4), seg1×rescue 1.39e-3. The README's fresh level for KDP_a seg1 is 5.0e-3. |
| Row acoustic-sum residual (pattern basis) | **PASS**. Max 1.834e-3 at irrep 16, a seg1 row; median 3.6e-4. This is exactly the 19 Nov forensic fresh-row maximum: `KDP_a_analysis2.json` gives 0.0018341, and every seg1 row equals the forensic `rowasr_tot` with a difference of 0.0. The README rounds this to 1.8e-3. Rescue rows 31–48 reach at most 4.5e-4 (irrep 45, median 1.7e-4); in the bad collection these rows had max 5.67 and median 1.05. |
| Rebuild vs dynG | **PASS**. Max 5.1e-3 (rel 3.5e-3). All of it is the imaginary part, which the time-reversal symmetrisation drops (the dynG is real). Re(rebuild) vs dynG: 5.0e-9 (rel 3.5e-9), i.e. print precision. |
| ε∞ and Z*: dynG vs tensors.xml / seg1 printed | **PASS**. ε 4.2e-13 / 3.9e-9; Z* 5.0e-13 / 5.0e-6 (print precision). a1's fresh solve_e and zstar_eu reproduce the original fresh seg1 values. |
| dynmat.x frequencies: 3 acoustic near 0; none < −10 cm⁻¹; max < 3800 cm⁻¹ | **PASS**. 3 acoustic at 0.00 (raw ph.x −3.70, −2.62, +3.39 before the ASR); **0 below −10 cm⁻¹**; max 2281.55. |

**Integrity verdict.** Every acceptance line of README §3 step 5 holds. The rescued block is cleaner than the original
fresh block. So the collected dynamical matrix, ε∞ and Z* are usable.

## 2. Γ frequencies and stability

Full table: `KDP_a_Fdd2_modes.csv` (frequency, C2v irrep, IR intensity, H weight, |Z_m|).

- **Optical modes.** The 45 optical modes are 10A1 + 11A2 + 12B1 + 12B2. This is exactly the decomposition of the 3N
  displacement representation under the structure's operations (11A1 + 11A2 + 13B1 + 13B2) minus the acoustic
  A1 + B1 + B2.
  - The labels use the Mulliken convention: C2 ‖ z; B1 is even under σ(xz) and polar along x; B2 is polar along y.
  - The mode characters match the C2v table to 1e-4.
- **Cross-checks.**
  - The simple ASR applied to the dynG reproduces dynmat.x's frequencies to 0.41 cm⁻¹ (KDP_c: 0.19).
  - The raw ph.x frequencies (before the ASR) agree with dynmat.x to ≤ 0.18 cm⁻¹ for every optical mode.
- **Imaginary modes: none.**
  - The three acoustic modes are 0.00 after asr = 'crystal'. Raw they are −3.70, −2.62 and +3.39 cm⁻¹, all |ω| < 10 cm⁻¹, the acoustic tolerance used for KDP_c.
  - The lowest optical mode is **B2 at 96.46 cm⁻¹**, so there is no small imaginary mode and no PLAN §6.3 retest case.
- **Stability verdict (HANDOVER "no imaginary modes", D7 for the ordered models): MET.** KDP_a_Fdd2 is dynamically
  stable at Γ, unlike the midpoint-H saddle KDP_c (3 imaginary proton modes).
- **H-bond geometry.** All 4 H are equivalent: O–H 1.0625 Å, H···O 1.4231 Å, O···O 2.4855 Å.
- **Frequency range.**
  - Highest: **A2 at 2281.55 cm⁻¹**, an O–H stretch that is IR-inactive.
  - The other O–H stretches are B2 2085.19, B1 2087.82 and A1 2090.48 cm⁻¹. H carries 0.88–0.93 of the mass-weighted
    eigenvector in these modes.
  - H bends lie at 1083.9–1114.7 and 1302.4–1323.4 cm⁻¹ (H weight 0.78–0.96).
  - Max 2281.55 < 3800 cm⁻¹.
  - The stretch is low for an O–H. That is expected for the short PBE-D3 O···O of 2.486 Å. It is reported as
    computed (harmonic, PBE).
- **IR-active modes.** By symmetry these are the A1 + B1 + B2 modes (34 modes); 33 of them have intensity > 0.01.
  - A1 377.15 has 0.0006. A2 is inactive (0.0000).
  - Polarisation: A1 along z, B1 along x, B2 along y (off-axis |Z_m| ≤ 0.0021).
  - Strongest, in (D/Å)²/amu: B1 2087.8 (208.5), B2 2085.2 (187.2), B2 1062.4 (58.6), A1 936.8 (24.5), B1 918.9
    (20.9), B1 440.0 (19.0), B2 1315.5 (12.4).
  - IR intensities recomputed from Z* and the modes equal dynmat.x's × 23.071 = 4.8032² (median; range 23.06–23.07).

## 3. Born effective charges (e; rows E, columns displacement, as ph.x prints them; without ASR)

| Atom (orbit) | Cartesian diagonal xx / yy / zz | Off-diagonal | Mean | Principal values (symmetric part) |
|---|---|---|---|---|
| K (2; atom 15) | 1.15908 / 1.15214 / 1.33875 | xy 0.00224, yx 0.04452 | 1.21666 | 1.13197, 1.17924, 1.33875 |
| P (2; atom 1) | 3.04320 / 3.10248 / 3.03565 | xy 0.40547, yx −0.57093 | 3.06044 | 2.98496, 3.03565, 3.16072 |
| O donor (4; atom 3; O–H 1.0625 Å) | −1.97157 / −1.35423 / −1.21566 | up to 0.63 (zx −0.62555) | −1.51382 | −2.39918, −1.29745, −0.84483 |
| O acceptor (4; atom 7; H···O 1.4231 Å) | −1.39066 / −2.00394 / −1.24666 | up to 0.55 (zy 0.54509) | −1.54709 | −2.29368, −1.35397, −0.99360 |
| H (4; atom 11) | 1.25995 / 1.22982 / 0.27389 | xy −0.96254, yx −0.96009, zx 0.33667, zy −0.33407 | 0.92122 | 0.23590, 0.28363, 2.24413 |

- **The orbits come from the structure's operations.** KDP_a has two O orbits, the donor and acceptor O of the
  ordered H-bond. Within each orbit the diagonals agree to ≤ 1.2e-5.
- **H along its O···O bond:** 2.19512 for all four H. The centred H of KDP_c gives 2.63182, so ordering the proton
  lowers its dynamical charge along the bond by 17 %.
- **Sum rule.** Σ Z* = diag(−0.00455, −0.00418, −0.00496); off-diagonals ≤ 2.3e-5. That is 0.16 % of max |Z*|.
  dynmat.x reports ‖Z*(ASR) − Z*‖ = 1.98e-3.
- **Source.** The values come from a1's fresh zstar_eu and equal what the original fresh seg1 printed to print
  precision (max |Δ| 5.0e-6).

## 4. ε∞ (no new row; the existing row is confirmed)

- **QE value.** The collected ε∞ is xx 2.399532, yy 2.430472, zz 2.270422 (off-diagonal ≤ 2.5e-6). It equals the
  summary.csv row `eps_inf_QE_ph_full_xx_yy_zz` (2.39953/2.43047/2.27042; commit 7f26e32) to every printed digit.
  - That row cites `ph_gamma.out` (md5 1f9ea97e). That file is the copy of the recovered seg2, which reprinted seg1's
    fresh tensors.
  - a1's fresh solve_e reproduces seg1's printed tensor to 3.9e-9.
- **Against ABINIT DFPT sciss0** (2.38818/2.41829/2.26223): +0.48 / +0.50 / +0.36 %. The existing note is unchanged.

## 5. Lattice (ionic) contribution at optical frequencies

**Method.** Same as KDP_c (PLAN §6.4.2; formula in Hartree atomic units):

  ε_ion,ab(ω) = (4π/Ω) Σ_m Z_m,a Z_m,b / (ω_m² − ω²),  with Z_m,a = Σ_κβ Z*_κ,aβ e_m,κβ / √M_κ

- The sum runs over the 45 optical modes, all real. Z* has the simple ASR. e_m are the dynmat.x modes converted to
  mass-weighted eigenvectors (orthonormal to 3.9e-6).
- Ω = 1279.72 bohr³ (189.63 Å³).
- The simple-ASR eigenvectors of the dynG give the same ε_ion to 1e-6.
- Off-diagonal elements are ≤ 1.7e-7 at all three wavelengths, as mm2 requires in this frame.

| λ (nm) | ε_ion xx | ε_ion yy | ε_ion zz | f-sum limit −(4π/Ωω²) Σ Z*Z*ᵀ/M (xx / yy / zz) |
|---|---|---|---|---|
| 1064 | **−0.03740** | **−0.03649** | **−0.00839** | −0.03596 / −0.03512 / −0.00825 |
| 532 | −0.00908 | −0.00886 | −0.00207 | −0.00899 / −0.00878 / −0.00206 |
| 1550 | −0.08319 | −0.08105 | −0.01818 | −0.07632 / −0.07453 / −0.01751 |

- **Frequency dependence.** At 1064 nm the mode sum is 4.0 / 3.9 / 1.7 % larger than the f-sum limit.
  - The O–H stretches (2085–2282 cm⁻¹) reach ω_m²/ω² = 5.9 % there.
  - At 532 nm the difference is ≤ 1.0 %.
  - So, unlike KDP_c (0.1 %, no stretch), the stretch frequencies enter slightly.
- **H share of the f-sum:** 82 % (xx), 81 % (yy), 42 % (zz).
- **Static ε0 (informative, not proposed).** All modes are real, so the static ionic term is defined: 5.895 / 5.138 /
  2.719 (JSON `eps0_ion_real_modes_only_diag_INFORMATIVE`). Then ε0 = ε∞ + ε_ion(0) = 8.29 / 7.57 / 4.99. It is
  outside PLAN §6.4.2's optical scope.
- **Effect on n.** Each axis of the Fdd2 frame changes as n_i → √(n_i² + ε_ion,ii).
  - The electronic IPA indices are n_i = √(Re ε_ii) from the analysis JSONs of the summary rows:
    `results/stage3/KDP_a_Fdd2/production/optic_hse_analysis.json` (md5 f24f9b36) and
    `results/stage3/KDP_a_Fdd2/expedge/optic_expedge_analysis.json` (md5 771b7bcf).
  - Δn = n_max − n_min = n_y − n_z, the definition of the existing KDP_a rows (HANDOVER: principal n and Δn).

| Electronic indices n_x / n_y / n_z | δn_x / δn_y / δn_z | δΔn | Δn: electronic → with lattice term |
|---|---|---|---|
| 1064 nm production (1.54937 / 1.56716 / 1.51605) | −0.012118 / −0.011685 / −0.002771 | **−0.00891** | 0.05111 → **0.04220** |
| 1064 nm expedge (1.53820 / 1.55534 / 1.50556) | −0.012206 / −0.011775 / −0.002790 | −0.00898 | 0.04979 → 0.04080 |
| 532 nm production (1.55815 / 1.57671 / 1.52430) | −0.002916 / −0.002813 / −0.000680 | **−0.00213** | 0.05241 → **0.05028** |
| 532 nm expedge (1.54627 / 1.56411 / 1.51314) | −0.002938 / −0.002836 / −0.000685 | −0.00215 | 0.05097 → 0.04882 |

- **Against PLAN §6.6.**
  - At 1064 nm, Δn with the lattice term (production 0.0422, expedge 0.0408) is inside the window 0.024–0.044
    (target 0.034), in its upper part.
  - At 532 nm, the primary test is 0.042 ± 30 %, i.e. 0.0294–0.0546. The electronic 0.05241 (the go/no-go value)
    and the lattice-corrected 0.05028 are both inside.
  - PLAN's IR-term estimates were −0.009 (1064 nm, Sellmeier split) and ~0.002 (532 nm). The ordered KDP_a model
    gives −0.0089 and −0.0021, close to both. The midpoint-H KDP_c gave −0.0122 and −0.0030, inflated by its
    centred-H charges and unstable modes.
- **Caveats.**
  - The indices are IPA, with no local fields.
  - KDP_a's Δn includes the orthorhombic in-plane split n_y − n_x: 0.0178 electronic and 0.0182 with the lattice
    term (1064 nm production, from the same JSON fields).
  - How to set the orthorhombic Δn against the uniaxial benchmark is the lead's and Anantha's call. The existing
    rows use n_max − n_min.

## 6. Archive and files

- **Archive.** `/root/sulfa-nlo-archive/msi/runs/KDP_a_Fdd2/04_phonons_rescue_20261120`: 170 files, 8.6 MB. It holds:
  - a1/, a2/ and collect/: *.in, *.out, *.time, dynG, dynmat.*, check, recheck and verify JSONs (plus
    `verify.stdout`), STAGE/ASSEMBLE markers, save md5 lists and COLLECT_MANIFEST.json;
  - the three phsaves' XML (`*/tmp/_ph0/KDP_a_Fdd2_ph.phsave/`; 1.2 + 1.2 + 5.7 MB, 78 files). These are the raw
    partials, kept so that verify_collect can be rerun from the archive. a2 has no tensors.xml (epsil = F). They are
    not save/ or wfc files;
  - `_queue/` (job.json, status.json, logs and run scripts of the 4 jobs).
- **Pull and MD5 check.** The archive was pulled by `pull_kdpa.sh`; its list is `pull_list.txt`. `MD5SUMS` (md5
  86898c7f) is identical to `MD5SUMS.msi`, which was computed on msi from the source files: **MD5 MATCH, 170 files**.
- **Files in this folder.**
  - `ph_gamma_analysis.py` (md5 07d5f3a5): the KDP_c script f02c24e1 plus C2v labels, the 3N decomposition, Z* per
    orbit and per-axis n shifts. Every formula and threshold is unchanged; the differences are listed in its
    docstring. It ran on msi with the py env at nice 10 (copy in `msi:/data/runs/ph_rescue_20261119/analysis/KDP_a_Fdd2/`,
    log `run.log`). Outputs: `KDP_a_Fdd2_ph_gamma_analysis.json` (d6f4706a) and `KDP_a_Fdd2_modes.csv` (b0ef3abc).
    Arguments: `--n-el-xyz` 1064 production / expedge and 532 production / expedge, with the indices in the table above
    at 7 decimals.
  - `verify.json` (md5 0736e5ff), `check_a1.recheck_20261120.json` (ebcc9ce3), `check_a2.recheck_20261120.json`
    (92208bac) and `check_collect.recheck_20261120.json` (7e56797a). Each is identical to the job's own check JSON.
  - `herm_blocks.py` (a62d8a0c) and `rebuild_real.py` (e515a009) → `extra_checks.txt` (22bb74d2). herm_blocks reads the
    forensic `msi:/data/runs/phdiag_20261119/forensics/results/KDP_a_per_irrep.csv`, md5 f108e209.
  - `make_rows.py` → `proposed_rows.csv` and `KDP_a_Fdd2_verify_ready.json`. It reads every number from the files
    above and computes the source md5s from the archive.
- **Key source md5s.**
  - `collect/dynmat.out` 39f7f297
  - `collect/ph_collect.out` 10a595c4
  - `collect/KDP_a_Fdd2_ph.dynG` 529b91f2
  - `collect/KDP_a_Fdd2_ir.out` e6abbab7
  - `a1/ph_rescue_a1.out` 12c3b58b
  - `a2/ph_rescue_a2.out` 196abc91
  - `a1/…/tensors.xml` = `collect/…/tensors.xml` f6c46548
- **New files on msi** (nothing was deleted or overwritten):
  - `a1/check_a1.recheck_20261120.json`, `a2/check_a2.recheck_20261120.json`,
    `collect/check_collect.recheck_20261120.json`, `collect/verify.json` and `collect/verify.stdout`;
  - the folder `/data/runs/ph_rescue_20261119/analysis/KDP_a_Fdd2/`.
- **Proposed summary.csv rows:** `proposed_rows.csv` (12 rows). Not appended; the lead appends them.

## 7. Independent verification (20 Nov 2026)

A separate verifier re-ran the checks and re-derived every proposed number with its own parser. It read the msi source
files, whose md5s equal the archive's.

- **Archive.** md5 was recomputed on both ends for all 170 files: the Pi copies, msi (read-only) and `MD5SUMS` all
  agree. The msi file set has not changed since the pull.
- **Checks.**
  - `check_fresh.py` (md5 a3b6df5d on msi): a1, a2 and collect all give PASS (exit 0), with JSON identical to the
    jobs' own `check_*.json`.
  - `verify_collect.py check` (md5 9f0b757a): output identical to `verify.json`.
  - The Hermiticity blocks were rebuilt independently from the 49 phsave partials: seg1 4.956e-3 at (23, 24), rescue
    1.182e-3, cross 1.393e-3. The row-ASR maxima are 1.834e-3 (irrep 16) and 4.47e-4 (irrep 45).
  - The raw ph.x frequencies and dynmat.x agree to 0.179 cm⁻¹ (optical modes).
- **Numbers.**
  - Frequencies, C2v labels (45/45 agree; optical characters within 7e-5), IR counts and intensities, Z* (all
    tensors, orbits, principal values, the bond component 2.19512), H-bond geometry, Ω, ε∞, ε_ion (1064/532/1550 nm),
    the f-sum limits and every n and Δn shift were re-derived; all agree.
- **Fixes, in `make_rows.py` → `proposed_rows.csv` and `KDP_a_Fdd2_verify_ready.json`.** Three values had been rounded
  twice:
  - `Zstar_sum_rule_QE_ph_xx_yy_zz` xx: −0.00456 → **−0.00455** (ph.x prints −0.00455; full precision −0.0045549);
  - `Delta_n_lattice_term_1064nm_QE_ph` note, dn_y: −0.01168 → **−0.01169** (−0.0116855);
  - `eps_ion_1064nm_QE_ph_xx_yy_zz` note, off-diagonal bound: "< 7e-08" → **"<= 7.4e-08"** (7.39e-8).
- **Wording.** In the queue summary at the top, the RSS units were corrected from MB to kB, as GNU time reports them.
- **For the lead (no change made).**
  - The committed row `eps_inf_QE_ph_full_xx_yy_zz` (7f26e32) and `Delta_n_static_QE_ph_full` cite `ph_gamma.out`
    (md5 1f9ea97e). That file is identical to `ph_gamma.seg2.out`, the recovered segment (30 irreps listed Done).
  - Its ε∞ equals what the fresh seg1 printed (`ph_gamma.seg1.out`, 4ac53b26) and a1's fresh solve_e (3.9e-9), so
    the value is right.
  - Under the QE rule the source could point to a fresh output that passes check_fresh (a1/ph_rescue_a1.out,
    12c3b58b). That is a source-path change only.

