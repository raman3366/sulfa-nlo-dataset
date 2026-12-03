# ABINIT optic SHG normalisation vs nonlinear DFPT (D5 open point), AlP, 15-16 Nov 2026 (msi)

**Verdict (independent review 16 Nov: CONFIRMED; reviewer's minor corrections applied): optic's resonant-only static χ(2) agrees with the independent DFPT value (optic_R / DFPT = 1.15-1.16 at
ecut 2.8 and 30 Ha, k-converged; the size expected for the independent-particle vs local-field + XC difference, which
the linear response at the same settings puts at 1.10); with the anti-resonant terms it is 2.30 × DFPT.**
So optic carries an extra overall factor 2 (in `nlinopt` it sits in `const_au = -2/(ucvol·nsym)` together with the
dropped ½ and the missing occupations; see section 6) that stands in for the missing anti-resonant (AR) terms: the true
(independent-particle) χ(2)(ω) is (R + AR)/2 in optic's normalisation, the production resonant-only **static** d are
right, and `nonlin2` / 10.8.3 `nlinopt` with `do_antiresonant = .FALSE.` double-count (×2). At finite frequency the
production resonant-only d are too high by 2R/(R+AR) (KDP_c: ×0.785 at 1064 nm, see section 6).

## 1. Question and method

D5 (RESULT.md of the parent folder, sections 2, 4.2 and 5) left one point open: both optic SHG routines use
`const_au = -2/(ucvol·nsym)`; ABINIT 10.8.3 carries a commented-out `-1` "bc 2 is unexplained". If the 2 replaces
the missing AR terms, the true χ(2) is (R+AR)/2 (production static values right); if not, d doubles. Test: the same
crystal, pseudopotentials, ecut and k-mesh in (a) nonlinear DFPT (2n+1 theorem, abinit + anaddb; exact within the
basis, static, includes local fields and the LDA kernel) and (b) optic at scissor 0 (independent particles, sum over
states): `nlinopt` (production, R only), `nonlin2` with `do_antiresonant = .TRUE.` (R) and `.FALSE.` (R+AR).
Expected if the 2 compensates for AR: optic_R/DFPT ≈ 1 × (IPA/LF factor, ≈ 1.1-1.2); if not: ≈ 0.5 × that.

All runs: ABINIT 10.0.3 (msi conda env `abinit`, the production version), sulfa-queue, 1 MPI rank, 1 thread.

## 2. System and settings (nothing typed by hand)

- **AlP zinc blende, ABINIT tutorial "nlo"** (tests/tutorespfn/Input/tnlo_2.abi and tnlo_6.abi of the 10.0.3 tag,
  `tutorial_10.0.3/`, fetched from raw.githubusercontent.com; the 10.8.3 copies from the piserver source tree are in
  `tutorial_10.8.3/`, same physics, only the psp folder name differs and 10.8.3 drops `dilatmx 1.05`). The original
  task suggested AlAs; the tutorial's system is AlP. PseudoDojo NC-SR 0.4 LDA (PW, pspxc -1012) `P.psp8`
  (md5 2a0308b6…) and `Al.psp8` (fef18c0c…), identical in the 10.0.3 and 10.8.3 test trees (`psp/MD5SUMS.txt`).
- `make_norm_inputs.py` copies the tutorial block "#Definition of the unit cell" … "# scf parameters" verbatim and
  changes only `ngkpt` (k scan) and `pp_dirpath`; `--ecut30` instead uncomments the tutorial's own
  `acell 7.2511099467E+00 … # ecut 30` line (and comments the ecut-2.8 one) and sets ecut 30.
  Other deviations from the tutorial: `nstep 50` (tutorial 8, "to limit the tutorial"); only electric-field
  perturbations (no phonons/strain); anaddb `nlflag 3` (d only) with the 9.0+ `ddb_filepath` syntax.
- DFPT (`dfpt_<lab>.abi`, datasets as tnlo_6): SCF, NSCF half BZ, DDK, E-field (`prepanl 1`), d²/dkdk, d²/dkde,
  DS7 third order full DFPT (`usepead 0`), DS8 third order PEAD (`usepead 1`, as tnlo_2 DS5).
  mrgddb (DS4 + DS7 or DS8) → anaddb.
- optic (`optic_chain_<lab>.abi`, as toptic_1): SCF, NSCF IBZ, NSCF full BZ (`kptopt 3`, nband 40/48/60,
  `nbdbuf 2`), 3 DDK (matrix elements only); optic: broadening 0.002 Ha, domega 0.0003 Ha, scissor 0,
  tolerance 0.002 Ha (production values), components xyz (`nlinopt`, `nonlin2`) and linear xx.
- k-meshes ngkpt N×N×N with the tutorial's 4 FCC shifts (4N³ points in the full BZ): N = 6, 8, 12 at ecut 2.8 Ha;
  N = 6 at ecut 30 Ha.

## 3. Checks that the DFPT side is right

- **Reproduces ABINIT's references.** k6, ecut 2.8: full DFPT d_123 = 9.318194 pm/V (10.0.3 reference tnlo_6.abo
  9.318199), PEAD 8.934450 (tnlo_4.abo anaddb 8.934453); ε∞ = 6.122167 (tutorial 6.12216718). anaddb d14 equals the
  abinit-printed d_123 to all printed digits for both routes.
- **External anchor for the d convention.** The tutorial's values (8.93 pm/V at ecut 2.8, 10.17 at ecut 5) are far
  from converged; its reference for the converged AlP d36 is Veithen, Gonze, Ghosez, PRB 71, 125107 (2005):
  **21 pm/V** (`doc/tutorial/nlo.md` l. 350, 383). That is ABINIT's own implementation, so the independent entries of
  Veithen's Table I (arXiv cond-mat/0409067) are the anchor: AlP d123 = Dal Corso 19, Souza (finite field) 19,
  Levine (sum over states) 21 pm/V. Dal Corso, Mauri, Rubio, PRB 53, 15638 (1996), Table I (independent
  code, LDA, 2n+1 theorem, local fields included), give for AlP **χ(2) = 39 pm/V**, i.e. d = χ/2 = 19.5 pm/V; their
  χ(2) is the χ = 2d14 convention (their GaP 83 vs exp. 74 (Dal Corso's table; 74 ± 4 is Levine-Bethea via Rashkeev Table III) and GaAs 205 vs 166 pm/V, the experimental
  χ = 2 d14). ABINIT's DFPT d therefore is d = χ/2 in the standard convention, with no hidden factor 2.
  The ecut-30 run here gives d14 = 20.78 pm/V and ε∞ = 8.32 (section 5), in line with both.

## 4. Convention chain (every step, with sources; ABINIT 10.0.3 unless stated)

| step | DFPT (abinit/anaddb) | optic |
|---|---|---|
| quantity in a.u. | `nlopt`, m_ddb.F90 l. 2363-2365: "Compute non linear-optical coefficients d_ijk (atomic units)", `d3cart = -3·d3cart/(ucvol·2)`, i.e. d = χ/2 with χ = -3E³/Ω (E³ = third-order energy, 2n+1 Taylor coefficient; Veithen 2005) | `nlinopt` l. 655: `const_au = -2/(ucvol·nsym)`, sum over k with `wtk` (full BZ, Σ wtk = 1) and over the nsym operations (`sym` tensor l. 754, hence /nsym); result is χ(2)(-2ω;ω,ω) |
| a.u. → SI | m_nonlinear.F90 l. 1097 and m_ddb.F90 l. 3378: × 16π²·(Bohr_Ang)²·1e-8·ε0/e_Cb = **24.4377 pm/V per a.u.** | l. 656 `au2esu = 5.8300348177d-8` (= a0²/e in esu, comment l. 660-664) and l. 1224 `totre·4π/30000/1e-5` (esu → m/V, "esu to SI(m/v)=(value_esu)*(4xpi)/30000", l. 1109) → **24.4208 pm/V per a.u.** (0.07 % from the DFPT factor: constants' rounding) |
| printed | abinit: "Non-linear optical susceptibility tensor d (pm/V)" (m_nonlinear l. 1100), d_ijk Cartesian; anaddb: "Non-linear optical coefficients d (pm/V)" (m_ddb l. 3418), Voigt d_iJ | `-ChiTotRe.out` (nlinopt) / `-ChiSHGTotRe.out` (nonlin2), column 3 "Tot-Re Chi(-2w,w,w) … *10^-12 m/V SI units" = χ in pm/V; column 1 = ħω in eV, first row ħω = domega = 0.008163 eV (loop from iw = 2, l. 1215) |
| χ vs d | already d | **d = χ/2** (same convention as DFPT, which defines d = χ/2 in a.u. before the common SI factor) |
| Voigt | m_ddb l. 3367-3373: `voigtindex` J = 4 ↔ (2,3); dvoigt(1,4) = ½(d_123 + d_132) = d14 | component `123` = χ_xyz → d14 = χ_xyz/2 |
| sign | d_123 = +9.318 (P at ¼¼¼, Al at 0, calculation frame) | χ_xyz = +21.62: same sign, same frame |
| frequency | static (ω = 0) | R only has a term linear in ω: value extrapolated linearly to ω = 0 from the first two rows (−0.43 %); R+AR is even in ω (first row = static to 5e-5) |

Static d of optic = Re χ_xyz(ω→0)/2; compared with DFPT d14 = d_123.

## 5. Results

d14 in pm/V. "R" = `nlinopt` (production) and `nonlin2 .TRUE.` (equal to ≤ 1e-4 relative); "R+AR" = `nonlin2
.FALSE.`. Ratios to the full-DFPT d14 of the same mesh.

| run | ecut (Ha) | k-mesh (x4 shifts) | nband_sum | DFPT d14 full (PEAD) | optic R d14 (nlinopt) | optic R+AR d14 (nonlin2 .FALSE.) | R / DFPT | (R+AR) / DFPT | (R+AR)/R | eps_xx IPA / eps_inf DFPT |
|---|---|---|---|---|---|---|---|---|---|---|
| k6 | 2.8 | 6x6x6 | 12 | 9.3182 (8.9344) | 10.2057 | 20.4116 | 1.095 | 2.191 | 2.0000 | 1.087 |
| k6 | 2.8 | 6x6x6 | 24 | 9.3182 (8.9344) | 10.5162 | 21.0326 | 1.129 | 2.257 | 2.0000 | 1.092 |
| k6 | 2.8 | 6x6x6 | 38 | 9.3182 (8.9344) | 10.7648 | 21.5296 | 1.155 | 2.310 | 2.0000 | 1.092 |
| k6c | 2.8 | 6x6x6 | 46 | 9.3182 (8.9344) | 11.2288 | 22.4578 | 1.205 | 2.410 | 2.0000 | 1.092 |
| k8 | 2.8 | 8x8x8 | 24 | 9.3084 (9.0907) | 10.5297 | 21.0581 | 1.131 | 2.262 | 1.9999 | 1.092 |
| k8 | 2.8 | 8x8x8 | 38 | 9.3084 (9.0907) | 10.7820 | 21.5627 | 1.158 | 2.316 | 1.9999 | 1.092 |
| k12 | 2.8 | 12x12x12 | 38 | 9.3095 (9.2123) | 10.7641 | 21.5283 | 1.156 | 2.313 | 2.0000 | 1.092 |
| e30k6 | 30 | 6x6x6 | 24 | 20.7811 (19.8255) | 23.3295 | 46.6678 | 1.123 | 2.246 | 2.0004 | 1.092 |
| e30k6 | 30 | 6x6x6 | 38 | 20.7811 (19.8255) | 23.5642 | 47.1371 | 1.134 | 2.268 | 2.0004 | 1.092 |
| e30k6 | 30 | 6x6x6 | 58 | 20.7811 (19.8255) | 23.8567 | 47.7222 | 1.148 | 2.296 | 2.0004 | 1.092 |

(k6c uses the k6 DFPT run: same mesh and settings, only the optic band count differs. "optic R" from `nlinopt`;
`nonlin2 .TRUE.` gives the same to ≤ 2e-4 relative in every row, see `norm_summary.json`. R values extrapolated to
ω = 0 from the first two grid points; R+AR is even in ω. (R+AR)/R → 2.0000 at ω = 0 in every case when R is taken from `nonlin2 .TRUE.`, as time-reversal
symmetry requires; with R from `nlinopt` the table shows 1.9999 (k8) and 2.0004 (e30k6).)

- **k-mesh:** DFPT d14 9.3182 / 9.3084 / 9.3095 (k6 / k8 / k12; PEAD 8.934 / 9.091 / 9.212 converging onto it);
  optic R 10.765 / 10.782 / 10.764: the ratio is converged in k to 0.3 % (1.155 / 1.158 / 1.156).
- **bands:** the ratio rises slowly with nband_sum (ecut 30: 1.123 / 1.134 / 1.148 for 24 / 38 / 58); the R+AR
  ratio rises with it (2.25 → 2.30), i.e. away from 1.
- **ecut 30 (converged basis; tutorial's ecut-30 lattice constant 7.2511 Bohr):** DFPT d14 = **20.78 pm/V** (PEAD
  19.83), ε∞ = 8.32, against Veithen 2005 d36 = 21 pm/V (the tutorial's reference value) and Dal Corso 1996 χ(2) =
  39 pm/V → d = 19.5, ε∞ = 8.2 (LDA, a0 = 10.19 bohr vs 10.255 here). The optic/DFPT ratios are the same as at
  ecut 2.8: R/DFPT 1.148, (R+AR)/DFPT 2.296.

Linear check at the same settings: optic `linopt` ε_xx(IPA, 0.008 eV) vs DFPT ε∞ (k6): ecut 2.8 6.686 vs 6.122,
ecut 30 9.091 vs 8.322: IPA/DFPT = 1.092 for ε; for ε − 1, **1.110 at ecut 2.8** (k6/k8/k12, 38 bands) **and 1.105 at ecut 30** (local fields + LDA kernel lower
the linear response by ≈ 10 %; `linopt` has no unexplained factor, section 6).

## 6. Interpretation

- **Which way?** optic R / DFPT = 1.156 (ecut 2.8, k12) and 1.148 (ecut 30; 1.10-1.21 over all meshes, band counts
  and cutoffs); R+AR / DFPT = 2.31 and 2.30 (2.19-2.41). The
  independent-particle (IPA) optic result must exceed the DFPT value by the local-field (LF) + XC effect, which the
  linear response at the same settings puts at +10.5-11.0 % (ε − 1), and which the literature puts at ≈ 10 % for χ(2)(0)
  of zinc-blende semiconductors: Levine's LDA+scissors χ(2)(0) without vs with LF, GaAs 184.6 vs 172.4 pm/V (+7 %),
  GaP 84.2 vs 75 pm/V (+12 %) (as tabulated by Rashkeev, Lambrecht, Segall, PRB 57, 3905 (1998), Table 3,
  arXiv cond-mat/9709185, who also state LF "do not change the SHG in the zero frequency limit by more than 10 %");
  Luppi, Hübener, Véniard (arXiv 1001.2472, 2010): LF lower GaAs χ(2) by "of the order of 10%" vs IPA; in the full
  paper (PRB 82, 235201 (2010), arXiv 1006.2649, Tables II-IV) GaAs static |χxyz| IPA/RPA = 559.3/480.9 = 1.16 and
  IPA/ALDA = 559.3/522.7 = 1.07, and LF are "of the order of the 15%" for SiC, AlAs and GaAs. A ratio of 1.16 fits;
  2.3 would need LF + XC to remove 57 % of χ(2) while they remove 10 % of χ(1). **The factor 2 compensates for the
  AR terms.**
- **Code-level accounting (consistent with this).** Rashkeev et al. Eq. (2) (= Hughes-Sipe form): χ_inter = (e³/ħ²Ω)
  Σ_{nml,k} r^a_nm{r^b_ml r^c_ln}/(ω_ln − ω_ml)·[2f_nm/(ω_mn − 2ω) + …], {r^b r^c} = ½(r^b r^c + r^c r^b), summed
  over all band pairs (both orderings = R + AR). ABINIT `nonlinopt` uses the same structure with f_nm = occ_n − occ_m
  (spin included, occ = 2; l. 2133), the ½ in {·} (l. 2160), all pairs if `.FALSE.`, and still `const_au = -2/…`
  (l. 1922; the sign is the electron charge, nsym normalises the symmetrisation sum): it is 2 × the complete formula.
  `nlinopt` has no occupations (valence × conduction loop, l. 790-793) and sums the two {·} permutations without the
  ½ (`f1 = sym(lx,ly,lz) + sym(lx,lz,ly)`, l. 798): relative to the complete formula, `nlinopt` lacks occupations (×½), drops the ½ in {·} (×2), is resonant-only (×½
  at ω → 0) and has −2/Ω (×2): ×1 at ω = 0, and ×2 on R at any ω. In `nlinopt` the const's 2 is effectively the spin
  factor; it is spurious only in `nonlinopt`, which already carries occ = 2. `linopt` (l. 342, 431) has occupations, both orderings and no extra 2, and
  agrees with DFPT ε∞ within the expected 10 %.
- **What follows for D5 and the production numbers** (all independent-particle level, as before):
  1. Production (resonant-only) **static** d are right; Jia et al. 2020's KDP values (same protocol) too.
  2. `nonlin2 .FALSE.` (and 10.8.3 `nlinopt .FALSE.`) results must be divided by 2: true χ(2)(ω) = (R + AR)/2.
  3. Hence at finite ω the production d are too high by 2R/(R+AR), i.e. true d = production d × f/2 with
     f = (R+AR)/R from parent RESULT 4.2. KDP_c (HSE scissor, 240-band factor): d36(1064 nm) 0.5843 → 0.459 pm/V
     (× 0.785; exp. 0.39), d36(1550 nm) 0.5249 → 0.441 (× 0.841), d14(1064 nm) 0.5704 → 0.447. The salts, with gaps
     2-3 eV smaller, have f(1064 nm) closer to 1, so their 1064-nm d drop by more (up to × 0.5 near resonance) and
     their ratios to KDP at 1064 nm drop by f_salt/f_KDP; static ratios are unchanged.
  4. Because const_au is frequency independent, the same factor 2 applies to Im χ(2) and |χ(2)| spectra above the
     gap (resonant part 2 × too large) in 10.0.3 `nlinopt` and in 10.8.3 with either setting (inference from the
     static normalisation; not tested separately).
  5. Also affected (review, 16 Nov): every finite-frequency SHG number, including the `max_abs_d_1064nm_INTERIM`
     rows of results/summary.csv and any Kleinman spreads quoted at 1064 nm in their notes (e.g. "up to 92/116/198 %");
     each needs the salt's own factor. **Not affected:** the Kleinman spreads at ω → 0 (the PLAN 6.3 criterion, from
     `nband_scan_summary.py` and the production rows), because the static values are right. So the AR terms do NOT
     explain the 58-109 % static Kleinman spreads of SA_H2PO4/SA_ClO4 (the original D5 hypothesis); that spread
     needs another explanation (band truncation, scissor without matrix-element renormalisation, or the intraband
     terms; not tested). The KDP_c 0.459 pm/V stays an estimate until the direct 440-band run `optic_hse_arF_zxy`
     (piserver) finishes.


## 7. What remains uncertain

- The LF + XC size for χ(2) itself was not computed (ABINIT has no IPA switch for the nonlinear DFPT); it is bounded by
  the linear analogue at the same settings (10.5-11.0 %) and the literature (≈ 10 %). The measured 1.16 is a little above
  that. The rest is the sum over states: optic rises with nband_sum (k6: 1.095, 1.129, 1.155, 1.205 for 12, 24,
  38, 46 bands), and at ecut 2.8 the top bands (2.0-2.2 Ha) are made of plane waves at the ecutsm-smeared edge of
  the basis, where optic's intraband sum rule (free-electron d²H/dk², no nonlocal d²V/dk²) is least valid. More
  bands only move R+AR further from DFPT (2.19 → 2.41), never towards it. None of this approaches a factor 2.
- One system (AlP, sp semiconductor, LDA, scissor 0). The normalisation is a code constant, so it does not depend on
  the system; the scissor treatment (matrix elements not renormalised) is a separate, known approximation.
- ecut 2.8 Ha is the tutorial's unconverged basis (d 9.3 vs converged ≈ 20 pm/V); the ecut-30 run gives the same
  ratios (1.148 / 2.296), with DFPT at the literature value. ecut 30 was run on the k6 mesh only (k converged to
  0.3 % at ecut 2.8).
- 10.8.3 was not run (build refused earlier); by reading, its default `nlinopt` equals 10.0.3 and its `.FALSE.`
  equals 10.0.3 `nonlin2 .FALSE.` (parent RESULT 3), so the conclusions carry over.

## 8. Files

- `make_norm_inputs.py`, `make_jobs.py`, `step.sh`, `analyse_norm.py` (→ `norm_summary.json`), `inputs/`
  (`inputs.md5`), `jobs/`, `psp/`, `tutorial_10.0.3/`, `tutorial_10.8.3/` (md5 lists inside).
- `runs/<label>/` from msi `/data/runs/validation/optic_normalisation/<label>/`: abinit/anaddb/mrgddb/optic inputs,
  `.abo`, logs, `.time`, DDB files, optic text outputs (no WFK/1WF/DEN/POT/EVK/GSR/OPTIC.nc); `runs/MD5SUMS.txt`.
  Labels: k6, k8, k12 (ecut 2.8, nband 40), k6c (nband 48, DFPT reference = k6), e30k6 (ecut 30; DFPT by job
  e30k6d, optic by job e30k6). k6b (nband 60) was cancelled by me after 3 min: npw 62-73 counts the dilatmx sphere,
  the plane waves above ecut are not usable bands, the NSCF did not converge (max residual 7.6e2) and the DS2
  eigenvalues were unphysical (−0.218, 0.00006, 0.0002, … Ha); kept in `runs/k6b_cancelled/` (input, abo, gzipped
  log). nband 48 (k6c) gives the same first 40 eigenvalues as nband 40 and converges at every k-point.
- Resources (`*.time`): ecut-2.8 jobs ≤ 1.5 GB (k12 chain 1.49 GB) at 1 rank while SA_ClO4 nbs759 ran; the ecut-30
  optic chain was submitted only after that job ended (18:45 UTC) and peaked at **6.1 GB** (DDK datasets, 60 bands ×
  2466 PW × 864 k): too large to run next to any other big job on msi. The ecut-30 DFPT (job e30k6d, started 18:38
  UTC, 0.32 GB at 18:48) peaked at 1.9 GB in its later datasets, after SA_ClO4 had ended (its job note said < 1 GB:
  an underestimate). Wall times: ecut 2.8 k6 DFPT 43 s, k12 12 min; ecut 30 DFPT 23 min, optic chain 13 min; each
  optic run 2 s - 9 min.
- msi keeps the WFK/1WF/DEN/EVK scratch (k12 2.6 GB, others < 0.8 GB, 4.2 GB in all) in
  `/data/runs/validation/optic_normalisation/`; not deleted (needs the lead's / Anantha's OK).
