# ABINIT optic: anti-resonant SHG terms (plan D5), KDP_c_midH, 15 Nov 2026 (piserver)

**Verdict (corrected after the review, 15 Nov 23:30 IST): partly done; the size of the anti-resonant (AR) terms
relative to the resonant (R) ones is measured, the absolute effect on d is undecided.** For KDP_c_midH at the
production HSE scissor (ABINIT 10.0.3 `nonlin2`; its `do_antiresonant = .FALSE.` mode gives the same Re χ(2) as
10.8.3 `nlinopt` with `.FALSE.` in ABINIT's own GaAs references, at scissor 0 only), **(R+AR)/R = 1.996 in the static
limit, 1.68 at 1550 nm and 1.57 at 1064 nm, within optic's normalisation**; the factor changes by ≤ 0.63 % from 160 to
240 bands. Whether the absolute d changes depends on the overall factor 2 in `optic` (`const_au = -2/(ucvol·nsym)`,
which the 10.8.3 source itself marks "2 is unexplained"): if that 2 stands in for the missing AR terms, the true
χ(2) is (R+AR)/2 and the resonant-only static values are already right; if not, d is about doubled (section 5). This
must be settled by an independent static χ(2) before any absolute value changes. **What holds either way:** static
ratios to KDP are unchanged (the factor is ≈ 2 for any insulator), and ratios at 1064 nm change by f_salt/f_KDP,
because a global factor cancels in a ratio (the factor shrinks as 2ħω nears the gap: −0.9 % at 1064 nm for a 0.47 eV
smaller KDP gap; the salts' gaps are 2-3 eV smaller, so this also bears on the resonant-only 1064-nm ratios already
recorded, e.g. SA_H2PO4). Baseline (a) reproduces the archived production output byte for byte. **Not done:** runs (b)
and (c) with ABINIT 10.8.3 (conda-forge has only 10.0.3, and building 10.8.3 from source was not done at that
stage; by reading the code, (b) equals (a)); the 440-band factor (`optic_hse_arF_zxy`, running).
**KDP_a_Fdd2 (done 16 Nov, msi, section 9):** at 240 bands (R+AR)/R = 1.996 static, 1.67-1.70 at 1550 nm and
1.56-1.60 at 1064 nm for its four large mm2 components (d33: 1.484 at 1064 nm); from 160 to 240 bands the factor moves
by ≤ 0.6 % (d33 +2.5 %). Its d36_t factor at 1064 nm (1.5759) is × 1.0038 of KDP_c's d36 factor at the same nband_sum.

## 1. What was asked and what was run

Plan D5 (approved by Anantha on 14 Nov) asked for three `optic` runs from the same archived EVK/GSR files and scissor:
(a) ABINIT 10.0.3 (production) as the baseline, (b) ABINIT ≥ 10.4 with default settings, (c) the same with
`do_antiresonant = .FALSE.`.

- **ABINIT ≥ 10.4 is not on conda-forge.** `conda search -c conda-forge --override-channels abinit` (conda 26.7.2,
  15 Nov 2026) lists only `abinit 10.0.3 hcc374b7_3` for linux-aarch64, and nothing above 10.0.3 for linux-64. The
  latest release is 10.8.3 (GitHub release, 7 Aug 2026; source download link forge.abinit.org).
- The new env `/data/miniforge3/envs/abinit_new` was created on piserver from conda-forge with the build tools
  (gcc/gfortran/g++ 14.4.0, autotools, python 3.12) and the runtime libraries of the production `abinit` env pinned
  to the same version and build (mpich 4.3.1, hdf5 1.14.6 mpi_mpich, libnetcdf 4.9.3, netcdf-fortran 4.6.2, fftw
  3.3.10, libxc 6.2.2, openblas 0.3.29: every one of the 57 non-ABINIT packages of
  `envs/locks/linux-aarch64/abinit.lock.txt` is in it with the same version and build). Lock:
  `env/abinit_new.lock.txt` (100 lines, 95 packages), list `env/abinit_new.list.txt`, solver log
  `env/create_abinit_new.log`. **It contains no ABINIT.** It was not put in `envs/locks/` because it is not a working
  ABINIT env. The existing `abinit` and `qe` envs were not touched.
- Building 10.8.3 from the GitHub tag archive (`abinit-10.8.3-github.tar.gz`, sha256
  `dc33fbb11726f44094858f67000832cf28f7c0695d79a7eb84302195296f2c09`, unpacked on piserver in
  `/data/runs/antiresonant/build/src/`) into that env, with the configure options of the conda-forge recipe, **was
  not done at that stage.** Nothing was compiled or executed from that source. So runs (b) and (c)
  were not made. The source tree was used only as text (docs, release notes, `m_optic_tools.F90`, test references).
- **Substitute for (c), with the production binary.** ABINIT 10.0.3 already contains a second SHG routine,
  `nonlinopt` (input `nonlin2_comp`), which sums over all band pairs with occupation factors and already honours
  `do_antiresonant` (in 10.0.3 `nlinopt`, the routine behind `nonlin_comp` and all our SHG numbers, ignores it).
  ABINIT's own test references show that 10.0.3 `nonlin2` with `do_antiresonant = .FALSE.` gives the same Re χ(2)
  as 10.8.3 `nlinopt` with `do_antiresonant = .FALSE.` (within 5e-4; section 3; shown there for GaAs at scissor 0),
  and its code is unchanged from 10.0.3 to 10.8.3.
  So the KDP_c runs below use ABINIT 10.0.3 `nonlin2`, resonant only (`.TRUE.`) and resonant + anti-resonant
  (`.FALSE.`), next to `nlinopt` (production).

## 2. What the 10.8 sources and docs say (read as text, not built)

Files: ABINIT 10.8.3 `src/98_main/optic.F90` (sha256 16c21f9c…) and `src/67_common/m_optic_tools.F90` (df8a518a…),
compared with the 10.0.3 files (`m_optic_tools.F90` d751fb9d…, `optic.F90` 61566394…, identical to the GitHub tag
10.0.3).

- **`do_antiresonant`** (namelist `&PARAMETERS`), default `.TRUE.` (optic.F90 l. 201: "use antiresonant
  approximation (do not consider anti-resonant transitions in the calculation)"). `.FALSE.` adds the anti-resonant
  terms; the log says "only available for nlinopt, nonlin2 and linel components" (l. 502). There is no variable page
  for it in the 10.8.3 docs (`abimkdocs/variables_optic.py` documents 15 optic variables, not `do_antiresonant`,
  `nonlin2_comp` or the decomposition variables); the release note v10.4 D.10 (quoted in the task) is the only text.
  In 10.0.3 the same variable existed but only `linelop` and `nonlinopt` used it; `nlinopt` did not take it.
- **What `.FALSE.` adds in `nlinopt` (10.8.3, l. 1572-1578):** five extra sums, one per term
  (inter 2ω, inter 1ω, intra 2ω, intra 1ω, intra 1ω σ), with denominators `(wnm - 2 Re ω)` and `(wnm - Re ω)`,
  wnm = E_n − E_m < 0 (valence n, scissor-shifted conduction m). The broadening is not applied (`dble(w)`), so these
  terms never resonate for ω > 0 and do not vanish at ω → 0. The text outputs (`ChiTotRe/Im`, `ChiRe/Im`, `ChiAbs`,
  `ChiRe/ImDec`) then hold resonant + anti-resonant sums (l. 1904-1941); `OPTIC.nc` also stores the anti-resonant
  parts (`shg_*_AR`, `shg_chi2tot_AR`) and the sum (`shg_chi2full`).
- **Default path of 10.8.3 `nlinopt` = 10.0.3.** With the AR and band-decomposition blocks removed, the two
  `nlinopt` routines differ only in the eV conversion of the printed energy column (2 × 13.60569172 →
  `Ha_eV` = 27.21138386, relative 1.5e-8) and in filling the symmetrised momentum arrays for all band pairs (the
  resonant terms read only the valence-conduction entries that 10.0.3 also filled). So run (b) would have reproduced
  run (a) to round-off; the ABINIT references confirm it (GaAs `linopt` and `nlinopt` files of 10.2.7 equal 10.0.3).
- **The overall constant is unchanged** (`const_au = -2/(ucvol·nsym)`, l. 698), but l. 697 keeps a commented-out
  alternative by the same developer: `!const_au=-1._dp/(...) ! VT: 1 instead of 2 bc 2 is unexplained`.
- **`nonlinopt` (`nonlin2_comp`) is computationally identical in 10.0.3 and 10.8.3** (only the same eV constant and
  NetCDF `#ifdef`s differ). It sums over all band pairs with occupation factors f_n − f_m; `do_antiresonant = .TRUE.`
  restricts it to valence n, conduction m (resonant only). Its output header says "Chi(-w,w,0)", but the code uses the
  SHG denominators `(wmn - 2w)` and `(wmn - w)`; the files have the same columns and units as `ChiTotRe`.
- **Other SHG / linear-optics changes, v10.2-v10.8 release notes:** only D.10 (anti-resonant terms; band-triplet
  decomposition `do_decompo`, `w_decompo`, `contrib_decompo`) and E.1 (`prtevk` was not read from the input; it does
  not change optic numbers). `linopt` changed only in constants (eV conversion, `Speed_Light` name). The scissor
  treatment (conduction energies shifted, momentum matrix elements not renormalised) is the same in all versions.

## 3. ABINIT's own test references (GaAs, v7/t48)

ABINIT test v7/t48 (GaAs zinc blende, LDA, scissor 0, broadening 0.001 Ha) already sets `do_antiresonant = .FALSE.`.
Its reference outputs (`abinit_refs_v7_t48/<version>/`, md5 in `MD5SUMS.txt`; 10.8.3 from the source tree,
10.0.3/10.2.7/10.4.7 from raw.githubusercontent.com at those tags) were compared by `compare_gaas_refs.py`
(output `compare_gaas_refs.txt`):

- `nlinopt` 10.2.7 = 10.0.3 exactly; 10.4.7 = 10.8.3 exactly: the change came with 10.4 (MR1143).
- 10.0.3 `nonlin2` (`.FALSE.`) = 10.8.3 `nonlin2` exactly, and its Re χ(2) equals 10.8.3 `nlinopt` (`.FALSE.`)
  within 5e-4 relative at every energy. Two independent routines give the same resonant + anti-resonant Re χ(2);
  10.0.3's own references already showed `nonlin2` at about twice `nlinopt` near ω = 0.
- In `nlinopt`, Im χ(2) is unchanged from 10.0.3 to 10.8.3 (`ChiIm` identical; the anti-resonant terms carry no
  broadening there); `nonlin2 .FALSE.` has a smaller Im χ(2) below the gap (its anti-resonant terms are broadened and
  cancel the resonant Lorentzian tail; equal near resonances). Re χ(2):

| ħω (eV) | 10.0.3 nlinopt (resonant) | 10.8.3 nlinopt (R + AR) | 10.0.3 nonlin2 (`.FALSE.`) | ratio R+AR / R |
|---|---|---|---|---|
| 0.054 | 201.3 | 385.6 | 385.5 | 1.915 |
| 0.109 | 211.0 | 387.7 | 387.6 | 1.837 |
| 0.272 | 245.8 | 402.6 | 402.6 | 1.638 |
| 0.544 | 332.9 | 464.5 | 464.4 | 1.395 |
| 1.088 | 883.4 | 981.9 | 981.8 | 1.111 |
| 2.721 | 12509 | 12563 | 12563 | 1.004 |

(χ(2)_xyz in pm/V; the GaAs gap in this test is small, so the factor falls off at low ħω. Each of the four
contributions inter 2ω, inter 1ω, intra 2ω, intra 1ω is about doubled at 0.054 eV: 1.95, 1.96, 1.94, 1.97.)

## 4. KDP_c_midH runs on piserver (ABINIT 10.0.3, 1 MPI rank)

Data: the production DDK `ddk_{x,y,z}o_EVK.nc` and `nscf_fullbzo_GSR.nc` of KDP_c_midH from
`/root/sulfa-nlo-archive/v1_final/runs/KDP_c_midH/03_abinit_optics/`, copied from the Pi to
`piserver:/data/runs/antiresonant/KDP_c_midH/ref_in/` (md5 122d285e…, df57a115…, 6dffc212…, 44a4420a…, equal to the
copies on msi). Inputs (`inputs/`, md5 in `inputs/MD5SUMS.txt`): the production `optic_hse.in` with the four file
names changed to the EVK/GSR files (as `validation/optic_evk_rerun/`), `num_lin_comp = 0`, and only the two
independent -42m components xyz (d14 = d25) and zxy (d36); production broadening 0.002 Ha, domega 0.0003 Ha,
tolerance 0.002 Ha. Scissor: HSE 0.0669227 Ha (production) or experimental edge 0.0495013 Ha (7.12 eV, as
`results/stage3/KDP_c_midH/expedge/`). Each run: `tools/run_optic.sh` (`mpiexec -n 1 optic`, OMP 1 thread) in
tmux, `vcgencmd get_throttled`, EXT5V and kernel under-voltage count before and after, a 60 s power sampler, and
`/usr/bin/time -v`. Outputs, logs and power records: `runs/KDP_c_midH/<run>/` (no `.nc`; the EVK/GSR links and
`OPTIC.nc` files stay on piserver).

| Run | Content | nband_sum | Wall time |
|---|---|---|---|
| `a_v1003_hse_stopped` | (a) full production optic_hse (6 linear + 18 SHG), stopped by me after 15 min (≈ 9 h at 1 rank) | 440 | — |
| `n1` | nlinopt {xyz, zxy} + nonlin2 {xyz, zxy}, `.TRUE.` | 440 | 3 h 49 min |
| `optic_hse_nb160_T`, `optic_hse_nb240_T` | the same | 160, 240 | 24 min, 1 h 04 min |
| `optic_hse_nb160_F`, `optic_hse_nb240_F` | nonlin2 {xyz, zxy}, `.FALSE.` | 160, 240 | 1 h 06 min, 3 h 38 min |
| `optic_expedge_nb160_T`, `optic_expedge_nb160_F` | as above at the experimental-edge scissor | 160 | 23 min 29 s, 1 h 10 min |
| `optic_hse_arF_zxy` | nonlin2 {zxy}, `.FALSE.`, production setting | 440 | 8 h 51 min (done 16 Nov 02:12 UTC; section 8) |

Why reduced `nband_sum` for `.FALSE.`: `nonlinopt` with `.FALSE.` loops over all 440 × 440 band pairs (valence-
valence and conduction-conduction pairs contribute zero but are computed) and all third bands, about 20 times the
cost at 160 bands; one component at 440 bands is ≈ 11 h at 1 rank (est. from the 160-band timing × (440/160)³).
The KDP_c band series (PROGRESS 31 Oct, PBE d36 at nband_sum 96/160/240/320/440 = 1.185/1.369/1.138/1.105/1.114
pm/V) puts 240 within 2 % of 440 and 160 about 23 % off, so the anti-resonant factor is measured at 160 and 240 and
its change between them is shown; the production-setting d36 run follows.

### 4.1 Baseline (a) and the two routines (HSE scissor)

- **(a) reproduces the archive.** piserver `nlinopt` at 1 rank (run `n1`) gives `ChiTotRe/Im`, `ChiRe/Im`, `ChiAbs`,
  `ChiRe/ImDec` for xyz and zxy **byte-identical** to the production run (snlo-v1, x86, 16 ranks). The first linear
  component of the stopped full run (a) differs from production in 3 of 9 348 lines, last printed digit (ARM64
  round-off, as in `validation/piserver_20261114/`). The full 24-component rerun was stopped to free the single rank
  for the anti-resonant runs.
- **`nonlin2` resonant-only = `nlinopt`** within 0.1-0.2 % at every point used here (d14 × 0.9990, d36 × 1.0019 at
  440 bands; × 0.9991 / 1.0015 at 160 bands) and within 0.3-0.7 % of the spectrum maximum over the whole 0-10.9 eV
  spectrum (`spectrum_diff.py`): the two routines differ only in how near-degenerate band pairs are cut (tolerance).
  So `nonlin2 .FALSE.` / `nonlin2 .TRUE.` at the same nband_sum isolates the anti-resonant terms.

### 4.2 Effect of the anti-resonant terms

d = χ(2)/2 in pm/V (real part; the imaginary parts are ≤ 1.4e-2 pm/V), tetragonal frame x ∥ a, y ∥ b, z ∥ c of
KDP_c_midH (= calculation frame); "static" is the lowest grid point, ħω = 0.008163 eV. Values from `compare_kdpc.py`
(`kdpc_compare_all.txt`, `.json`; tables generated by `make_tables.py` → `kdpc_tables.md`); full tensors from `scripts/optic_analysis.py` (`analysis/`): all components other
than d14 = d25 and d36 are zero by the -42m point group (computed as exactly 0 in the 18-component production run;
here inferred, since the anti-resonant terms are symmetrised with the same tensor).

**HSE scissor 0.0669227 Ha (production)**

| run | d14 static | d14 1550 nm | d14 1064 nm | d36 static | d36 1550 nm | d36 1064 nm |
|---|---|---|---|---|---|---|
| nlinopt 440 (production, = piserver n1) | 0.4170 | 0.5125 | 0.5704 | 0.4273 | 0.5249 | 0.5843 |
| nonlin2 .TRUE. 440 | 0.4166 | 0.5120 | 0.5699 | 0.4281 | 0.5259 | 0.5854 |
| nlinopt 240 | 0.4364 | 0.5357 | 0.5959 | 0.4417 | 0.5414 | 0.6020 |
| nonlin2 .TRUE. 240 | 0.4360 | 0.5352 | 0.5953 | 0.4425 | 0.5425 | 0.6031 |
| nonlin2 .FALSE. 240 | 0.8704 | 0.8992 | 0.9333 | 0.8833 | 0.9124 | 0.9468 |
| nlinopt 160 | 0.4727 | 0.5796 | 0.6443 | 0.5395 | 0.6573 | 0.7285 |
| nonlin2 .TRUE. 160 | 0.4723 | 0.5791 | 0.6438 | 0.5404 | 0.6583 | 0.7297 |
| nonlin2 .FALSE. 160 | 0.9427 | 0.9736 | 1.0103 | 1.0787 | 1.1126 | 1.1528 |
| nonlin2 .FALSE. 440 (zxy only) | — | — | — | — | — | — |
| factor F/T, 160 bands | ×1.9961 | ×1.6814 | ×1.5693 | ×1.9962 | ×1.6901 | ×1.5799 |
| factor F/T, 240 bands | ×1.9961 | ×1.6800 | ×1.5677 | ×1.9961 | ×1.6819 | ×1.5700 |
| factor F/T, 440 bands (zxy only) | — | — | — | — | — | — |
| estimate: nlinopt 440 × factor(240) | 0.8324 | 0.8610 | 0.8943 | 0.8529 | 0.8829 | 0.9173 |

**Experimental-edge scissor 0.0495013 Ha (KDP_c 7.12 eV)**

| run | d14 static | d14 1550 nm | d14 1064 nm | d36 static | d36 1550 nm | d36 1064 nm |
|---|---|---|---|---|---|---|
| nlinopt 440 (msi, 14 Nov, results/stage3/KDP_c_midH/expedge) | 0.4809 | 0.5964 | 0.6674 | 0.4914 | 0.6095 | 0.6823 |
| nlinopt 160 | 0.5440 | 0.6731 | 0.7524 | 0.6185 | 0.7606 | 0.8477 |
| nonlin2 .TRUE. 160 | 0.5435 | 0.6725 | 0.7517 | 0.6195 | 0.7618 | 0.8491 |
| nonlin2 .FALSE. 160 | 1.0848 | 1.1235 | 1.1696 | 1.2365 | 1.2790 | 1.3296 |
| factor F/T, 160 bands | ×1.9960 | ×1.6706 | ×1.5559 | ×1.9961 | ×1.6789 | ×1.5659 |
| estimate: nlinopt 440 × factor(160) | 0.9598 | 0.9963 | 1.0385 | 0.9809 | 1.0233 | 1.0685 |

(d14 and d36 here are d_xyz and d_zxy of the calculation frame = the tetragonal frame; d25 = d14 by symmetry.)

The anti-resonant factor (`.FALSE.` / `.TRUE.`) against photon energy, xyz at 240 bands (`factor_curve.py`): 1.996
(0.008 eV), 1.887 (0.25), 1.787 (0.5), 1.680 (0.8), 1.616 (1.0), 1.568 (1.165 = 1064 nm), 1.479 (1.5), 1.367 (2.0),
1.276 (2.5), 1.201 (3.0), 1.138 (3.5 eV). The anti-resonant part itself is a smooth background that falls slowly
with ħω (xyz, 240 bands: 0.869 pm/V in χ at 0.008 eV, 0.676 at 1.165 eV); the resonant part grows towards the gap.
Below the gap the imaginary part of the `.FALSE.` result goes to ~4e-5 pm/V at 0.008 eV (vs 5.7e-3 resonant only):
the anti-resonant terms cancel the Lorentzian tail of the resonant ones, as Im χ(2)(ω → 0) = 0 requires. (In 10.8.3
`nlinopt` the anti-resonant terms carry no broadening, so there Im χ(2) stays as in 10.0.3; the real parts agree.)

## 5. Answers

1. **Static limit: (R+AR)/R = 2 within optic's normalisation** (whether the absolute d doubles depends on the
   open normalisation point below). At ħω = 0.008 eV the factor is 1.9960-1.9962 for d14 and d36,
   at 160 and 240 bands and at both scissors. For a time-reversal-symmetric crystal the anti-resonant sum equals the
   resonant one at ω → 0; the 0.2 % short of 2 comes from the 0.002 Ha broadening of the resonant terms.
2. **How much does finite-frequency d change?** At 1550 nm by ×1.67-1.69, at 1064 nm by ×1.556-1.580 (KDP_c; the
   tables give each component and scissor). The factor falls towards 1 as 2ħω approaches the gap, so the dispersion
   of d is much flatter with the anti-resonant terms: d36 rises by 35 % from 0.008 eV to 1064 nm resonant-only
   (160 bands) but by 7 % with them.
3. **Band convergence of the factor:** from 160 to 240 bands the static factor does not move (1.9961-1.9962); at
   1550/1064 nm it moves by -0.08/-0.10 % for d14 (1.6814 → 1.6800, 1.5693 → 1.5677) and -0.49/-0.63 % for d36
   (1.6901 → 1.6819, 1.5799 → 1.5700), while d itself moves by 8.1-22.2 % (relative to the 240-band value; 7.5-18.1 % relative to 160). From 240 to 440 bands d moves by only
   3-5 %, so the 440-band factor is expected within a few tenths of a percent of the 240-band one; the rows
   "production d × factor" in the tables are estimates and labelled so (the experimental-edge estimate uses the
   160-band factor, so its finite-frequency d36 may be ~0.6 % high). The direct production-setting check (d36,
   `nonlin2 .FALSE.` at 440 bands, run `optic_hse_arF_zxy`) started on piserver at 17:21 UTC and needs ≈ 10-12 h; it
   finished on 16 Nov: factor 1.5666 at 1064 nm, 0.2 % below the 240-band value (section 8).
4. **Ratios to KDP: not the same factor at finite frequency.** The static factor is ≈ 2 for any insulator (ω ≪ gap),
   so static ratios to KDP stay as they are (to ~0.1 %). At 1064 nm the factor depends on how close 2ħω is to the
   gap: lowering KDP_c's gap by 0.47 eV (HSE 7.59 → experimental 7.12 eV) already lowers it from 1.5799 to 1.5659
   (d36, -0.9 %). The salts have gaps ~2-3 eV below KDP's, so their 1064-nm factors will be smaller than KDP's and
   d(salt)/d(KDP) at 1064 nm will drop; by how much has to be computed per salt (it cannot be read off KDP).
5. **Jia et al. 2020 (P-KDP, near-static, same ABINIT `optic` protocol at the 7.12 eV scissor): 0.486 / 0.470
   pm/V** for d36 / d14. Our 10.0.3 values 0.4914 / 0.4809 (+1.1 / +2.3 %) reproduce that protocol, which is the
   resonant-only (anti-resonant approximation) one. With the anti-resonant terms the same calculation gives about
   twice as much: estimate 0.981 / 0.960 pm/V (conditional on const_au = 2) (production d × the 160-band factor 1.9961 / 1.9960 at that scissor). The
   agreement with Jia therefore checks our pipeline, not the completeness of the formula.
6. **Experiment:** KDP d36 = 0.39 pm/V (PLAN 6.6). Production resonant-only d36(1064 nm) = 0.5843 pm/V (×1.50); with
   the anti-resonant terms, estimate 0.917 pm/V, conditional on const_au = 2 (×2.35; production d36 × the 240-band factor 1.5700).

**Open point: the overall normalisation.** 10.8.3 keeps `const_au = -2/(ucvol·nsym)` but carries a commented-out
alternative with 1 marked "2 is unexplained" (section 2). If the 2 is right (whether it is the spin-degeneracy factor is not settled by reading the code: 10.8.3 `nonlinopt`
already carries spin degeneracy through fnm = occ_n − occ_m and still uses −2),
the anti-resonant result is the complete one: every resonant-only `optic` d (ours, Jia's) is about half the static
value, and the complete d is 56-69 % above the resonant-only one at 1064-1550 nm. If the 2 were standing in for the missing anti-resonant terms, the
anti-resonant result double-counts. This test cannot decide between the two: both `optic` routines share the
constant. An independent static χ(2) decides it, e.g. ABINIT's nonlinear DFPT (2n+1 theorem, anaddb d_ij; its
support for our PBE/PseudoDojo set must be checked first) for KDP_c or GaAs at scissor 0, against `optic` at the
same settings with and without the anti-resonant terms.

## 6. What this means for the paper (Anantha's decision; plan D5 called the switch a method change)

- Every SHG number so far (KDP benchmarks, the salts when they come) is resonant-only. With the anti-resonant terms
  the static values double and the 1064-nm values rise by ~55-60 % for KDP, by a different factor for each salt.
- Options: (i) keep the resonant-only protocol (= Jia 2020 and earlier ABINIT `optic` papers) and state it in the
  methods; (ii) add the anti-resonant terms everywhere after the normalisation check. For (ii), the cheapest route is
  10.8.3 `nlinopt` with `do_antiresonant = .FALSE.` (cost ≈ 2 × the resonant run: only valence-conduction and
  conduction-valence pairs), which needs ABINIT ≥ 10.4 built from source (not on conda-forge; the build was refused
  here and needs your OK). The 10.0.3 route used here (`nonlin2 .FALSE.`) loops over all band pairs and third
  bands, so its cost grows as nband_sum³ × k-points: ≈ 11-13 h per component for KDP_c at 440 bands on one piserver
  rank (est.), and far more for the salts, whose optics use several hundred to more than a thousand bands. It is a
  check route, not a production route.
- Linear optics (n, Δn) are not affected (`do_antiresonant` does not enter `linopt`).

## 7. Problems and notes

- conda-forge has no ABINIT ≥ 10.4; building 10.8.3 from source was not done at that stage (section 1).
- Run (a) as a full 24-component rerun was stopped after 15 min (≈ 9 h at 1 rank); its two SHG components that matter
  were rerun in `n1` and are byte-identical to production.
- piserver lost power at ~11:22 UTC (supply disturbed by hand; no under-voltage or throttling before it: last sample
  `throttled=0x0`, EXT5V 5.146 V at 11:21:49 UTC). It cut `optic_expedge_nb160_F` during its second component; the
  partial folder is kept (`runs/KDP_c_midH/optic_expedge_nb160_F.powerloss_20261115/`) and the chain was restarted
  (`tools/chain3r_kdpc.sh`, not written by me: same runs and settings). The rerun's first component is byte-identical
  to the one written before the power loss.
- Power: `throttled=0x0` and 0 kernel under-voltage lines before and after every run (`run_meta.txt`,
  `power_samples.txt`); SoC 54.3-68.6 °C. piserver ran 3 ranks in total (this test 1, the D1 test 2).
- Memory: 4.8 GB peak for `optic` at 1 rank (`time_v.txt`).
- Chain changes are logged in `runs/KDP_c_midH/chain.log` (the first chain with full-band `.FALSE.` runs was replaced
  before those runs started, once the cost of `nonlin2 .FALSE.` was measured).
- KDP_a_Fdd2: run on msi on 16 Nov at 160 and 240 bands, all five mm2 components (section 9; 1 h 24 min and
  4 h 10 min at 1 rank).

## 8. Production-setting check (finished 16 Nov 2026, 07:42 IST)

`optic_hse_arF_zxy` (d36, `nonlin2 .FALSE.`, 440 bands, HSE scissor) ran on 1 piserver rank: 8 h 51 min, peak RSS
4.81 GB. `final_compare.sh` filled the 440-band rows of `kdpc_tables.md` (copied here with `kdpc_compare_all.*`;
the run folder is in `runs/KDP_c_midH/optic_hse_arF_zxy/`, with no `.nc`, EVK or GSR files):

| d36, HSE scissor | static | 1550 nm | 1064 nm |
|---|---|---|---|
| nlinopt 440 (production, R) | 0.4273 | 0.5249 | 0.5843 |
| nonlin2 .TRUE. 440 (R) | 0.4281 | 0.5259 | 0.5854 |
| nonlin2 .FALSE. 440 (R+AR) | 0.8545 | 0.8832 | 0.9172 |
| factor F/T at 440 bands | 1.9961 | 1.6792 | 1.5666 |
| earlier estimate: nlinopt 440 × factor(240) | 0.8529 | 0.8829 | 0.9173 |

- The 240-band factor (1.5700 at 1064 nm) was 0.2 % above the direct 440-band one (1.5666). The estimate of R+AR at
  440 bands was right to 1e-4 at 1064 nm. This confirms the band behaviour of the factor (≤ 0.6 % from 160 to 440 bands).
- With the normalisation result (true χ(2) = (R+AR)/2), KDP_c d36 at the production setting is **0.4586 pm/V at
  1064 nm** (0.9172/2, `nonlin2` route) and 0.4416 at 1550 nm. From production `nlinopt` × f/2 it is 0.4577 / 0.4407.
  The 0.2 % difference is the known `nlinopt`/`nonlin2` tolerance-cut difference. The static value 0.4273 is
  unchanged. Experiment: 0.39 pm/V (PLAN 6.6).
- The chain then stopped at the STOP file (lead's decision, 16 Nov): the experimental-edge 240-band pair was dropped.
  The 160-band experimental-edge factor stays the only one at that scissor. piserver keeps the EVK/GSR copies and the
  run folders with `OPTIC.nc`.

## 9. KDP_a_Fdd2 (16 Nov 2026, msi)

**Result.** At the production HSE scissor of KDP_a (0.0680757 Ha) and nband_sum 240, (R+AR)/R = **1.9960-1.9964 in
the static limit, 1.673-1.703 at 1550 nm and 1.559-1.596 at 1064 nm** for d15, d24, d31 and d32 (calculation frame);
the small d33 falls faster (1.9950 / 1.611 / 1.484). For the KDP tetragonal-frame **d36_t = (d31 − d32)/2** (the
quantity the project quotes for KDP_a), f = **1.9962 / 1.6867 / 1.5759**, i.e. **× 1.0038 of KDP_c's d36 factor at
1064 nm** at the same nband_sum (1.5700; × 1.0028 at 160 bands); for d14_t = (d15 − d24)/2, 1.5719 vs 1.5677
(× 1.0027). **Band check:** from 160 to 240 bands the factor moves by at most −0.60 % at 1064 nm for the four large
components (d36_t −0.53 %, d14_t −0.14 %; KDP_c −0.63 % / −0.10 %) while d itself moves by 8-22 % (d36_t −18.7 %);
d33 moves +2.5 %. With the normalisation result (true χ(2) = (R+AR)/2, `normalisation/RESULT.md`), the estimated true
d36_t(1064 nm) of KDP_a is **0.397 pm/V** (production, resonant-only: 0.5035; 240-band factor), an estimate.

### 9.1 Runs

- **Data:** the production DDK `ddk_{x,y,z}o_EVK.nc` and `nscf_fullbzo_GSR.nc` of KDP_a from
  `/root/sulfa-nlo-archive/v1_final/runs/KDP_a_Fdd2/03_abinit_optics/`, copied to
  `msi:/data/runs/validation/antiresonant_kdpa/ref_in/`; md5 1db17455…, be86e50e…, 07399e1a…, 15c0bbc2… on both ends
  (`runs/KDP_a_Fdd2/ref_in_MD5SUMS.{pi,msi}.txt`), the same files as the 14 Nov EVK rerun that reproduced production
  132/132 (`validation/optic_evk_rerun/KDP_a_Fdd2/`).
- **Inputs** (`make_kdpa_inputs.py 160` / `240` → `inputs/KDP_a_Fdd2/optic_kdpa_hse_nb{160,240}_{T,F}.in`, md5
  44654ed2… / e3609641… (160), 50fc33e6… / 7c7b9718… (240); `MD5SUMS.txt`, `diff_vs_production.txt`,
  `diff_vs_production_nb240.txt`; the 240 inputs differ from the 160 ones only in nband_sum): the production
  `optic_hse.in` (md5 bc4e874c…) with the four file names
  changed (this step reproduces `optic_hse_evk.in` of the EVK rerun byte for byte), nband_sum, `do_antiresonant`,
  `num_lin_comp = 0` and the SHG list. The script applies the same edit function to the KDP_c EVK input and checks
  that it reproduces `inputs/optic_hse_nb160_{T,F}.in` byte for byte, so the KDP_a inputs differ from production
  exactly as the KDP_c ones do. Components: the five symmetry-allowed ones of the production analysis
  (`results/stage3/KDP_a_Fdd2/production/optic_hse_analysis.json`, point group mm2 from `gs.abi`), written as in the
  production list: 113, 223, 311, 322, 333 = xxz (d15), yyz (d24), zxx (d31), zyy (d32), zzz (d33). Frame: calculation
  frame x ∥ a, y ∥ b, z ∥ c of the Fdd2 cell (a_o, b_o along the tetragonal [110], [−110]); the other 13 components
  are zero by symmetry (computed as exactly 0 in the production run). Production broadening 0.002 Ha, domega
  0.0003 Ha, tolerance 0.002 Ha.
- **Runs:** msi, sulfa-queue, ABINIT 10.0.3 (env `abinit`), `mpirun -np 1`, 1 thread, `tools/run_optic_msi.sh`
  (`/usr/bin/time -v`, 60 s samples of optic RSS, free memory and CPU temperature), one after the other:

| run (job) | content | wall time | max RSS |
|---|---|---|---|
| `nb160_T` (D5AR-KDP_a-nb160_T) | nlinopt + nonlin2 `.TRUE.`, 5 components | 19 min 27 s | 4,804,068 KiB (4.58 GiB) |
| `nb160_F` (D5AR-KDP_a-nb160_F) | nonlin2 `.FALSE.`, 5 components | 1 h 04 min 33 s | 4,803,928 KiB (4.58 GiB) |
| `nb240_T` (D5AR-KDP_a-nb240_T) | nlinopt + nonlin2 `.TRUE.`, 5 components, 240 bands | 47 min 10 s | 4,803,864 KiB (4.58 GiB) |
| `nb240_F` (D5AR-KDP_a-nb240_F) | nonlin2 `.FALSE.`, 5 components, 240 bands | 3 h 22 min 31 s | 4,803,848 KiB (4.58 GiB) |

  Per component at 160 / 240 bands: nlinopt 54 s / 1.9 min, nonlin2 `.TRUE.` 3.0 / 7.5 min, nonlin2 `.FALSE.` 12.9 /
  39.8 min (2.5-3 × faster per rank than piserver was for KDP_c; 240/160 cost ratios 2.43 and 3.14). The peak (the same 4.80 million KiB as KDP_c's "4.8 GB" at every nband_sum) is reached
  in the first minute, while the EVK files are read (all 484 bands × 216 k); the steady RSS is 2.36-2.37 GiB at 160 bands and up to 2.50 GiB at
  240 (`mem_samples.txt`). Two runs together could reach ≈ 7 GiB, all of msi's RAM (6.3 GiB available at the start), so they ran in sequence. CPU package 52-61 °C, except 00:04-00:19 UTC on 16 Nov (during
  `nb240_F`), when a load outside the queue also ran on msi (CPU at 4.1 GHz, 62-74 °C, up to 0.3 GB less memory free) and
  the fourth component took 43.3 min instead of 39.8; the outputs are not affected.

### 9.2 Results

Tables from `make_tables_kdpa.py` (`kdpa_tables.md`), values from `compare_shg.py` (`kdpa_compare.{txt,json}`; it
generalises `compare_kdpc.py` to any component list and linear combinations, and reproduces all 42 values of
`kdpc_compare_all.json` exactly on the KDP_c runs). Static = lowest grid point, ħω = 0.008163 eV; imaginary parts
≤ 1.2e-2 pm/V.

Check: production (nlinopt 440) d36_t = (d31-d32)/2 and d14_t = (d15-d24)/2 equal the tetragonal-frame values of `results/stage3/KDP_a_Fdd2/production/optic_hse_analysis.json` (rotation R) at 1064 and 1550 nm to < 1e-9 pm/V.

**KDP_a_Fdd2, HSE scissor 0.0680757 Ha, ABINIT 10.0.3 (msi, 1 rank): d in pm/V (real part)**; d15 ... d33 in the calculation frame (x || a, y || b, z || c of the Fdd2 cell), d36_t = (d31 - d32)/2 and d14_t = (d15 - d24)/2 in the KDP tetragonal frame.

| d | point | nlinopt 440 (production) | nlinopt 160 | nlinopt 240 | nonlin2 .TRUE. 160 | nonlin2 .TRUE. 240 | nonlin2 .FALSE. 160 | nonlin2 .FALSE. 240 |
|---|---|---|---|---|---|---|---|---|
| d15 (xxz) | static | 0.2890 | 0.3251 | 0.2869 | 0.3237 | 0.2856 | 0.6462 | 0.5701 |
| d15 (xxz) | 1550 nm | 0.3522 | 0.3968 | 0.3504 | 0.3952 | 0.3488 | 0.6664 | 0.5879 |
| d15 (xxz) | 1064 nm | 0.3901 | 0.4399 | 0.3885 | 0.4380 | 0.3867 | 0.6902 | 0.6090 |
| d24 (yyz) | static | -0.4324 | -0.5045 | -0.4606 | -0.5050 | -0.4611 | -1.0081 | -0.9205 |
| d24 (yyz) | 1550 nm | -0.5316 | -0.6171 | -0.5645 | -0.6177 | -0.5652 | -1.0405 | -0.9506 |
| d24 (yyz) | 1064 nm | -0.5917 | -0.6851 | -0.6274 | -0.6858 | -0.6281 | -1.0789 | -0.9862 |
| d31 (zxx) | static | 0.3116 | 0.4542 | 0.3531 | 0.4569 | 0.3557 | 0.9121 | 0.7102 |
| d31 (zxx) | 1550 nm | 0.3778 | 0.5457 | 0.4256 | 0.5490 | 0.4289 | 0.9374 | 0.7303 |
| d31 (zxx) | 1064 nm | 0.4173 | 0.6002 | 0.4688 | 0.6039 | 0.4725 | 0.9672 | 0.7540 |
| d32 (zyy) | static | -0.4288 | -0.4968 | -0.4144 | -0.4958 | -0.4134 | -0.9897 | -0.8252 |
| d32 (zyy) | 1550 nm | -0.5288 | -0.6095 | -0.5115 | -0.6083 | -0.5102 | -1.0226 | -0.8538 |
| d32 (zyy) | 1064 nm | -0.5898 | -0.6780 | -0.5707 | -0.6766 | -0.5693 | -1.0615 | -0.8878 |
| d33 (zzz) | static | -0.1090 | -0.0625 | -0.0849 | -0.0625 | -0.0849 | -0.1247 | -0.1694 |
| d33 (zzz) | 1550 nm | -0.1401 | -0.0838 | -0.1106 | -0.0838 | -0.1106 | -0.1323 | -0.1782 |
| d33 (zzz) | 1064 nm | -0.1600 | -0.0979 | -0.1273 | -0.0979 | -0.1273 | -0.1417 | -0.1889 |
| d36_t | static | 0.3702 | 0.4755 | 0.3837 | 0.4763 | 0.3846 | 0.9509 | 0.7677 |
| d36_t | 1550 nm | 0.4533 | 0.5776 | 0.4686 | 0.5786 | 0.4696 | 0.9800 | 0.7921 |
| d36_t | 1064 nm | 0.5035 | 0.6391 | 0.5197 | 0.6402 | 0.5209 | 1.0143 | 0.8209 |
| d14_t | static | 0.3607 | 0.4148 | 0.3738 | 0.4144 | 0.3734 | 0.8272 | 0.7453 |
| d14_t | 1550 nm | 0.4419 | 0.5069 | 0.4575 | 0.5064 | 0.4570 | 0.8535 | 0.7693 |
| d14_t | 1064 nm | 0.4909 | 0.5625 | 0.5080 | 0.5619 | 0.5074 | 0.8845 | 0.7976 |

**Factor f = F/T at 160 and 240 bands, band change of f and of d, R cross-check** (d change: nlinopt; estimates = production d × f/2, labelled estimates)

| d | point | f 160 | f 240 | f change 160 → 240 | d change 160 → 240 | d change 240 → 440 | .TRUE./nlinopt 160 | .TRUE./nlinopt 240 | estimate: production × f(160)/2 | estimate: production × f(240)/2 |
|---|---|---|---|---|---|---|---|---|---|---|
| d15 (xxz) | static | ×1.9962 | ×1.9962 | -0.00 % | -11.73 % | +0.73 % | ×0.9958 | ×0.9953 | 0.2885 | 0.2885 |
| d15 (xxz) | 1550 nm | ×1.6864 | ×1.6857 | -0.04 % | -11.69 % | +0.51 % | ×0.9958 | ×0.9953 | 0.2970 | 0.2969 |
| d15 (xxz) | 1064 nm | ×1.5757 | ×1.5750 | -0.05 % | -11.67 % | +0.41 % | ×0.9958 | ×0.9953 | 0.3074 | 0.3072 |
| d24 (yyz) | static | ×1.9962 | ×1.9961 | -0.00 % | -8.70 % | -6.13 % | ×1.0010 | ×1.0011 | -0.4316 | -0.4316 |
| d24 (yyz) | 1550 nm | ×1.6845 | ×1.6819 | -0.15 % | -8.51 % | -5.84 % | ×1.0010 | ×1.0011 | -0.4477 | -0.4470 |
| d24 (yyz) | 1064 nm | ×1.5732 | ×1.5700 | -0.20 % | -8.42 % | -5.69 % | ×1.0010 | ×1.0011 | -0.4654 | -0.4645 |
| d31 (zxx) | static | ×1.9965 | ×1.9964 | -0.00 % | -22.26 % | -11.75 % | ×1.0059 | ×1.0076 | 0.3110 | 0.3110 |
| d31 (zxx) | 1550 nm | ×1.7074 | ×1.7027 | -0.28 % | -22.00 % | -11.25 % | ×1.0060 | ×1.0077 | 0.3225 | 0.3216 |
| d31 (zxx) | 1064 nm | ×1.6016 | ×1.5958 | -0.36 % | -21.89 % | -10.98 % | ×1.0061 | ×1.0078 | 0.3342 | 0.3330 |
| d32 (zyy) | static | ×1.9961 | ×1.9960 | -0.01 % | -16.59 % | +3.48 % | ×0.9979 | ×0.9975 | -0.4280 | -0.4280 |
| d32 (zyy) | 1550 nm | ×1.6811 | ×1.6733 | -0.46 % | -16.08 % | +3.38 % | ×0.9979 | ×0.9976 | -0.4445 | -0.4424 |
| d32 (zyy) | 1064 nm | ×1.5689 | ×1.5594 | -0.60 % | -15.83 % | +3.34 % | ×0.9979 | ×0.9976 | -0.4626 | -0.4598 |
| d33 (zzz) | static | ×1.9945 | ×1.9950 | +0.03 % | +35.79 % | +28.45 % | ×1.0000 | ×1.0000 | -0.1087 | -0.1088 |
| d33 (zzz) | 1550 nm | ×1.5786 | ×1.6106 | +2.03 % | +31.96 % | +26.64 % | ×1.0000 | ×1.0000 | -0.1106 | -0.1128 |
| d33 (zzz) | 1064 nm | ×1.4473 | ×1.4839 | +2.53 % | +30.03 % | +25.70 % | ×1.0000 | ×1.0000 | -0.1158 | -0.1187 |
| d36_t | static | ×1.9963 | ×1.9962 | -0.01 % | -19.30 % | -3.53 % | ×1.0017 | ×1.0022 | 0.3695 | 0.3695 |
| d36_t | 1550 nm | ×1.6936 | ×1.6867 | -0.40 % | -18.88 % | -3.26 % | ×1.0018 | ×1.0022 | 0.3838 | 0.3823 |
| d36_t | 1064 nm | ×1.5843 | ×1.5759 | -0.53 % | -18.68 % | -3.12 % | ×1.0018 | ×1.0022 | 0.3989 | 0.3968 |
| d14_t | static | ×1.9962 | ×1.9961 | -0.00 % | -9.89 % | -3.49 % | ×0.9990 | ×0.9989 | 0.3600 | 0.3600 |
| d14_t | 1550 nm | ×1.6852 | ×1.6834 | -0.11 % | -9.76 % | -3.41 % | ×0.9990 | ×0.9989 | 0.3723 | 0.3719 |
| d14_t | 1064 nm | ×1.5742 | ×1.5719 | -0.14 % | -9.69 % | -3.36 % | ×0.9990 | ×0.9989 | 0.3864 | 0.3858 |

**Factor of the d36- and d14-equivalents, KDP_a vs KDP_c at the same nband_sum (HSE scissor of each model; KDP_c from `kdpc_compare_all.json`)**

| quantity (KDP_a / KDP_c) | point | f KDP_a 160 | f KDP_c 160 | f_a/f_c 160 | f KDP_a 240 | f KDP_c 240 | f_a/f_c 240 | production d KDP_a / KDP_c (ratio) | estimate d KDP_a / KDP_c, f(240)/2 (ratio) |
|---|---|---|---|---|---|---|---|---|---|
| d36_t / zxy (d36) | static | ×1.9963 | ×1.9962 | 1.0000 | ×1.9962 | ×1.9961 | 1.0000 | 0.3702 / 0.4273 (0.8664) | 0.3695 / 0.4264 (0.8665) |
| d36_t / zxy (d36) | 1550 nm | ×1.6936 | ×1.6901 | 1.0021 | ×1.6867 | ×1.6819 | 1.0028 | 0.4533 / 0.5249 (0.8635) | 0.3823 / 0.4414 (0.8659) |
| d36_t / zxy (d36) | 1064 nm | ×1.5843 | ×1.5799 | 1.0028 | ×1.5759 | ×1.5700 | 1.0038 | 0.5035 / 0.5843 (0.8618) | 0.3968 / 0.4587 (0.8650) |
| d14_t / xyz (d14) | static | ×1.9962 | ×1.9961 | 1.0000 | ×1.9961 | ×1.9961 | 1.0000 | 0.3607 / 0.4170 (0.8650) | 0.3600 / 0.4162 (0.8650) |
| d14_t / xyz (d14) | 1550 nm | ×1.6852 | ×1.6814 | 1.0023 | ×1.6834 | ×1.6800 | 1.0020 | 0.4419 / 0.5125 (0.8622) | 0.3719 / 0.4305 (0.8639) |
| d14_t / xyz (d14) | 1064 nm | ×1.5742 | ×1.5693 | 1.0031 | ×1.5719 | ×1.5677 | 1.0027 | 0.4909 / 0.5704 (0.8606) | 0.3858 / 0.4471 (0.8629) |

**Kleinman pairs at the lowest omega (0.008163 eV), Re d in pm/V** (Kleinman symmetry, exact for a lossless static chi(2), requires d15 = d31 and d24 = d32; spread = |a - b| / max(|a|, |b|), as optic_analysis.py)

| pair | run | first | second | spread |
|---|---|---|---|---|
| d15 (xxz) / d31 (zxx) | hse nlinopt 440 | 0.2890 | 0.3116 | 7.2 % |
| d15 (xxz) / d31 (zxx) | hse nonlin2 T 160 | 0.3237 | 0.4569 | 29.1 % |
| d15 (xxz) / d31 (zxx) | hse nonlin2 F 160 | 0.6462 | 0.9121 | 29.2 % |
| d15 (xxz) / d31 (zxx) | hse nonlin2 T 240 | 0.2856 | 0.3557 | 19.7 % |
| d15 (xxz) / d31 (zxx) | hse nonlin2 F 240 | 0.5701 | 0.7102 | 19.7 % |
| d24 (yyz) / d32 (zyy) | hse nlinopt 440 | -0.4324 | -0.4288 | 0.8 % |
| d24 (yyz) / d32 (zyy) | hse nonlin2 T 160 | -0.5050 | -0.4958 | 1.8 % |
| d24 (yyz) / d32 (zyy) | hse nonlin2 F 160 | -1.0081 | -0.9897 | 1.8 % |
| d24 (yyz) / d32 (zyy) | hse nonlin2 T 240 | -0.4611 | -0.4134 | 10.4 % |
| d24 (yyz) / d32 (zyy) | hse nonlin2 F 240 | -0.9205 | -0.8252 | 10.4 % |

- **nonlin2 R = nlinopt** within 0.1-0.8 % for d15, d24, d31 and d32 and to 1e-4 for d33 at the three points
  (d36_t × 1.0017-1.0022, d14_t × 0.9989-0.9990) at both band counts, and within 0.18-0.98 % of the spectrum maximum
  over the whole spectrum (`kdpa_spectrum_diffs.txt`; KDP_c 0.3-0.7 %). As for KDP_c, `.FALSE.`/`.TRUE.` at the same nband_sum isolates
  the AR terms.
- **Static limit:** f = 2 within 0.2-0.3 % for every component at both band counts, as for KDP_c and AlP.
- **Finite frequency:** the factor falls with ħω as for KDP_c (`kdpa_factor_curves.txt`, d24 at 160 bands: 1.996 at
  0.008 eV, 1.684 at 0.8, 1.573 at 1.165, 1.374 at 2.0, 1.144 at 3.5 eV; at 240 bands 1.996, 1.570 at 1.165, 1.141 at
  3.5 eV). d33, the smallest and most dispersive component, falls fastest (1.447 / 1.484 at 1064 nm, 160 / 240 bands).
- **Band convergence of the factor (160 → 240 bands):** static ≤ 0.03 %; at 1550 / 1064 nm d15 −0.04 / −0.05 %, d24
  −0.15 / −0.20 %, d31 −0.28 / −0.36 %, d32 −0.46 / −0.60 %, d36_t −0.40 / −0.53 %, d14_t −0.11 / −0.14 %, while d
  (nlinopt) moves by −8 to −22 % (d36_t −18.7 % at 1064 nm). This matches KDP_c (d36 −0.49 / −0.63 %, d14 −0.08 /
  −0.10 %). From 240 to 440 bands d36_t and d14_t move by only −3.1 to −3.5 %, so the 240-band factors of these two
  quantities are expected within ~0.1-0.2 % of the 440-band ones (extrapolation, not measured). d33 is the exception:
  its factor moves +2.0 / +2.5 % and its d is still changing by +26-28 % from 240 to 440 bands, so the d33 factor is
  not band-converged (|d33| ≈ 0.11-0.16 pm/V; it does not enter d36_t or d14_t).
- **KDP_a vs KDP_c:** the d36- and d14-equivalent factors agree within 0.4 % at 1064 nm (0.3 % at 1550 nm) at the same
  nband_sum: d36 × 1.0038 / 1.0028 and d14 × 1.0027 / 1.0031 at 240 / 160 bands. KDP_a's optic gap is only 0.02 eV larger (ABINIT PBE gap + scissor: 7.6139 vs 7.5945 eV); by KDP_c's
  scissor sensitivity (−0.9 % for −0.47 eV, section 5, item 4) that accounts for ≈ 0.04 % of the difference, so the rest is
  band-structure detail of the two models. For the salts' ratios to KDP at 1064 nm (which change by f_salt/f_KDP),
  the two KDP references therefore move together: the KDP_a/KDP_c d36 ratio at 1064 nm goes from 0.8618 (production)
  to an estimated 0.8650 (both 240-band factors; 0.8642 with both 160-band factors).
- **Kleinman spread (PLAN 6.3 criterion; the salts' summary.csv rows `Kleinman_spread_lowest_omega_production` call it
  open pending D5; KDP_a's production value, 7.2 % for d15/d31, is in its `optic_hse_analysis`):** the AR terms do
  not change it. d15/d31 differ by 29.1 % (R) and 29.2 % (R+AR) at 160 bands and 19.7 % (both) at 240; d24/d32 by
  1.8 % (both) at 160 and 10.4 % (both) at 240, because the static factor is the same ≈ 2 for every component. The
  production 7.2 % (440 bands) is therefore not caused by the missing AR terms; its change with nband_sum (d15/d31
  29.1 → 19.7 → 7.2 %, d24/d32 1.8 → 10.4 → 0.8 %) points to the truncated band sum (inference).
- **Estimates (production d × f/2, f at 240 bands; labelled estimates, not results):** d36_t 0.3695 / 0.3823 /
  0.3968 pm/V (static / 1550 / 1064 nm; production 0.3702 / 0.4533 / 0.5035; with the 160-band f 0.3989 at 1064 nm),
  d14_t 0.3600 / 0.3719 / 0.3858. The static estimates equal production within 0.2 %, as the normalisation result
  requires.

### 9.3 What is uncertain

- **Band convergence of the factor beyond 240 bands** is extrapolated, not measured (9.2): ~0.1-0.2 % expected for
  d36_t and d14_t; d33 not converged. A 440-band `nonlin2 .FALSE.` run would cost ≈ (440/240)³ × 40 min ≈ 4 h per
  component on msi (est.).
- The estimates rest on the AlP normalisation result (`normalisation/RESULT.md`).
- KDP_c's 440-band factor check (`optic_hse_arF_zxy`, section 8) is not part of this comparison.

### 9.4 Files

- `make_kdpa_inputs.py`; `inputs/KDP_a_Fdd2/` (the four inputs, `MD5SUMS.txt`, `diff_vs_production.txt`,
  `diff_vs_production_nb240.txt`, `job_nb{160,240}_{T,F}.json`); `tools/run_optic_msi.sh`, `tools/fetch_kdpa.sh`; `compare_shg.py`, `analyse_kdpa.sh`
  (run on msi in `/data/runs/validation/antiresonant_kdpa/analysis/`, Python of the msi env `py`),
  `make_tables_kdpa.py`; outputs `kdpa_compare.{txt,json}`, `kdpa_spectrum_diffs.txt`, `kdpa_factor_curves.txt`,
  `kdpa_tables.md`.
- `runs/KDP_a_Fdd2/`: `nb{160,240}_{T,F}/` (input, log, all text outputs, `run_meta.txt`, `mem_samples.txt`,
  `time_v.txt`; no `.nc`), `queue/` (job.json, status.json, runner logs), `MD5SUMS.txt` (230 files, equal to msi),
  `ref_in_MD5SUMS.{pi,msi}.txt`.
- msi keeps `/data/runs/validation/antiresonant_kdpa/` (EVK/GSR copies 2.5 GB, `OPTIC.nc` of the four runs, analysis
  copy); not deleted (needs the lead's / Anantha's OK).
