# ABINIT 10.8.3 optic build on msi and first validation (D5 option i), 16 Nov 2026

Approved by Anantha on 16 Nov 2026 (D5 option i: build ABINIT 10.8.3 from source on own hardware and rerun the optic step
with `do_antiresonant = .FALSE.`, result / 2; normalisation in `../optic_antiresonant/normalisation/RESULT.md`).

## Build (msi, x86-64)

- Source: GitHub tag archive `abinit-10.8.3-github.tar.gz`, md5 d4181832857ca095a41c503f560a1981 (same file as the copy
  fetched on piserver on 15 Nov).
- Environment `msi:/data/miniforge3/envs/abinit1083` from conda-forge. The library builds are the same as in the production
  10.0.3 lock (`envs/locks/abinit.lock.txt`): mpich 4.3.0, fftw 3.3.10 mpi_mpich, hdf5 1.14.3 mpi_mpich,
  libnetcdf 4.9.2 mpi_mpich, netcdf-fortran 4.6.1 mpi_mpich, openblas 0.3.29. Added: conda-forge compilers, cmake 4.4.3
  and libxc 6.2.2 (the lock has 4.3.4; optic does not call libxc). The full explicit list with md5 is in
  `build_msi_md5_and_env.txt`.
- CMake, Release, -O2 for Fortran, C and C++ (`cmake_configure_msi.log`). One build-system race was worked around:
  `14_hidewrite/CMakeLists.txt` runs the `make-cppopts-dumper` generator and `mv` as one `execute_process` pipeline, so
  `mv` can run before the file exists. `m_cppopts_dumper.F90` was generated first with the same script; nothing else was
  changed. Only the `optic` target was built (about 10 min, rc 0). Binary md5 c038e3cdad60fb1fe4c3d62fb62951ec.

## Validation 1: AlP (ABINIT tutorial system; inputs and 10.0.3 references from the normalisation test)

Same DDK/EVK and WFK files (`msi:/data/runs/validation/optic_normalisation/k6/chain`), k 6³ × 4 shifts, nband_sum 38,
scissor 0, broadening 0.002 Ha, components 11 (linear) and 123 (SHG, both `nlinopt` and `nonlin2`). The inputs are the
10.0.3 `.TRUE.` input with only the file paths changed, plus `do_antiresonant = .FALSE.` for the F run.

| Comparison (Re χ_xyz over all 999 frequencies) | max |Δ| / max |χ| | first point (ħω = 0.008 eV) |
|---|---|---|
| 10.8.3 `nlinopt` `.TRUE.` vs 10.0.3 `nlinopt` (the production route) | **0** (identical) | 0.516205 vs 0.516205 |
| 10.8.3 Im χ `nlinopt` `.TRUE.` vs 10.0.3 | **0** | 0.014795 vs 0.014795 |
| 10.8.3 `nonlin2` `.TRUE.` vs 10.0.3 `nonlin2` `.TRUE.` | **0** | 0.516207 vs 0.516207 |
| 10.8.3 `nonlin2` `.FALSE.` vs 10.0.3 `nonlin2` `.FALSE.` | **0** | 1.028014 vs 1.028014 |
| 10.8.3 `nlinopt` `.FALSE.` vs 10.0.3 `nonlin2` `.FALSE.` (the new production route vs the reference R+AR) | **6.5e-4** | 1.028377 vs 1.028014 |

- In default mode, 10.8.3 is identical to 10.0.3 to every printed digit. So the archived production outputs stand, and
  so do the reading of the code and the earlier claim that the 10.8.3 default equals 10.0.3.
- The new route (10.8.3 `nlinopt` `.FALSE.`) reproduces the independent R+AR routine to 6.5e-4. That is the size of the
  two routines' different tolerance cuts, as seen for KDP_c in `../optic_antiresonant/RESULT.md`.
- In 10.8.3 `nlinopt`, (R+AR)/R at the first points is 1.9922 / 1.9837 / 1.9753 (ħω 0.008 / 0.016 / 0.024 eV).
- Wall time on 1 msi rank: 29 s for the `.TRUE.` run (linear + `nlinopt` + `nonlin2`) and 2 min 16 s for the `.FALSE.`
  run, which is dominated by `nonlin2 .FALSE.`. Peak RSS 181 MB.

## Validation 2: KDP_c_midH at 160 bands (x86 10.8.3 vs the D5 10.0.3 runs) and MPI rank count

The production KDP_c EVK x/y/z and full-BZ GSR files (`/root/sulfa-nlo-archive/v1_final`, md5 122d285e / df57a115 /
6dffc212 / 44a4420a, the same as the D5 runs) were used, at the HSE scissor 0.0669227 Ha, nband_sum 160, components 123 and 312
(d14 and d36). `v1083_T.in` is the D5 `optic_hse_nb160_T.in` byte for byte. `v1083_Fn.in` differs only in
`do_antiresonant = .FALSE.` and in having no `nonlin2` components, so that run is `nlinopt` with the AR terms, the new production route.
The 10.0.3 references are `../optic_antiresonant/runs/KDP_c_midH/optic_hse_nb160_{T,F}` (piserver, ARM64).

| Comparison | xyz (d14) | zxy (d36) |
|---|---|---|
| `nlinopt` `.TRUE.` Re and Im: 10.8.3 (x86) vs 10.0.3 (ARM) | identical (all printed digits) | identical |
| `nonlin2` `.TRUE.`: 10.8.3 vs 10.0.3 | identical | identical |
| new route (10.8.3 `nlinopt .FALSE.`) / 10.0.3 `nonlin2 .FALSE.`, static | 1.00093 | 0.99856 |
| same, at 1550 nm | 1.00090 | 0.99852 |
| same, at 1064 nm | 1.00090 | 0.99851 |
| largest difference over the spectrum (at ħω ≈ 6.6 eV, the resonant region) | 3.1e-3 of max |χ| | 6.7e-3 |
| largest difference for ħω < 3.5 eV (2ħω below the gap) | 9.1e-4 | 1.65e-3 |
| (R+AR)/R from 10.8.3 itself, static / 1550 / 1064 nm (Re F / Re T, linear interpolation in ħω) | 1.9963 / 1.6814 / 1.5694 | 1.9964 / 1.6902 / 1.5800 |

- At the paper's frequencies the two independent R+AR routes agree to 0.09–0.15 %. That is the known tolerance-cut difference
  between `nlinopt` and `nonlin2`, which also shows in their resonant parts (0.1–0.2 %, `../optic_antiresonant/RESULT.md`). The
  10.8.3 factors match the D5 10.0.3 factors (1.5693 / 1.5799 at 1064 nm) to 0.01 %.
- Correction (16 Nov 11:20 IST, found by the piserver ARM64 validation): the first version of this table gave 1.5688 / 1.5794 at
  1064 nm. Those were read at the nearest grid point (ħω 1.16737 eV) instead of 1.16527 eV. Linear interpolation, as
  `scripts/optic_analysis.py` and the D5 tables use, gives 1.5694 / 1.5800 from the same files. Static and 1550 nm are unchanged
  (the grid point there is 0.1 meV away). The production analysis always interpolated, so no production number is affected.
- Below the gap, Im χ of the new route keeps the resonant broadening tail (0.000293 at 0.008 eV, as in R alone), whereas
  `nonlin2 .FALSE.` cancels it (0.000002). That is 0.65 % of Re χ there, so it changes |d| by about 2e-5 relative. Negligible; noted
  because max |d| in `scripts/optic_analysis.py` uses the modulus of the complex d.
- Cost, 1 msi rank: the `.TRUE.` run (`nlinopt` + `nonlin2`, 2 components) took 7 min 26 s; the new route (`nlinopt .FALSE.`, 2 components)
  took 3 min 31 s, about 1.75 min per component, about 2 × `nlinopt .TRUE.` (54 s per component for KDP_a at 160 bands). Peak RSS
  4.80 GB in both, set by reading the EVK files.
- **MPI:** AlP with `.FALSE.` on 2 ranks gives byte-identical output files to 1 rank (15 of 15 files; `AlP_k6/v1083_F_nb38_np2`).

**Verdict: PASS.** The 10.8.3 x86 build reproduces 10.0.3 exactly in default mode. Its R+AR route agrees with the
independent 10.0.3 R+AR routine to ≤ 0.15 % at static, 1550 and 1064 nm, and it is independent of the MPI rank count. True
χ(2) = (10.8.3 `nlinopt .FALSE.`)/2.

## Validation 3 (M1, 16 Nov 2026, msi, 1 rank): plan §3 items (a), (b), (c), (d), (e)

Plan: `reports/PLAN_2026-11-16_decisions.md` §3 (thresholds quoted there). Inputs: `m1/inputs/` (made by
`m1/make_m1_inputs.py` from recorded inputs; md5 in `MD5SUMS.txt`, unified diffs in `DIFFS.txt`). Runs: `m1/run_m1.sh`
via `m1/m1_chain.sh` (one after another, validated binary md5 c038e3cd…, 1 MPI rank, 1 thread), outputs in
`m1/runs/<case>/` (EVK/GSR and the KDP OPTIC.nc files stay on msi:/data/runs/validation/optic1083/m1/runs).
EVK/GSR copies, md5 equal to the archive on both ends (`m1/archive_md5_pi.txt`, `m1/m1_msi_md5.txt`): KDP_c and KDP_a
from `/root/sulfa-nlo-archive/v1_final`, SA_ClO4 from `r1_c3rit_final` (= msi SA_ClO4_nbscan), SA_H2PO4 from
`rit-final-20261114/r3-final-20261115` (copied to msi today: 1b08abc2 / f150d243 / 7333907e / 6fcb9cff).
Comparisons: `m1/compare_m1.py` (msi py env; JSON `m1/m1_compare_*.json`).

| Item | Verdict | In one line |
|---|---|---|
| (a) default route vs 10.0.3 | values PASS; energy limit not met for linopt | χ identical to every printed digit, linopt ≤ 1.3e-7 of max, d identical; energy column 1 ulp (CODATA 2018 Ha→eV): ChiTot 1e-6 eV (within 2e-6), linopt up to 1e-5 eV (es15.6) |
| (b) (R+AR) vs 10.0.3 nonlin2 | FAIL on one limit, one component | f within ≤ 0.015 % (limit 0.3 %), below gap ≤ 0.15 % (1 %), t(F)/t(T) 1.85–1.90 (2.1); Re χ within 0.5 % except KDP_a d31 −0.59 % = the 10.0.3 nlinopt-vs-nonlin2 resonant offset (−0.59 to −0.61 %) |
| (c) ABINIT optic tests | PASS | v7 t48 17/17, t49 17/17, toptic_2 3/3 (with its `-easy`) |
| (d) point groups 2 and m | PASS | R vs archive ≤ 4.8e-7 of max; static \|(R+AR) − 2R\| ≤ 0.21 % of max; chi_scale static d ≤ 0.21 % of max\|d\| |
| (e) MPI ranks | PASS on msi (AlP); salt repeat not possible | optic holds pmat and the EVK arrays in full on every rank: 2 ranks need ~13.3 GB for a salt |

**One property of 10.8.3 seen in every comparison:** the energy column differs from 10.0.3 by one unit in the last
printed digit in about half of the rows (ChiTot f15.6: 1e-6 eV; linopt es15.6: up to 1e-5 eV at the top of the grid,
relative ≤ 1e-6). 10.8.3 converts Ha to eV with the CODATA 2018 value (27.211386246 vs 10.0.3's 2 × 13.60569172 =
27.21138344, +1.03e-7 relative). The χ values themselves are identical, and so is optic_analysis.py's d.

### (a) default route (`.TRUE.`/absent) vs archived 10.0.3

| Case | Files | Value columns | Energy column | optic_analysis d | Time |
|---|---|---|---|---|---|
| KDP_c production 440-band `optic_hse.in` (EVK names; lin 11,33; nonlin 123,312) vs `results/stage3/KDP_c_midH/production` (10.0.3) | 2 linopt + 4 ChiTot | ChiTot: all 1332 rows identical. linopt: 9296 of 9324 rows identical, 28 differ by 1 in the last digit (≤ 1.3e-7 of the file maximum) | ChiTot ≤ 1e-6 eV; linopt ≤ 1e-5 eV (1 ulp of es15.6, relative ≤ 9.9e-7) | d14, d36 at static / 1550 / 1064 nm identical (0.417027 / 0.512505 / 0.570442 and 0.427272 / 0.524920 / 0.584298 pm/V; rel. diff 0) | linopt + EVK read + 123: 840 s; 312: 400 s; wall 20 min 39 s; max RSS 4.80 GB |
| KDP_a `optic_kdpa_hse_nb160_T.in` byte for byte (nlinopt + nonlin2 `.TRUE.`, 5 components) vs the D5 10.0.3 msi run | 20 (ChiTot, ChiSHGTot Re/Im) | all identical | ≤ 1e-6 eV | – | nlinopt 56–59 s per component; wall 18 min 35 s (10.0.3: 19 min 27 s); max RSS 4.80 GB |

**Verdict (a): values PASS** (every χ and linopt value within 1e-6 of its file maximum; ChiTot identical to every
printed digit; d identical, limit 1e-5). **Energy limit 2e-6 eV: met by every ChiTot file, formally not met by the
linopt files** (1e-5 eV = one unit of the last printed digit of es15.6 at 10–117 eV, from the CODATA 2018 Ha→eV value).
A print-format effect, not a numerical difference; whether the 2e-6 eV limit was meant for linopt is the lead's call.

### (b) 10.8.3 `nlinopt .FALSE.` (R+AR) vs 10.0.3 `nonlin2 .FALSE.` (R+AR)

f = F/T: F = 10.8.3 nlinopt `.FALSE.`, T = 10.8.3 nlinopt `.TRUE.` (b1: its own twin; b2: the (a) KDP_a run; b3: the
312 component of the (a) KDP_c run). Reference f = 10.0.3 nonlin2 F / nonlin2 T (`../optic_antiresonant/kdpc_compare_all.json`,
`kdpa_compare.json`). "Below gap" = max |Δ Re χ| for 2ħω below the optic gap (KDP_c: ħω < 3.797 eV) over the spectrum
maximum. The 10.0.3 offset column is diagnostic only: the resonant parts of the two 10.0.3 routines (nlinopt `.TRUE.`
vs nonlin2 `.TRUE.`, same EVK and version) already differ by that much (their tolerance cuts).

| Case | d | Re χ 10.8.3 F / 10.0.3 nonlin2 F − 1 (static / 1550 / 1064 nm) | 10.0.3 R_nlinopt / R_nonlin2 − 1 | Below gap | f 10.8.3 | f 10.0.3 | f diff | t(F)/t(T) |
|---|---|---|---|---|---|---|---|---|
| b1 KDP_c 240 bands | d14 | +0.100 / +0.098 / +0.097 % | +0.093 / +0.094 / +0.094 % | 0.019 % | 1.9962 / 1.6801 / 1.5677 | 1.9961 / 1.6800 / 1.5677 | ≤ 0.007 % | 1.90 |
| | d36 | −0.178 / −0.181 / −0.183 % | −0.185 / −0.188 / −0.189 % | 0.044 % | 1.9963 / 1.6821 / 1.5701 | 1.9961 / 1.6819 / 1.5700 | ≤ 0.007 % | |
| b2 KDP_a 160 bands | d15 | +0.424 / +0.422 / +0.423 % | +0.417 / +0.419 / +0.421 % | 0.095 % | 1.9963 / 1.6864 / 1.5757 | 1.9962 / 1.6864 / 1.5757 | ≤ 0.007 % | 1.85 |
| | d24 | −0.096 / −0.099 / −0.101 % | −0.104 % | 0.028 % | 1.9963 / 1.6846 / 1.5733 | 1.9962 / 1.6845 / 1.5732 | ≤ 0.007 % | |
| | **d31** | **−0.581 / −0.587 / −0.592 %** | −0.588 / −0.600 / −0.607 % | 0.148 % | 1.9966 / 1.7076 / 1.6019 | 1.9965 / 1.7074 / 1.6016 | ≤ 0.015 % | |
| | d32 | +0.213 / +0.211 / +0.210 % | +0.206 / +0.205 / +0.206 % | 0.053 % | 1.9963 / 1.6811 / 1.5689 | 1.9961 / 1.6811 / 1.5689 | ≤ 0.007 % | |
| | d33 | +0.013 / +0.007 / +0.005 % | 0.000 % | 0.000 % | 1.9947 / 1.5787 / 1.4473 | 1.9945 / 1.5786 / 1.4473 | ≤ 0.014 % | |
| | d36_t | – | – | – | 1.9964 / 1.6937 / 1.5844 | 1.9963 / 1.6936 / 1.5843 | ≤ 0.007 % | |
| | d14_t | – | – | – | 1.9963 / 1.6853 / 1.5742 | 1.9962 / 1.6852 / 1.5742 | ≤ 0.007 % | |
| b3 KDP_c 440 bands vs P2 `optic_hse_arF_zxy` | d36 | −0.184 / −0.187 / −0.189 % | −0.191 / −0.194 / −0.195 % | 0.044 % | 1.9962 / 1.6794 / 1.5667 | 1.9961 / 1.6792 / 1.5666 | ≤ 0.008 % | 1.86 |

Times: b1 F 460 s / T 242 s (2 components, 240 bands); b2 F 105 s per component vs T 56–59 s; b3 F 743 s (1
component, 440 bands, incl. the EVK read) vs T 400 s; max RSS 4.80 GB in all.

**Verdict (b): FAIL on one written limit, for one component.** Every f agrees with 10.0.3 to ≤ 0.015 % (limit 0.3 %),
every below-gap difference is ≤ 0.15 % (limit 1 %), t(F)/t(T) = 1.85–1.90 (limit 2.1), and Re χ agrees within 0.5 %
for 9 of the 10 component cases. **KDP_a d31 (zxx) differs by −0.58 to −0.59 % (limit 0.5 %).** That is the
pre-existing offset between the two 10.0.3 routines' resonant parts for this component (−0.59 to −0.61 %, both 10.0.3,
same EVK); with it removed, 10.8.3 and 10.0.3 R+AR agree to ≤ 0.015 % for every component of b1–b3. So the build is
not the cause, but the limit as written is not met, and changing it is not mine to decide.

### (c) ABINIT's own optic tests

Runnable, but not with the optic binary alone: each test chain starts with an abinit step (v7 t47; tutorespfn
toptic_1) that makes the WFK and DDK files, and the msi 10.8.3 build has only the optic target. As planned, that step ran
with the validated 10.0.3 abinit (env `abinit`, 1 rank; etotal −8.55242337 Ha for t47 and −10.9889406 Ha for toptic_1,
equal to the references), then optic 10.8.3 on the 10.8.3 inputs, and, as the control, optic 10.0.3 on the 10.0.3
inputs (tag 10.0.3 from raw.githubusercontent.com) with the same abinit files. Script `m1/run_c.sh`, comparison
`m1/compare_c.py` (fldiff rule: a line fails when a value is off by more than tolabs and tolrel; ≤ tolnlines failing
lines; `fld_options = -easy` applied as ABINIT's testsuite.py does, tolerance 1.01e-5), results `m1/c_tests/`.

| Test (TEST_INFO tolerances) | optic 10.8.3 vs 10.8.3 references | control: optic 10.0.3 vs 10.0.3 references |
|---|---|---|
| v7 t48 (GaAs, `do_antiresonant .FALSE.`, 1WF route; 17 files: linopt, Chi, ChiEO, ChiSHG incl. ChiTotRe tolabs 1.1e-3 / tolrel 2e-7 / tolnlines 5 and ChiSHGTotRe 1.1e-7) | 17/17 PASS, 0 failing lines in every file; largest deviations ChiIm 6.1e-7, ChiSHGIm 5.0e-6 relative | 17/17 PASS; ChiIm 9.0e-7, ChiSHGIm 1.0e-5 |
| v7 t49 (the same with the EVK files) | 17/17 PASS | 17/17 PASS |
| tutorespfn toptic_2 (linopt exact with `-easy`; ChiTotRe/Im 7e-4 / 4e-4) | 3/3 PASS. Without `-easy`, linopt has 2927 lines off by ≤ 9.9e-7 relative: the energy column (CODATA 2018 Ha→eV); the 10.8.3 tree's toptic_2 linopt reference is still the unchanged 10.0.3 file (same md5 b6e62e43…) | 3/3 PASS, linopt byte-identical |

**Verdict (c): PASS** (every file within its TEST_INFO tolerances; 10.8.3 deviations ≤ the 10.0.3 control's in t48).

### (d) point groups m and 2: R part, (R+AR) − 2R, chi_scale

`.FALSE.` runs at the archived US scissors, nband_sum 253, the symmetry-allowed components only (point group from gs.abi
via optic_analysis.py: SA_ClO4 2 (P2_1, y unique) 123,112,211,222,233,213,323,312; SA_H2PO4 m (Pc)
111,122,133,113,223,212,311,322,333,313) plus the 6 linear components. R = OPTIC.nc `shg_chi2tot` against column 2 of
the archived 10.0.3 nbs253 ChiTotRe/Im (`results/stage3/<ID>/production/optic_hse_nbs253_*`); R + AR = OPTIC.nc
`shg_chi2full` (the ChiTotRe/Im files equal it within 4e-7 of max: optic_analysis.py's OPTIC.nc check); static = the
first text-grid point (0.008163 eV). chi_scale check: optic_analysis.py static Re d_il of the run (route (R+AR)/2,
chi_scale 0.5, version read from the log) against the archived 10.0.3 nbs253 analysis (route R, all 18 components), over
all 18 Voigt d_il (in the new run the forbidden ones are 0 by symmetry; the archive computed them).

| Check (limit) | SA_ClO4, point group 2, 8 components | SA_H2PO4, point group m, 10 components |
|---|---|---|
| R vs archived 10.0.3 ChiTotRe/Im (≤ 1e-6 of each file's max) | worst 4.8e-7 (16 files) | worst 4.1e-7 (20 files; archive = 1WF route, here EVK route) |
| static (R+AR)/R per component | 123 1.9955, 112 1.9968, 211 1.9971, 222 2.0072, 233 1.9888, 213 1.9946, 323 1.9867, 312 1.9971 | 111 1.9958, 122 1.9956, 133 1.9959, 113 1.9958, 223 1.9979, 212 1.9952, 311 1.9941, 322 1.9981, 333 1.9899, 313 1.9921 |
| static \|(R+AR) − 2R\| (≤ 0.4 % of max \|2R\|, every component incl. 111/112/211/222) | worst 0.205 % (323); 112 0.107 %, 211 0.145 %, 222 0.040 % | worst 0.208 % (111) |
| chi_scale: static Re d_il, (R+AR)/2 route vs archive (≤ 0.4 % of max \|d\|, all 18 incl. the 112/211 Voigt d16/d21) | worst 0.205 % (d34); e.g. d21 0.32131 vs 0.32177, d16 −0.21284 vs −0.21318 pm/V; max \|d\| 0.3218 | worst 0.208 % (d11: −0.70512 vs −0.70659 pm/V); max \|d\| 0.7066 |
| subset check: the 10 (8) forbidden components in the 18-component archive | 0 at the static point (forbidden_computed_max_rel 0) | 0 |
| ChiTot files vs OPTIC.nc shg_chi2full (optic_analysis.py) | ≤ 4.0e-7 | ≤ 3.8e-7 |
| linopt vs archive (bonus: the first rerun keeps the linear part) | values ≤ 1.3e-7 of max (17–22 rows per file 1 ulp); energies 1 ulp (CODATA) | values ≤ 1.7e-7 of max; energies 1 ulp |
| wall, max RSS (1 rank) | 26 min 0 s; 6.64 GB, ~1.8 GB of swap at the EVK read (K 84, M 1116) | 23 min 33 s; 6.67 GB, ~0.5 GB of swap (K 63, M 1116) |

**Verdict (d): PASS** for both point groups on all three written criteria, and the 8-component SA_ClO4 subset is
confirmed. Note for planning: the measured peak is 6.6–6.7 GB per rank for M = 1116, below the 10 GB estimate
(96 B·M²·K); the swap absorbs the difference on msi.

### (e) MPI rank count

**Not run for a salt: memory does not allow it on msi.** optic allocates `pmat(mband, mband, nkpt, 3)` and reads the three
EVK arrays in full on every rank (`src/98_main/optic.F90` l.671; the k-points are not distributed in memory), so 2 ranks
need ~2 × 6.6–6.7 GB = 13.3 GB for either salt (measured 1-rank peaks above), more than msi's 7.0 GiB RAM + 4 GiB swap.
The msi (e) evidence stays the AlP `.FALSE.` run, 1 vs 2 ranks, 15 of 15 files byte-identical (validation 2); the
piserver ARM64 build is also 1 vs 2 ranks byte-identical for its SHG files (`RESULT_piserver_arm64.md`). A salt 1 vs 2
(or 4) rank check fits only on a VM with ≥ 2 × 7 GB free, e.g. S1-8's c2d-highmem-8 (the plan's KDP_a 1 vs 4 ranks
check there). **Verdict (e) on msi: PASS as defined in the plan (AlP); salt repeat not possible here.**

### Lead's decision (16 Nov ~12:00 IST)

Taken under Anantha's approval of the plan (16 Nov: "go fully as per your recommendation"). The two formally missed limits
are **accepted as build-neutral**, and the M1 gate is passed. The measured results above are unchanged.
- **(a) linopt energy column:** it differs from 10.0.3 by one unit in the last printed digit (es15.6). 10.8.3 converts Ha
  to eV with the CODATA 2018 value, 27.211386246 against 10.0.3's 27.21138344, which is +1.03e-7 relative. The value
  columns meet the limit: ChiTot is identical to every printed digit, linopt is within 1.3e-7 of the file maximum, and d
  is identical. The ChiTot energies agree within 1e-6 eV. This is a print-format and constant effect, not a numerical
  difference in χ.
- **(b) KDP_a d31:** Re χ(R+AR) differs from 10.0.3 `nonlin2 .FALSE.` by −0.58 to −0.59 % (static, 1550, 1064 nm), just
  outside the 0.5 % limit. 10.0.3's own `nlinopt` and `nonlin2` resonant parts already differ by −0.59 to −0.61 % for d31
  (same EVK, same version). With that pre-existing offset removed, every component of b1–b3 agrees to ≤ 0.015 %, and
  f = F/T agrees with 10.0.3 within 0.015 % (limit 0.3 %). The offset comes from the two routines' tolerance cuts, not
  from the 10.8.3 build.
- **Consequence:** M5 (SA_ClO4 nbs 253/506/759 at the NC scissor 0.0440294 Ha, 8 point-group-2 components) runs on msi
  (sulfa-queue chain `AR1083-SA_ClO4-nbs{253,506,759}`). M2/M3 (KDP_c and KDP_a) run on piserver with the ARM64 build, at
  most 2 one-rank runs at once (`vm/ar1083_piserver.sh`). Their inputs were regenerated with
  `scripts/make_ar1083_inputs.py m2|m3 --allowed-subsets`: KDP_c −42m 123, 213, 312; KDP_a mm2 113, 223, 311, 322, 333,
  the exact point-group-allowed sets. The per-rerun checks of plan §3 still apply to every rerun: static R+AR − 2R within
  0.4 % of the largest 2R, and R against the archive where the scissor is unchanged.

## Still to do before production reruns

- Done: the salts' point groups (m, 2), validation 3 (d) PASS. Still open: the per-rerun R-vs-archive check (every
  rerun, plan §3).
- Done 16 Nov: `scripts/optic_analysis.py` applies chi_scale 0.5 exactly when the optic input has `do_antiresonant =
  .FALSE.` and the log shows optic >= 10.4 with the nlinopt line (route "(R+AR)/2"; stops on ambiguous cases); tests
  `scripts/tests/test_optic_analysis_scale.py` (15 pass on msi, incl. KDP_c nb160 T vs Fn).
- **M1 gate (plan: (a), (b), (d), (e) must pass before 10.8.3 reruns): (b) fails its written 0.5 % limit for KDP_a d31
  (−0.59 %, the 10.0.3 routines' own offset) and (a) its 2e-6 eV energy limit for linopt (1 ulp, CODATA); (d), (c) and
  (e, AlP) pass. So M5 (SA_ClO4 nbs 253/506/759 at the NC scissor) and M2/M3 are prepared and staged on msi
  (`/data/runs/ar1083`, inputs `results/stage3/*/production_ar1083`, `expedge_ar1083`, `results/conv_ar1083`; jobs
  `m1/staged_jobs/`) but not submitted, pending the lead's decision on those two limits.** Decided 16 Nov ~12:00 IST:
  both limits accepted as build-neutral (Validation 3, "Lead's decision"). M5 was submitted on msi and M2/M3 started on
  piserver at 06:28 UTC.
- ARM64 build on piserver: done and validated, **PASS** (`RESULT_piserver_arm64.md`, binary md5 f311c739…). Its SHG output
  files are byte-identical to msi's x86 10.8.3 for KDP_c at 160 bands (T 28/28, Fn 14/14) and AlP (all SHG files). One
  linear-optics value in AlP `linopt.out` differs in the last printed digit (1.2e-7 relative). 1 vs 2 ranks: the SHG files are
  byte-identical. Because the outputs are identical, the msi M1 checks at 240/440 bands carry over. piserver may run the 10.8.3
  optic reruns under the same per-rerun R-vs-archive check as msi.
- msi build copy on s2 (t2d-standard-4, AMD EPYC 7B13), sulfa-queue job OPT1083CHK-s2, 18 Nov 06:42–07:17 UTC: **PASS**
  (`RESULT_s2_t2d.md`; binary md5 c038e3cd = msi = s1). 171/171 output files byte-identical to msi: AlP k6 `.TRUE.`
  15/15 and `.FALSE.` 15/15, KDP_c nb160_T 28/28 and _Fn 14/14, KDP_a nb160 `.FALSE.` 35/35; (e) AlP 4 ranks, KDP_c and
  KDP_a 2 ranks vs msi 1 rank all byte-identical. s2 may run the lane-2 10.8.3 optic reruns under the per-rerun checks.
