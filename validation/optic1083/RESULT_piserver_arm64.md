# ABINIT 10.8.3 optic, ARM64 build on piserver: validation (plan item P5), 16 Nov 2026

Plan item P5 in `reports/PLAN_2026-11-16_decisions.md`: the piserver ARM64 build must pass the same two checks as the msi
x86 build (`RESULT.md` in this folder) before it produces any number for the paper. All runs, outputs and comparisons are
in `piserver_arm64/` (MD5SUMS there). On piserver: `/data/runs/validation/optic1083_arm64/`.

## Build (piserver, aarch64)

- Source: the same GitHub tag archive as msi, `abinit-10.8.3-github.tar.gz`, md5 d4181832857ca095a41c503f560a1981
  (`piserver:/data/runs/antiresonant/build/dl/`).
- Recipe: as msi. CMake Release with -O2 for Fortran, C and C++. `m_cppopts_dumper.F90` was generated first (same race
  workaround) and only the `optic` target was built (`build_optic_piserver.sh`, `cmake_configure_piserver.log`). The effective
  `optic.dir/flags.make` is the same on both machines: `-O2 -ffree-line-length-none -fallow-argument-mismatch -fno-backtrace
  -Wno-maybe-uninitialized -fopenmp`, defines `-DHAVE_CONFIG_H -DHAVE_MPI -DNDEBUG -D_FORTIFY_SOURCE=2`. make rc 0 at
  2026-11-16T03:57:47Z. Binary `piserver:/data/runs/antiresonant/build/src/abinit-10.8.3/build/src/98_main/optic`,
  md5 **f311c7393b48ba8027b24797d96d59f2**; its log says "Version 10.8.3 of OPTIC … aarch64_Linux_GNU_14.4.0".
- Environment `piserver:/data/miniforge3/envs/abinit_new` (conda-forge, linux-aarch64). The full explicit list with md5 is in
  `piserver_arm64/build_piserver_md5_and_env.txt`. Versions compared with the msi env `abinit1083`:

| Package | piserver (abinit_new) | msi (abinit1083) |
|---|---|---|
| gcc / gfortran (compilers) | **14.4.0** | 15.3.0 |
| libgfortran / libgcc runtime | 16.2.0 | 16.2.0 |
| mpich | **4.3.1** | 4.3.0 |
| hdf5 (mpi_mpich) | **1.14.6** | 1.14.3 |
| libnetcdf (mpi_mpich) | **4.9.3** | 4.9.2 |
| netcdf-fortran (mpi_mpich) | **4.6.2** | 4.6.1 |
| fftw (mpi_mpich) | 3.3.10 | 3.3.10 |
| libopenblas (pthreads) / libblas, liblapack | 0.3.29 / 3.9.0 openblas | 0.3.29 / 3.9.0 openblas |
| libxc | 6.2.2 | 6.2.2 |
| cmake | 4.5.0 | 4.4.3 |
| libhwloc | 2.12.1 | 2.11.2 |

  The MPI and I/O libraries on piserver (mpich 4.3.1, hdf5 1.14.6, libnetcdf 4.9.3, netcdf-fortran 4.6.2, fftw 3.3.10,
  openblas 0.3.29) match the piserver 10.0.3 env `abinit`, which made the D5 10.0.3 KDP_c references. Both configure
  logs report "netcdf-mpi NOT FOUND" (optic does no parallel netCDF I/O).

## Runs

- Binary used for every run: md5 f311c739… (recorded in each `*.run_meta.txt`); `mpiexec` from the env (MPICH 4.3.1 hydra);
  `OMP_NUM_THREADS=1`. Scripts `piserver_arm64/run_all.sh` and `run_one.sh`. At most 3 ranks at once: KDP_c T and KDP_c Fn
  (1 rank each) side by side, plus AlP T and then AlP F on the third core. AlP F on 2 ranks ran after those two finished, beside KDP_c T.
- AlP inputs: the msi 10.8.3 inputs (md5 e17438df / 87719b78, checked on msi) with only the four file paths changed. The
  DDK/EVK and WFK files were copied from `msi:/data/runs/validation/optic_normalisation/k6/chain` (md5 ee4dd9e1 DS3_WFK,
  38ad6464 / 40c9f87d / 8f9f5569 DS4/5/6_EVK.nc, the same before and after the copy; `AlP_k6/chain/MD5SUMS`).
- KDP_c inputs: `v1083_T.in` and `v1083_Fn.in` byte for byte as on msi (md5 2e88a8fe, the same as the D5 `optic_hse_nb160_T.in`, and
  fbef3021). EVK x/y/z and full-BZ GSR from the D5 area `piserver:/data/runs/antiresonant/KDP_c_midH/ref_in` (symlinks).
  md5 122d285e / df57a115 / 6dffc212 / 44a4420a, checked before the runs (`KDP_c_nb160/inputs_md5_check.txt`: all OK). Nothing was copied from the archive.
- References: msi x86 10.8.3 outputs (`AlP_k6/`, `KDP_c_nb160/` in this folder); 10.0.3 AlP
  (`../optic_antiresonant/normalisation/runs/k6/optic_k6_{T,F}_nb38`); 10.0.3 KDP_c (D5, piserver ARM, conda 10.0.3,
  `../optic_antiresonant/runs/KDP_c_midH/optic_hse_nb160_{T,F}`; the repo copies are identical to the piserver originals, 42/42 files).
- Comparison: `piserver_arm64/compare_arm64.py` (pure Python, run on piserver), output `compare_arm64.txt` / `.json`.
  Definitions as in `RESULT.md`. Column 3 is χ(2) in pm/V and d = χ/2. "Static" is the first grid point (0.008163 eV);
  1550 and 1064 nm are linear interpolations on the ω grid. The spectrum-wide difference is max_ω |a − b| / max_ω |b|.

## Validation 1: AlP (k 6³ × 4 shifts, nband_sum 38, scissor 0, components 11 and 123)

| Comparison (999 frequencies) | Re: max \|Δ\| / max \|χ\| | Im: max \|Δ\| / max \|χ\| | first point Re χ_xyz (ħω = 0.008 eV) |
|---|---|---|---|
| ARM 10.8.3 `nlinopt` `.TRUE.` vs 10.0.3 `nlinopt` | **0** | **0** | 21.622740 vs 21.622740 |
| ARM 10.8.3 `nonlin2` `.TRUE.` vs 10.0.3 `nonlin2` `.TRUE.` | **0** | **0** | 21.622820 vs 21.622820 |
| ARM 10.8.3 `nonlin2` `.FALSE.` vs 10.0.3 `nonlin2` `.FALSE.` | **0** | **0** | 43.061340 vs 43.061340 |
| ARM 10.8.3 `nlinopt` `.FALSE.` vs 10.0.3 `nonlin2` `.FALSE.` | 6.47e-4 | 6.84e-4 | 43.076580 vs 43.061340 (msi: 6.5e-4, same) |
| ARM vs x86 10.8.3, `nlinopt` `.TRUE.` / `nonlin2` `.TRUE.` | **0** / **0** | **0** / **0** | identical |
| ARM vs x86 10.8.3, `nlinopt` `.FALSE.` / `nonlin2` `.FALSE.` | **0** / **0** | **0** / **0** | identical |

- **File by file, ARM vs x86 10.8.3:** 14 of 15 output files are byte-identical, in both the T and the F run (all SHG files).
  The 15th is `linopt.out` (ε_xx). Of its 6993 rows, one differs in the last printed digit: κ at ħω = 0.02449 eV, 8.115812E-05
  (ARM) vs 8.115811E-05 (x86). That is 1.2e-7 of the value and 2.4e-12 of the κ block's maximum. ε itself (Im, Re, |ε|) is identical.
- **ARM 10.8.3 vs 10.0.3, all files:** every value column is identical as printed in all 14 SHG files. Only the energy column
  differs, by 1.0e-6 eV (last printed digit) in some rows, and the header "energy window" in its last digit. In `linopt.out`,
  16 of 6993 value rows differ by one last digit (worst 3.8e-7 of the block maximum, in the absorption-coefficient block). The same
  energy-column and linopt last-digit differences are present between msi x86 10.8.3 and 10.0.3 (2931 linopt rows, 15 value
  rows), so they come from the 10.0.3 → 10.8.3 version change (eV/unit constants), not from the ARM build. The plan's (a) tolerance
  (1e-6 of each file's maximum; energies within 2e-6 eV) is met.
- (R+AR)/R in ARM 10.8.3 `nlinopt` at the first points: 1.9922 / 1.9837 / 1.9753, the same as msi.
- **MPI (`.FALSE.`, 1 vs 2 ranks on ARM):** 14 of 15 files byte-identical (every SHG file). `linopt.out` differs in the same
  single digit as above: the 2-rank ARM `linopt.out` is byte-identical to the msi x86 1-rank file, so the 1-rank ARM run alone rounds
  that one value differently. That fails strict byte identity (msi had 15/15) but meets the plan's fallback, "within the last printed digit".
- Wall time, 1 rank (with 2 other optic runs on the board): T 32.8 s (msi 28.7 s); F 2 min 17 s (msi 2 min 16 s); F on 2 ranks 1 min 9 s.
  Peak RSS 181 MB (msi 181 MB).

## Validation 2: KDP_c_midH, 160 bands, HSE scissor 0.0669227 Ha, components 123 (d14) and 312 (d36)

| Comparison | xyz (d14) | zxy (d36) |
|---|---|---|
| ARM 10.8.3 vs x86 10.8.3, `.TRUE.` run (`nlinopt` + `nonlin2`, 28 files) | **byte-identical (28/28)** | (included) |
| ARM 10.8.3 vs x86 10.8.3, `.FALSE.` run (`nlinopt`, 14 files) | **byte-identical (14/14)** | (included) |
| `nlinopt` `.TRUE.` Re and Im, ARM 10.8.3 vs ARM 10.0.3 (D5) | identical (all printed digits) | identical |
| `nonlin2` `.TRUE.`, ARM 10.8.3 vs ARM 10.0.3 | identical | identical |
| new route (ARM 10.8.3 `nlinopt .FALSE.`) / 10.0.3 `nonlin2 .FALSE.`, static | 1.00093 | 0.99856 |
| same, at 1550 nm | 1.00090 | 0.99852 |
| same, at 1064 nm | 1.00090 | 0.99851 |
| largest Re difference over the spectrum | 3.13e-3 of max \|χ\| (ħω 6.58 eV) | 6.65e-3 (ħω 6.57 eV) |
| largest Re difference for ħω < 3.5 eV | 9.08e-4 | 1.65e-3 |
| ARM / x86 − 1 for `.FALSE.` Re d at static, 1550, 1064 nm | 0, 0, 0 | 0, 0, 0 |
| Re d (pm/V) `.TRUE.` (R) at static / 1550 / 1064 nm | 0.472681 / 0.579588 / 0.644312 | 0.539536 / 0.657302 / 0.728513 |
| true d = (`nlinopt .FALSE.`)/2 (pm/V) at static / 1550 / 1064 nm | 0.471798 / 0.487263 / 0.505580 | 0.538562 / 0.555485 / 0.575538 |
| (R+AR)/R, Re F / Re T (`nlinopt`), static / 1550 / 1064 nm | 1.9963 / 1.6814 / 1.5694 | 1.9964 / 1.6902 / 1.5800 |

- In all 28 files of the `.TRUE.` run, every value column equals 10.0.3. Only the energy column differs, by 1.0e-6 eV in some rows,
  and the header's energy window in its last digit. That is the version effect seen in validation 1, and it is the same on msi.
- Every number in the table is the same as on msi, because the files are byte-identical. The ratios to 10.0.3 `nonlin2 .FALSE.`
  and the spectrum-wide differences reproduce `RESULT.md` (1.00093 / 0.99856 static; 3.1e-3 and 6.7e-3; 9.1e-4 and 1.65e-3).
  The Im difference below 3.5 eV (9.7e-2 / 9.9e-2 of the small Im maximum there) is the known broadening tail that `nlinopt .FALSE.`
  keeps and `nonlin2 .FALSE.` cancels (`RESULT.md`). Im is not compared below the gap.
- Note on (R+AR)/R at 1064 nm: Re F / Re T as computed here gives 1.5694 / 1.5800, identical for both builds. `RESULT.md` lists
  1.5688 / 1.5794, and its evaluation method is not recorded there. Static and 1550 nm agree (1.9963 / 1.9964; 1.6814 / 1.6902). The same script gives the D5 10.0.3
  factors (`nonlin2` F / `nonlin2` T) exactly as in `kdpc_compare_all.json` (1.6814 / 1.5693 and 1.6901 / 1.5799). The two builds give the
  same files, so this 6e-4 difference is in how the factor is read, not in the build.
- Cost, 1 rank, with the other KDP_c run and an AlP run on the board: `.TRUE.` (`nlinopt` + `nonlin2`, 2 components) 14 min 31 s
  (msi 7 min 26 s). `nlinopt` per component, including the EVK read for the first, 2 min 09 s and 1 min 58 s; `nonlin2` 5 min 15 s and 5 min 09 s.
  New route (`nlinopt .FALSE.`, 2 components) 7 min 14 s (msi 3 min 31 s): 3 min 44 s and 3 min 30 s per component, 1.8 × `nlinopt .TRUE.`
  (plan limit 2.1). piserver runs about 2 × slower per rank than msi here. Peak RSS 4.81 GB in both runs (msi 4.80 GB), set by reading the EVK
  files. With the two KDP_c runs side by side, MemAvailable read 9.99–12.9 GB at the spot checks and the run starts (no
  continuous sampling); swap used 0 at those checks.

## Power and throttling

`vcgencmd get_throttled` = 0x0 before and after every run and in all 60-s samples (`*.power_samples.txt`). Kernel log: 0
voltage lines this boot, before and after each run and at the end. EXT5V rail 5.12–5.24 V. SoC temperature 49.9–62.6 °C.
Board on the UPS HAT.

## Verdict: PASS

- Default mode (`.TRUE.`): piserver ARM64 10.8.3 equals 10.0.3 and msi x86 10.8.3 to every printed digit in every SHG file
  (AlP and KDP_c; KDP_c byte-identical to msi). The only differences are 1e-6 eV in the printed energy column vs 10.0.3 (the
  version effect, present on msi too) and one last-digit κ value in AlP `linopt.out` vs msi (1.2e-7 of the value).
- `.FALSE.` route: byte-identical to msi x86 10.8.3 for KDP_c (Δ = 0 at static, 1550 and 1064 nm; limit 1e-5) and AlP SHG. The R+AR
  comparison with 10.0.3 `nonlin2 .FALSE.` reproduces the msi numbers (0.09–0.15 %).
- Rank count: every SHG output is byte-identical at 1 and 2 ranks. One `linopt.out` value differs in its last printed digit (the
  2-rank file equals msi), within the plan's (e) fallback criterion but not strictly byte-identical (msi: 15/15).

Therefore the piserver build may produce optic numbers (true χ(2) = `nlinopt .FALSE.`/2) on the same footing as the msi build.

## Not covered here (plan §3, "The piserver ARM64 build needs (a), (b) and (e) in full")

This run covered validations 1 and 2 of `RESULT.md`, the brief for P5. Of the plan's fuller list, these were not run on piserver: (a) the
440-band KDP_c `optic_hse.in` and KDP_a nb160_T; (b) KDP_c 240 bands, KDP_a 160 bands (5 components) and KDP_c d36 at 440 bands; and
(e) KDP_a nb160 `.FALSE.` at 1 vs 4 ranks. The 4-rank test exceeds this brief's 3-rank limit. The msi M1 chain covers (a) and (b) for x86. Since ARM and
x86 give byte-identical SHG files here, the lead may judge whether the ARM build needs them as well.
