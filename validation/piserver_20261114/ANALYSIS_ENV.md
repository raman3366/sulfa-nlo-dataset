# Analysis Python environment on piserver: build and reproducibility test, 14 Nov 2026

**Verdict: PASS.** piserver's `~/.venvs/sulfa` can replace the arya Pi's analysis venv. It has the same CPython version (3.12.3) and the same 18 wheels, pinned by sha256. Its 7,645 site-packages files are byte-identical to the Pi's. Every committed analysis output that was re-run with its recorded command came out identical on piserver, on the Pi and in the committed file, except for the absolute repository path that `optic_analysis.py` writes into its output. Not one number differs.

## Machines
| | arya Pi (reference) | piserver |
|---|---|---|
| Board, CPU | Raspberry Pi 5 Rev 1.1, 4 x Cortex-A76 (part 0xd0b r1) | same |
| OS, glibc | Ubuntu 24.04.4, glibc 2.39 | Ubuntu 26.04.1, glibc 2.43 |
| Interpreter | Ubuntu /usr/bin/python3.12 3.12.3 (GCC 13.3.0 build) | python-build-standalone 20240415 CPython 3.12.3 (GCC 6.3.0, --with-lto) |
| venv | /root/.venvs/sulfa (28 Oct) | ~/.venvs/sulfa (14 Nov) |
| numpy SIMD/BLAS runtime (np.show_runtime) | NEON baseline, bundled OpenBLAS | identical output |

Other interpreter differences: `sys.hash_info.algorithm` is siphash13 on the Pi and fnv on piserver. This changes string hashes only, and those are randomised per process anyway, so set iteration order is never reproducible on either machine. The scripts sort where order matters, and the outputs below show no effect. `sys.float_info` is identical on both.

## Environment build (details: envs/analysis/README.md)
1. Interpreter: cpython-3.12.3+20240415-aarch64-unknown-linux-gnu-install_only.tar.gz, sha256 ec8126de97945e629cca9aedc80a29c4ae2992c9d69f2655e27ae73906ba187d. Three sources give the same hash: the release's SHA256SUMS, the asset's .sha256 file and uv 0.12.13's download-metadata.json. This is the same file `uv python install 3.12.3` selects. Unpacked to ~/.local/opt/cpython-3.12.3+20240415/, with no sudo.
2. Pins: envs/analysis/requirements-pi.txt holds 18 packages plus pip 26.2.2. The list was generated from the Pi venv's dist-info (name, version, WHEEL tags). For each package, the hash is that of the one PyPI wheel with the same tag set (analysis_env/wheel_hashes.py).
3. `pip download --require-hashes --only-binary=:all: --no-deps` on piserver fetched 19 wheels into /data/wheelhouse/sulfa-analysis-cp312-aarch64/. Their sha256 values are those in the requirements file, for example numpy-2.5.4-cp312-cp312-manylinux_2_27_aarch64.manylinux_2_28_aarch64.whl fe4d21ab...
4. The wheels were installed offline (--no-index --require-hashes --no-deps). `pip check` is clean, and `pip freeze` on piserver equals the Pi's list exactly: ase 3.29.0, contourpy 1.4.0, cycler 0.12.1, fonttools 4.68.0, gemmi 0.7.5, kiwisolver 1.5.1, matplotlib 3.11.2, numpy 2.5.4, packaging 26.3, pandas 3.1.0, pillow 13.0.0, pyparsing 3.3.3, python-dateutil 3.0.0, scipy 1.18.1, six 1.17.0, spglib 2.8.0, typing_extensions 4.16.0, tzdata 2026.6.
5. Installed-file check (analysis_env/venv_manifest.py): site-packages holds 7,645 files outside __pycache__/*.pyc on each machine.
   - Same paths, and 0 sha256 differences between the Pi and piserver.
   - The RECORD hash check finds 0 mismatches on either machine (7,672 and 7,683 entries).
   - The only installer-written differences are 11 REQUESTED markers. They exist because piserver named every package directly, while the Pi pulled those 11 in as dependencies.
   - envs/analysis/build_venv_pbs.sh was also run into a throwaway venv (/data/validate/analysis_env_20261114/venv_buildtest). It gave the same 7,645 hashes.

Imports: the analysis scripts import only numpy, spglib, scipy, gemmi and ase beyond the standard library. Nothing imports netCDF4, h5py, pandas or matplotlib. Three things are outside the venv on every machine:
- PySCF (scripts/ff_hyperpol_ionpair_SAPonly.py) and dftd3 (vm/validate/qe_d3_reference.py) live in the VM conda py env (envs/locks/py.lock.txt).
- vm/validate/lib/abinit_compare.py needs ABINIT's tests/pymods.
- validation/optic_evk_rerun/cmp_nc.py is standard-library Python, but it reads ncdump output. ncdump comes from the ABINIT conda env (libnetcdf). It is not on the arya Pi, and on piserver it arrives with that env.

## Reproducibility test
The inputs on piserver are ~/sulfa-nlo. `rsync -nrc` against the Pi working tree, which is clean at 6fbcd0e, found no difference in scripts/, systems/, structures/ or results/. The scripts' inputs were last changed before the committed outputs were made: optic_analysis.py on 31 Oct, the system_info/gs.abi files on 31 Oct and kdp_models.json on 28 Oct.

`analysis_env/run_analysis_repro.sh REPO OUT PYTHON` was run on piserver (OUT = /data/validate/analysis_env_20261114/out_piserver) and on the Pi (OUT = a scratch folder). It writes only into OUT. results/summary.csv had md5 7658d8e7... before and after on both machines.

The commands are the recorded ones. They were reconstructed from each JSON's optic_input/system_info fields (both relative, so they were run from the repo root with --system-info), from the stdout .txt files, from the scripts' docstrings and from the PROGRESS rows of 1 Nov and 14 Nov:
```
python scripts/optic_analysis.py results/stage3/<ID>/expedge/optic_expedge.in --system-info systems/<ID>/system_info.json --json OUT/<ID>/expedge/optic_expedge_analysis.json > OUT/<ID>/expedge/optic_expedge_analysis.txt   # <ID> = KDP_a_Fdd2, KDP_c_midH
python scripts/optic_analysis.py results/stage3/KDP_a_Fdd2/production/<v>.in --system-info systems/KDP_a_Fdd2/system_info.json --json OUT/.../<v>_analysis.json > OUT/.../<v>_analysis.txt   # <v> = optic_pbe, optic_hse, optic_hse_{plus,minus}300meV
python scripts/optic_analysis.py --compare results/conv/nb16/KDP_c_midH/optic_pbe_nbs{96,160,240,320,440,560}.in results/conv/nb16/KDP_c_midH/optic_pbe.in --series bands --json OUT/conv/nb16/KDP_c_midH/compare_bands.json
(cd OUT/expedge_rows_cwd && python REPO/scripts/expedge_rows.py 9a973a6)   # copy: committed summary.csv lines 1-120 + step-1 JSONs
python -I scripts/tests/test_optic_analysis.py -v
python scripts/optics_tools.py selftest
python -I scripts/build_kdp_models.py --out OUT/build_kdp_models
```
expedge_rows.py has no dry-run mode and appends to ./results/summary.csv. It therefore ran in a copy that held the committed summary.csv without its last 10 rows (the expedge rows, commit 9a973a6), together with the scissor JSON, the ChiTotRe files and the analysis JSONs made in step 1.

The comparison is analysis_env/compare_outputs.py. Field-level results are in analysis_env/compare_result.json. "Path only" means the files become byte-identical once the absolute repository root (/root/workspace/R012_sulfa-nlo, /root/workspace/sulfa-nlo before the 12 Nov rename, or ~/sulfa-nlo) is replaced by one placeholder.

| Output | committed vs Pi rerun | committed vs piserver rerun | Pi vs piserver |
|---|---|---|---|
| KDP_a_Fdd2 expedge optic_expedge_analysis.json | byte-identical | path only (results[0].dir) | path only (results[0].dir) |
| KDP_a_Fdd2 expedge optic_expedge_analysis.txt | byte-identical | path only (line 1) | path only (line 1) |
| KDP_c_midH expedge optic_expedge_analysis.json | byte-identical | path only (results[0].dir) | path only (results[0].dir) |
| KDP_c_midH expedge optic_expedge_analysis.txt | byte-identical | path only (line 1) | path only (line 1) |
| KDP_a production optic_pbe / optic_hse / optic_hse_plus300meV / optic_hse_minus300meV _analysis.json (4 files) | path only (results[0].dir; committed under the pre-rename path) | path only | path only |
| the same 4 _analysis.txt | path only (line 1) | path only (line 1) | path only (line 1) |
| KDP_c nb16 --compare compare_bands.json | path only (7 x compare.rows[i].entry, results[i].dir, results[i].system_info) | path only (same 21 fields) | path only (same 21 fields) |
| nb16 --compare stdout / stderr (3 NaN-linopt warnings) | not committed | not committed | stdout path only (14 header/entry lines); stderr byte-identical |
| expedge_rows.py: summary.csv after the append | byte-identical to the committed results/summary.csv (130 lines) | byte-identical | byte-identical |
| expedge_rows.py stdout | not committed | not committed | byte-identical |
| test_optic_analysis.py (10 tests) | not committed | not committed | identical apart from the timing line: 9 OK; GaAs real-data test skipped on both (needs SULFA_TOPTIC_*) |
| optics_tools.py selftest stdout | not committed | not committed | byte-identical |
| build_kdp_models.py: 5 extxyz files | byte-identical | byte-identical | byte-identical |
| build_kdp_models.py: 3 CIFs | build date in header line 4 only (2026-10-28 vs 2026-11-14) | same | byte-identical |
| build_kdp_models.py: kdp_models.json | 'generated' date and output-path keys of models.*.files only (identical after removing both) | same | path keys only |

Maximum relative difference of any numeric field or token, in every comparison: 0 (no numeric field differs). The numbers checked include KDP_a expedge d36(1064 nm) 0.4471 pm/V, KDP_c expedge 0.6823 pm/V, KDP_a HSE-scissor production d36(1064 nm) 0.5035 pm/V, the summary.csv rows 121-130, and the KDP model round-trip deviations (2.3e-15 Å, equal in all three).

Wall time: about 0.4-0.5 s per optic_analysis.py run on both machines and 5-6 s for the unit tests. During the later timing repeats piserver was also running another job's 4-rank QE tests, so the times are not a benchmark.

## Power (piserver on the 15 W charger)
| Time (IST) | get_throttled | Temperature |
|---|---|---|
| 16:32:05 (before the env build) | 0x0 | 51.0 °C |
| 16:37:00 (before the analysis runs) | 0x0 | 47.2 °C |
| 16:37:11 (after the analysis runs) | 0x0 | 51.0 °C |
| 16:40:33 (end) | 0x50000 | 59.3 °C |

The kernel logged "hwmon hwmon1: Undervoltage detected!" at 16:39:15, 16:40:24 and 16:40:43, each followed by "Voltage normalised" about 2 s later. All three coincide with another job's 4-rank QE runs (ph.x, then `pw.x -input fd_x_minus.in`). The 5 V rail read 4.887 V at 16:40:43. This work's runs are all single-process and last seconds: the analyses at 16:37:00-16:37:11 and build_kdp_models.py at 16:39:43-16:39:47. They did not coincide with any event. The throttle flags are sticky until reboot, so later readings on piserver start from 0x50000.

## Files and locations
- Repo (not committed): envs/analysis/requirements-pi.txt, envs/analysis/README.md, envs/analysis/build_venv_pbs.sh, this file, and analysis_env/ (test, comparison and manifest scripts, plus compare_result.json).
- piserver: venv ~/.venvs/sulfa; interpreter ~/.local/opt/cpython-3.12.3+20240415/; wheelhouse /data/wheelhouse/sulfa-analysis-cp312-aarch64/ (19 wheels, 91 MB); work folder /data/validate/analysis_env_20261114/ (outputs out_piserver/, logs, manifests, power.log, and the throwaway venv_buildtest/, 453 MB, which can be deleted).
- ~/sulfa-nlo on piserver does not yet have envs/analysis/. It arrives with the next rsync from the Pi.
