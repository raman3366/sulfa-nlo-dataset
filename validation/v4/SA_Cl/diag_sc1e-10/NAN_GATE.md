# Optic NaN/Inf gate (26 Nov 2026)

Rule 3 of Anantha's decision (26 Nov 2026 ~06:55 IST, "Use 1e-10 guard. Yes.", `NAN_GUARD.md`): every optic analysis checks for NaN/Inf and stops on it. It never skips silently.

- Gate: `tools/optic_nan_check.py`, md5 **e0d17c332e464418cdc17dec2a05d9d4**.
- Tests: `tools/tests/test_optic_nan_check.py`, md5 aa2ce1e781709c3a3b49e65c869c1bbb.

## What it checks
**Text outputs.** These are `*-linopt.out` and every `*Chi*.out`: ChiTotRe/Im, ChiRe/Im, ChiAbs, ChiReDec/ImDec, the 10.8.3 `ChiSHG*` files and `ChiEO*`.
- Blank lines and lines starting with `#` are headers. They are never parsed, so a header word such as "nan" or "Infinity" is not a false positive.
- Every whitespace token on every other line must be a finite number. A token is bad if it is:
  - NaN, in any case or sign;
  - Inf or Infinity, in any case or sign;
  - a Fortran overflow field (any token containing `*`);
  - a value that overflows to Inf (for example `1.0E+999`);
  - anything else that is not a number (counted as "unparsed").
- Numbers written with a `D` exponent, or Fortran 3-digit exponents with no E (`1.234567-100`), are finite.
- A file with no numeric row is bad ("empty").
- Counts are per token. Two overflowed fields that print as one merged token count once.

**`*OPTIC.nc`.** Every float or complex variable is checked: linopt_epsilon, shg_*, wmesh and the rest. The format is found from the file signature:
- ABINIT's files are netCDF-4/HDF5 (`\x89HDF`). These are read with h5py, or with netCDF4 if h5py is missing.
- netCDF-3 files are read with netCDF4 or with `scipy.io.netcdf_file`.
- With no reader for the format, the file is reported `OPTIC.nc NOT CHECKED <path> (reason)`. It is never passed silently.
- netCDF dimension-only datasets are skipped.
- An empty file, a file with no netCDF/HDF5 signature, or a file that cannot be read is bad.

**Paths.** A PATH that does not exist is bad. A PATH that names a file is checked whatever the file is called. A directory is walked recursively, and only files with optic names are taken.

## How to run
```
python3 -I tools/optic_nan_check.py PATH [PATH ...] [--json OUT] [--require-nc] [-v]
```

| last line | exit |
|---|---|
| `OPTIC_NAN_CHECK PASS <n checked>`, preceded by `OPTIC.nc NOT CHECKED: k file(s) ...` when an OPTIC.nc could not be read | 0 |
| `OPTIC_NAN_CHECK FAIL <n bad> of <n>`, with one `BAD <path> nan=.. inf=.. overflow=.. unparsed=..` line per bad file (rows, values and the first bad token) | 3 |
| `OPTIC_NAN_CHECK NOFILES` | 2 |
| `OPTIC_NAN_CHECK UNCHECKED <k> of <n>`: only unreadable OPTIC.nc files, or `--require-nc` | 4 |
| usage error | 1 |

API for scripts:
- `check_paths(paths, require_nc=False)` returns a dict. Its keys are status, exit_code, summary, n_files, n_checked, n_bad, n_unchecked, bad, unchecked, missing, files, nc_reader, tool and tool_md5.
- `require_clean(paths, what="")` raises `OpticNaNError`, naming each bad file, unless the status is PASS.

Needs: stdlib plus numpy. numpy is used for OPTIC.nc and for the fast text path; without numpy, text files are checked in pure Python.

Readers found on 26 Nov:

| machine, interpreter | readers | OPTIC.nc (HDF5) |
|---|---|---|
| Pi, `/usr/bin/python3` 3.12.3 | numpy 1.26.4; scipy 1.11.4 `netcdf_file` (netCDF-3 only); no h5py, no netCDF4 | NOT CHECKED |
| Pi, `/root/.venvs/sulfa/bin/python` | numpy 2.5.4, scipy 1.18.1; no h5py, no netCDF4 | NOT CHECKED |
| msi, `/data/miniforge3/envs/py/bin/python` (checked read-only over ssh) | numpy 2.5.4, h5py 3.16.0; no netCDF4 | checked |

- On the Pi the text files are the gate. They hold the same numbers: the 3 NaN OPTIC.nc files below match the 18 NaN linopt files.
- GCP VMs: `validation/v4/run_cmp_v4c.sh` says the VM `py` env has numpy and h5py. I did not check this on a VM today.

## Tests
- `python3 -m pytest -q tools/tests/test_optic_nan_check.py` (Pi system python): **36 passed, 1 skipped**. The skipped test is the HDF5 one, because there is no h5py.
- With `/root/aitf-venv/bin/python` (same system packages plus h5py 3.16.0; another project's venv, used read-only): **37 passed**.
- What the tests cover:
  - token classes;
  - clean linopt; NaN; Inf; an overflow to Inf; `*****`; unparsed; header-only;
  - header words that must not trip the gate;
  - all optic text names found, and non-optic files ignored;
  - an explicit file under any name; duplicates; a missing path;
  - an empty directory gives exit 2;
  - `require_clean`;
  - OPTIC.nc: netCDF-3 written with scipy (clean, and NaN + Inf); HDF5 written with h5py (clean, NaN, and a dimension-only dataset skipped); HDF5 with no reader (NOT CHECKED; exit 4 alone or with `--require-nc`; PASS when text files sit beside it); a file that is not netCDF;
  - CLI exit codes in a subprocess.
- `cd tools && python3 -m pytest -q`: **113 passed, 1 skipped**. That is the 77 gcp_vm tests plus the new ones; nothing else broke.
- `scripts/tests/test_optic_analysis.py` with the sulfa venv: **14 tests OK (1 skipped)**. Before the change it ran 10; I added 4 `TestNaNGate` tests.
- `scripts/tests/test_optic_analysis_scale.py`: **15 OK (2 skipped)**, unchanged.
- The Pi's system python3 gives 5 `No module named 'spglib'` errors in `test_optic_analysis.py`. The unmodified HEAD version gives the same 5.

## Real-data results (Pi system python3)
- `/root/sulfa-nlo-archive/skdt2/s3/runs/v4/SA_Cl` (unguarded): **`OPTIC_NAN_CHECK FAIL 18 of 35`** (exit 3).
  - The 18 bad files are 6 linopt files each of `optic_R`, `optic_A3prod_gsr` and `optic_A3prod_wfk`, at `nan=7992` each.
  - The 5 OPTIC.nc files were NOT CHECKED (no reader).
  - With h5py: `FAIL 21 of 35`. The extra 3 bad files are those legs' OPTIC.nc, with `linopt_epsilon` NaN in 15,984 of 15,996 values, as in NAN_GUARD.md.
- `/root/sulfa-nlo-archive/skdt2/s3/runs/v4/SA_Cl_sc1e-10` (guarded): **`OPTIC_NAN_CHECK PASS 30`** (exit 0), with 5 OPTIC.nc NOT CHECKED. With h5py: `PASS 35`, 39 float variables per file.
- Clean production set `/root/sulfa-nlo-archive/msi/ar1083/SA_H2PO4/production_ar1083` (7 roots, 10.8.3): **`OPTIC_NAN_CHECK PASS 532`** (exit 0), with 7 OPTIC.nc NOT CHECKED. With h5py: `PASS 539`.
- Whole archive `/root/sulfa-nlo-archive`, with h5py, in 81 s:
  - 16,944 files: 16,499 text and 445 OPTIC.nc.
  - Result: `FAIL 42 of 16944`.
  - The 42 are exactly the two known sets: SA_Cl V4 unguarded (18 linopt + 3 nc), and `v1_final/runs/conv/nb16/KDP_c_midH` roots `optic_pbe`, `optic_pbe_nbs440` and `optic_pbe_nbs560` (18 linopt + 3 nc; the 31 Oct NaN set).
  - No unparsed, empty or overflow token was found anywhere, so there are no false positives.
- Wired `scripts/optic_analysis.py` on the archived roots:
  - unguarded SA_Cl `optic_R`: STOP, `OPTIC_NAN_CHECK FAIL 6 of 7`, each file named;
  - guarded `optic_R`: runs, with Δn 0.27814 at 1064 nm;
  - KDP_c nb16 `optic_pbe_nbs440`: STOP. The HEAD version printed `WARNING ... linear optics of this entry not reported` and went on.

## Wiring
Edited (Pi-side; not md5-pinned by any job or MD5 record):

| script | change | md5 before → after |
|---|---|---|
| `scripts/optic_analysis.py` | `gate_root()` at the start of `analyse()` (also used by `--compare`) | 564aafe4 → **fca501d5** |
| `scripts/expedge_rows.py` | `nan_gate([f])` before each ChiTotRe file it reads (route R rows for summary.csv) | 422d1e8c → **18e5f7da** |
| `scripts/tests/test_optic_analysis.py` | 4 tests: a NaN linopt value, a `*****` ChiTotIm field (also merged), a clean root recording `nan_gate` PASS, and another root's NaN file that does not stop this root | 486b5f96 → 6ceefed5 |

`scripts/optic_analysis.py`:
- **What `gate_root()` checks:** every optic output of the root (`<stem>_000i_000j[_000k]-*.out` and `<stem>_OPTIC.nc`) goes through the gate before anything is read. A failure is a STOP naming each file.
- **Records:** the JSON gets `nan_gate` (tool md5, status, counts, OPTIC.nc not checked). Stderr gets one line when an OPTIC.nc was not checked.
- **Behaviour change:** the 31 Oct NaN-linopt skip is now a STOP, and ChiTot curves are also checked for finite values.
- **Loading:** the gate is loaded from `<repo>/tools/optic_nan_check.py` by path. If that file is missing, the analysis STOPs, so any repo mirror must carry it.
- **md5 records:** the old md5 564aafe4 appears only as provenance, never as a runtime pin. It is in `results/summary.csv`, `PROGRESS.md`, `validation/optic1083/RERUN_CHECKS.md`, `a8/W1_RESULT.md`, `kdpb_expedge/{NOTES,VERIFY}.md`, `sano3_expedge/NOTES.md`, `results/stage5/dfpt_eps_lf_config_KDP_c_20261118.json`, `results/stage5/KDP_c_midH/s5_nc/eps_inf_lf_vs_ipa.{txt,json}` and `analysis/quality_2026-11-17/{shg_terms,dispersion}.json`, and in a comment in the finished `validation/optic1083/a8/scripts/run_a8w1_msi.sh`. No MD5 record or job JSON pins `scripts/optic_analysis.py`, `scripts/expedge_rows.py` or `scripts/tests/test_optic_analysis.py` (verifier, 26 Nov).

`scripts/expedge_rows.py`:
- Output is byte-identical before and after the edit. Default route R gives rows md5 96761c82 and the same stdout; `--dir expedge_ar1083` gives 95a8ad7b and the same stdout. These md5s depend on the COMMIT argument, which is not recorded here. Re-verified 26 Nov by the verifier: the HEAD and edited scripts, given the same COMMIT and `--out` in a scratch folder, give identical CSV and stdout in both modes, and `results/summary.csv` is unchanged. A NaN put into a scratch copy of a ChiTotRe file the script reads gives `STOP: expedge_rows: OPTIC_NAN_CHECK FAIL 1 of 1`, and no rows are written.
- Its old md5 is in `validation/optic1083/kdpb_expedge/ident/RESULT.txt`, a 24 Nov identity record. That is not a job pin.

Pinned, not edited:

| script (md5) | pin | job / use | NaN behaviour today |
|---|---|---|---|
| `validation/v4/cmp_routes.py` (84f6187e), `validation/v4/v4c_compare.py` (5b351161), wrapper `validation/v4/run_cmp_v4c.sh` (09163ad1) | `validation/v4/SCRIPTS_MD5.txt`, `validation/v4/SA_SO4/SCRIPTS_MD5_SA_SO4.txt` | `V4-SA_SO4-cmp` on s6: the last V4 job; the V4 jobs are submitted per `validation/v4/SA_SO4/RUNBOOK.md` §5 (at or after the NSCF), and the scripts are staged by `stage_on_s6.sh` | crashes (ValueError, as SA_Cl on 25 Nov): not silent, but NaN is not named |
| `validation/optic1083/reruns/check_rerun.py` (317c0a9b), `check_linear_job.py` (dbf8d981), `static_odd_part.py` (2a821d3c), `scan_doubling.py` (4f3c5144) | `validation/optic1083/reruns/MD5SUMS` | A8 analyses on msi (wave 2 next); the SA_Cl msi 10.8.3 rerun check | the `all(v <= limit)` verdicts give FAIL on NaN. But two `check_rerun.py` verdicts are built with Python `max()`: the file-pair `ok` (line 62, over the value columns) and `chitot_text_vs_nc_full.ok` (line 165, over the components). `max([0.0, nan])` is 0.0, so a NaN anywhere but first is dropped and the verdict can be ok=True. The "worst" fields hide a NaN the same way. Gate the run folder before these checks (verifier, 26 Nov) |
| `validation/optic1083/a8/scripts/merge_a8.py` (4148f7e8), `cmp_p9.py` (194cbc79), `run_a8w1_msi.sh` (c5eb6508), `static_root.py` (a66db2e3) | `validation/optic1083/a8/MD5SUMS` | A8 wave-2 analysis on msi | merge has no NaN check; its output then goes to the gated `optic_analysis.py` |
| `validation/lf_chi2_pilot/ipa_piserver_20261124/tools/ipa_check.py` (c1716cca), `cmp_t1_arm.py` (e5645b97) | that folder's `MD5SUMS` and the md5 in `jobs/piserver/LFC2-KDPa1-ipa_*.json`, `ARMCHK-T1A1-*.json` | piserver IPA chain (nscf_ibz running) | cmp_t1_arm already fails on NaN; ipa_check has no NaN check |
| `validation/optic_wfk_route/cmp_routes.py` (84f6187e, same file as v4) | `validation/optic_wfk_route/T2_KDP_a_g96/SCRIPTS_MD5.txt` | historical | as v4 |
| `validation/lf_chi2_pilot/analyse_step1.py` (9f41f842) | `validation/lf_chi2_pilot/MD5SUMS_step1` | historical | – |
| `analysis/quality_2026-11-17/{dispersion,pm_tables,shg_terms}.py`, `stage_to_msi.sh` | `analysis/quality_2026-11-17/MD5SUMS` | historical (17 Nov) | NOT gated: they import `optic_analysis` but read the raw files with its low-level readers (`dispersion.py`, `pm_tables.py`: `oa.read_linopt`; `shg_terms.py`: `oa.read_chi`), not `analyse()`, so `gate_root()` never runs. Before a rerun, run `tools/optic_nan_check.py` on the data folders. `stage_to_msi.sh` copies `scripts/optic_analysis.py` without `tools/` (verifier, 26 Nov) |
| `validation/optic1083/h2c/scripts/{merge_h2c.py,nc_continuity.py,run_h2c_msi.sh}` | `validation/optic1083/h2c/MD5SUMS` | historical | – |
| `validation/optic1083/kdpb_expedge/{merge_kdpb_expedge.py,run_kdpb_expedge_msi.sh}`, `verify_20261125/{indep_kdpb.py,verify_merge.sh}` | the two `MD5SUMS` | historical | – |
| `validation/optic1083/sano3_expedge/{merge_sano3_expedge.py,run_sano3_expedge_msi.sh}` | `validation/optic1083/sano3_expedge/MD5SUMS` | historical | – |
| `validation/optic1083/p6/{alp_split_test.sh,kdpb_split.py}` | `validation/optic1083/p6/MD5SUMS` | historical | – |
| `validation/optic1083/piserver_arm64/compare_arm64.py` | `validation/optic1083/piserver_arm64/MD5SUMS` | historical | – |
| `validation/optic_antiresonant/normalisation/{analyse_norm.py,make_jobs.py,make_norm_inputs.py}` | `normalisation/MD5SUMS.txt` | historical | – |

Historical, not wired (finished validations, results recorded, no pin):
- `validation/abinit_toptic/{optic_mpi_test.sh,toptic_cmp.py,toptic_test.sh}`, `vm/validate/abinit_toptic.sh`, `vm/calib/chi2_symmetry_check.py`
- `validation/optic1083/m1/{compare_m1.py,kdp_subset_check.py,make_m1_inputs.py,run_c.sh}`
- `validation/optic_antiresonant/`:
  - `{analyse_kdpa.sh,analyse_run.sh,compare_gaas_refs.py,compare_kdpc.py,compare_shg.py,final_compare.sh,make_tables.py,make_tables_kdpa.py,spectrum_diff.py,factor_curve.py}`
  - `normalisation/review_recompute.py`
  - `tools/{chain_kdpc,chain2_kdpc,chain3_kdpc,fetch_kdpa}.sh`
- `validation/piserver_20261114/{analysis_env/run_analysis_repro.sh,compare_abinit_refs.py}`. The repro script's `conv/nb16/KDP_c_midH/compare_bands` step would now STOP. The 31 Oct `results/conv/nb16/KDP_c_midH/compare_bands.json`, with its `linear_nan`, stays as the record.
- `validation/v4/SA_Cl/diag_sc1e-10/{guard_effect.py,nc_probe.py,nan_scan.py,make_diag.sh}`

Not optic-output readers. They read analysis JSONs only, so the gated `optic_analysis.py` covers them upstream; or they are input generators or VM tooling:
- JSON readers: `scripts/salt_production_rows.py`, `scripts/nband_scan_summary.py`, `validation/lf_chi2_pilot/linear_lf_vs_scissor.py`.
- `oa.point_group` only: `analysis/quality_2026-11-17/struct_descriptors.py`, `validation/optic1083/m4/h2po4_allowed.py`, `validation/optic1083/s18/no3_allowed.py`.
- Input or job generators: `scripts/make_ar1083_inputs.py`, `vm/make_ar1083_jobs.py`, `validation/optic_wfk_route/T1_KDP_a/make_t1_inputs.py`, `validation/optic_wfk_route/T2_KDP_a/make_t2_inputs.py`.
- Comment or test mentions only: `vm/submit_system.py`, `vm/runner/tests/test_submit_system.py`.
- `validation/ph_rescue_20261119/assemble_collect.py`: a phonon ELECTRO_OPTIC flag, not optic output.
- `vm/optic_gate.sh`: a memory/lock gate, pinned by `stage_d2/MD5SUMS`.

## For the lead (not done here)
1. **A8 wave-2 analysis work copy on msi:** add `tools/optic_nan_check.py` next to `scripts/optic_analysis.py`, and record optic_analysis md5 fca501d5, not 564aafe4. Before the pinned `merge_a8.py`, run the gate on the raw roots.
2. **SA_SO4 V4-C (`V4-SA_SO4-cmp`):** run the gate on `run/` before `run_cmp_v4c.sh`. This takes either a job edit plus the `JOBS_MD5.txt` repin and staging the tool on s6, or a gate run on the Pi after the pull.
3. **SA_Cl msi 10.8.3 rerun package:** gate the run directory before `check_rerun.py`.
4. **Low-level readers (verifier, 26 Nov):** `gate_root()` runs only inside `analyse()`. Importers that call `oa.read_linopt` / `oa.read_chi` directly bypass it: the quality_2026-11-17 scripts, `optic1083/m1/{compare_m1,kdp_subset_check}.py` and `p6/kdpb_split.py`. One option is a gate call inside those two readers in the unpinned `scripts/optic_analysis.py`, which would cover every importer. That is a design change for the lead; it is not done here.
5. **Work-copy staging lists:** scripts that copy named files into a work copy, such as `analysis/quality_2026-11-17/stage_to_msi.sh` (`FILES=(scripts/optic_analysis.py ...)`), must add `tools/optic_nan_check.py`. Without it the edited `optic_analysis.py` STOPs. That stop is loud, not silent.

## Update (lead, 26 Nov 2026 08:10 IST)
- `scripts/optic_analysis.py` now also stops inside its low-level readers: `read_linopt()` and `read_chi()` call `die()` on any NaN/Inf value, so every importer (the pinned `analysis/quality_2026-11-17/*`, `validation/optic1083/m1/*`, `p6/kdpb_split.py`) stops too, not only paths through `analyse()`. md5 fca501d5 → f0726aba799e893061f3ff2c8b2d96e2. Tests: `test_optic_analysis.py` + `_scale.py` 29 run, OK (3 skipped); gate 36 passed, 1 skipped; tools 113 passed, 1 skipped. Real data: the unguarded SA_Cl `optic_R_0001_0001-linopt.out` STOPs (2,664 NaN values); the guarded one reads (1,332 rows).
- The gate itself is unchanged (e0d17c33), so its pins in the SA_Cl msi rerun jobs and in `validation/v4/SA_SO4/SCRIPTS_MD5_SA_SO4.txt` hold.
- For SA_SO4, the "pinned, crashes without naming the NaN" row and "For you" item 2 above are superseded: `V4-SA_SO4-cmp` now runs the gate as step 0 (`validation/v4/SA_SO4/GUARD_20261126.md`).
- `validation/optic1083/reruns/check_rerun.py` can pass a NaN through its `max()` verdicts (lines 62, 165): always run the gate on a run folder before `check_rerun.py` (the SA_Cl msi rerun chain does).
