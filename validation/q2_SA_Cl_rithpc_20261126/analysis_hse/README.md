# SA_Cl stage-5 eps_inf with local fields, case hse (30 Nov 2026)

The NC-scissor case (dfpt_sciss 0.0512690000 Ha, `validation/q2_SA_Cl_s6/set_dfpt_sciss_SA_Cl.json`) finished on rit-hpc:
`SA_Cl-dfpt_anaddb_hse` ended 2026-11-29T21:04Z, so every `SA_Cl-dfpt_*` job is done. The sciss0 case is in
`../analysis_sciss0/` (commits 1945f0d and 1e63854). Nothing here changes the sciss0 records.

## Where the files come from

- Original machine paths:
  - main copy: `rit-hpc:/data/runs/q2_SA_Cl/SA_Cl/05_abinit_dfpt_eps` (nscf_half, mrgddb, anaddb);
  - lanes: `rit-hpc:/data/runs/q2_SA_Cl/lanes/dfpt_<step>/SA_Cl/05_abinit_dfpt_eps` (DDK and E-field).
- Keeper copies: `/root/sulfa-nlo-archive/rit-hpc/autobackup/SA_Cl-dfpt_<step>/{work,queue}`. These have md5 on both
  ends (`MD5SUMS`; `LEDGER.tsv`). The anaddb_hse work MD5SUMS has md5 9a09dfa0.
- `results/stage5/SA_Cl/{anaddb_eps_hse.abi, anaddb_eps_hse.abo, anaddb_eps_hse_anaddb.nc, eps_hse_DDB}` were copied
  from `autobackup/SA_Cl-dfpt_anaddb_hse/work`. All four md5s match its MD5SUMS:
  - f80f65ef (.abi)
  - 90897ca8 (.abo)
  - 5d837424 (_anaddb.nc)
  - 97e938ed (DDB)
- Formal archive (SUBMIT.md §5): `pull_q2_rithpc.sh /root/sulfa-nlo-archive/rit-hpc/runs/q2_SA_Cl`.
  - It is read-only on rit-hpc. It copied 321 files (89 MB) with md5 Pi = rit-hpc. The DEST MD5SUMS has md5 319058a3,
    and the run ended with `PULL_Q2_OK`.
  - Before running it, we checked the size on rit-hpc. The tree without wavefunctions, densities and potentials is
    833 files and 0.096 GB, and no other file is over 300 MB. The Pi had 69 GB free.
  - The pulled hse files are byte-identical to the keeper copies (15 files compared with cmp).
- `q2_parity.py` was run on that tree, writing `parity_vs_s6.json`. It is copied as
  `results/stage5/SA_Cl/q2_parity_vs_s6.json` (same md5).

## Scripts (run in this order, Pi, repository root)

1. `add_emacro_hse.sh` appends `== hse` to `results/stage5/SA_Cl/emacro_cart.txt`.
   - It runs `ncdump -v emacro_cart` on msi, with the ABINIT env's ncdump (netCDF 4.9.2), on the mirror copy. The
     mirror md5 was checked equal to the Pi copy first.
   - The sciss0 section stays byte-for-byte unchanged. The proof:
     - the first 404 bytes of the new file `cmp`-equal `1945f0d:results/stage5/SA_Cl/emacro_cart.txt`;
     - the sciss0 section, split as `dfpt_eps_lf.py` splits it, is string-identical to the committed one.
   - Its provenance line keeps the 29 Nov wording "section hse to be added", because that line is part of the unchanged
     bytes.
2. `build_config_SA_Cl.py` rewrites `results/stage5/dfpt_eps_lf_config_SA_Cl_20261129.json`.
   - It extends the sciss0 builder and adds the hse case. Every setting is read from the run files.
   - It asserts that these parts equal the 1945f0d config: the SA_ClO4 control, the SA_Cl frame, dfpt_settings, out,
     and the sciss0 case. Only `note` changed.
   - hse `expect_sciss_Ha` is taken from the `dfpt_sciss` of the three E-field inputs. `ipa_sciss_Ha` is the scissor
     in `optic_hse_analysis.json`.
   - The `scissor_check` field records every written form of the scissor. All of them parse to the same double, with
     |difference| exactly 0 Ha:
     - the E-field inputs `0.0512690000`;
     - the merged DDB title `0.0512690000`;
     - the DDB header `0.51269000000000D-01`;
     - `optic_hse.in` `0.0512690000`;
     - the analysis JSON `0.051269`;
     - `results/stage2/SA_Cl/scissor_nc.json` scissor_Ha `0.051269`. This is the source cited by summary.csv row
       SA_Cl scissor_NC.
3. `ddb_merge_check.py --sciss-from <efield_x_hse.abi> eps_hse_DDB <lane x/y/z DDBs>` gives PASS.
   - It uses the same element logic as the sciss0 checker, plus checks of the scissor and the E-E off-diagonal noise.
   - The merged DDB (3033 elements) equals the sequential overwrite of the three lane DDBs, string by string. Each E-E
     diagonal comes from its own lane.
   - The dfpt_sciss is the same in the merged title, the merged header and the three lane headers, and equals the
     input value exactly.
   - The 6 E-E off-diagonal elements appear in more than one lane. They are at most 4.6e-14 (reduced). If another
     lane's value had been kept, eps would change by at most 2.8e-16.
   - Run on sciss0, this checker also gives PASS, with 5.8e-14 / 3.1e-16, the "<= 6e-14 / <= 3e-16" of the committed
     sciss0 note.
   - mrgddb read exactly `efield_x/y/z_hseo_DDB` (`mrgddb_hse.in`). In the main copy these are symlinks to the lane
     files (`LINKS.ls` of the formal pull).
4. `run_lf_msi.sh` runs `scripts/dfpt_eps_lf.py` on msi (unchanged, 313ea5b5) for the SA_ClO4 control, SA_Cl sciss0 and
   SA_Cl hse.
   - The mirror was synced from the Pi first. Four older scripts on msi (`expedge_rows.py`, `make_ar1083_inputs.py`,
     `optic_analysis.py`, `tests/test_optic_analysis.py`) were older committed versions, and were updated to the Pi's.
   - The control run rewrites the mirror's `results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.{json,txt}`. Both were restored
     from the Pi afterwards, and their md5 equals the Pi's.
   - The control output is kept in `results/stage5/SA_Cl/control_SA_ClO4_20261130/`:
     - its txt is byte-identical to the committed SA_ClO4 txt;
     - its json differs from the committed SA_ClO4 json only in `config` and `note`;
     - it reproduces Delta n 0.14690 / 0.12807. The script stops otherwise.
   - The 29 Nov sciss0 control output stays in `control_SA_ClO4/`.
   - `--check` reran everything into a temp dir. All four outputs were byte-identical to the committed ones.
5. `recheck_sciss0_rows.sh` runs the committed sciss0 row generator on this run's outputs. The only changes are its
   output path and its control path.
   - Both rows equal summary.csv rows 550/551 in every column except git_commit (`SCISS0_ROWS_SAME`).
   - In `eps_inf_lf_vs_ipa.json`, the sciss0 case differs from 1e63854 only in `dfpt.emacro_md5`, because the emacro
     file gained the hse section.
6. `binaries_md5_msi.txt`: md5 of msi's ABINIT env abinit/mrgddb/anaddb (be6b0e90 / 9f1212fb / c5e8dae4). These equal
   the rit-hpc job gates (exit 94).
7. `make_rows_SA_Cl_hse.py` writes `results/stage5/SA_Cl/candidate_rows_hse.csv` (rows eps_inf_DFPT_xx_yy_zz_hse and
   Delta_n_static_DFPT_hse).
   - Run it after the commit that holds the files. It stops unless HEAD holds every repository file it cites, unchanged.
   - git_commit = HEAD.

## Convergence and restarts (hse E-fields; from the .abo, status.json and runner logs)

- E-field x/y/z hse:
  - each `.abo` has "Calculation completed.";
  - vres2 1.26E-13 / 4.49E-14 / 6.68E-13 < tolvrs 1.00E-12, in 22 / 23 / 20 iterations;
  - 11 ranks (NP=11, mpi_nproc 11).
- None was hit by a power cut. Each ran once from scratch, in one segment: status `restarts` 0, one `started` event,
  and abinit_restart "START ... (no .abo yet)".
- y_hse ran as a 3rd E-field lane. On 29 Nov the lead changed only its `depends_on` (`job.json.pre_3lane_20261129` is
  kept). The inputs are unchanged: their md5 is `md5_after` of set_dfpt_sciss.
- The DDK 1WF are the ones sciss0 used: DDK x/y/z took 20 / 20 / 19 iterations to tolwfr 1e-22, each rerun once from
  scratch after a power cut.
- Peak RSS per E-field lane (q2_parity.py): 55.5-55.8 GiB (estimate 57.2).

## ddk_x vs s6: exactly what was compared

`q2_parity.py` compares these values: the iteration count, the converged 2DEtotal of the last ETOT line, the
non-variational 2DEtotal, ek2, the f-sum ratio and 9 energy components. All differences are 0.

`make_rows_SA_Cl_hse.py` also compares all 20 ETOT lines.
- The iteration, 2DEtotal and residual columns are identical.
- The printed dE column differs by up to 1.0e-12 Ha from iteration 9 on (round-off).

The committed sciss0 note says "the ETOT/residual history (q2_parity.py)". q2_parity.py itself compares the count and
the last ETOT only. The line-by-line comparison here supports the wording for the 2DEtotal and residual columns.
