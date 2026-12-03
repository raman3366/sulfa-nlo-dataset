# SA_SO4 stage-5 eps_inf with local fields, case hse (2 Dec 2026)

The NC-scissor case (dfpt_sciss 0.0512653000 Ha, `../set_dfpt_sciss_SA_SO4.json`) of the SA_SO4 Q2 chain is complete.
`SA_SO4-dfpt_anaddb_hse` ended 2026-12-02T12:52:23Z on rit-hpc, so every `SA_SO4-dfpt_*` job is done. E-field x and y
ran on rit-hpc. E-field z was computed on GCP VM s10 and imported into rit-hpc's lane before rit-hpc's own z job started
(PROGRESS 2026-12-01 18:55 IST). The sciss0 case is in `../analysis_sciss0/` (commits f5243d1 and 0b4a11f). Nothing
here changes its committed files. This folder follows SA_Cl's `../../q2_SA_Cl_rithpc_20261126/analysis_hse/`. The
imported z leg is handled the way `../analysis_sciss0/` handled s9's. Nothing here is committed. Times are UTC unless
marked IST.

## Where the files come from

- **Original machine paths:**
  - main copy: `rit-hpc:/data/runs/q2_SA_SO4/SA_SO4/05_abinit_dfpt_eps` (nscf_half, eigcheck, mrgddb, anaddb);
  - lanes: `rit-hpc:/data/runs/q2_SA_SO4/lanes/dfpt_<step>/SA_SO4/05_abinit_dfpt_eps` (DDK x/y/z, E-field x/y/z hse);
  - E-field z hse was computed at `s10:/data/runs/q2_SA_SO4/lanes/dfpt_efield_z_hse/SA_SO4/05_abinit_dfpt_eps`. s10 was
    snlo-s10, gcp-skdt-3, t2d-standard-32 on-demand, ABINIT 10.0.3 be6b0e90, 20 ranks. It is deleted.
- **Keeper copies** (md5 on both ends): `/root/sulfa-nlo-archive/rit-hpc/autobackup/SA_SO4-dfpt_<step>/{work,queue}`,
  each with its own `MD5SUMS`; `LEDGER.tsv` is one level up. The md5 of each work `MD5SUMS` (= the `LEDGER.tsv` column):

  | Step | work MD5SUMS | backed up |
  |---|---|---|
  | efield_x_hse | 5ad07f1f | 2026-12-02T00:49:32Z |
  | efield_y_hse | 9443d120 | 2026-12-02T13:02:07Z |
  | efield_z_hse (rit-hpc's lane with the s10 import) | 53557c44 | 2026-12-02T13:02:34Z |
  | mrgddb_hse, anaddb_hse | 9caa5ecd | 2026-12-02T13:02:49Z / 13:03:05Z |

  The DDK and NSCF steps are shared with sciss0; their keeper copies are listed in `../analysis_sciss0/README.md`.
  The z lane holds the s10 files as imported: `.abo` 64a39aaf, DDB 101e397b, OUT.nc fd83f80a, and the machine-tagged
  `dfpt_efield_z_hse.s10.seg0.log` (8392c62f) and `mem_dfpt_efield_z_hse.s10.seg0.txt` (d407522b). It also holds
  `mem_dfpt_efield_z_hse.seg0.txt`, the memlog of rit-hpc's own z job, which found the imported `.abo` and exited DONE
  in 10 s.
- **s10 pull** (md5 Pi = s10): `/root/sulfa-nlo-archive/skdt3/s10/results/q2_z_hse`. It has the lane folder (MD5SUMS.pull
  a3e68542), s10's queue folder (MD5SUMS.pull 9645f11b), the probe's queue folder and `IMPORT_MD5SUMS.txt`. Its `.abo`,
  DDB, OUT.nc, log and memlog md5s equal the keeper's z lane copies (checked by `run_parity_hse.sh` and the row generator).
- **The z leg's inputs on s10 = rit-hpc's.** s10 read the same NSCF WFK and DDK x/y/z 1WF as rit-hpc's E-field lanes:
  nscf_halfo_WFK 5b5df6fc, ddk_xo_1WF541 58beb4e2, ddk_yo_1WF542 d32e0bca, ddk_zo_1WF543 5888147e.
  - `tools/q2so4_xfer_s10.sh` (committed) streamed each file rit-hpc → Pi pipe → s10. Its log
    `/root/sulfa-nlo-archive/logs/q2so4_xfer_s10.log` (md5 7c1d4161) has, per file, "md5 on s10 ... = rit-hpc", the line
    "all 4 files on s10: ..." at 2026-11-30T14:32:34Z and ends `XFER10_ALL_OK 2026-11-30T14:38:46Z`.
  - The rit-hpc md5 it compared with is the s9 relay's hash, taken on rit-hpc after the step that writes each file had
    ended (`/root/sulfa-nlo-archive/logs/q2so4_xfer_s9.log`, as for sciss0). The s10 relay reused it only while size and
    mtime on rit-hpc still matched (logged per file). The s10 checker's stat of the originals on rit-hpc on 1 Dec
    (`/root/sulfa-nlo-archive/skdt3/s10/predelete_20261201/rit_hpc_stat.tsv`) shows the same size and mtime, 1 link each.
  - s10's pre-delete inventory `/root/sulfa-nlo-archive/skdt3/s10/predelete_20261201/MD5_ALL.vm.tsv` (6408507d, = its
    `MD5SUMS` 1f97e7af, which verifies) has the same four md5s in `lanes/dfpt_efield_z_hse`, plus `efield_z_hse.abi`
    b1772dc7 (= staged).
  - `../LINKS.txt` shows rit-hpc's E-field x/y/z hse lanes link the same source files: the main-copy WFK and the DDK lanes'
    1WF.
- **Copies in `results/stage5/SA_SO4/`** (`copy_anaddb_hse.sh`): `anaddb_eps_hse.{abi,abo}`, `anaddb_eps_hse_anaddb.nc` and
  `eps_hse_DDB` were copied from `autobackup/SA_SO4-dfpt_anaddb_hse/work`. All four md5s match its MD5SUMS: f80f65ef
  (.abi), b3c1cb3e (.abo), 18afa272 (.nc), 375080f9 (DDB). The read-only check on rit-hpc
  (`rithpc_mrgddb_links_hse.txt`) gives the same md5s for the DDB, the .nc and the .abo on rit-hpc, and the keeper md5s for
  the three lane DDBs (be998036 / eabce382 / 101e397b).
- **Formal pull.** A separate workflow ran `../pull_q2_rithpc.sh /root/sulfa-nlo-archive/rit-hpc/runs/q2_SA_SO4`
  (full mode, read-only on rit-hpc) at 18:38-18:41 IST on 2 Dec, after every job had ended. Its `MD5SUMS` (281 files,
  md5 937dd877) verifies with `md5sum -c`. This folder did not run it. The row generator compares 11 hse files of the pull
  with the keeper copies (merged DDB, .nc, .abo, .abi, mrgddb_hse.in, and each lane's `.abo` and DDB): all equal.

## Scripts (run in this order, Pi, repository root)

1. **`copy_anaddb_hse.sh`** copies the four anaddb_hse files (md5 = keeper MD5SUMS) and writes
   `rithpc_mrgddb_links_hse.txt` (read-only `ssh rit-hpc`: readlink of the three main-copy DDBs, `mrgddb_hse.in`, md5 of
   the lane DDBs, the merged DDB, the .nc and the .abo). It ended `COPY_ANADDB_HSE_OK`.
2. **`add_emacro_hse.sh`** appends `== hse` to `results/stage5/SA_SO4/emacro_cart.txt` (now 8e367fe8).
   - It runs `ncdump -v emacro_cart` on msi, with the ABINIT env's ncdump (netCDF 4.9.2), on the mirror copy of the .nc.
     The .nc md5 is checked equal three ways first: keeper MD5SUMS = Pi = msi.
   - The sciss0 section stays byte-for-byte unchanged: the first 404 bytes of the new file `cmp`-equal
     `f5243d1:results/stage5/SA_SO4/emacro_cart.txt` (= HEAD's), and the sciss0 section, split as `dfpt_eps_lf.py` splits
     it, is string-identical. Its provenance line keeps the 1 Dec wording "section hse to be added", because that line is
     part of the unchanged bytes. It ended `EMACRO_HSE_OK`.
3. **`binaries_md5_msi.txt`** records the msi ABINIT env md5s, read again on 2 Dec: abinit be6b0e90, mrgddb 9f1212fb,
   anaddb c5e8dae4. These equal the rit-hpc job gates and the s10 job gate, and `../analysis_sciss0/binaries_md5_msi.txt`.
4. **`../analysis_sciss0/ddb_merge_check.py`**, unchanged (= HEAD, 0551cdcc), with `--sciss-from efield_x_hse.abi` on the
   merged DDB and the keeper lane DDBs x/y/z. Its output is in `ddb_merge_check_hse.txt`, ending **MERGE_CHECK PASS**:
   - The merged DDB has 3313 elements. It equals the sequential overwrite of the lane DDBs x/y/z (1175/1167/1175
     elements) string by string, in the mrgddb input order.
   - Each E-E diagonal comes from its own lane.
   - The dfpt_sciss is 0.0512653 in the merged title (`0.0512653000`), the merged header and the three lane headers. It
     equals the E-field input exactly.
   - There are 6 E-E off-diagonal elements, all present in more than one lane, at most 2.7e-14 (reduced). If another
     lane's value had been kept, eps would change by at most 3.4e-16.
5. **`run_parity_hse.sh VIEW_DIR`** runs the package's `../q2_parity.py` (unchanged, = HEAD) on a read-only symlink view.
   It writes `results/stage5/SA_SO4/q2_parity_hse.json` (9fe88c3f); the run ended `PARITY_HSE_OK`.
   - The view was made at
     `<scratch>/q2so4_hse/q2tree`.
     The JSON's `dest` and its file paths point there. The mapping is that of `../analysis_sciss0/run_parity_sciss0.sh`,
     with the hse lanes:
     - `q2tree/SA_SO4/05_abinit_dfpt_eps` → `autobackup/SA_SO4-dfpt_anaddb_hse/work`;
     - `q2tree/lanes/dfpt_<step>/SA_SO4/05_abinit_dfpt_eps` → `autobackup/SA_SO4-dfpt_<step>/work` (ddk_x/y/z,
       efield_x/y_hse);
     - `q2tree/queue/SA_SO4-dfpt_<step>` → `autobackup/SA_SO4-dfpt_<step>/queue`.
   - **efield_z_hse is mapped as s9's z leg was.** Its lane folder holds per-file links to the keeper's z lane, except the
     two memlogs. The memlog is s10's own file under its s10 name (from the s10 pull; md5 d407522b = the keeper's
     `.s10.seg0` copy, checked). `queue/SA_SO4-dfpt_efield_z_hse` is the s10 pull queue, the run that computed the leg.
     The reasons are those of the sciss0 view: `q2_parity.py`'s memlog regex returns None on the machine-tagged name
     `mem_dfpt_efield_z_hse.s10.seg0.txt`, and rit-hpc's own z memlog and queue belong to the 10-s no-op job.
   - The sciss0 E-field lanes are not in this view; their parity is `q2_parity_sciss0.json`.
   - Consequences in the JSON: z_hse's wall time (58117.5 s = 16.14 h) and memory (peak 102.46 GiB, lowest
     MemAvailable 21.80 GiB) are s10's; the `estimate_wall_h` and `gate_GiB` (136) beside them are the rit-hpc estimates
     (s10's gate was 110 GiB). The `dfpt_ddk_y` entry is ddk_y's first segment, as in the sciss0 JSON.
6. **`build_config_SA_SO4.py`** rewrites `results/stage5/dfpt_eps_lf_config_SA_SO4_20261201.json` in place (now
   93e40590), as SA_Cl's hse builder rewrote its config.
   - It first reruns the committed sciss0 builder (`../analysis_sciss0/build_config_SA_SO4.py`, = HEAD) unchanged except
     its output path (one line, into a temporary file). That output equals the committed config (f5243d1) byte for byte, so the
     SA_ClO4 control, `frame`, `dfpt_settings`, `out` and the sciss0 case are re-derived from the run files.
   - It takes those parts from it and asserts them equal to f5243d1. Only `note` changes; the hse case is appended.
     `git diff` shows exactly that (the note line changed, and 15 lines added for the case).
   - The hse case: `expect_sciss_Ha` from the three E-field inputs' `dfpt_sciss`, `scissor_note`, `scissor_check`, the
     IPA reference, `efield_runs` (rit-hpc x/y; s10 z with machine, binary, ranks, dates, the probe, the four input md5s
     from the transfer log and the s10 inventory) and `source`.
   - `scissor_check` records every written form of the scissor. All parse to the same double, |difference| exactly 0 Ha:
     the E-field inputs `0.0512653000`; the merged DDB title `0.0512653000`; the DDB header `0.51265300000000D-01`;
     `optic_hse.in` `0.0512653000`; the analysis JSON `0.0512653`; `results/stage2/SA_SO4/scissor_nc.json` scissor_Ha
     `0.0512653`. The last is the source cited by summary.csv row SA_SO4 scissor_NC.
   - The IPA reference is `results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_analysis.json` (c6a6cf81): optic 10.8.3
     c038e3cd (the same binary as the PBE reference), scissor 0.0512653 Ha (no guard: the scissor is not 0), nband_sum
     1824 = 6 × nocc 304. Its symmetry and system blocks equal the PBE reference's. Its `optic_hse.in` (scissor,
     nband_sum) and the run_meta input md5 are checked in the msi archive.
7. **`run_lf_msi.sh`** runs `scripts/dfpt_eps_lf.py` on msi, unchanged (313ea5b5 = HEAD), for the control, SA_SO4 sciss0
   and SA_SO4 hse.
   - The 16 inputs are synced to the mirror, and their md5s are checked equal to the Pi's.
   - Outputs: `results/stage5/SA_SO4/eps_inf_lf_vs_ipa.{json,txt}` (5d2c6fd9 / ff5f0f76) and the control's output in
     `results/stage5/SA_SO4/control_SA_ClO4_20261202/` (373ec966 / c9e47800). The 1 Dec control output stays in
     `control_SA_ClO4/`.
   - The control txt is byte-identical to the committed SA_ClO4 txt. The control json differs from the committed one
     only in `config` and `note`. The control reproduces 0.14690 / 0.12807; the script stops otherwise.
   - The mirror's SA_ClO4 outputs were restored from the Pi (md5 checked).
   - In the new JSON the sciss0 case differs from HEAD's only in `dfpt.emacro_md5`, because the emacro file gained the hse
     section. The new txt is HEAD's txt plus 7 appended hse lines.
   - `--check` reran everything into a temporary folder. All four outputs were byte-identical.
8. **`recheck_sciss0_rows.sh`** runs the committed sciss0 row generator (= HEAD) with `--test` on this run's outputs. The
   only change (sed, one line) is the control path, `control_SA_ClO4_20261202`. Both rows equal summary.csv lines 616/617
   in every column except git_commit (`SCISS0_ROWS_SAME`). No path in the rows changed: the config and the JSON keep their
   names.
9. **`make_rows_SA_SO4_hse.py`** makes the rows eps_inf_DFPT_xx_yy_zz_hse and Delta_n_static_DFPT_hse.
   - The quantities, units, formats and note structure are SA_Cl's hse rows'. The checks of the sciss0 generator are
     added:
     - the merge check is run inside (`../analysis_sciss0/ddb_merge_check.py`);
     - the binaries are compared with `binaries_md5_msi.txt`;
     - the main-copy links and the rit-hpc md5s are read from `rithpc_mrgddb_links_hse.txt`;
     - the z leg: the imported files = the s10 pull; the s10 probe; its four inputs (s10 transfer log, the s9 relay's
       hashes and their times, the size and mtime the s10 relay compared, the s10 checker's rit-hpc stat, the s10
       inventory, `../LINKS.txt`);
     - the inputs that ran = `../STAGING_MD5SUMS` = the keeper `MD5SUMS` = `md5_after` of `../set_dfpt_sciss_SA_SO4.json`;
       s10's z input = its inventory = `../s10/STAGING_S10_MD5SUMS`;
     - the job edits (below) against the committed package jobs and the kept `.pre_*` copies; s10's job = the committed
       `../s10/SA_SO4-dfpt_efield_z_hse.json`, with no `.pre_*` copy;
     - the PROGRESS rows that record the edits and the s10 import;
     - convergence and restart lines, and the s10 runner's adoption (below);
     - the IPA Delta n = row Delta_n_static_IPA_v4_ar1083 (value, source file and md5);
     - the formal pull, if it exists: 11 hse files = the keeper copies.
   - git_commit = HEAD. **Default:** it writes `results/stage5/SA_SO4/candidate_rows_hse.csv` only if HEAD holds all
     **39** cited or compared repository files unchanged. Otherwise it stops and writes nothing.
   - **`--test OUT.csv`** writes OUT.csv instead, never the candidate path, and lists the files HEAD does not hold yet. Its
     git_commit is a placeholder (HEAD at the trial) and is never appended.
   - The trial run on 2 Dec (`--test`, HEAD e3ccc0f) wrote
     `<scratch>/q2so4_hse/candidate_rows_hse.test.csv`
     (973c543f). It reported the 14 files HEAD does not hold yet, all in the three uncommitted paths:
     `results/stage5/SA_SO4/` (9), the config, and this folder (4). The other 25 equal HEAD.
10. **`tools/append_rows.py`** dry run (no `--yes`) on the `--test` output printed "2 rows OK for append (dry run)".
    `summary.csv` is unchanged (md5 1fd1b531, 622 lines). This dry run cannot catch a placeholder git_commit.
11. **Order for the rows of record (the lead's steps; this folder commits nothing):**
    1. Commit this folder, `results/stage5/SA_SO4/` (the hse files, `emacro_cart.txt`, `eps_inf_lf_vs_ipa.{json,txt}`,
       `q2_parity_hse.json`, `control_SA_ClO4_20261202/`) and `results/stage5/dfpt_eps_lf_config_SA_SO4_20261201.json`.
    2. Run `python3 -I validation/q2_SA_SO4_rithpc_20261129/analysis_hse/make_rows_SA_SO4_hse.py` with no option. It must
       print "HEAD holds all 39 cited files", and git_commit must be that commit.
    3. Dry-run `python3 tools/append_rows.py results/stage5/SA_SO4/candidate_rows_hse.csv`, then append with `--yes`.
    4. Commit the candidate with `summary.csv`, as for sciss0 (f5243d1, then 0b4a11f).

## Convergence and restarts (hse E-fields; from the .abo, status.json and runner logs)

- **E-field legs.** Each `.abo` has "Calculation completed." once. vres2 7.53E-13 / 4.23E-13 / 1.02E-13 (x/y/z), below
  tolvrs 1.00E-12, in 22 / 22 / 23 iterations, on 20 ranks.
  - x and y on rit-hpc: one segment each, from scratch (status `restarts` 0, one `started` event, `abinit_restart` START,
    no .abo yet), no `adopted` event. Wall 43478.9 s (12.08 h, 1 Dec 12:44:13Z to 2 Dec 00:48:52Z) and 43380.4 s
    (12.05 h, 2 Dec 00:48:52Z to 12:51:52Z). y converged at about 11:29Z: in the keeper's `autobackup/SA_SO4-dfpt_efield_y_hse/work/mem_dfpt_efield_y_hse.seg0.txt` the end phase starts between 11:28:53Z and 11:29:53Z (rss_sum 74.3 -> 110.9 GB); the end phase took the rest, as x's did.
  - z on s10: one segment from scratch (`restarts` 0, START), 58117.5 s (16.14 h, 30 Nov 21:11:20Z to 1 Dec 13:19:57Z;
    abinit exited 13:18:48Z). The s10 runner service was stopped and restarted once during the leg, at 1 Dec 06:25:41Z
    (same boot id, no VM reboot). Its abinit processes kept running and the new runner adopted the job (`adopted` event,
    the same pid 6345; runner journal in the s10 inventory `boot_side/`, md5 checked). abinit was not interrupted. The
    cause of that runner restart is not recorded in PROGRESS.md.
  - rit-hpc's own z job ran after y_hse, found the imported converged `.abo` (`abinit_restart.py` DONE) and exited in
    10 s without computing. mrgddb_hse and anaddb_hse then ran on rit-hpc in 10 s each (2 Dec 12:52:03-12:52:23Z).
- **s10 probe.** Before the leg, s10 ran x_sciss0 with nstep 1 (`../s10/README.md` B6). Its first ETOT line
  (`/root/sulfa-nlo-archive/skdt3/s10/predelete_20261201/small/runs/q2_SA_SO4/_probe/SA_SO4/05_abinit_dfpt_eps/probe_etot1.txt`,
  md5 8de62d1a = the s10 inventory, and the same bytes as s9's probe) equals rit-hpc's x_sciss0
  `-ETOT  1  -71.053260756097 ...` in every column.
- **Inputs.** The inputs that ran equal the staged package (`../STAGING_MD5SUMS`), the keeper `MD5SUMS` and `md5_after`
  of `../set_dfpt_sciss_SA_SO4.json`: efield_x/y/z_hse.abi 73cccb82 / 65c38921 / b1772dc7, mrgddb_hse.in 78ccec61,
  anaddb_eps_hse.abi f80f65ef. s10's z input is the same (b1772dc7, s10 inventory).
- **Job edits (scheduling only).** Each `job.json` that ran equals the committed package job (`../jobs/`) except these
  fields. The kept `.pre_*` copy of each edited job equals the package job:
  - 30 Nov (PROGRESS 2026-11-30 05:19 IST, "6 E-fields 40 → 60 h"): `timeout_h` E-field x/y/z_hse 40 → 60 h.
    `job.json.pre_timeout_20261130` is kept. The z job is rit-hpc's own, which did not compute.
  - The DDK edits shared with sciss0 (29 Nov `depends_on`, 30 Nov ddk_z `timeout_h`) are checked again; they are in
    `../analysis_sciss0/README.md`.
  - mrgddb_hse and anaddb_hse are unedited. s10's z job equals the committed `../s10/SA_SO4-dfpt_efield_z_hse.json`
    (as a dict) and has no `.pre_*` copy.
  - No segment came near its timeout. The longest was 16.14 h (s10's z leg), and `stop_reason` is null in every
    status.json.
- **DDKs and NSCF** are shared with sciss0: DDK x/z 22 iterations each, DDK y 14 + 8 (clean `abinit.exit` stop, then
  RESTART from its own 1WF), tolwfr 1e-22; NSCF eigenvalues = s6's V4 IBZ NSCF to 2.2e-13 Ha (eigcheck PASS, 18 k).
- **No reference run.** SA_SO4 has no earlier DFPT run, so no E-field step can be compared step by step with another
  run. The cross-machine checks are the s10 probe (E-field x_sciss0, first SCF step) and the md5 equality of all four large
  inputs of the z leg.
- **Memory** (`q2_parity.py`): E-field peak 105.78 / 105.73 GiB on rit-hpc (x/y; lowest MemAvailable 69.87 / 67.87 GiB)
  and 102.46 GiB on s10 (z; lowest MemAvailable 21.80 GiB; the s10 memlog shows up to 31.7 GiB of its 32 GiB swap in use
  in the end phase, no OOM, as PROGRESS 1 Dec 18:55 IST records); estimate 107.4 GiB.

## Numbers (`results/stage5/SA_SO4/eps_inf_lf_vs_ipa.txt`)

- **DFPT eps_inf, hse** (dfpt_sciss 0.0512653 Ha), calculation frame x‖a, y‖b, z‖c: xx/yy/zz 2.43885 / 2.34321 / 2.73839.
  The off-diagonals are ≤ 1.4e-32, and the DDB-derived eps agrees with emacro_cart to 5.3e-15.
- **Principal n:** 1.53076 (y = b) / 1.56168 (x = a) / 1.65481 (z = c), so **Delta n 0.12405**.
- **IPA reference:** optic at the same NC scissor, nband_sum 1824, 0.00816 eV, gives Delta n 0.13345 (= row
  Delta_n_static_IPA_v4_ar1083), so local fields change Delta n by **−7.0 %** (principal eps −12.7 / −15.2 / −12.8 %,
  y/x/z; mean eps −13.55 %). At sciss0 the change is −14.4 %.
- **Scissor effect on DFPT:** against the committed sciss0 rows the NC scissor changes eps xx/yy/zz by −6.3 / −6.1 / −7.9 %
  and Delta n by −14.2 % (0.14456 → 0.12405).
- **IPA band residual** (HSE-scissor band scan, 1368 → 1824 bands): static Re eps +0.43 % (max over xx/yy/zz), Delta n
  −0.19 %.

## Review fixes (2 Dec 2026, before the rows of record)

Two independent reviews (provenance; numbers and physics) returned READY with minor issues only. Fixed in
`make_rows_SA_SO4_hse.py` before the commit: the NC scissor in level_of_theory is printed with 4 decimals (1.3950 eV, as
the SA_SO4 scissor_NC row); the formal pull is required (MD5SUMS 937dd877) so the official rows cannot silently drop its
citation; the peak-memory clause states that z's 102.5 GiB is RSS on s10 with up to 31.7 GiB of swap in use (computed
from s10's memlog), while x and y ran on rit-hpc without swap. `q2_parity_hse.json` paths point into a scratch
view, as the committed sciss0 json does: `run_parity_hse.sh NEWDIR` rebuilds the view (mapping in the script) and
reproduces the JSON, identical except for the view path (checked by the provenance review).
