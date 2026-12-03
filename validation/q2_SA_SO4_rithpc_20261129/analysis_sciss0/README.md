# SA_SO4 stage-5 eps_inf with local fields, case sciss0 (1 Dec 2026)

The sciss0 case (dfpt_sciss 0) of the SA_SO4 Q2 chain is complete. `SA_SO4-dfpt_anaddb_sciss0` ended
2026-12-01T12:44Z on rit-hpc. The E-field z leg was computed on GCP VM s9 and imported into rit-hpc's lane before
rit-hpc's own z job started (PROGRESS 2026-12-01 12:45 IST). The hse case (NC scissor 0.0512653 Ha,
`../set_dfpt_sciss_SA_SO4.json`) is still running and is added later. This folder follows the SA_Cl recipe:
`../../q2_SA_Cl_rithpc_20261126/analysis_sciss0/`, with the later fixes from `../analysis_hse/` there.
Nothing here is committed. Times are UTC unless marked IST.

## Where the files come from

- **Original machine paths:**
  - main copy: `rit-hpc:/data/runs/q2_SA_SO4/SA_SO4/05_abinit_dfpt_eps` (nscf_half, eigcheck, mrgddb, anaddb);
  - lanes: `rit-hpc:/data/runs/q2_SA_SO4/lanes/dfpt_<step>/SA_SO4/05_abinit_dfpt_eps` (DDK x/y/z, E-field x/y/z);
  - E-field z was computed at `s9:/data/runs/q2_SA_SO4/lanes/dfpt_efield_z_sciss0/SA_SO4/05_abinit_dfpt_eps`. s9 was
    snlo-s9, gcp-skdt-2, t2d-standard-32, ABINIT 10.0.3 be6b0e90, 20 ranks. It is deleted.
- **Keeper copies** (md5 on both ends): `/root/sulfa-nlo-archive/rit-hpc/autobackup/SA_SO4-dfpt_<step>/{work,queue}`,
  each with its own `MD5SUMS`; `LEDGER.tsv` is one level up. The md5 of each work `MD5SUMS` (= the `LEDGER.tsv` column):

  | Step | work MD5SUMS |
  |---|---|
  | nscf_half, eigcheck | 588a433e |
  | ddk_x | 8a78df1b |
  | ddk_y | 0f3a120e |
  | ddk_z | 935559ea |
  | efield_x_sciss0 | 7c89eded |
  | efield_y_sciss0 | f6facc4b |
  | efield_z_sciss0 | 0448572b |
  | mrgddb_sciss0, anaddb_sciss0 | 6a3d88df |

  The z lane holds the s9 files as imported: `.abo` e680a142, DDB 662020ab, and the machine-tagged
  `dfpt_efield_z_sciss0.s9.seg0.log` / `mem_dfpt_efield_z_sciss0.s9.seg0.txt`.
- **s9 pull** (md5 Pi = s9): `/root/sulfa-nlo-archive/skdt2/s9/results/q2_z_sciss0`. It has the lane folder (MD5SUMS.pull
  d73ffae4), s9's queue folder (MD5SUMS.pull 5fdb4475) and `IMPORT_MD5SUMS.txt`. Its `.abo`, DDB and memlog md5s equal
  the keeper's z lane copies.
- **The z leg's inputs on s9 = rit-hpc's.** s9 read the same NSCF WFK and DDK x/y/z 1WF as rit-hpc's E-field lanes.
  `tools/q2so4_xfer_s9.sh` (committed, e03060d) hashed each file on rit-hpc, relayed it via the Pi and checked the md5 on
  s9: nscf_halfo_WFK 5b5df6fc, ddk_xo_1WF541 58beb4e2, ddk_yo_1WF542 d32e0bca, ddk_zo_1WF543 5888147e.
  - The log `/root/sulfa-nlo-archive/logs/q2so4_xfer_s9.log` (md5 f82c3663) ends with "all 4 files on s9: ..." at
    2026-11-30T12:48:54Z and then `XFER_ALL_OK`.
  - Each file was hashed on rit-hpc after the step that writes it had ended. ddk_yo_1WF542 was hashed at 07:14:18Z, after
    DDK y's restart ended (06:42:30Z); `ddk_y_restart.abi` writes the same `ddk_yo` prefix.
  - s9's pre-delete inventory `/root/sulfa-nlo-archive/skdt2/s9/predelete_20261201/MD5_ALL.vm.tsv` (e509b4de, = its
    `MD5SUMS`) has the same four md5s in `lanes/dfpt_efield_z_sciss0`, plus `efield_z_sciss0.abi` 8830e045 (= staged).
  - `../LINKS.txt` shows rit-hpc's E-field x/y/z lanes link the same source files: the main-copy WFK and the DDK lanes' 1WF.
  - The probe (below) compares only the first SCF step of E-field x. The md5 equality covers all four large inputs of the
    z leg.
- **Copies in `results/stage5/SA_SO4/`:** `anaddb_eps_sciss0.{abi,abo}`, `anaddb_eps_sciss0_anaddb.nc` and
  `eps_sciss0_DDB` were copied from `autobackup/SA_SO4-dfpt_anaddb_sciss0/work`. All four md5s match its MD5SUMS:
  238bfc2e (.abi), 345f6cb0 (.abo), 22fe4fd0 (.nc), cd97567b (DDB). The read-only check on rit-hpc
  (`rithpc_mrgddb_links_sciss0.txt`) gives the same md5s for the DDB, the .nc and the .abo on rit-hpc.

## Scripts (run in this order, Pi, repository root)

1. **`add_emacro_sciss0.sh`** writes `results/stage5/SA_SO4/emacro_cart.txt` (b54a4c63) with one section, `== sciss0`.
   - It runs `ncdump -v emacro_cart` on msi, with the ABINIT env's ncdump (netCDF 4.9.2), on the mirror copy of the .nc.
     The .nc md5 is checked equal three ways first: keeper MD5SUMS = Pi = msi.
   - The format is the same as SA_Cl's file (1945f0d). Its provenance line says the hse section is still to come.
   - The hse case is appended after these bytes, the way `../../q2_SA_Cl_rithpc_20261126/analysis_hse/add_emacro_hse.sh`
     appended SA_Cl's. The sciss0 bytes do not change.
2. **`binaries_md5_msi.txt`** records the msi ABINIT env md5s: abinit be6b0e90, mrgddb 9f1212fb, anaddb c5e8dae4.
   - These equal the rit-hpc job gates and the s9 job gate (be6b0e90).
   - They are the same as SA_Cl's `analysis_hse/binaries_md5_msi.txt`.
3. **`ddb_merge_check.py`** is SA_Cl's `analysis_hse` checker with its logic unchanged; only the docstring differs.
   Its output is in `ddb_merge_check_sciss0.txt`, ending **MERGE_CHECK PASS**:
   - The merged DDB has 3313 elements. It equals the sequential overwrite of the lane DDBs x/y/z (1175/1167/1175
     elements) string by string, in the mrgddb input order.
   - Each E-E diagonal comes from its own lane.
   - The dfpt_sciss is 0.0 in the merged title, the merged header and the three lane headers. It equals the E-field
     input exactly.
   - There are 6 E-E off-diagonal elements, all present in more than one lane, at most 3.6e-14 (reduced). If another
     lane's value had been kept, eps would change by at most 4.2e-16. This is within the s9 README's "≤ 6e-14" for
     cross-lane off-diagonals.
   - `rithpc_mrgddb_links_sciss0.txt` is a read-only check on rit-hpc. The three main-copy DDBs that
     `mrgddb_sciss0.in` names are symlinks to the lane files. The lane DDB md5s d43bcaea / 13ee0586 / 662020ab equal the
     keeper MD5SUMS.
4. **`run_parity_sciss0.sh VIEW_DIR`** runs the package's `../q2_parity.py` (unchanged, = HEAD) on a read-only symlink
   view. It writes `results/stage5/SA_SO4/q2_parity_sciss0.json` (d72e3383); the run ended `PARITY_SCISS0_OK`.
   - The view was made at `<scratch>/q2so4_sciss0/q2tree`.
     The JSON's `dest` and its file paths point there. They map as follows:
     - `q2tree/SA_SO4/05_abinit_dfpt_eps` → `autobackup/SA_SO4-dfpt_anaddb_sciss0/work`;
     - `q2tree/lanes/dfpt_<step>/SA_SO4/05_abinit_dfpt_eps` → `autobackup/SA_SO4-dfpt_<step>/work`;
     - `q2tree/queue/SA_SO4-dfpt_<step>` → `autobackup/SA_SO4-dfpt_<step>/queue`.
   - **efield_z_sciss0 is mapped differently.** Its lane folder holds per-file links to the keeper's z lane, except the
     two memlogs. The memlog is s9's own file under its s9 name (from the s9 pull; md5 2bdfddb7 = the keeper's
     `.s9.seg0` copy, checked). `queue/SA_SO4-dfpt_efield_z_sciss0` is the s9 pull queue, the run that computed the leg.
   - There are two reasons for this:
     - `q2_parity.py`'s memlog regex `mem_(dfpt_\w+?)\.seg\d+\.txt` returns None on the machine-tagged name
       `mem_dfpt_efield_z_sciss0.s9.seg0.txt`, while its glob still matches it. A plain view would crash with an
       AttributeError (checked in Python, not by running it).
     - rit-hpc's own z memlog and queue belong to the 10-s job that found the imported `.abo` and exited DONE.
   - Consequences in the JSON:
     - z_sciss0's wall time (62359.3 s = 17.32 h) and memory (peak 105.15 GiB, lowest MemAvailable 19.42 GiB) are s9's.
     - The `estimate_wall_h` and `gate_GiB` (136) beside them are the rit-hpc estimates. s9's own gate was 110 GiB.
     - The `dfpt_ddk_y` entry is ddk_y's first segment (`ddk_y.abo`: 14 iterations, residm 8.9e-16, not converged),
       because `q2_parity.py` reads only `<step>.abo`. The converged result is `ddk_y_restart.abo` (step 5).
5. **`build_config_SA_SO4.py`** writes `results/stage5/dfpt_eps_lf_config_SA_SO4_20261201.json` (d5c712ab).
   - The sciss0 `efield_runs` also records that s9 read the same NSCF WFK and DDK 1WF as rit-hpc (the four md5s above,
     parsed from the transfer log and checked against s9's inventory). This was added after the review of 1 Dec; the
     earlier version (6e12bd99) differed only in that clause.
   - The SA_ClO4 control is copied unchanged from the SA_Cl config, which equals the KDP_b config's.
   - SA_SO4 sciss0 is added. Every setting is read from the run files: the inputs, the .abo, job gates, queue logs and
     status, and the eigcheck.
   - The frame is the text of SA_SO4's committed rows (`summary.csv` Delta_n_static_IPA_v4_ar1083). The script checks
     it against the E-field input's cell (a 9.6543, b 9.7591, c 18.579 A) and the IPA JSON's Pbcn / mmm.
   - The IPA reference is `results/stage3/SA_SO4/msi_reruns_ar1083/optic_pbe_analysis.json`: optic 10.8.3 c038e3cd,
     scissor 1e-10 Ha guard (`validation/v4/SA_SO4/GUARD_20261126.md`), nband_sum 1824 = 6 × nocc 304. Its `optic_pbe.in`
     and run_meta input md5 are checked in the msi archive.
6. **`run_lf_msi.sh`** runs `scripts/dfpt_eps_lf.py` on msi, unchanged (313ea5b5), for the control and SA_SO4 sciss0.
   - The 13 inputs are synced to the mirror, and their md5s are checked equal to the Pi's.
   - Outputs: `results/stage5/SA_SO4/eps_inf_lf_vs_ipa.{json,txt}` (3e35e2a9 / 4f71a693) and the control's output in
     `results/stage5/SA_SO4/control_SA_ClO4/`. The control txt is byte-identical to the committed SA_ClO4 txt
     (c9e47800). The control json differs from the committed one only in `config` and `note`. The control reproduces
     0.14690 / 0.12807; the script stops otherwise.
   - The mirror's SA_ClO4 outputs were restored from the Pi (md5 checked).
   - `--check` reran everything into a temporary folder. All four outputs were byte-identical. It was run again with the
     final config (d5c712ab): all four outputs byte-identical again (`dfpt_eps_lf.py` does not copy `efield_runs`).
7. **`make_rows_SA_SO4_sciss0.py`** makes the rows eps_inf_DFPT_xx_yy_zz_sciss0 and Delta_n_static_DFPT_sciss0.
   - The quantities, units, formats and note structure are SA_Cl's sciss0 rows'. The hse generator's checks are added:
     - the merge check is run inside;
     - the binaries are compared with `binaries_md5_msi.txt`;
     - the IPA PBE Delta n is checked against the note of the committed IPA row;
     - the main-copy links are read from `rithpc_mrgddb_links_sciss0.txt`.
   - Checks added after the review of 1 Dec:
     - the z leg's four inputs: transfer log, each hash time after its step's end, s9 inventory, `../LINKS.txt`;
     - the inputs that ran = `../STAGING_MD5SUMS` (and the keeper `MD5SUMS`), DDK y's restart input = `ddk_y.abi` plus
       its two restart lines;
     - the job edits (see "Job edits" below) against the committed package jobs and the kept `.pre_*` copies;
     - the two PROGRESS rows that record the edits.
   - git_commit = HEAD. **Default:** it writes `results/stage5/SA_SO4/candidate_rows_sciss0.csv` only if HEAD holds all
     **33** cited or compared repository files unchanged. Otherwise it stops and writes nothing.
   - **`--test OUT.csv`** (as SA_Cl's `make_rows_SA_Cl_hse.py --test`) writes OUT.csv instead, never the candidate path,
     and lists the files HEAD does not hold yet. Its git_commit is a placeholder (HEAD at the trial) and is never appended.
   - The first version wrote a `--pre-commit` trial to the candidate path itself, citing dbdf4f1, which holds none of the
     new files. `tools/append_rows.py` only checks that the commit exists, so its dry run passed. That file was removed
     from `results/stage5/SA_SO4/`. A copy (753bf87a) is at
     `<scratch>/q2so4_sciss0/before_fix/candidate_rows_sciss0.placeholder_dbdf4f1.csv`.
   - The trial run on 1 Dec (`--test`, HEAD dbdf4f1) reported the 14 files HEAD does not hold yet. All 14 are in the three
     uncommitted paths: `results/stage5/SA_SO4/` (9), the config, and this folder (4). The other 19 equal HEAD.
8. **`tools/append_rows.py`** dry run (no `--yes`) on the `--test` output printed "2 rows OK for append (dry run)".
   `summary.csv` is unchanged (md5 7cbbd625, 615 lines). This dry run cannot catch a placeholder git_commit.
9. **Order for the rows of record (the lead's steps; this folder commits nothing):**
   1. Commit this folder, `results/stage5/SA_SO4/` and `results/stage5/dfpt_eps_lf_config_SA_SO4_20261201.json`.
   2. Run `python3 -I validation/q2_SA_SO4_rithpc_20261129/analysis_sciss0/make_rows_SA_SO4_sciss0.py` with no option. It
      must print "HEAD holds all 33 cited files", and git_commit must be that commit.
   3. Dry-run `tools/append_rows.py` on the candidate, then append with `--yes`.
   4. Commit the candidate with `summary.csv`, as SA_Cl did (1945f0d, then 1e63854).

## Convergence and restarts (from the .abo, status.json and runner logs)

- **Inputs.** The inputs that ran equal the staged package (`../STAGING_MD5SUMS`) and the keeper `MD5SUMS`:
  nscf_half.abi 39f9acfe, ddk_x/y/z.abi 3f93f326 / f809f1b7 / d950cb9e, efield_x/y/z_sciss0.abi a2724fd8 / bd13c7ad /
  8830e045, mrgddb_sciss0.in ac707f18, anaddb_eps_sciss0.abi 238bfc2e. s9's z input is the same (8830e045, s9 inventory).
  DDK y's restart input `ddk_y_restart.abi` is `ddk_y.abi` plus `ird1wf 1`, `indata_prefix "ddk_y_rs"` and a title
  suffix, written by `abinit_restart.py`.
- **Job edits (scheduling only).** Six of this case's jobs were edited on rit-hpc, seven edits in all. Each `job.json`
  that ran equals the committed package job (`../jobs/`) except these fields. The first kept `.pre_*` copy of each edited
  job equals the package job, and each later state differs from the one before only in that edit's fields:
  - 29 Nov (PROGRESS 2026-11-29 12:54 IST): DDK x/y/z `depends_on` [eigcheck, SA_Cl efield_y_hse, SA_Cl efield_z_hse] →
    [eigcheck, SA_Cl efield_y_hse], so that SA_Cl efield_y_hse could run as a 3rd E-field lane. An annotation was
    appended to `note`. `job.json.pre_3lane_20261129` is kept.
  - 30 Nov (PROGRESS 2026-11-30 05:19 IST): `timeout_h` ddk_z 36 → 45 h and E-field x/y/z_sciss0 40 → 60 h.
    `job.json.pre_timeout_20261130` is kept. The z job is rit-hpc's own, which did not compute.
  - nscf_half, eigcheck, link_ddk, mrgddb_sciss0 and anaddb_sciss0 are unedited. s9's z job equals the committed
    `../s9/SA_SO4-dfpt_efield_z_sciss0.json` and has no `.pre_*` copy.
  - No segment came near its timeout. The longest was 17.32 h (s9's z leg), and `stop_reason` is null in every
    status.json. DDK y's first segment ended by abinit.exit (below).
- **E-field legs.** E-field x/y/z each has "Calculation completed.". vres2 is 1.38E-13 / 2.96E-13 / 1.08E-13, below tolvrs
  1.00E-12, in 24 / 26 / 25 iterations, on 20 ranks. Each ran once from scratch in one segment (restarts 0, abinit_restart
  START): x and y on rit-hpc, z on s9.
- **s9 probe.** The probe ran x_sciss0 with nstep 1 on s9. Its first ETOT line
  (`/root/sulfa-nlo-archive/skdt2/s9/predelete_20261201/small/runs/q2_SA_SO4/_probe/SA_SO4/05_abinit_dfpt_eps/probe_etot1.txt`,
  md5 8de62d1a = s9 inventory) equals rit-hpc's x_sciss0 `-ETOT  1  -71.053260756097 ...` in every column.
- **DDKs.** DDK x and z converged to tolwfr 1e-22 in 22 iterations each, one segment each.
- **DDK y restart.** DDK y was stopped cleanly by `abinit.exit` at 04:19Z on 30 Nov, after 14 iterations (7.26 h into the
  segment, residual 8.911E-16). This was not the 24-h timer. It then RESTARTed from its own 1WF (`ddk_y_restart.abi`:
  `ird1wf 1` + `indata_prefix`), and converged to 1e-22 in 8 more iterations (status restarts 1). Who or what created
  that `abinit.exit` is not in PROGRESS.md or the keeper log.
  - This differs from SA_Cl, whose reruns started from scratch and reused no partial 1WF.
- **NSCF.** NSCF half ran on 10 ranks. Its eigenvalues equal s6's V4 IBZ NSCF to 2.2e-13 Ha (eigcheck PASS, 18 k,
  tol 1e-6 Ha).
- **No reference run.** SA_SO4 has no earlier DFPT run, so no step can be compared step by step with another run (SA_Cl
  compared ddk_x with s6). There are two cross-machine checks. The s9 probe covers E-field x at the first SCF step, and
  the md5 equality covers all four large inputs of the z leg ("Where the files come from").
- **Memory.** Peak memory (`q2_parity.py`): DDK 65.5 GiB; E-field 105.75 / 105.78 / 105.15 GiB (est. 107.4); NSCF 19.45 GiB.

## Numbers (`results/stage5/SA_SO4/eps_inf_lf_vs_ipa.txt`)

- **DFPT eps_inf, sciss0**, calculation frame x‖a, y‖b, z‖c: xx/yy/zz 2.60284 / 2.49477 / 2.97234. The off-diagonals are
  ≤ 1.4e-32, and the DDB-derived eps agrees with emacro_cart to 5.8e-15.
- **Principal n:** 1.57948 (y = b) / 1.61333 (x = a) / 1.72405 (z = c), so **Delta n 0.14456**.
- **IPA reference:** optic PBE, 1e-10 Ha guard, 0.00816 eV, gives Delta n 0.16893, so local fields change Delta n by
  **−14.4 %**.

## For the hse case (later)

- The config keeps the parts both cases share in `frame`, `dfpt_settings` and `out`: geometry, k, bands, GS, NSCF and
  DDK on rit-hpc, and the binaries.
- Whatever belongs to the sciss0 E-field legs is in the sciss0 case, under `efield_runs` and `source`: the machines, the
  dates and the s9 leg.
- An hse builder can therefore:
  - assert that SA_ClO4, `frame`, `dfpt_settings`, `out` and the sciss0 case equal this file;
  - append its own case, with its own `efield_runs` (s10 legs);
  - append `== hse` to `emacro_cart.txt` after the 404 sciss0 bytes.
- `ddb_merge_check.py` works unchanged with `--sciss-from efield_x_hse.abi`. `run_parity_sciss0.sh` shows how to map an
  imported lane.
- `make_rows_SA_SO4_sciss0.py` reads only `cases[0]`, which must be sciss0, from the LF JSON and the config. It does not
  stop when an hse case follows. A recheck of the sciss0 rows can run it unchanged with `--test OUT.csv`, with the control
  path changed by sed if the hse run writes its control elsewhere. This is the analogue of SA_Cl's
  `analysis_hse/recheck_sciss0_rows.sh`.
  - Simulated on 1 Dec: a copy of the JSON and config with a second case appended. The script ran, and its rows equalled
    the `--test` rows except for the config path in note2, which pointed at the copy.
