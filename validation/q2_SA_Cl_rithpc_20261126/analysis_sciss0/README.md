# SA_Cl stage-5 eps_inf with local fields, case sciss0 (29 Nov 2026)

Scripts that made the sciss0 analysis records (run 29 Nov 2026, workflow wf_886b8b58-ec1; two independent verifications
READY-WITH-FIXES, fixes applied here):
- `build_config_SA_Cl.py`: writes `results/stage5/dfpt_eps_lf_config_SA_Cl_20261129.json` (SA_ClO4 control unchanged + SA_Cl sciss0).
- `ddb_merge_check.py`: the merged DDB equals the three lane DDBs element by element (mrgddb input order, last lane wins).
- `make_rows_SA_Cl_sciss0.py`: candidate summary.csv rows from `results/stage5/SA_Cl/eps_inf_lf_vs_ipa.json`, the run files
  in the keeper archive and `results/stage5/SA_Cl/q2_parity_sciss0.json`; git_commit = HEAD when run.

`results/stage5/SA_Cl/q2_parity_sciss0.json` was made by `validation/q2_SA_Cl_rithpc_20261126/q2_parity.py` on a read-only
symlink view of the keeper archive (no pull_q2_rithpc.sh tree exists yet). The paths it records under
`<scratch>/q2tree/` map as follows:
- `q2tree/SA_Cl/05_abinit_dfpt_eps` → `/root/sulfa-nlo-archive/rit-hpc/autobackup/SA_Cl-dfpt_anaddb_sciss0/work`
- `q2tree/lanes/dfpt_<step>/SA_Cl/05_abinit_dfpt_eps` → `/root/sulfa-nlo-archive/rit-hpc/autobackup/SA_Cl-dfpt_<step>/work`

`results/stage5/SA_Cl/control_SA_ClO4/` holds the SA_ClO4 control output of the same run (txt byte-identical to the committed
`results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.txt`; json numbers identical).
The hse case is added when rit-hpc's anaddb_hse is done; the sciss0 section of emacro_cart.txt stays byte-unchanged.
30 Nov 2026: the hse case was added by the scripts in `../analysis_hse/` (README there); the sciss0 section of emacro_cart.txt and the sciss0 case of the config are unchanged (checked there).
