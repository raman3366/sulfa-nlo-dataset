# SA_ClO4: QE ph.x ε∞ local-field variants lrpa and lnoloc (s7, 20 Nov 2026)

This completes the SA_ClO4 QE eps step that `RESULT.md` (full run) left open. The full run, its rows and its archive are
unchanged. Same protocol as SA_H2PO4 (PROGRESS row "2026-11-20 01:30 IST").

## Runs (s7, gcp-skdt-3, t2d-standard-4, 4 ranks, `ph.x -nk 1`, workdir `/data/runs/SA_ClO4/04_phonons`)
| job | input (md5) | start → end (UTC, 20 Nov) | wall | E-field iterations, last \|ddv_scf\|² | queue |
|---|---|---|---|---|---|
| `SA_ClO4-ph_eps_lrpa` | `ph_eps_lrpa.in` (942a0daf) | 00:18:07 → 02:50:38 | 9151 s (2.54 h) | 14, 1.9e-17 | done, rc 0, seg0, 0 restarts |
| `SA_ClO4-ph_eps_lnoloc` | `ph_eps_lnoloc.in` (cd7a6c6b) | 02:50:38 → 04:12:58 | 4940 s (1.37 h) | 5, 1.7e-19 | done, rc 0, seg0, 0 restarts |

- Each input is `ph_eps_full.in` with only the title line, `fildyn` and one key changed (`lrpa = .true.` or `lnoloc = .true.`). The other
  settings are `epsil = .true.`, `trans = .false.`, tr2_ph 1e-16, the D3 Hessian, max_seconds 28000 (> 3× the wall time)
  and no recover key.
- Both jobs ran with the 20 Nov non-recovering job.json: restartable false, rerun_on_interrupt true, no restart_command
  or continue_if. Each ran one segment, rc 0 in the log and in run/step0.seg0.rc, /usr/bin/time exit 0, maxRSS 916,096 /
  916,184 kB.
- Each `.out` is identical to its `.seg0.out`. Before "Electric Fields Calculation", each output equals the full run's
  line for line except the volatile lines: start time, free memory, input name, title, clock, and the full run's Z*
  banner (Z* is off with lrpa/lnoloc). So the structure, k set (16 k), cutoffs and xc are the same.
- QE 7.5 prints `RPA dielectric constant in cartesian axis (DV_xc=0)` for lrpa and
  `Dielectric constant in cartesian axis (DV_Hxc=0)` for lnoloc. The regex of `eps_clo4.py` matches neither, so
  `eps_clo4_lf.py` uses one heading per variant and asserts exactly one dielectric heading per file.

## check_fresh (validation/ph_rescue_20261119/check_fresh.py, md5 a3b6df5d on the Pi, s7 and msi)
`check_fresh.py fresh --eps-only` (the README section 6.3 check for lrpa/lnoloc runs) gives **PASS for both**: recover
absent, 0 irreps listed as Done, dvanqq 1 call, solve_e 1 call, no Z*, JOB DONE.
- On s7, read-only, from stdout: `check_SA_ClO4_lrpa.json`, `check_SA_ClO4_lnoloc.json`.
- On the archived copies on msi: `check_SA_ClO4_{lrpa,lnoloc}.recheck_20261120.json`, also PASS.

README section 3, steps 2, 3 and 5, and section 8, step 5 (chunk partials, the collect check, verify_collect.py) apply to phonon runs. Nothing here
was a phonon run, chunked or recovered, so they do not apply. `verify_lf.py` → `verify_lf.json` (**PASS**) does the
eps-only equivalent on the archive copies:
- both archives' md5 (26 files 3b3e9be0, 48 files ca878126), each equal to the s7 list;
- the input-key diff against full;
- the identity of the pre-E-field output;
- E-field convergence below tr2_ph;
- status/job/log/rc;
- wall time < max_seconds;
- both check_fresh verdicts;
- control_ph.xml after lnoloc (ELECTRIC_FIELD true, PHONON_RUN false).

## ε∞ (PBE, no scissor), frame x||a, y||b, z = x × y (P2_1, point group 2; β = 93.716°), the frame of the full run
These are the symmetrised tensors. The printed asymmetry is 7e-9 (full), 5e-9 (lrpa) and 2.2e-8 (lnoloc), and xy = yz = 0.
lnoloc's `tensors.xml` (phsave after the last run) equals its printed tensor to 4.3e-10.

| | xx | yy | zz | xz | principal ε | n | Δn | ε_max axis to c |
|---|---|---|---|---|---|---|---|---|
| full (RPA+xc LF) | 2.54565 | 2.55644 | 2.87357 | −0.17954 | 2.46647 / 2.55644 / 2.95276 | 1.57050 / 1.59889 / 1.71836 | 0.14786 | 20.1° |
| lrpa (Hartree LF only) | 2.40891 | 2.41706 | 2.72055 | −0.16986 | 2.33422 / 2.41706 / 2.79523 | 1.52782 / 1.55469 / 1.67189 | 0.14408 | 20.0° |
| lnoloc (no LF) | 3.06218 | 3.07430 | 3.40512 | −0.21808 | 2.95623 / 3.07430 / 3.51106 | 1.71937 / 1.75337 / 1.87378 | 0.15442 | 22.2° |

- In all three runs y = b is a principal axis, and it is the middle eigenvalue. So the sorted principal values belong to
  the same axes, and the ratios below compare like with like. The two ac-plane axes rotate by −0.06° (lrpa) and
  +2.11° (lnoloc) relative to full.
- The full run reproduces its committed rows (`eps_inf_QE_ph_full_xx_yy_zz_xz`, `Delta_n_static_QE_ph_full`) to every
  digit.

## Local-field ratios vs the full run (variant / full)
| | xx | yy | zz | xz | principal ε (low / mid / high) | Δn | mean ε |
|---|---|---|---|---|---|---|---|
| lrpa / full | 0.9463 | 0.9455 | 0.9467 | 0.9461 | 0.9464 / 0.9455 / 0.9467 | 0.9744 | 0.9462 |
| lnoloc / full | 1.2029 | 1.2026 | 1.1850 | 1.2146 | 1.1986 / 1.2026 / 1.1891 | 1.0443 | 1.1963 |

The table uses the definitions of the SA_H2PO4 and KDP rows. On Δn:
- **local fields (full vs lnoloc): Δn −4.25 %**;
- xc kernel (full vs lrpa): +2.62 %;
- Hartree only (lrpa vs lnoloc): −6.69 %.

Local fields lower the principal ε by 16.57 / 16.85 / 15.90 %, the mean ε by 16.41 % and ε−1 by 23.94 %. The principal
n fall by 8.66 / 8.81 / 8.29 %. The ε_max axis turns 2.1° towards c.

## Comparison with ABINIT (results/stage5/SA_ClO4/eps_inf_lf_vs_ipa.json, case sciss0, md5 a0ab1e1d)
- **LF effect.** ABINIT DFPT sciss0 vs IPA optic (PBE, no scissor, nband_sum 1012, 0.00816 eV) gives Δn −4.04 %,
  principal ε −17.09 / −17.34 / −16.36 % and mean ε −16.90 %. QE gives −4.25 % and −16.57 / −16.85 / −15.90 %: QE − ABINIT is −0.20
  percentage points on Δn and about +0.5 points on ε. The axis rotation is 2.1° in QE and 2.4° in ABINIT (IPA 22.45°
  from c, DFPT 20.05°).
- **QE lnoloc vs ABINIT IPA optic.** The methods differ: static Sternheimer DFPT with 16 k against a sum over states at
  k 7x3x4 and 0.00816 eV. Against the IPA tensor 3.07412 / 3.08364 / 3.41064 / −0.21802, QE gives −0.39 / −0.30 / −0.16 %,
  xz +0.03 %. The principal values differ by −0.36 / −0.30 / −0.19 %, and Δn by +0.87 % (0.15442 vs 0.15308).
- **Context.** In QE, SA_H2PO4's LF effect on Δn was −27.5 %, and the KDP models gave −11.2 / +1.6 / +0.1 %. SA_ClO4's
  LF effect is small (−4 %), in both codes.

## Archive
`/root/sulfa-nlo-archive/skdt3/s7/runs/SA_ClO4/04_phonons_lf_20261120/` holds **26 files, MD5SUMS 3b3e9be0**. It is
identical to MD5SUMS.vm (md5 computed on s7 for the same files: MD5 MATCH). It contains:
- from `/data/runs/SA_ClO4/04_phonons`: scf_ph.in, ph_eps_full.in, ph_eps_lrpa.in, ph_eps_lnoloc.in (all four equal to the
  full-run archive copies), plus the lrpa and lnoloc `.out`, `.seg0.out` and `.seg0.time`;
- `tmp/_ph0/SA_ClO4_ph.phsave/`: control_ph.xml, status_run.xml and tensors.xml. They show the state after lnoloc, the
  last run in this outdir, so tensors.xml = lnoloc ε;
- `_queue/`: job.json, the job.json backups (`.bak_20261119_lrpa`, `.bak_20261120_norecover`), status.json, the log and the
  run/step0.seg0.{sh,rc} of both jobs.
- Key md5: ph_eps_lrpa.out 7c596babde328b730df3aca4d5a30750, ph_eps_lnoloc.out 2686a747e69541c4b470a575d8fbe281.

It is a new sibling folder, as for KDP_c's `04_phonons_rescue_20261120`. The full-run archive `04_phonons_20261120`
(48 files, MD5SUMS ca878126, the value cited in summary.csv) is untouched. It was re-checked on the Pi and on msi:
md5sum -c OK.

msi working copy: `/data/runs/s7_ph_lane_SA_ClO4_lf_20261120/`, holding both archives (md5 checked), `ref/` (summary.csv md5
6f4f8973, eps_inf_lf_vs_ipa.json), the scripts and their outputs. The outputs were pulled back with md5 equal on msi and
the Pi.

## Files here (new; the full-run files are unchanged)
- `pull_clo4_lf.sh`, `pull_list_lf.txt`: the pull_clo4.sh approach for this batch. It adds no `_phE_probe` group,
  tolerates an empty group, and uses no `rm -rf`. Run: `bash pull_clo4_lf.sh pull_list_lf.txt <new archive dir>`.
- `check_SA_ClO4_lrpa.json`, `check_SA_ClO4_lnoloc.json`: check_fresh on s7.
- `check_SA_ClO4_lrpa.recheck_20261120.json`, `check_SA_ClO4_lnoloc.recheck_20261120.json`: check_fresh on the archived copies (msi).
- `eps_clo4_lf.py` → `eps_clo4_lf.json`: tensors, principal values, Δn, ratios vs full, LF changes and the ABINIT
  comparison. Run on msi with
  `/data/miniforge3/envs/py/bin/python -I eps_clo4_lf.py FULL_OUT LRPA_OUT LNOLOC_OUT summary.csv eps_inf_lf_vs_ipa.json tensors.xml`.
- `verify_lf.py` → `verify_lf.json`: independent checks on the archived copies (PASS).
- `make_rows_lf.py` → `proposed_rows_lf.csv`: 3 rows with the 9 summary.csv columns and no header, formatted from
  the two JSONs. The rows are `eps_inf_QE_ph_lrpa_xx_yy_zz_xz`, `eps_inf_QE_ph_lnoloc_xx_yy_zz_xz` and
  `Delta_n_static_QE_ph_LF_change` (−4.25 %).
  - The note of the committed row `Delta_n_static_QE_ph_full` (SA_ClO4) still says lrpa/lnoloc are pending.
    summary.csv is append-only, so the third row carries the LF effect.
  - Not appended; the lead appends them.
- `verifier_indep_lf.py` → `verifier_indep_lf.json`: the independent verifier's own parser (separate regexes, analytic
  diagonalisation of the xz block), run on msi (`/usr/bin/python3 -I`) on a fresh copy of the Pi archives in
  `/data/runs/verify_indep_SA_ClO4_lf_20261120/`. It reproduces every number in the 3 proposed rows. The verifier also
  re-ran check_fresh `--eps-only` (PASS on msi and, read-only, on s7), `eps_clo4_lf.py` (identical apart from paths),
  `verify_lf.py` (PASS) and `make_rows_lf.py` (byte-identical rows). s7's md5 values equal the archive MD5SUMS for all 26 files.
