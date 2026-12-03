# SA_NO3: QE ph.x ε∞ full, lrpa and lnoloc (s7, 20 Nov 2026)

This is the SA_NO3 step of lane 2, item 6. It uses the protocol of SA_H2PO4 (PROGRESS row "2026-11-20 01:30 IST") and of
SA_ClO4 (`../SA_ClO4_eps/RESULT.md`, `RESULT_lf.md`). The three runs finished on s7 before the project hold. The hold
waiter then took s7's snapshot and stopped the VM. Every file used here comes from that snapshot, not from the VM.

## Runs (s7, gcp-skdt-3, t2d-standard-4, 4 ranks, `ph.x -nk 1`, workdir `/data/runs/SA_NO3/04_phonons`)
| job | input (md5) | start → end (UTC, 20 Nov) | wall | E-field iterations, last \|ddv_scf\|² | queue |
|---|---|---|---|---|---|
| `SA_NO3-ph_eps_full` | `ph_eps_full.in` (3c335bf7) | 04:43:06 → 07:33:08 | 10196 s (2.83 h) | 17, 6.6e-17 | done, rc 0, seg0, 0 restarts |
| `SA_NO3-ph_eps_lrpa` | `ph_eps_lrpa.in` (786a04ff) | 07:33:08 → 09:07:53 | 5684 s (1.58 h) | 14, 1.4e-17 | done, rc 0, seg0, 0 restarts |
| `SA_NO3-ph_eps_lnoloc` | `ph_eps_lnoloc.in` (721a2c53) | 09:07:53 → 09:54:26 | 2791 s (0.78 h) | 4, 4.5e-17 | done, rc 0, seg0, 0 restarts |

- **Inputs.** All three have `epsil = .true.`, `trans = .false.`, tr2_ph 1e-16, the D3 Hessian, max_seconds 28000 and
  no recover key. lrpa and lnoloc differ from full only in the title, `fildyn` and the one key (`lrpa` / `lnoloc` = .true.).
  - The inputs equal the repo copies: `systems/SA_NO3/04_phonons/ph_eps_{lrpa,lnoloc}.in`, `scf_ph.in` (1ca12bbe) and
    `validation/s2_lane2/ph_eps_full/SA_NO3/ph_eps_full.in`.
  - The job notes give the same md5s, and the full job's command also checks its input md5 before ph.x starts.
- **Non-recovering jobs (20 Nov).** restartable false, rerun_on_interrupt true, no restart_command or continue_if.
  - Each job ran one segment.
  - rc 0 in the log and in run/step0.seg0.rc; /usr/bin/time exit 0.
  - maxRSS about 1.06 GB.
- **Outputs.** Each `.out` is identical to its `.seg0.out`. Before "Electric Fields Calculation", lrpa and lnoloc equal the
  full run line for line, except the volatile lines (start time, free memory, input name, title, clock and the full run's
  Z* banner). 529 lines are compared in each. So all three runs share the structure, the k set, the cutoffs and the xc.
- **Earlier steps** (all done with rc 0 and 0 restarts, 04:12:58 → 04:43:06 UTC):
  - ramprobe: pw.x estimate 3.71 GB total; measured 3.58 GB.
  - scf_ph: 24 iterations, k 3x3x3 unshifted, 10 k, 84 bands (occupied).
  - d3hess.
  - setcheck: SETCHECK PASS, 144 irreps, 0 FFT warnings.
- **Structure.** It is identical to the ABINIT DFPT input (`efield_x_sciss0.abi` of the
  `05_abinit_dfpt_eps_nc` archive, md5 8b83c9e1):
  - CELL_PARAMETERS = rprim, and ATOMIC_POSITIONS (crystal) = xred, both with max |diff| 0.0;
  - the species of all 48 atoms are the same.
- **Calculation cell.** It is primitive (48 atoms) and written in the project frame:
  - a1 + a2 = conventional a, along x;
  - a2 − a1 = b, along y;
  - c = a3, in the xz plane, at 107.04° from x (β = 107.04°).

  `eps_no3.py` asserts this frame. QE prints ε in these Cartesian axes, so the tensors below are in the frame of every
  SA_NO3 row: x||a, y||b, z = x × y (Cc, point group m).

## check_fresh (validation/ph_rescue_20261119/check_fresh.py, md5 a3b6df5d on the Pi and on msi)
In `fresh --eps-only` mode, check_fresh is a text parse of the output and the input, using only the standard library.
`--phsave` is not read unless `--irr` or `--patterns-md5` is given. The result is **PASS for all three**:
- recover absent;
- 0 irreps listed as Done;
- dvanqq 1 call;
- solve_e 1 call;
- zstar_eu 1 call (full) or 0 (lrpa, lnoloc);
- JOB DONE.

s7 is stopped for the hold, so the check ran on the archived copies, on two machines:
- msi (nice 19, md5-checked copy in `/data/runs/s7_ph_lane_SA_NO3_eps_20261120/archive`): `check_SA_NO3_{full,lrpa,lnoloc}.json`.
- The Pi (archive itself): `check_SA_NO3_{full,lrpa,lnoloc}.pi_20261120.json`.
- The full run also passes the stricter `--epsil` mode: solve_e, zstar_eu, ε and Z* all present
  (`check_SA_NO3_full_epsil.pi_20261120.json`). That JSON is byte-identical to the `--eps-only` one, because the report
  does not record the mode flag.

README section 3, steps 2, 3 and 5, and section 8, step 5 (chunk partials, the collect check, verify_collect.py) apply to
phonon runs. Nothing here was a phonon run, chunked or recovered, so they do not apply. `verify_no3.py` →
`verify_no3.json` (**PASS**) is the eps-only equivalent; its checks are listed in the script header.

## ε∞ (PBE, no scissor), frame x||a, y||b, z = x × y (Cc, point group m)
These are the symmetrised tensors. The printed asymmetry is 1.3e-8 (full), 0 (lrpa) and 2.0e-8 (lnoloc), and xy = yz = 0.

| | xx | yy | zz | xz | principal ε, sorted | n, sorted | Δn |
|---|---|---|---|---|---|---|---|
| full (RPA+xc LF) | 2.54340 | 2.81014 | 2.55210 | 0.26970 | 2.27801 / 2.81014 / 2.81749 | 1.50931 / 1.67635 / 1.67854 | **0.16923** |
| lrpa (Hartree LF only) | 2.40886 | 2.66142 | 2.41315 | 0.24946 | 2.16153 / 2.66048 / 2.66142 | 1.47022 / 1.63110 / 1.63139 | 0.16117 |
| lnoloc (no LF) | 3.07036 | 3.40623 | 3.06057 | 0.40071 | 2.66473 / 3.40623 / 3.46620 | 1.63240 / 1.84560 / 1.86177 | 0.22937 |

**y = b is nearly degenerate with the larger ac-plane value.** This is the main difference from SA_ClO4.
- ε(ac-high) − ε(b) is +0.00735 in full, −0.00094 in lrpa and +0.05997 in lnoloc. ABINIT gives +0.00820 for DFPT sciss0
  and +0.06246 for IPA.
- So in lrpa, b is the largest principal value, and the sorted order is not the same axes as in full and lnoloc
  (`sorted_order_same_axes_in_all_runs: false`).
- `eps_no3.py` therefore also gives the principal values by axis: ac-low, b, ac-high. Every ratio and change of a
  principal value below is by axis.
- Δn is always n_max − n_min. In full and lnoloc that is n(ac-high) − n(ac-low); in lrpa it is n(b) − n(ac-low). Because
  the two upper values are nearly degenerate, the Δn values stay continuous: the swap moves lrpa's Δn by 0.0003.
- Statically the crystal is close to uniaxial. In full, n(b) and n(ac-high) differ by 0.0022, and the low axis lies in
  the ac plane.

**Axes.**
- The lowest-n axis is at −44.54° from x (angle positive toward z) in full, −44.75° in lrpa and −45.35° in lnoloc.
  ABINIT gives −44.52° (DFPT sciss0) and −45.33° (IPA).
- The ac-low axis is 28.4° from c, and the ac-high axis 61.6° from c.
- Local fields rotate the ac-plane axes by +0.81° (lnoloc → full). ABINIT, IPA → DFPT, also gives +0.81°.

## Local-field ratios vs the full run (variant / full)
| | xx | yy | zz | xz | principal ε by axis (ac-low / b / ac-high) | Δn | mean ε |
|---|---|---|---|---|---|---|---|
| lrpa / full | 0.9471 | 0.9471 | 0.9456 | 0.9250 | 0.9489 / 0.9471 / 0.9443 | 0.9524 | 0.9466 |
| lnoloc / full | 1.2072 | 1.2121 | 1.1992 | 1.4857 | 1.1698 / 1.2121 / 1.2302 | 1.3554 | 1.2064 |

The table uses the definitions of the SA_H2PO4, SA_ClO4 and KDP rows. On Δn:
- **local fields (full vs lnoloc): Δn −26.22 %**;
- xc kernel (full vs lrpa): +5.00 %;
- Hartree only (lrpa vs lnoloc): −29.74 %.

Local fields lower the principal ε by axis by −14.51 / −17.50 / −18.72 %, the mean ε by −17.11 % and ε−1 by −24.96 %.
The principal n fall by −7.54 / −9.17 / −9.84 %, and xz falls by −32.7 %. The xc kernel raises the principal ε by +5.39 / +5.59 / +5.90 %.

## Comparison with ABINIT (all PBE, no scissor, same frame)
- **QE full vs ABINIT 10.0.3 DFPT sciss0** (row `eps_inf_DFPT_xx_yy_zz_xz_sciss0`, 2.53539/2.79976/2.54434/0.26806,
  git 6c2fae0):
  - components +0.32 / +0.37 / +0.30 %, xz +0.61 % (same sign);
  - principal values by axis +0.27 / +0.37 / +0.34 %;
  - mean ε +0.33 %;
  - **Δn 0.16923 vs 0.16846 (+0.46 %)**;
  - axis angle −0.02°.

  This is the same systematic QE − ABINIT offset as SA_ClO4 (+0.3 %, Δn +0.65 %) and SA_H2PO4 (+0.4 %, Δn +0.7 %),
  although QE samples only k 3x3x3 (10 k) and ABINIT DFPT 5x5x4.
- **LF effect.** ABINIT DFPT sciss0 vs IPA optic (`results/stage5/SA_NO3/eps_inf_lf_vs_ipa.json`, case sciss0,
  md5 9182214d; IPA = ABINIT 10.8.3 optic, nband_sum 924, 0.00816 eV) gives:
  - Δn −26.51 %;
  - principal ε −15.07 / −18.01 / −19.25 %;
  - mean ε −17.64 %.

  QE gives −26.22 % and −14.51 / −17.50 / −18.72 %. So QE − ABINIT is **+0.29 percentage points on Δn** and about
  +0.5 points on ε. Row `Delta_n_static_DFPT_sciss0` quotes the ABINIT figure as −26.5 %.
- **QE lnoloc vs ABINIT IPA optic.** The methods differ: static Sternheimer DFPT with 10 k against a sum over states at
  k 5x5x4 and 0.00816 eV. Against the IPA tensor 3.08055 / 3.41468 / 3.07138 / 0.40115:
  - components −0.33 / −0.25 / −0.35 %, xz −0.11 %;
  - principal values by axis −0.38 / −0.25 / −0.31 %;
  - **Δn 0.22937 vs 0.22923 (+0.06 %)**;
  - axis angle −0.02°.
- **Context.** The LF effect on Δn in QE:

  | system | LF effect on Δn |
  |---|---|
  | SA_NO3 | −26.2 % |
  | SA_H2PO4 | −27.5 % |
  | SA_ClO4 | −4.25 % |
  | KDP_a / KDP_b / KDP_c | −11.2 / +1.6 / +0.1 % |

  SA_NO3's large LF reduction of the birefringence is confirmed in a second code, to within 0.3 percentage points.

## Archive
`/root/sulfa-nlo-archive/skdt3/s7/runs/SA_NO3/04_phonons_20261120/` holds **84 files, MD5SUMS 8ebcd052**. Its layout is
the one of SA_ClO4's `04_phonons_20261120` (pull_clo4.sh).
- **What it holds:**
  - from `/data/runs/SA_NO3/04_phonons`: every file in the snapshot (26). That is all inputs (scf_ph, its restart twin,
    d3hess, dynmat, ph_gamma, ph_eps_full / lrpa / lnoloc plus the _recover inputs), the scf_ph and d3hess outputs, and
    the three ph_eps `.out`, `.seg0.out` and `.seg0.time`;
  - `_phE_probe/`: the estimate, ramprobe (seg0) and setcheck files from `/data/runs/phE_probe/SA_NO3` (12);
  - `_queue/`: job.json (and backups), status.json, the log and run/step0.seg0.{sh,rc,main} of the 7 SA_NO3-ph jobs
    (ramprobe, scf, d3hess, setcheck, eps_full / lrpa / lnoloc; 46).
- **How it was made.** `archive_no3.sh` copied the files from the s7 hold snapshot
  `/root/sulfa-nlo-archive/skdt3/s7/hold_20261120/` with cp -p, without overwriting anything. That snapshot is
  SNAPSHOT_OK s7 655 files, MD5SUMS f2a8c6bc, equal to MD5SUMS.vm, which was computed on s7 at 10:00 UTC before the stop.
  - The script wrote `MD5SUMS` (md5 of the copies) and `MD5SUMS.snapshot` (the snapshot's lines for the same files, with
    the paths mapped). It printed **MD5 MATCH 84 files 8ebcd052**.
  - `md5sum -c` passed on the Pi and on msi.
  - coreutils printed a harmless "-n is non-portable" warning for each cp.
- **Key md5:**
  - ph_eps_full.out b80323d08c30d4f3f100fafd7c594702;
  - ph_eps_lrpa.out c651126baacafc5e0d91a46b39e7df53;
  - ph_eps_lnoloc.out 559bd55eb8d639d5a7fb66c3da5dd7df.
- **Not archived: the phsave folder.** `tmp/_ph0/SA_NO3_ph.phsave` (control_ph.xml, status_run.xml, tensors.xml) is not in
  the snapshot, because `tools/hold_snapshot.sh` skips `_ph0/`. So there is no tensors.xml-vs-printed-tensor
  cross-check here; SA_ClO4 had one (4.3e-10).
  - The files are still on s7's kept data disk. Nothing was deleted.
  - Taking them needs s7 started, which the hold does not allow. They are not needed for these numbers: the printed
    tensors are the source, as for SA_H2PO4 and SA_ClO4.
- **Not recorded: Z*.** The full run's Z* (printed, ASR sum mean 0.0545 e) is not recorded, as for SA_ClO4.

msi working copy: `/data/runs/s7_ph_lane_SA_NO3_eps_20261120/`. It holds:
- `archive/`, md5-checked;
- `ref/`: summary.csv md5 c3b4342a, eps_inf_lf_vs_ipa.json, the repo inputs, the snapshot MD5SUMS, the ABINIT input and
  the Pi check JSONs;
- `scripts/` and `out/`.

Every output was pulled back to this folder with its md5 equal on msi and on the Pi.

## Files here
- `archive_no3.sh`: copy from the hold snapshot into the archive, with md5 against the snapshot's MD5SUMS. Run:
  `bash archive_no3.sh /root/sulfa-nlo-archive/skdt3/s7/hold_20261120 <new dir>`.
- `check_SA_NO3_{full,lrpa,lnoloc}.json`: check_fresh `--eps-only` on msi.
- `check_SA_NO3_{full,lrpa,lnoloc}.pi_20261120.json`: the same check on the Pi.
- `check_SA_NO3_full_epsil.pi_20261120.json`: `--epsil` on the full run (Pi).
- `eps_no3.py` → `eps_no3.json`: tensors, principal values (sorted and by axis), Δn, axis angles, ratios vs full, the
  LF / xc / Hartree changes and both ABINIT comparisons. Run on msi:
  `/data/miniforge3/envs/py/bin/python -I eps_no3.py FULL_OUT LRPA_OUT LNOLOC_OUT scf_ph.in summary.csv eps_inf_lf_vs_ipa.json`.
- `verify_no3.py` → `verify_no3.json`: **PASS**. It uses the standard library only and ran on msi with `/usr/bin/python3 -I`. It checks:
  - the archive against the snapshot and s7;
  - the input keys and the repo copies;
  - the pre-E-field identity;
  - E-field convergence;
  - queue, rc and time;
  - the earlier steps and SETCHECK;
  - the six check_fresh JSONs;
  - the structure against ABINIT.
- `make_rows_no3.py` → `proposed_rows.csv`: 5 rows with the 9 summary.csv columns and no header, git_commit 735b88a
  (HEAD when they were written). Formatting only. Re-running it on msi gave byte-identical rows (md5 57a5b3ef).
  - The rows: `eps_inf_QE_ph_full_xx_yy_zz_xz`, `Delta_n_static_QE_ph_full`, `eps_inf_QE_ph_lrpa_xx_yy_zz_xz`,
    `eps_inf_QE_ph_lnoloc_xx_yy_zz_xz` and `Delta_n_static_QE_ph_LF_change` (−26.22 %), as the SA_ClO4 set.
  - Not appended; the lead appends them.
- `indep_no3.py` → `indep_no3.json`: **PASS, 27/27**. It is an independent re-derivation using the standard library only:
  its own line parse, analytic 2×2 diagonalisation of the xz block, and the ABINIT numbers recomputed from summary.csv and
  the LF json. It reproduces every value column and the key note numbers of the 5 rows.
