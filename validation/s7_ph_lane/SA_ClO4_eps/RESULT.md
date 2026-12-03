# SA_ClO4: QE ph.x ε∞ with full local fields (s7, 20 Nov 2026)

This track repeats the SA_H2PO4 QE eps step (PROGRESS row "2026-11-20 01:30 IST | KDP_c_midH, SA_H2PO4 | QE ph.x ε∞
full / lrpa / lnoloc recorded") for SA_ClO4. Only the full run is done. lrpa is running on s7 and lnoloc is queued, so
their rows come later.

## Run
- Job `SA_ClO4-ph_eps_full` on s7 (gcp-skdt-3, t2d-standard-4, 4 ranks, `ph.x -nk 1`). It ran from
  2026-11-19T19:15:02Z to 2026-11-20T00:18:07Z: one segment (seg0), rc 0, 0 restarts, 5:03:03 wall (5.05 h), maxRSS 0.92 GB.
- The input `ph_eps_full.in` (md5 14cfdaae) is `epsil = .true.`, `trans = .false.`, tr2_ph 1e-16, D3 Hessian, with no recover key.
  The E-field part converged in 17 iterations. The job was made non-recovering on 20 Nov: in the archived job.json,
  restartable is false and there is no restart_command or continue_if.
- Earlier steps, all done with rc 0: ramprobe (pw.x estimate 4.24 GB total; measured 4.08 GB), scf_ph
  (23 iterations, 16 k, 92 bands), d3hess, setcheck (SETCHECK PASS, 149 irreps, no FFT warnings).
- The structure is identical to the ABINIT DFPT inputs. `systems/SA_ClO4/04_phonons/scf_ph.in` = VM scf_ph.in
  (md5 abef2d7d). The cell matches ABINIT rprim to 10 digits, and all 50 reduced positions are identical.

## check_fresh (validation/ph_rescue_20261119/check_fresh.py, md5 a3b6df5d on the Pi and on s7)
`check_fresh.py fresh --eps-only` gives **PASS**: recover absent, 0 irreps listed as Done, dvanqq 1 call, solve_e 1 call,
zstar_eu 1 call, JOB DONE. It was run read-only on s7 (stdout saved as `check_SA_ClO4_full.json`) and again on the
archived copy (also PASS). ph_eps_full.out = ph_eps_full.seg0.out (cmp identical).

## ε∞ (full RPA + xc local fields, PBE, no scissor)
Frame: x||a, y||b, z = x × y (P2_1, point group 2; β = 93.716°, c in the xz plane at 93.716° from x).
The printed tensor is symmetric to 7e-9. These are the symmetrised values:

| | xx | yy | zz | xz |
|---|---|---|---|---|
| QE ph.x full | 2.54565 | 2.55644 | 2.87357 | −0.17954 |
| ABINIT DFPT sciss0 | 2.53831 | 2.54886 | 2.86396 | −0.17793 |
| QE vs ABINIT | +0.29 % | +0.30 % | +0.34 % | +0.91 % (same sign) |

Principal values come from diagonalising the tensor. y = b is a principal axis, and the other two axes are rotated in the ac plane:
- QE: ε 2.46647 / 2.55644 / 2.95276, n 1.57050 / 1.59889 / 1.71836. The ε_max axis is 20.08° from c, on the side away from a
  (66.20° from x towards −z).
- ABINIT sciss0: ε 2.45995 / 2.54886 / 2.94232, n 1.56842 / 1.59651 / 1.71532. Its ε_max axis is 20.05° from c.
- **Static Δn = n_max − n_min = 0.14786** (QE). ABINIT DFPT sciss0 gives 0.14690, so QE is **+0.65 %**. For comparison,
  SA_H2PO4's Δn was +0.7 %. On the ε components, KDP_c was +0.54 / +0.37 % and SA_H2PO4 +0.4 %.
- The mean ε is 2.65855 in QE and 2.65038 in ABINIT (+0.31 %). This is the same systematic QE − ABINIT offset seen for SA_H2PO4 (+0.4 %).

## Archive
`/root/sulfa-nlo-archive/skdt3/s7/runs/SA_ClO4/04_phonons_20261120/` holds **48 files, MD5SUMS ca878126**, matching
MD5SUMS.vm (md5 computed on s7 for the same files). It contains:
- From `/data/runs/SA_ClO4/04_phonons`: all inputs (scf_ph, d3hess, dynmat, ph_gamma, ph_eps_full / lrpa / lnoloc plus the
  _recover inputs), plus the scf_ph, d3hess and ph_eps_full outputs and their seg0 out/time files.
- `_phE_probe/`: the setcheck, ramprobe (seg0) and estimate outputs from `/data/runs/phE_probe/SA_ClO4`.
- `_queue/`: job.json, status.json and logs of the five done jobs (ramprobe, scf, d3hess, setcheck, eps_full; for eps_full also
  job.json.bak_20261120_norecover).
- ph_eps_full.out md5 719b79a8d89cc5ecc8c3476a669b8235.

The lrpa .seg0.out/.time files are still being written, and there are no lnoloc outputs yet. Both are left out. To add them
later, append their paths (and `queue/SA_ClO4-ph_eps_{lrpa,lnoloc}/...`) to `pull_list.txt` and re-run
`pull_clo4.sh pull_list.txt <archive dir>`. This regenerates MD5SUMS over all files, so the MD5SUMS hash cited in the rows
will change. ph_eps_full.out's own md5 will not.

## Files here
- `proposed_rows.csv`: 2 rows (eps_inf_QE_ph_full_xx_yy_zz_xz, Delta_n_static_QE_ph_full), with the 9 summary.csv columns and no header.
- `eps_clo4.py` / `eps_clo4.json`: the tensor parse, diagonalisation and ABINIT comparison (`python3 -I eps_clo4.py OUT summary.csv`).
- `check_SA_ClO4_full.json`: the check_fresh verdict from s7.
- `pull_clo4.sh`, `pull_list.txt`: the archive pull with md5 on both ends.
