# 10.8.3 optic reruns: per-rerun acceptance checks

Plan: `reports/PLAN_2026-11-16_decisions.md` §3, "Every later rerun". Route: `do_antiresonant .FALSE.`, SHG = (R+AR)/2
(D5 option (i)). Checked 16 Nov 2026, 14:55 IST (first four runs), 19:05 IST (the next twelve) and 23:00 IST (P9
SA_ClO4 optic_hse on s1, KDP_c optic_expedge on piserver), and 17 Nov 03:00 IST (seven SHG runs: piserver KDP_c
optic_hse_minus300meV, nb11 nbs240 and nbs320, M6 KDP_a optic_hse and ±300; msi M4 SA_H2PO4 optic_hse; plus the
four P6 KDP_b linear one-component jobs that had ended), and 17 Nov 07:00 IST (S1-8 SA_NO3 optic_hse and optic_pbe on
s1), and 17 Nov 11:45 IST (S1-8 SA_NO3 optic_hse_plus300meV and _minus300meV on s1; msi M4 SA_H2PO4 optic_pbe; piserver
P6 KDP_b optic_pbe_lin13, _lin12, _shg123, _shg213, _shg312 and P7 KDP_b optic_hse_lin11/22/33/23/13/12), and 17 Nov
13:40 IST (S18SCAN SA_NO3 optic_hse_nbs462, _nbs693 and _nbs231 on s1), and 18 Nov 03:00 IST (msi M4 SA_H2PO4
optic_hse_plus300meV, _minus300meV, _nbs253 and _nbs506), and 18 Nov 06:55 IST (msi M4 SA_H2PO4 optic_hse_nbs759),
and 18 Nov 08:45 IST (piserver P7 KDP_b optic_hse_shg123/213/312 and the 9 jobs each of optic_hse_plus300meV and
_minus300meV), on the msi py env (h5py; piserver's venv has none).

Script: `reruns/check_rerun.py` (md5 db352558 for the first four runs below; from 15:40 IST, md5 317c0a9b, used for the twelve runs of 19:05 IST, the two of 23:00 IST, the seven SHG runs of 03:00 IST, the two S1-8 runs of 17 Nov 07:00 IST, the six SHG runs of 11:45 IST, the three S18SCAN runs of 13:40 IST, the four M4 runs of 18 Nov 03:00 IST, M4 nbs759 of 06:55 IST and the nine P7 KDP_b SHG jobs of 08:45 IST; it also reports the ω = 0 value and decides on it, see "Test of that inference"). It uses the M1 (d) method of `m1/compare_m1.py`: R = OPTIC.nc
`shg_chi2tot`, R+AR = `shg_chi2full`, and static = the first text-grid point (wmesh index 1, 0.008163 eV). Outputs:
`reruns/rerun_*.json` and `.txt` (md5 in `reruns/MD5SUMS`). The P6 KDP_b linear one-component jobs (no SHG component,
so no static check) go through `reruns/check_linear_job.py` (md5 dbf8d981, new 17 Nov): linopt vs archive with
`file_cmp()` imported unchanged from `check_rerun.py`, plus the same input/log/OPTIC.nc consistency items. The P7 KDP_b
hse linear jobs (NC scissor, changed) go through the same script for the consistency items; their comparison with the
10.0.3 US-scissor files is information only and is recorded as N/A, whatever the script prints (its label says so).

Checks and limits:
- **Static.** max over the computed components of |(R+AR) − 2R| / max|2R|. Limit 0.4 %.
- **R vs archive.** Only where the scissor is unchanged. R is compared with the archived 10.0.3 ChiTotRe/Im (column 2).
  Limit 1e-6 of each file's maximum.
- **linopt vs archive.** For the first rerun per system at an unchanged scissor. Limit 1e-6 of each file's maximum.
  For KDP_b, whose P6 runs are split into one job per component, it is made per linear job against the matching
  component file of the archived all-component run.

## Results

| Run (machine, optic build) | Scissor (Ha) | Check | Number | Limit | Verdict |
|---|---|---|---|---|---|
| SA_ClO4 nbs253 (msi x86, c038e3cd; 1554 s) | 0.0440294 (NC, new) | static | 0.204 % (323) | 0.4 % | PASS |
| **SA_ClO4 nbs506** (msi x86; 6817 s) | 0.0440294 (NC, new) | static | **0.425 % (233)** at ω1; 0.035 % at ω = 0 | 0.4 % | **FAIL at ω1 as written; accepted** (odd-in-ω part of R, tested below) |
| KDP_c optic_hse (piserver ARM64, f311c739; 1:58:07) | 0.065344 (NC, new) | static | 0.189 % (312) | 0.4 % | PASS |
| KDP_a optic_pbe (piserver ARM64; 2:43:48) | 0 (unchanged) | static | 0.225 % (322) | 0.4 % | PASS |
| | | R vs archive (5 comps × Re/Im = 10 files) | 3.9e-7 (322 Im) | 1e-6 | PASS |
| | | linopt vs archive (6 files) | values 1.4e-7; energy 1.0e-5 eV (rel 9.9e-7) | 1e-6 | PASS (values) |
| SA_ClO4 nbs759 (msi x86; 15,345 s) | 0.0440294 (NC, new) | static | 0.422 % (233) at ω1; **0.036 % (233) at ω = 0** | 0.4 % | **PASS** (ω = 0 decides; ω1 over 0.4 %, for the record) |
| KDP_c optic_pbe (piserver ARM64; 1:56:48) | 0 (unchanged) | static | 0.221 % (312) at ω1; 0.011 % at ω = 0 | 0.4 % | PASS |
| | | R vs archive (3 comps × Re/Im = 6 files) | 6.8e-8 (312 Re) | 1e-6 | PASS |
| | | linopt vs archive (6 files) | values 1.3e-7; energy 1.0e-5 eV (rel 9.9e-7) | 1e-6 | PASS (values) |
| KDP_c optic_hse_plus300meV (piserver ARM64; 1:56:53) | 0.0763688 (NC, new) | static | 0.184 % (312) at ω1; 0.0072 % at ω = 0 | 0.4 % | PASS |
| **KDP_a optic_expedge** (piserver ARM64; 2:42:12) | 0.0822634 (unchanged) | static | 0.184 % (322) at ω1; 0.0072 % at ω = 0 | 0.4 % | PASS |
| | | R vs archive (5 comps × Re/Im = 10 files) | 1.4e-7 (333 Im) | 1e-6 | PASS |
| KDP_c conv ecut48 optic_pbe (piserver; 5:53) | 0 (unchanged) | static; R vs archive (6 files) | 0.218 % (312), ω = 0 0.0105 %; 4.8e-7 (312 Im) | 0.4 %; 1e-6 | PASS; PASS |
| KDP_c conv ecut52 optic_pbe (piserver; 5:53) | 0 (unchanged) | static; R vs archive (6 files) | 0.218 % (312), ω = 0 0.0105 %; 4.8e-7 (312 Im) | 0.4 %; 1e-6 | PASS; PASS |
| KDP_c conv k45 optic_pbe (piserver; 19:44) | 0 (unchanged) | static; R vs archive (6 files) | 0.218 % (312), ω = 0 0.0106 %; 6.1e-8 (312 Re) | 0.4 %; 1e-6 | PASS; PASS |
| KDP_c conv broad optic_pbe (0.002 Ha; piserver; 5:52) | 0 (unchanged) | static; R vs archive (6 files) | 0.218 % (312), ω = 0 0.0105 %; 4.2e-7 (312 Im) | 0.4 %; 1e-6 | PASS; PASS |
| KDP_c conv broad optic_pbe_b0p001 (piserver; 5:50) | 0 (unchanged) | static; R vs archive (6 files) | 0.226 % (312), ω = 0 0.0026 %; 3.8e-7 (123 Im) | 0.4 %; 1e-6 | PASS; PASS |
| KDP_c conv broad optic_pbe_b0p004 (piserver; 5:51) | 0 (unchanged) | static; R vs archive (6 files) | 0.186 % (312), ω = 0 0.042 %; 8.7e-8 (312 Re) | 0.4 %; 1e-6 | PASS; PASS |
| KDP_c conv nb11 optic_pbe_nbs96 (piserver; 6:00) | 0 (unchanged) | static; R vs archive (6 files) | 0.218 % (312), ω = 0 0.0105 %; 4.7e-7 (312 Im) | 0.4 %; 1e-6 | PASS; PASS |
| KDP_c conv nb11 optic_pbe_nbs160 (piserver; 16:32) | 0 (unchanged) | static; R vs archive (6 files) | 0.213 % (312), ω = 0 0.0101 %; 4.8e-7 (312 Im) | 0.4 %; 1e-6 | PASS; PASS |
| **SA_ClO4 P9 optic_hse, nbs1012** (s1 c2d-highmem-8, msi build copy c038e3cd, 4 ranks; 2:08:48, job 7738 s) | 0.0440294 (NC, new) | static | 0.290 % (233) at ω1; **0.0259 % (233) at ω = 0** | 0.4 % | **PASS** |
| **KDP_c optic_expedge** (piserver ARM64; 1:56:44) | 0.0495013 (unchanged) | static | 0.196 % (312) at ω1; 0.0082 % (312) at ω = 0 | 0.4 % | PASS |
| | | R vs archive (3 comps × Re/Im = 6 files) | 7.8e-8 (123 Re) | 1e-6 | PASS |
| KDP_c optic_hse_minus300meV (piserver ARM64; 1:57:13) | 0.0543192 (NC, new) | static | 0.193 % (312) at ω1; 0.0080 % (312) at ω = 0 | 0.4 % | PASS |
| KDP_c conv nb11 optic_pbe_nbs240 (piserver; 36:35) | 0 (unchanged) | static; R vs archive (6 files) | 0.219 % (312), ω = 0 0.0105 %; 6.9e-8 (312 Re) | 0.4 %; 1e-6 | PASS; PASS |
| KDP_c conv nb11 optic_pbe_nbs320 (piserver; 1:03:02) | 0 (unchanged) | static; R vs archive (6 files) | 0.221 % (312), ω = 0 0.0107 %; 6.9e-8 (312 Re) | 0.4 %; 1e-6 | PASS; PASS |
| **KDP_a optic_hse** (M6, piserver ARM64; 2:41:52) | 0.0665493 (NC, new) | static | 0.190 % (322) at ω1; 0.0078 % (322) at ω = 0 | 0.4 % | PASS |
| KDP_a optic_hse_plus300meV (M6, piserver ARM64; 2:41:47) | 0.0775741 (NC, new) | static | 0.186 % (322) at ω1; 0.0074 % (322) at ω = 0 | 0.4 % | PASS |
| KDP_a optic_hse_minus300meV (M6, piserver ARM64; 2:41:29) | 0.0555246 (NC, new) | static | 0.195 % (322) at ω1; 0.0082 % (322) at ω = 0 | 0.4 % | PASS |
| **SA_H2PO4 optic_hse** (M4, msi x86, c038e3cd, 1 rank; 6:52:54, job 24,778 s) | 0.044926 (NC, new) | static | 0.205 % (111) at ω1; 0.0092 % (111) at ω = 0 | 0.4 % | PASS |
| KDP_b optic_pbe_lin11, lin22, lin33, lin23 (P6, one-component linear jobs, piserver ARM64; 18:11, 18:11, 18:11, 16:58) | 0 (unchanged) | linopt vs archive (1 file per job) | values 1.2e-7 / 1.1e-7 / 1.4e-7 / 0 (lin23 identical); energy 1.0e-5 eV (rel 9.9e-7) | 1e-6 | PASS (values) |
| **SA_NO3 optic_hse** (S1-8, s1 c2d-highmem-8, msi build copy c038e3cd, 4 ranks; 2:24:53, job 8701.5 s; nband_sum 924) | 0.0597507 (NC, new) | static | 0.242 % (333) at ω1; **0.0143 % (333) at ω = 0** | 0.4 % | **PASS** |
| | | R vs archive; linopt vs production | no 10.0.3 baseline at nband_sum 924 (V2 EVK, 1020 bands) | — | **N/A** (not PASS) |
| SA_NO3 optic_pbe (S1-8, s1, 4 ranks; 2:25:01, job 8711.7 s; nband_sum 924) | 0 (V2 EVK, new) | static | 0.326 % (333) at ω1; **0.0271 % (113) at ω = 0** | 0.4 % | **PASS** |
| | | R vs archive; linopt vs production | no 10.0.3 baseline at nband_sum 924 (V2 EVK, 1020 bands) | — | **N/A** (not PASS) |
| SA_NO3 optic_hse_plus300meV (S1-8, s1, 4 ranks; 2:24:46, job 8692.7 s; nband_sum 924) | 0.0707755 (NC + 0.3 eV, new) | static | 0.231 % (333) at ω1; **0.0130 % (333) at ω = 0** | 0.4 % | **PASS** |
| | | R vs archive; linopt vs production | no 10.0.3 baseline at nband_sum 924 | — | **N/A** (not PASS) |
| SA_NO3 optic_hse_minus300meV (S1-8, s1, 4 ranks; 2:25:39, job 8742.9 s; nband_sum 924) | 0.0487259 (NC − 0.3 eV, new) | static | 0.256 % (333) at ω1; **0.0159 % (333) at ω = 0** | 0.4 % | **PASS** |
| | | R vs archive; linopt vs production | no 10.0.3 baseline at nband_sum 924 | — | **N/A** (not PASS) |
| **SA_H2PO4 optic_pbe** (M4, msi x86, c038e3cd, 1 rank; 6:55:12, job 24,918.6 s; nband_sum 1012) | 0 (unchanged) | static | 0.232 % (111) at ω1; **0.0193 % (322) at ω = 0** | 0.4 % | **PASS** |
| | | R vs archive (10 comps × Re/Im = 20 files) | 3.9e-7 (111 Im) | 1e-6 | **PASS** |
| | | linopt vs archive (6 files; first SA_H2PO4 rerun at an unchanged scissor) | values 1.5e-7 (13); energy 1.0e-5 eV (rel 9.9e-7) | 1e-6 | **PASS** (values) |
| KDP_b optic_pbe_lin13, lin12 (P6, piserver ARM64; 16:58, 16:57) | 0 (unchanged) | linopt vs archive (1 file per job) | 0 / 0 (identical; symmetry-zero components of point group 222); energy 1.0e-5 eV (rel 9.9e-7) | 1e-6 | PASS (values) |
| **KDP_b optic_pbe_shg123** (P6, piserver ARM64; 1:52:11) | 0 (unchanged) | static; R vs archive (Re/Im = 2 files) | 0.219 % at ω1, **0.0104 % at ω = 0**; 7.9e-8 (123 Re) | 0.4 %; 1e-6 | **PASS; PASS** |
| **KDP_b optic_pbe_shg213** (P6, piserver ARM64; 1:52:19) | 0 (unchanged) | static; R vs archive (2 files) | 0.220 % at ω1, **0.0105 % at ω = 0**; 7.3e-8 (213 Re) | 0.4 %; 1e-6 | **PASS; PASS** |
| **KDP_b optic_pbe_shg312** (P6, piserver ARM64; 1:52:46) | 0 (unchanged) | static; R vs archive (2 files) | 0.220 % at ω1, **0.0106 % at ω = 0**; 9.4e-8 (312 Re) | 0.4 %; 1e-6 | **PASS; PASS** |
| KDP_b optic_hse_lin11, lin22, lin33, lin23, lin13, lin12 (P7, piserver ARM64; 18:12, 18:11, 18:12, 16:58, 16:58, 16:59) | 0.0642709 (NC, new) | linopt vs archive | scissor changed (10.0.3: US 0.0659144 Ha); information only: 7.5e-2 / 8.3e-2 / 9.5e-2 of file max for 11/22/33, 0 for the three symmetry-zero off-diagonals | — | **N/A** (not PASS); consistency OK |
| **SA_NO3 optic_hse_nbs462** (S18SCAN, s1 c2d-highmem-8, msi build copy c038e3cd, 4 ranks; 36:45, job 2205.9 s) | 0.0597507 (NC, new) | static | 0.241 % (333) at ω1; **0.0146 % (333) at ω = 0** | 0.4 % | **PASS** |
| SA_NO3 optic_hse_nbs693 (S18SCAN, s1, 4 ranks; 1:22:03, job 4933.1 s) | 0.0597507 (NC, new) | static | 0.250 % (333) at ω1; **0.0148 % (333) at ω = 0** | 0.4 % | **PASS** |
| SA_NO3 optic_hse_nbs231 (S18SCAN, s1, 4 ranks; 8:18, job 501.3 s) | 0.0597507 (NC, new) | static | 0.249 % (111) at ω1; **0.0145 % (111) at ω = 0** | 0.4 % | **PASS** |
| | | R vs archive; linopt vs production | no 10.0.3 baseline at these band counts (V2 EVK, 1020 bands) | — | **N/A** (not PASS), all three |
| SA_H2PO4 optic_hse_plus300meV (M4, msi x86, c038e3cd, 1 rank; 6:54:44, job 24,888.4 s; nband_sum 1012) | 0.0559508 (NC + 0.3 eV, new) | static | 0.199 % (111) at ω1; **0.0086 % (111) at ω = 0** | 0.4 % | **PASS** |
| SA_H2PO4 optic_hse_minus300meV (M4, msi, 1 rank; 6:56:39, job 25,008.6 s; nband_sum 1012) | 0.0339012 (NC − 0.3 eV, new) | static | 0.211 % (111) at ω1; **0.0097 % (111) at ω = 0** | 0.4 % | **PASS** |
| **SA_H2PO4 optic_hse_nbs253** (M4, msi, 1 rank; 23:24, job 1413.4 s) | 0.044926 (NC, new) | static | 0.208 % (111) at ω1; **0.0102 % (333) at ω = 0** | 0.4 % | **PASS** |
| **SA_H2PO4 optic_hse_nbs506** (M4, msi, 1 rank; 1:44:02, job 6244.4 s) | 0.044926 (NC, new) | static | 0.204 % (111) at ω1; **0.0091 % (111) at ω = 0** | 0.4 % | **PASS** |
| | | R vs archive; linopt vs archive | scissor changed (10.0.3: US 0.044896 Ha, ± 0.3 eV = 0.0559208 / 0.0338712 Ha, and the US-scissor scan) | — | **N/A** (not PASS), all four |
| SA_H2PO4 optic_hse_nbs759 (M4, msi, 1 rank; 3:53:47, job 14,032.9 s; information-only scan point) | 0.044926 (NC, new) | static | 0.204 % (111) at ω1; **0.0091 % (111) at ω = 0** | 0.4 % | **PASS** |
| | | R vs archive; linopt vs archive | scissor changed (10.0.3: US 0.044896 Ha) | — | **N/A** (not PASS) |
| **KDP_b optic_hse_shg123 / shg213 / shg312** (P7, one-component SHG jobs, piserver ARM64 f311c739, 1 rank; 1:52:02, 1:52:11, 1:52:24) | 0.0642709 (NC, new) | static (per job) | 0.189 / 0.189 / 0.188 % at ω1; **0.0075 / 0.0076 / 0.0076 % at ω = 0** | 0.4 % | **PASS** (all three) |
| KDP_b optic_hse_plus300meV_shg123 / shg213 / shg312 (P7, piserver; 1:53:02, 1:52:58, 1:52:12) | 0.0752957 (NC + 0.3 eV, new) | static (per job) | 0.184 / 0.185 / 0.184 % at ω1; **0.0072 % at ω = 0** (each) | 0.4 % | **PASS** (all three) |
| KDP_b optic_hse_minus300meV_shg123 / shg213 / shg312 (P7, piserver; 1:52:07, 1:52:33, 1:52:01) | 0.0532461 (NC − 0.3 eV, new) | static (per job) | 0.193 / 0.194 / 0.193 % at ω1; **0.0079 / 0.0080 / 0.0080 % at ω = 0** | 0.4 % | **PASS** (all three) |
| | | R vs archive | scissor changed (10.0.3: US 0.0659144 Ha, ± 0.3 eV = 0.0769392 / 0.0548896 Ha) | — | **N/A** (not PASS), all nine |
| KDP_b optic_hse_plus300meV_lin11, 22, 33, 23, 13, 12 (P7, piserver; 18:11, 18:11, 18:12, 16:58, 16:58, 16:58) | 0.0752957 (NC + 0.3 eV, new) | linopt vs archive | scissor changed (10.0.3: US + 0.3 eV 0.0769392 Ha); information only: 8.5e-2 / 1.0e-1 / 1.0e-1 of file max for 11/22/33, 0 for the three symmetry-zero off-diagonals | — | **N/A** (not PASS); consistency OK |
| KDP_b optic_hse_minus300meV_lin11, 22, 33, 23, 13, 12 (P7, piserver; 18:12, 18:11, 18:11, 16:58, 16:58, 16:58) | 0.0532461 (NC − 0.3 eV, new) | linopt vs archive | scissor changed (10.0.3: US − 0.3 eV 0.0548896 Ha); information only: 8.2e-2 / 8.6e-2 / 7.8e-2 of file max for 11/22/33, 0 for the three off-diagonals | — | **N/A** (not PASS); consistency OK |

Wall times of the piserver runs are from `piserver_run.log`; all of them ended rc 0 with throttled=0x0. Still running
at 13:34 UTC (log read) and not checked: lane A KDP_c optic_hse_minus300meV, lane B KDP_c nb11 optic_pbe_nbs240.
Update, 23:00 IST (log read 17:19 UTC): the old runner (tmux `ar1083`) logged "all done" at 16:14:28 UTC, throttled=0x0.
Ended rc 0 and still not checked: lane A KDP_c optic_hse_minus300meV (14:17:37 UTC, 1:57:13), lane B nb11
optic_pbe_nbs240 (13:47:53 UTC, 36:35) and nbs320 (14:51:01 UTC, 1:03:02). P9's wall is from `optic_hse.time` and
`run_meta_optic_hse.txt` (13:52:13–16:01:01 UTC); the queue job (13:52:13–16:01:10 UTC) took 7737.5 s.
Update, 17 Nov 03:00 IST (logs read 21:18–21:34 UTC): the three old-lane runs above are now checked. The follow-on
runner (tmux `ar1083next`, `piserver_next.log`) ran M6 with the mm2 allowed subset: KDP_a optic_hse (lane X,
14:58:19–17:40:17 UTC), optic_hse_plus300meV (lane Y, 16:16:20–18:58:14 UTC) and optic_hse_minus300meV (lane X,
17:40:17–20:21:52 UTC), all rc 0, throttled=0x0. The first, full-list M6 optic_hse attempt (rc 1 after 3:03, kept in
`KDP_a_Fdd2/production_ar1083/stopped_fulllist_20261116/`) is not a result: it was neither checked nor copied. Lane P
(P6, KDP_b optic_pbe, one component per job, alone) then ran lin11 (20:22:06–20:40:17), lin22 (20:40:30–20:58:41),
lin33 (20:58:55–21:17:07 UTC) and lin23 (21:17:20–21:34:18 UTC, 16:58), rc 0, throttled=0x0, max RSS 11.04 GB each.
lin13 started 21:34:18 UTC (last log read) and is not checked. No KDP_b SHG job had ended. M4 SA_H2PO4 optic_hse (msi queue
`AR1083-SA_H2PO4-optic_hse`) ran 13:25:52–20:18:51 UTC, rc 0, 24,778 s; `run_meta_optic_hse.txt` gives wall 6:52:54 and
max RSS 6.65 GB. msi optic_pbe started after it at 20:18:51 UTC and was running; it was not copied.
Update, 17 Nov 07:00 IST (s1 read 01:19 UTC): S1-8 on s1 (queue `AR1083-S18-SA_NO3-optic_hse` → `_optic_pbe`, one
4-rank job each, `vm/s18_s1.py`) ran optic_hse 20:08:14–22:33:16 UTC (8701.5 s; `run_meta_optic_hse.txt` 20:08:15–22:33:09,
wall 2:24:53) and optic_pbe 22:33:16 UTC–00:58:28 UTC (8711.7 s; wall 2:25:01), both rc 0, "Calculation completed",
1 attempt, no restart. Max RSS 9.81 GB per rank (est. ~10.0), no swap (s1 has none). The SHG components took 13.2–13.3 min
each (file times; est. 13.2). optic_hse_plus300meV was running (started 00:58:28 UTC) and −300 queued; neither was
checked or copied.
Update, 17 Nov 11:45 IST (s1 read 06:01 UTC; msi and piserver 06:02 UTC): S1-8 optic_hse_plus300meV ran 00:58:28–03:23:20
UTC (8692.7 s; `run_meta` wall 2:24:46) and optic_hse_minus300meV 03:28:58–05:54:41 UTC (8742.9 s; wall 2:25:39), both rc 0,
"Calculation completed", 1 attempt, no restart, max RSS 9.81 GB per rank, no swap. The s1 window reset (stop/start,
03:23–03:29 UTC) fell between them; nothing ran during it. s1 then started the S18SCAN nbs462 job in the same folder
(05:54:41 UTC); none of its files (nor nbs231/693 inputs, `s18_progress.txt`, the EVK/GSR symlinks) was copied. msi
`AR1083-SA_H2PO4-optic_pbe` ran 20:18:51–03:14:10 UTC (24,918.6 s; `run_meta_optic_pbe.txt` wall 6:55:12, max RSS
6.67 GB, input md5 2da48062, optic c038e3cd, 1 rank), rc 0; msi optic_hse_plus300meV was running and was not copied.
piserver lane P (`piserver_next.log`) ran P6 lin13 (21:34:18–21:51:30), lin12 (21:51:30–22:08:41), shg123
(22:08:41–00:01:06, 1:52:11), shg213 (00:01:06–01:53:39, 1:52:19), shg312 (01:53:39–03:46:40 UTC, 1:52:46), then P7 hse
lin11, lin22, lin33, lin23, lin13, lin12 (03:46:40–05:33:32 UTC, 16:57–18:12 each), all rc 0, throttled=0x0, max RSS
11.04 GB. P7 hse shg123 was running (started 05:33:32 UTC) and was not checked or copied. With lin13, lin12 and the three
allowed SHG components the P6 pbe set (6 linear + 3 SHG of point group 222) is complete; the 15 forbidden SHG components
(phase 2) were not run.
Update, 17 Nov 13:40 IST (s1 read 08:03 UTC): the S18SCAN jobs on s1 (`vm/s18scan_s1.py`, queue
`AR1083-S18SCAN-SA_NO3-optic_hse_nbs{462,693,231}-r1`, chained, one 4-rank job each) ran nbs462 05:54:41–06:31:27 UTC
(2205.9 s; `run_meta` wall 36:44.76), nbs693 06:31:27–07:53:40 UTC (4933.1 s; wall 1:22:03) and nbs231 07:53:40–08:02:02
UTC (501.3 s; wall 8:17.64), all rc 0, "Calculation completed", 1 attempt, no restart, max RSS 9.81 GB per rank, no swap
(est. 0.60 / 1.36 / 0.15 h). The cancelled first submissions (`AR1083-S18SCAN-SA_NO3-optic_hse_nbs{462,693,231}`,
"cancelled before start" at 01:55:49–50 UTC, when the lead moved the scan ahead of P9) never ran and were not copied.
s1 then started P9 SA_ClO4 optic_hse_plus300meV-r2 in its own folder; nothing of P9 was copied.
Update, 18 Nov 03:00 IST (msi read 21:18–21:24 UTC, 17 Nov): msi M4 (queue `AR1083-SA_H2PO4-<stem>`, one 1-rank job each,
chained after optic_pbe) ran optic_hse_plus300meV 03:14:10–10:08:58 UTC (24,888.4 s; `run_meta` wall 6:54:44),
optic_hse_minus300meV 10:08:58–17:05:47 UTC (25,008.6 s; wall 6:56:39), optic_hse_nbs253 17:05:47–17:29:20 UTC (1413.4 s;
wall 23:23.71) and optic_hse_nbs506 17:29:20–19:13:25 UTC (6244.4 s; wall 1:44:02), all rc 0, "Calculation completed",
1 attempt, no restart. Max RSS 6.70 / 6.68 / 6.65 / 6.71 GB, min free swap 4.07 / 3.71 / 4.07 / 4.07 GB (`run_meta`).
optic_hse_nbs759 started 19:13:25 UTC and was running (21:18 UTC: optic at ~100 % of one core, 4.7 GB RSS); nothing of
it (input, log, outputs, run_meta, mem, queue folder) was checked or copied, and the job was not touched.
Update, 18 Nov 06:55 IST (msi read 01:23 UTC): msi M4 `AR1083-SA_H2PO4-optic_hse_nbs759` ran 19:13:25–23:07:18 UTC
(14,032.9 s; `run_meta` 19:13:25–23:07:13 UTC, wall 3:53:47), rc 0, "Calculation completed", 1 attempt, no restart.
Max RSS 6.68 GB (6,684,636 kB), min free swap 4.07 GB (`run_meta`). Input md5 7d7ef0ad (= repo), optic c038e3cd,
1 rank. It ends the M4 chain: msi's queue had no queued job after it until the LF χ(2) pilot
(`LFC2-KDP0-peaddry`, submitted 01:22:04 UTC 18 Nov). The check ran after that submission, in the msi py env at nice 10.
Update, 18 Nov 08:45 IST (piserver read 02:15 UTC): lane P (`piserver_next.log`) ran P7 KDP_b optic_hse shg123
(05:33:32–07:25:48 UTC, 1:52:02), shg213 (–09:18:14, 1:52:11) and shg312 (–11:10:53, 1:52:24), then optic_hse_plus300meV
lin11, 22, 33, 23, 13, 12, shg123, 213, 312 (11:10:53–18:36:40 UTC) and optic_hse_minus300meV, the same nine
(18:36:41 UTC 17 Nov – 02:00:58 UTC 18 Nov). All 21 ended rc 0 with "Calculation completed", throttled=0x0 before and after
each job and 0 kernel voltage lines (`run_meta`); max RSS 11.04 GB each (11,037,428–11,041,552 kB), min MemAvailable
≥ 8.81 GB, swap untouched. The log then reads "nothing left in the queue, lane ends" and "all done; throttled=0x0;
kernel voltage lines 0" (02:00:58 UTC). With these the 36 P6/P7 jobs are complete: 4 runs × (6 linear + the 3 allowed
SHG components of point group 222). The 15 forbidden SHG components per run (phase 2, 60 inputs) were not run. Their
inputs on piserver equal the repo inputs (md5, all 96), and they were not copied. The checks ran on the msi py env at
nice 10, with one thread, next to the running LF χ(2) pilot (1 rank, not touched).

The R-vs-archive check does not apply to SA_ClO4 nbs253/506/759, SA_ClO4 P9 optic_hse, KDP_c
optic_hse/optic_hse_plus300meV/optic_hse_minus300meV, KDP_a optic_hse/±300 (M6) or SA_H2PO4 optic_hse (M4), because
their scissor changed (US to NC). linopt also changes with the scissor, so it was not compared for those runs. KDP_c's linopt
check came with its optic_pbe rerun (PASS above). The KDP_c conv runs, KDP_a expedge and KDP_c expedge get static and
R only, as written (linopt for the first rerun per system). The KDP_b linear jobs have no SHG component, so they have no
static or R check; as the first KDP_b rerun at an unchanged scissor (0) they get linopt vs archive. The KDP_b SHG jobs
(123, 213, 312) will get the static check per job, and R vs the archived component files.
The S1-8 SA_NO3 runs (optic_hse, optic_pbe) have no 10.0.3 counterpart: they read the V2 EVK (s3, 16–17 Nov; 1020 bands,
nbdbuf 96) at nband_sum 924, and no 10.0.3 SA_NO3 run exists at those bands (the only archived SA_NO3 optic is the 30 Oct
interim PBE run at 2.4 × nocc). So "R vs archive" and "linopt vs production" are **N/A** for both, not PASS, as
`s18/RUNBOOK.md` states; the static check and the consistency items apply. The same holds for S1-8 optic_hse_plus300meV
and _minus300meV (11:45 IST): N/A, static and consistency only, and for the three S18SCAN runs (13:40 IST; nband_sum
462, 693, 231 on the same V2 EVK): N/A, static and consistency only.
SA_H2PO4 optic_pbe (11:45 IST) is the first SA_H2PO4 rerun at an unchanged scissor (0), so it gets static, R vs archive
and linopt vs archive. The KDP_b SHG jobs 123, 213 and 312 got the static check per job and R vs the archived component
files (2 files each); they have no linopt. The P7 KDP_b hse linear jobs have no SHG component and a changed scissor
(US 0.0659144 → NC 0.0642709 Ha), so no plan check applies to them: linopt vs archive is N/A, and only the consistency
items are recorded.
The four M4 runs of 18 Nov 03:00 IST (SA_H2PO4 optic_hse_plus300meV, _minus300meV, _nbs253, _nbs506) ran at the NC
scissor 0.044926 Ha (± 0.3 eV: 0.0559508 / 0.0339012 Ha); the 10.0.3 counterparts in `results/stage3/SA_H2PO4/production/`
used the US scissor 0.044896 Ha (0.0559208 / 0.0338712 Ha; the scan at 0.044896 Ha). So R vs archive and linopt vs
archive are **N/A** for all four, as for M4 optic_hse; the static check and the consistency items apply. SA_H2PO4's
R and linopt checks at an unchanged scissor were made with optic_pbe (11:45 IST, PASS).
The P7 KDP_b jobs of 18 Nov 08:45 IST ran at the NC scissor 0.0642709 Ha and ± 0.3 eV (0.0752957 / 0.0532461 Ha). The
10.0.3 hse runs used the US scissor 0.0659144 Ha (± 0.3 eV: 0.0769392 / 0.0548896 Ha). So R vs archive (the nine SHG
jobs) and linopt vs archive (the twelve ±0.3 eV linear jobs) are **N/A**, not PASS. The static check applies per SHG job,
and the consistency items apply to all 21. KDP_b's R and linopt checks at an unchanged scissor were made with P6
optic_pbe (17 Nov, PASS).

Archived 10.0.3 counterparts for R vs archive, md5 equal to the repo copies:
- KDP_c optic_pbe: `v1_final/runs/KDP_c_midH/03_abinit_optics/optic_pbe_*` (= `results/stage3/KDP_c_midH/production/`).
- conv: `v1_final/runs/conv/{ecut48,ecut52,k45,broad,nb11}/KDP_c_midH/03_abinit_optics/<stem>_*` (= `results/conv/<set>/KDP_c_midH/`).
  The nb11 reruns read the production EVK; the nb11 EVK was not archived, and the archived nb11 optic_pbe at 440 bands
  is byte-identical to production (PROGRESS 11:32 IST).
- KDP_a expedge: `results/stage3/KDP_a_Fdd2/expedge/` (msi, 14 Nov, 10.0.3 x86, 2 ranks, EVK route). md5 equal to the
  msi original `/data/runs/expedge/KDP_a_Fdd2`.
- KDP_c expedge: `results/stage3/KDP_c_midH/expedge/` (msi, 14 Nov, 10.0.3 x86, 2 ranks, EVK route, the archived
  production DDK/NSCF outputs). The 44 files used (input, log, 36 ChiTotRe/Im, 6 linopt) have md5 equal to the msi
  original `/data/runs/expedge/KDP_c_midH`. `v1_final` holds only `optic_expedge.in` for KDP_c, with no outputs, so it
  cannot be the reference. The rerun input's INPUTS_DIFF also names `results/stage3/KDP_c_midH/expedge/` as its source.
- nb11 nbs240/nbs320 (17 Nov): `v1_final/runs/conv/nb11/KDP_c_midH/03_abinit_optics/optic_pbe_nbs{240,320}_*` (= `results/conv/nb11/KDP_c_midH/`); the 88 files used (inputs, logs, 72 ChiTotRe/Im, 12 linopt) have md5 equal on both.
- KDP_b linopt (17 Nov): `r1_final/runs/KDP_b_ice/03_abinit_optics/optic_pbe_000{i}_000{j}-linopt.out` (= `results/stage3/KDP_b_ice/production/`, with `optic_pbe.in`/`.log`, 8 files md5 equal). It is the 10.0.3 production run: 1WF route, nband_sum 880, scissor 0, all 6 linear and 18 SHG components in one run. The P6 jobs use the EVK route and the r1_final EVK/GSR (dd8e0002/c331e18d/0d8c4817/ac236409, `p6/archive_md5_kdpb.txt` = piserver `ref/KDP_b_ice/MD5SUMS.archive`).
- KDP_b SHG (17 Nov 11:45 IST): the same run's `optic_pbe_{0001_0002_0003,0002_0001_0003,0003_0001_0002}-ChiTot{Re,Im}.out`
  (6 files), and for the information-only hse comparison `optic_hse.in`/`.log` and the 6 `optic_hse_*-linopt.out` of the
  10.0.3 hse run (US scissor 0.0659144 Ha); repo = r1_final archive md5 for all 34 KDP_b production files used.
- KDP_b ±0.3 eV (18 Nov 08:45 IST), information only: `optic_hse_{plus,minus}300meV.in`/`.log` and their 6 linopt each
  (16 files, added to msi `ref/KDP_b_ice_r1_final`, now 38 files, MD5SUMS.pi e41f4595 = repo md5). For the analysis
  comparison (last section) the 132 hse/±300 production files (in, log, 36 ChiTotRe/Im, 6 linopt per run) were checked:
  repo = `r1_final/runs/KDP_b_ice/03_abinit_optics/` md5 for all 132.
- SA_H2PO4 optic_pbe (17 Nov 11:45 IST): `r3_c3rit_final/runs/SA_H2PO4/03_abinit_optics/optic_pbe_*` (= `results/stage3/SA_H2PO4/production/`;
  `optic_pbe.in`/`.log`, 36 ChiTotRe/Im, 6 linopt, 44 files md5 equal). It is the 10.0.3 production run: 1WF route, nband_sum
  1012, scissor 0, 18 SHG components. The rerun's input differs from it only in the DDK/WFK file names (EVK/GSR), the added
  `do_antiresonant .FALSE.` and the point-group-m subset (`diff` of the repo inputs).

The check can tell the conv sets apart. Their archived ChiTotRe/Im differ from each other by 2e-4 (ecut48 vs ecut52) up
to 0.24 (k45 vs the rest) of the file maximum. broad optic_pbe and nb11 nbs96 differ by only 1.2–3.2e-6. Both use
nband_sum 96 and broadening 0.002 Ha, but come from different DFT chains (EVK md5 17401353 vs 122d285e).

The other components of the static check:
- **SA_ClO4 nbs506:** 323 0.236, 112 0.159, 312 0.139, 123 0.127, 213 0.066, 222 0.047, 211 0.009 %.
- **SA_ClO4 nbs253:** 233 0.158, 211 0.145, 123 0.135, 112 0.106, 312 0.076, 213 0.056, 222 0.040 %. At the archived
  US scissor, M1 (d1) gave 0.205 % (323).
- **KDP_c:** 123 and 213 0.185 % each, 312 0.189 %.
- **KDP_a:** 113 0.138, 223 0.221, 311 0.143, 333 0.077 %.
- **SA_ClO4 nbs759:** at ω1 312 0.229, 323 0.199, 112 0.147, 123 0.114, 213 0.103, 211 0.068, 222 0.062 %. At ω = 0
  323 0.027 and 312 0.018 %; the rest are ≤ 0.008 %.
- **KDP_c optic_pbe:** 123 and 213 0.216 % each. **optic_hse_plus300meV:** 123 and 213 0.180 % each.
- **KDP_a optic_expedge:** 113 0.119, 223 0.184, 311 0.125, 333 0.054 %.
- **KDP_c conv (8 runs):** 123 = 213 in every run, 0.175–0.212 %; 312 is the worst in all eight (table).
- **SA_ClO4 P9 optic_hse (nbs1012):** at ω1 233 0.290, 312 0.186, 323 0.184, 112 0.104, 123 0.091, 211 0.089,
  222 0.089, 213 0.077 %. At ω = 0 233 0.026, 323 0.023 and 312 0.015 %; the rest are ≤ 0.008 %. The same odd-in-ω
  pattern as nbs506/759. At ω1 it stays under 0.4 % here: the absolute 233 difference is 5.3e-12 (nbs759 6.1e-12)
  and max|2R| is 1.818e-9 (222; nbs759 1.444e-9, also 222), json `max_abs_2R`.
- **KDP_c optic_expedge:** 123 and 213 0.192 % each at ω1 (ω = 0: 0.0080 % each).
- **KDP_c optic_hse_minus300meV:** 123 and 213 0.190 % each at ω1 (ω = 0: 0.0078 % each).
- **KDP_c nb11 nbs240 and nbs320:** 123 and 213 0.218 % each at ω1 in both (ω = 0: 0.0104 %).
- **KDP_a optic_hse (M6):** at ω1 223 0.190, 311 0.128, 113 0.122, 333 0.057 %; at ω = 0 223 0.0076, 311 0.0049,
  113 0.0047, 333 0.0027 %. **+300:** 223 0.185, 311 0.126, 113 0.120, 333 0.055 %. **−300:** 223 0.194, 311 0.130,
  113 0.124, 333 0.060 %.
- **SA_H2PO4 optic_hse (M4):** at ω1 113 0.149, 311 0.108, 133 0.100, 122 0.098, 313 0.094, 212 0.057, 333 0.048,
  322 0.024, 223 0.000 %; at ω = 0 all ≤ 0.0073 % besides 111. max|2R| is 7.484e-9 (111). (R+AR)/R is 1.994–2.000
  for every component except 333 (2.018), the smallest one at ω1 (|d33| 0.0435 pm/V against 0.782 for d11), where the
  same absolute difference is a larger fraction of R.
- **SA_NO3 optic_hse (S1-8):** at ω1 333 0.242, 111 0.239, 113 0.183, 122 0.183, 311 0.170, 212 0.161, 313 0.152,
  322 0.149, 223 0.138, 133 0.120 %; at ω = 0 333 0.0143, 111 0.0134, 113 0.0129 %, the rest 0.0079–0.0119 %. max|2R|
  8.048e-9 (111). (R+AR)/R 1.9933–1.9956 for every component. The linear extrapolation of the ω1–ω3 trend to ω → 0 is
  ≤ 0.0143 % (json `static_omega_trend_info`), as in the earlier runs.
- **SA_NO3 optic_pbe (S1-8):** at ω1 333 0.326, 111 0.303, 113 0.292, 311 0.269, 322 0.249, 223 0.221, 313 0.212,
  122 0.211, 212 0.194, 133 0.178 %; at ω = 0 113 0.0271, 333 0.0258, 311 0.0253 %, the rest 0.0133–0.0246 %. max|2R|
  1.679e-8 (333). (R+AR)/R 1.9916–1.9945.
- **SA_NO3 optic_hse_plus300meV (S1-8):** at ω1 333 0.231, 111 0.229, 122 0.179, 113 0.169, 311 0.159, 212 0.157,
  313 0.144, 322 0.137, 223 0.127, 133 0.113 %; at ω = 0 333 0.0130, 111 0.0123 %, the rest 0.0071–0.0114 %. max|2R|
  7.179e-9 (111). (R+AR)/R 1.9935–1.9957. **minus300meV:** at ω1 333 0.256, 111 0.249, 113 0.199, 122 0.188, 311 0.186,
  212 0.167, 322 0.163, 313 0.161, 223 0.150, 133 0.129 %; at ω = 0 333 0.0159, 111 0.0147, 113 0.0146 %, the rest
  0.0089–0.0136 %. max|2R| 9.035e-9 (111). (R+AR)/R 1.9930–1.9954. Linear ω → 0 extrapolation ≤ 0.0130 / 0.0159 %.
- **SA_H2PO4 optic_pbe (M4):** at ω1 111 0.232, 113 0.180, 311 0.148, 313 0.140, 122 0.128, 133 0.120, 333 0.119,
  322 0.072, 212 0.070, 223 0.050 %; at ω = 0 322 0.0193, 333 0.0151 %, the rest 0.0045–0.0117 %. max|2R| 1.141e-8 (111).
  (R+AR)/R 1.9934–1.9954 except the three smallest components, 223 2.0178, 322 2.0115 and 333 1.9748 (|2R| 0.056, 0.126
  and 0.094 of the largest), the pattern of the M4 optic_hse 333 above.
- **KDP_b optic_pbe_shg123 / shg213 / shg312 (P6, one component per job):** 0.219 / 0.220 / 0.220 % at ω1 and 0.0104 /
  0.0105 / 0.0106 % at ω = 0, (R+AR)/R 1.9956 in each. With one component per job, max|2R| is that component's own
  (6.392e-9 / 6.327e-9 / 6.479e-9), so the check is per component; in the all-component KDP_c runs, 123 = 213 at
  0.216 % (ω1, optic_pbe).
- **SA_NO3 optic_hse_nbs462 (S18SCAN):** at ω1 333 0.241, 122 0.220, 111 0.217, 212 0.188, 113 0.183, 311 0.179,
  322 0.160, 313 0.159, 223 0.130, 133 0.096 %; at ω = 0 333 0.0146, 113 0.0129, 111 0.0121 %, the rest 0.0068–0.0120 %.
  max|2R| 8.046e-9 (122). (R+AR)/R 1.9928–1.9956. Linear ω → 0 extrapolation ≤ 0.0147 %.
- **SA_NO3 optic_hse_nbs693 (S18SCAN):** at ω1 333 0.250, 111 0.241, 122 0.204, 113 0.188, 311 0.186, 212 0.175,
  313 0.158, 322 0.152, 223 0.145, 133 0.122 %; at ω = 0 333 0.0148, 111 0.0136, 113 0.0132 %, the rest 0.0082–0.0127 %.
  max|2R| 7.963e-9 (111). (R+AR)/R 1.9935–1.9955. Linear ω → 0 extrapolation ≤ 0.0149 %.
- **SA_NO3 optic_hse_nbs231 (S18SCAN):** at ω1 111 0.249, 122 0.200, 311 0.127, 212 0.110, 313 0.095, 223 0.083,
  322 0.041, 133 0.034, 113 0.032, 333 0.017 %; at ω = 0 111 0.0145 %, the rest 0.0012–0.0092 %. max|2R| 7.358e-9 (111).
  (R+AR)/R 1.9919–1.9960 except the three smallest components, 133 1.9617, 113 2.0088 and 322 1.9754 (|2R| 0.018, 0.074
  and 0.033 of the largest), the pattern of the M4 optic_hse 333 above. Linear ω → 0 extrapolation ≤ 0.0145 %.
- **SA_H2PO4 optic_hse_plus300meV (M4):** at ω1 111 0.199, 113 0.142, 311 0.102, 133 0.096, 122 0.093, 313 0.087, 212 0.055,
  333 0.038, 322 0.034, 223 0.007 %; at ω = 0 111 0.0086, 113 0.0067 %, the rest 0.0023–0.0054 %. max|2R| 6.809e-9 (111).
  (R+AR)/R 1.9946–1.9990 except 333 2.0092 (|2R| 0.082 of the largest). Linear ω → 0 extrapolation ≤ 0.0087 %.
- **SA_H2PO4 optic_hse_minus300meV (M4):** at ω1 111 0.211, 113 0.154, 311 0.115, 133 0.104, 122 0.103, 313 0.102,
  333 0.061, 212 0.060, 322 0.010, 223 0.007 %; at ω = 0 111 0.0097, 113 0.0079, 333 0.0076 %, the rest 0.0032–0.0068 %.
  max|2R| 8.276e-9 (111). (R+AR)/R 1.9942–2.0011 except 333 2.0492 (|2R| 0.025 of the largest). Linear ω → 0
  extrapolation ≤ 0.0097 %.
- **SA_H2PO4 optic_hse_nbs253 (M4):** at ω1 111 0.208, 133 0.176, 113 0.160, 122 0.122, 333 0.113, 212 0.102, 311 0.075,
  313 0.046, 322 0.043, 223 0.031 %; at ω = 0 333 0.0102, 111 0.0094 %, the rest 0.0023–0.0085 %. max|2R| 6.744e-9 (111).
  (R+AR)/R 1.9899–1.9981. Linear ω → 0 extrapolation ≤ 0.0102 %.
- **SA_H2PO4 optic_hse_nbs506 (M4):** at ω1 111 0.204, 113 0.157, 133 0.127, 122 0.114, 311 0.097, 313 0.095, 322 0.093,
  333 0.092, 212 0.070, 223 0.038 %; at ω = 0 111 0.0091, 333 0.0086 %, the rest 0.0003–0.0075 %. max|2R| 7.187e-9 (111).
  (R+AR)/R 1.9943–1.9970 except 333 1.9876 (|2R| 0.148 of the largest). Linear ω → 0 extrapolation ≤ 0.0091 %.
- **SA_H2PO4 optic_hse_nbs759 (M4, 06:55 IST):** at ω1 111 0.204, 113 0.151, 311 0.103, 133 0.103, 122 0.099, 313 0.093,
  333 0.062, 212 0.055, 322 0.055, 223 0.015 %; at ω = 0 111 0.0091, 113 0.0074, 333 0.0069 %, the rest 0.0017–0.0059 %.
  max|2R| 7.496e-9 (111). (R+AR)/R 1.9944–1.9983 except 333 1.9347 (|2R| 0.019 of the largest). Linear ω → 0
  extrapolation ≤ 0.0091 %.
- **KDP_b P7 SHG jobs (one component per job, 08:45 IST):** optic_hse shg123 / 213 / 312 0.189 / 0.189 / 0.188 % at ω1
  and 0.0075 / 0.0076 / 0.0076 % at ω = 0, (R+AR)/R 1.9962, max|2R| 3.678e-9 / 3.637e-9 / 3.731e-9; +300 0.184 / 0.185 /
  0.184 % and 0.0072 % (each), (R+AR)/R 1.9963, max|2R| 3.373e-9 / 3.333e-9 / 3.424e-9; −300 0.193 / 0.194 / 0.193 % and
  0.0079 / 0.0080 / 0.0080 %, (R+AR)/R 1.9961, max|2R| 4.018e-9 / 3.976e-9 / 4.073e-9. Linear ω → 0 extrapolation =
  the ω = 0 value to 1e-4 % in every job. Larger scissor, smaller difference, as for KDP_a and KDP_c.

Consistency checks, for the record. All fifty SHG runs (the eighteen above, the seven of 17 Nov 03:00 IST,
the two S1-8 runs of 07:00 IST, the six SHG runs of 11:45 IST, the three S18SCAN runs of 13:40 IST, the four M4
runs of 18 Nov 03:00 IST, M4 nbs759 of 06:55 IST and the nine P7 KDP_b SHG jobs of 08:45 IST):
- show optic 10.8.3 and the "Will not use the antiresonant approximation" line in the log;
- have `do_antiresonant` .FALSE. in both the input and OPTIC.nc;
- have the same input components as OPTIC.nc;
- log "Calculation completed" with rc 0;
- have ChiTotRe/Im text files equal to OPTIC.nc `shg_chi2full` within 4.9e-7 of each file's maximum (the seven of
  17 Nov: ≤ 3.9e-7, SA_H2PO4; S1-8: 4.2e-7 optic_hse, 3.0e-7 optic_pbe; 11:45 IST: S1-8 +300 4.3e-7, −300 4.1e-7,
  SA_H2PO4 optic_pbe 3.9e-7, KDP_b shg123/213/312 8.0e-8 / 7.4e-8 / 9.7e-8; 13:40 IST: S18SCAN nbs462 / nbs693 /
  nbs231 4.2e-7 / 4.3e-7 / 4.1e-7; 18 Nov 03:00 IST: M4 +300 / −300 / nbs253 / nbs506 4.2e-7 / 4.4e-7 / 3.6e-7 /
  4.1e-7; 06:55 IST: M4 nbs759 4.5e-7; 18 Nov 08:45 IST: KDP_b P7 optic_hse shg123/213/312 1.0e-7 / 1.1e-7 / 1.3e-7,
  +300 1.2e-7 / 1.2e-7 / 1.4e-7, −300 1.0e-7 / 9.8e-8 / 1.3e-7; 1332 text rows each, first text energy 0.008163 eV =
  wmesh index 1).

The four KDP_b linear jobs show optic 10.8.3, the "Will not use the antiresonant approximation" line and "Calculation
completed" in the log. Each has `do_antiresonant` .FALSE. in the input and 0 in OPTIC.nc (abinit_version 10.8.3), one
lin_comp, `num_nonlin_comp = 0`, and exactly one linopt file, for its own component. Each linopt file has 9324 rows,
of which 9302 / 9300 / 9296 / 9324 (lin11 / 22 / 33 / 23) are identical in value to the archived file. The energy column differs by
1 ulp of es15.6 (1.0e-5 eV), the CODATA 2018 effect seen in every earlier linopt check. The eight linear jobs of
11:45 IST (P6 pbe lin13, lin12; P7 hse lin11, 22, 33, 23, 13, 12) pass the same consistency items (log, input, OPTIC.nc
abinit_version 10.8.3 and do_antiresonant 0, one lin_comp, `num_nonlin_comp = 0`, one linopt file of 9324 rows for their
own component). pbe lin13 and lin12 are identical in value to the archived files in all 9324 rows: the off-diagonal
components xz, xy (and yz) vanish in point group 222, and their files hold only the constant values 0 and 1, in the
archive too. The hse off-diagonal files are identical to the 10.0.3 hse ones for the same reason; the diagonal hse
files differ from the 10.0.3 US-scissor files by 7.5e-2 / 8.3e-2 / 9.5e-2 of the file maximum (11 / 22 / 33), with 0
identical value rows: that is the scissor change, not a check (N/A).
The twelve P7 ±0.3 eV linear jobs of 18 Nov 08:45 IST (`check_linear_job.py`, dbf8d981, against the 10.0.3
`optic_hse_{plus,minus}300meV_*-linopt.out`) pass the same consistency items: optic 10.8.3, the AR line and "Calculation
completed" in the log, `do_antiresonant` .FALSE. in the input and 0 in OPTIC.nc (abinit_version 10.8.3), one lin_comp,
`num_nonlin_comp = 0`, one linopt file of 9324 rows for their own component. The off-diagonal files (23, 13, 12) are
identical in value to the 10.0.3 files in all 9324 rows (symmetry zeros, as above). The diagonal files differ by 8.5e-2 /
1.0e-1 / 1.0e-1 (+300) and 8.2e-2 / 8.6e-2 / 7.8e-2 (−300) of the file maximum, with 0 identical value rows. That is the
scissor change, N/A. The script prints "FAIL" for those six, as for P7 hse lin11/22/33; that is not a verdict. Energy
column: 1 ulp (1.0e-5 eV) in every file.

The input md5s match the repo: 8f1bb812, 775c439f, 32975cf5 and 503f12fd. The twelve runs of 19:05 IST:
- SA_ClO4 nbs759 c84015c0;
- KDP_c optic_pbe 17ea76b7 and optic_hse_plus300meV 6ea12018;
- KDP_a optic_expedge 66b9ee3d;
- conv a1f28557 (ecut48, ecut52, k45, broad optic_pbe and nb11 nbs96 share one input), b0p001 8c0df548, b0p004 1c56d07f
  and nbs160 5763d1b2.

The two runs of 23:00 IST: SA_ClO4 P9 optic_hse f3211ca8 and KDP_c optic_expedge b567080b (both = repo `INPUTS_MD5.txt`).

The runs of 17 Nov 03:00 IST, all = repo `INPUTS_MD5.txt`:
- KDP_c optic_hse_minus300meV 65cf8301; nb11 nbs240 4613236e and nbs320 606c6329;
- KDP_a optic_hse e8c226df, optic_hse_plus300meV 429fa713 and optic_hse_minus300meV 925b3b22;
- SA_H2PO4 optic_hse cb6ed3f5;
- KDP_b optic_pbe_lin11 3ae8acd4, lin22 aa6c74d4, lin33 c1278eee and lin23 c602a145.

The two S1-8 runs of 17 Nov 07:00 IST: SA_NO3 optic_hse f8e13d8f and optic_pbe 49f8688b (= repo `INPUTS_MD5.txt` af059c9f).

The runs of 17 Nov 11:45 IST, all = repo `INPUTS_MD5.txt` and = the `input md5` of their run_meta:
- SA_NO3 optic_hse_plus300meV 3f62540f and optic_hse_minus300meV fbbf4c8f (repo `INPUTS_MD5.txt` now f8ec1436, which
  adds the three s18scan lines to af059c9f);
- SA_H2PO4 optic_pbe 2da48062;
- KDP_b optic_pbe_lin13 85cdc6b5, lin12 94146b75, shg123 4a0d2b53, shg213 193df36a, shg312 fa7602dd;
- KDP_b optic_hse_lin11 601dce9b, lin22 ab461007, lin33 79978acb, lin23 c8c8d4a5, lin13 0b704d4b, lin12 cd800545.

The three S18SCAN runs of 17 Nov 13:40 IST: SA_NO3 optic_hse_nbs462 af8d051c, nbs693 1bd3328b and nbs231 3f13e8bd (= repo
`INPUTS_MD5.txt` f8ec1436 = the s1 copy, and = the `input md5` of their run_meta). Each differs from `optic_hse.in` only in
the `nband_sum` line (`diff` of the archived inputs).

The four M4 runs of 18 Nov 03:00 IST: SA_H2PO4 optic_hse_plus300meV 94d0a9ec, optic_hse_minus300meV 21cbfa2f,
optic_hse_nbs253 f6767f60 and optic_hse_nbs506 deb5764f (= repo `INPUTS_MD5.txt` 135b6049 = the msi copy, and = the
`input md5` of their run_meta). Each differs from `optic_hse.in` only in the `scissor` line (±300) or the `nband_sum`
line (nbs; `diff` of the repo inputs).

The 21 P7 KDP_b jobs of 18 Nov 08:45 IST, all = repo `INPUTS_MD5.txt` (f967eb12, unchanged) = the archive copy and = the
`input md5` of their run_meta:
- optic_hse shg123 7eca323f, shg213 fbbcc4dd, shg312 172915db;
- optic_hse_plus300meV lin11 f0b3791a, lin22 8de86041, lin33 590fa775, lin23 efc22498, lin13 cc4a14e4, lin12 40d842e8,
  shg123 68af6d01, shg213 55c66d2d, shg312 84bc11de;
- optic_hse_minus300meV lin11 d569e8e3, lin22 16f76e3b, lin33 99c86ead, lin23 f6adcbd6, lin13 9f552446, lin12 f78005dc,
  shg123 f69d7047, shg213 ae3837b9, shg312 5330d7d1.

The piserver run_meta files record optic md5 f311c739 for all fifty-six piserver runs archived so far (the eleven KDP_b jobs of 11:45 IST and the 21 of 18 Nov 08:45 IST included), and an EVK/GSR md5 check against
`MD5SUMS.archive` before each start ("md5 OK"; nb11 and the KDP_c production runs read `ref/KDP_c_midH`, M6 `ref/KDP_a_Fdd2`,
P6 `ref/KDP_b_ice`). M4's `run_meta_optic_hse.txt` on msi records optic md5 c038e3cd and input md5 cb6ed3f5. Its
EVK/GSR are msi `/data/runs/validation/optic1083/m1/ref_SA_H2PO4`; `M4_STAGE_CHECK.txt` (13:25:24 UTC) found them, the
inputs and the job files equal to the archive and repo records (`m1/archive_md5_pi.txt`, r3-final-20261115), and lists
the runner (67ccef22) and optic (c038e3cd) md5s. P9's `run_meta_optic_hse.txt` on s1 records optic md5 c038e3cd (the msi build,
checked by `vm/optic1083_job.sh` before the start; the s1 binary still has that md5 at 17:20 UTC) and input md5 f3211ca8.
Its EVK/GSR are s1 `/data/runs/ar1083/evk/SA_ClO4` (`MD5SUMS` there: a75d12c0/23207222/7a6f6a05/32211a4c = archive
`r1_c3rit_final`, the EVK/GSR M5 used on msi, PROGRESS 19:22 IST and the M5 submission row).
The S1-8 `run_meta_optic_{hse,pbe}.txt` on s1 record optic md5 c038e3cd (checked by the runner `optic1083_job.sh`
67ccef22 before each start) and input md5 f8e13d8f / 49f8688b. Their EVK/GSR are s1 `/data/runs/ar1083/evk/SA_NO3`
(`MD5SUMS.archive`: ddk_x f87ac49b, ddk_y 4526f58e, ddk_z 30a66c60, GSR 1b2a7384 = the V2 pulls in
`/root/sulfa-nlo-archive/skdt2/s3/runs/SA_NO3/03_abinit_optics` and R2, `s18/STAGING_MANIFEST.tsv`), md5-checked by
`s18_s1.py preflight` (PREFLIGHT_OK, PROGRESS 17 Nov 01:40 IST). The queue job.json files equal the repo
`s18/jobs/` files in content (key by key; the byte md5s differ, 0fb2dc9f / be7a1bd4 vs 0e605d00 / 40e7ae85).
11:45 IST: `run_meta_optic_hse_{plus,minus}300meV.txt` record optic md5 c038e3cd, input md5 3f62540f / fbbf4c8f and the
same EVK/GSR source; their queue job.json files equal `s18/jobs/AR1083-S18-SA_NO3-optic_hse_{plus,minus}300meV.json` key
by key (bytes 4036539b / 2151efad vs f19edc53 / 8fbe92bd). msi `run_meta_optic_pbe.txt` records optic c038e3cd, input
2da48062 and the M4 EVK/GSR folder (`m1/ref_SA_H2PO4`, checked by `M4_STAGE_CHECK.txt`, unchanged in the archive).
13:40 IST: `run_meta_optic_hse_nbs{462,693,231}.txt` record optic md5 c038e3cd, input md5 af8d051c / 1bd3328b / 3f13e8bd
and the same EVK/GSR source, `/data/runs/ar1083/evk/SA_NO3`. Those four files still have the size and mtime they had when
the md5 list there was written (16 Nov 20:01 UTC, before the S1-8 preflight). They were not md5-summed again, so as not to
load s1 while P9 runs. The queue job.json files equal `s18/jobs_scan/AR1083-S18SCAN-SA_NO3-optic_hse_nbs{462,693,231}.json`
key by key, except `job_id` (with `-r1`) and `depends_on`, which follow the lead's reorder (nbs462 after
AR1083-S18-SA_NO3-optic_hse_minus300meV, not P9 −300; then 693 and 231 after the `-r1` jobs).
18 Nov 03:00 IST: msi `run_meta_optic_hse_{plus300meV,minus300meV,nbs253,nbs506}.txt` record optic md5 c038e3cd, input
md5 94d0a9ec / 21cbfa2f / f6767f60 / deb5764f, 1 MPI rank, 1 OpenMP thread, and the M4 EVK/GSR folder
`/data/runs/validation/optic1083/m1/ref_SA_H2PO4` (checked against the archive record by `M4_STAGE_CHECK.txt`,
16 Nov 13:25 UTC). The four EVK/GSR files there (3 × 1,266,900,898 B ddk, 11,502,481 B GSR) have mtimes of 15 Nov,
before that check; they were not md5-summed again, so as not to load msi while nbs759 runs. The four queue job.json
files equal `m4/staged_jobs/AR1083-SA_H2PO4-optic_hse_{plus300meV,minus300meV,nbs253,nbs506}.json` key by key (bytes
3de26b6e / 62983106 / a7f87228 / 2c022042 vs 56fd175c / 2be1e5c1 / 2dd829e4 / 226f943f; the staged files are the ones
`M4_STAGE_CHECK.txt` found equal to the repo).

### SA_ClO4 nbs506 static FAIL

The written limit is missed by 0.025 percentage points, for component 233. That is also the largest |2R| at nbs506
(2R = 1.678e-9 against 3.071e-9 for 211 at nbs253).

In every run and every component, (R+AR) − 2R grows about linearly with ω over the first three grid points. For nbs506
233 the values are 0.425, 0.880 and 1.332 % at 0.0082, 0.0163 and 0.0245 eV. A linear fit extrapolates them to
+0.035 % at ω → 0. For all four runs the extrapolation is ≤ 0.035 % (json `static_omega_trend_info`).

Inference, not tested further: the difference is the part of R that is odd in ω, which R+AR cancels by construction.
It is not a numerical defect of the AR term. The limit as written applies at 0.008163 eV, though, so the verdict stays
FAIL. Whether to accept it or redefine the static point is the lead's call.

### Test of that inference (lead, 16 Nov 2026 15:25 IST) and decision

Script `reruns/static_odd_part.py` (md5 2a821d3c), run on msi with the py env. Output: `reruns/static_odd_part.{txt,json}`
(md5 0e82c12d / ac0e9650). The antiresonant terms are the resonant ones with ω → −ω, conjugated, so
Re(R+AR)(ω) = Re R(ω) + Re R(−ω). That is twice the even part of Re R, and it equals 2R exactly only at ω = 0.
OPTIC.nc stores ω = 0 (wmesh index 0 = 0.000000 eV); the text files start at 0.008163 eV. Results for all four
runs and every component:

| Test | Prediction if the inference is right | Result |
|---|---|---|
| (a) \|(R+AR) − 2R\| at ω = 0 exactly | ≈ 0 | **≤ 0.035 %** of max\|2R\| (worst: nbs506 233, +0.0352 %; nbs253 323, +0.0202 %; KDP_c 0.0076 %; KDP_a 0.0111 %). 11× inside the 0.4 % limit |
| (b) Linear term of Re(R+AR), fitted over the first 5 grid points, divided by 2 × that of Re R | ≈ 0 | ≤ 0.002 in magnitude for every component, except nbs506 211 at 0.013, where R's slope is almost zero (its ω1 difference is −0.009 %) |
| (c) Measured (R+AR) − 2R at ω1, divided by the predicted −2 c1(R) ω1 | ≈ 1 | 0.83–0.97 (nbs506 233: 0.92). The remainder is the ω³ term plus the (a) intercept. Same outlier: nbs506 211 at 1.74, on a −0.009 % difference |
| (d) Shift of (R+AR)/2 from ω = 0 to ω1. optic_analysis.py reads its "static" d at ω1 | O(ω²), negligible | ≤ 0.0013 % of max\|R+AR\| |

The test bears the inference out. The ω1 difference is the odd-in-ω part of R, which grows linearly with ω and
which R+AR cancels. The AR term itself agrees with 2R to ≤ 0.035 % at ω = 0. (b) and (c) are fits over the first five
grid points. The nbs506 slope of 233 is about twice nbs253's relative to max|2R| because max|2R| fell from 3.07e-9
(nbs253) to 1.68e-9 (nbs506); this band dependence is what the M5 scan measures, not a fault of the check. Static d
values on the (R+AR)/2 route are unaffected (d).

**Lead's decision**, under Anantha's approval of the 16 Nov plan, as with M1 (a)/(b) in `RESULT.md`:
- SA_ClO4 nbs506 is **accepted**. The formal miss at 0.008163 eV (0.425 % against 0.4 %) is the odd part of R, not an
  AR defect; at ω = 0 the run is 0.035 %.
- From now on every rerun reports both numbers: the plan's value at ω1, kept for the record, and the value at
  ω = 0 (wmesh index 0). The ω = 0 value decides PASS/FAIL, against the same 0.4 % limit. A rerun that exceeds 0.4 % at
  ω = 0 fails.
- This is reported to Anantha in the next 4-hourly report, and they can overrule it.

## KDP_a on the piserver ARM64 build

**optic_pbe: PASS.** This is the first KDP_a (point group mm2) evidence for this build. R matches the archived 10.0.3
run within 3.9e-7 of each file's maximum for all five allowed components, 113, 223, 311, 322 and 333 (Re and Im). The
archived run is `v1_final/runs/KDP_a_Fdd2/03_abinit_optics/optic_pbe_*`, the same files as
`results/stage3/KDP_a_Fdd2/production/`, md5 checked. It used the 1WF route; the rerun uses the EVK route.

linopt agrees within 1.4e-7 of each file's maximum: 9293–9324 of 9324 value rows are identical, and the rest differ by at
most 1.4e-7 of the file maximum. The energy column is 1 ulp of es15.6 (1.0e-5 eV) everywhere. That is the CODATA 2018 Ha→eV effect, already
accepted as build-neutral on 16 Nov (`RESULT.md`, "Lead's decision").

The run used the archived EVK/GSR: piserver `ref/KDP_a_Fdd2/MD5SUMS.archive` matches the Pi record
`m1/archive_md5_pi.txt` (ddk_x 1db17455, ddk_y be86e50e, ddk_z 07399e1a, GSR 15c0bbc2). Under the 12:45 IST PROGRESS
rule, the piserver KDP_a numbers are still held until the expedge check is done.

**optic_expedge: PASS** (lane B, 09:17–11:59 UTC, rc 0, 2:42:12, throttled=0x0; checked 19:05 IST). The scissor is
unchanged at 0.0822634 Ha (experimental edge 8.0 eV). Only do_antiresonant and the component subset changed
(`results/stage3/KDP_a_Fdd2/expedge_ar1083/INPUTS_DIFF.txt`). R matches the archived 10.0.3 run within 1.4e-7 of each
file's maximum (worst 333 Im) for all five components, Re and Im (10 files). The archived run is
`results/stage3/KDP_a_Fdd2/expedge/`: msi, 14 Nov, 10.0.3 x86 on 2 ranks, EVK route, the same EVK/GSR. Its md5 equals
the msi original. Static: 0.184 % (322) at ω1 and 0.0072 % at ω = 0, PASS. Input md5 66b9ee3d (= repo), OPTIC.nc dce4b714.
The rerun used the same EVK/GSR as optic_pbe, md5-checked against `MD5SUMS.archive` at its start (`run_meta_optic_expedge.txt`).

Both KDP_a checks the 12:45 IST rule asks for (optic_pbe and expedge, R vs archive) now pass, on two different scissors
(0 and 0.0822634 Ha). That meets the condition for using the piserver ARM64 KDP_a numbers. Lifting the hold in
PROGRESS is the lead's step.

**M6 optic_hse and ±300: PASS** (static; checked 17 Nov 03:00 IST). They ran at the NC scissors 0.0665493 / 0.0775741 /
0.0555246 Ha with the mm2 allowed subset 113, 223, 311, 322, 333, so R vs archive does not apply (the archived 10.0.3
runs used the US scissor 0.0680757 Ha ± 0.3 eV). Static at ω = 0: 0.0078 / 0.0074 / 0.0082 % (322); at ω1 0.190 /
0.186 / 0.195 %. OPTIC.nc 3319c033 / 3491e999 / 372b7da0. The same EVK/GSR as optic_pbe and expedge, md5-checked at
each start. Headline values are in the last section.

## Copy-back (small outputs only, md5 compared on both ends)

| Archive folder (Pi) | Source | Files | MD5SUMS md5 |
|---|---|---|---|
| `/root/sulfa-nlo-archive/msi/ar1083/SA_ClO4/production_ar1083/` | msi:/data/runs/ar1083/SA_ClO4/production_ar1083 (nbs253, nbs506, nbs759 added 19:05 IST, INPUTS_MD5.txt) | 205 | e1347055 (14:55 IST: 137, c2a0a418) |
| `/root/sulfa-nlo-archive/msi/ar1083/queue/` | msi:/data/queue/AR1083-SA_ClO4-nbs{253,506,759} (job/status json, logs, run sh/rc); AR1083-SA_H2PO4-optic_hse (the same + run main) added 17 Nov 03:00 IST; AR1083-SA_H2PO4-optic_pbe (6) added 11:45 IST; AR1083-SA_H2PO4-optic_hse_{plus300meV,minus300meV,nbs253,nbs506} (6 each) added 18 Nov 03:00 IST; AR1083-SA_H2PO4-optic_hse_nbs759 (6) added 06:55 IST | 57 | a8b5fb9d (03:00 IST: 51, c60918c0) |
| `/root/sulfa-nlo-archive/msi/ar1083/SA_H2PO4/production_ar1083/` | msi:/data/runs/ar1083/SA_H2PO4/production_ar1083, M4 optic_hse (all 7 files per component, 6 linopt, in/log/time/OPTIC.nc, run_meta, mem) + INPUTS_MD5.txt, M4_STAGE_CHECK.txt, .archive_evk_md5, .repo_md5 (17 Nov 03:00 IST); optic_pbe (the same 82 files) added 11:45 IST; optic_hse_plus300meV, _minus300meV, _nbs253, _nbs506 (82 files each) added 18 Nov 03:00 IST; optic_hse_nbs759 (82 files) added 06:55 IST | 578 | cdf0b9d5 (03:00 IST: 496, d208353b) |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_c_midH/production_ar1083/` | piserver, optic_hse, optic_pbe, optic_hse_plus300meV, optic_hse_minus300meV (17 Nov) + INPUTS_* | 138 | ce5cfec0 (23:00 IST: 104, 4aa818a6) |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_a_Fdd2/production_ar1083/` | piserver, optic_pbe; M6 optic_hse, optic_hse_plus300meV, optic_hse_minus300meV (17 Nov) + INPUTS_* | 194 | d1123779 (23:00 IST: 50, 09e53d27) |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083/` | piserver, P6 optic_pbe_lin11, _lin22, _lin33, _lin23 + INPUTS_* (17 Nov); P6 optic_pbe_lin13, _lin12, _shg123, _shg213, _shg312 and P7 optic_hse_lin11, _lin22, _lin33, _lin23, _lin13, _lin12 added 11:45 IST (per job: in, log, time, OPTIC.nc, run_meta, mem, runner out, + 1 linopt or 7 SHG files); P7 optic_hse_shg123/213/312 and all 9 jobs of optic_hse_plus300meV and _minus300meV (222 files) added 18 Nov 08:45 IST: all 36 P6/P7 jobs complete | 362 | 278eb9f9 (11:45 IST: 140, cb28af4c) |
| `/root/sulfa-nlo-archive/piserver/ar1083/runner/` | piserver:/data/runs/ar1083/piserver_next.log (lane X/Y M6, lane P P6/P7; ends "all done" 02:00:58 UTC 18 Nov) and piserver_run.log (lanes A/B, 16 Nov) (18 Nov 08:45 IST) | 2 | 5fbe7084 |
| `/root/sulfa-nlo-archive/piserver/ar1083/ref/KDP_b_ice/` | piserver EVK md5 records (17 Nov) | 2 | 9088bae4 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_a_Fdd2/expedge_ar1083/` | piserver, optic_expedge + INPUTS_* | 50 | 1bf602b1 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_c_midH/conv_ar1083/{ecut48,ecut52,k45}/` | piserver, optic_pbe + INPUTS_* | 36 each | 93dc4f1b / f39e9742 / 825ba988 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_c_midH/conv_ar1083/broad/` | piserver, optic_pbe, _b0p001, _b0p004 + INPUTS_* | 104 | 4f14dd30 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_c_midH/conv_ar1083/nb11/` | piserver, optic_pbe_nbs96, _nbs160, _nbs240, _nbs320 (the last two 17 Nov) + INPUTS_* | 138 | 958a8eeb (23:00 IST: 70, 0db877ba) |
| `/root/sulfa-nlo-archive/piserver/ar1083/ref/{KDP_a_Fdd2,KDP_c_midH}/` | piserver EVK md5 records | 2 + 2 | 88f6a0c1 / 19e55c37 |
| `/root/sulfa-nlo-archive/piserver/ar1083/ref/KDP_c_midH_conv_{ecut48,ecut52,k45,broad}/` | piserver EVK md5 records | 2 each | 16e4cda3 / e5431652 / 34d086c3 / a18825e7 |
| `/root/sulfa-nlo-archive/piserver/ar1083/KDP_c_midH/expedge_ar1083/` | piserver, optic_expedge + INPUTS_* (23:00 IST) | 36 | ea94ce36 |
| `/root/sulfa-nlo-archive/skdt/s1/ar1083/SA_ClO4/production_ar1083/` | s1:/data/runs/ar1083/SA_ClO4/production_ar1083, P9 optic_hse only (all 7 files per component, 6 linopt, in/log/time/OPTIC.nc, run_meta, mem, mem5s) + INPUTS_* (23:00 IST) | 71 | f4f0c8ef |
| `/root/sulfa-nlo-archive/skdt/s1/ar1083/queue/AR1083-P9-SA_ClO4-optic_hse/` | s1:/data/queue/AR1083-P9-SA_ClO4-optic_hse (job/status json, log, run sh/rc/main) | 6 | a58d8ed2 |
| `/root/sulfa-nlo-archive/skdt/s1/ar1083/SA_NO3/production_ar1083/` | s1:/data/runs/ar1083/SA_NO3/production_ar1083, S1-8 optic_hse and optic_pbe (per run: 7 files × 10 components, 6 linopt, in/log/time/OPTIC.nc, run_meta, mem) + INPUTS_DIFF.txt, INPUTS_MD5.txt (17 Nov 07:00 IST); optic_hse_plus300meV and _minus300meV (82 files each) added 11:45 IST, INPUTS_* replaced; S18SCAN optic_hse_nbs462, _nbs693, _nbs231 (82 files each) added 13:40 IST | 576 | 218a4181 (11:45 IST: 330, 1ec9b924) |
| `/root/sulfa-nlo-archive/skdt/s1/ar1083/queue/AR1083-S18-SA_NO3-optic_{hse,pbe}/` | s1:/data/queue/AR1083-S18-SA_NO3-optic_{hse,pbe} (job/status json, log, run sh/rc/main) | 6 + 6 | 105f6a2b / e683c68d |
| `/root/sulfa-nlo-archive/skdt/s1/ar1083/queue/AR1083-S18-SA_NO3-optic_hse_{plus,minus}300meV/` | s1:/data/queue/AR1083-S18-SA_NO3-optic_hse_{plus,minus}300meV (the same 6 files; 11:45 IST) | 6 + 6 | 8fa3ea79 / 3188c16b |
| `/root/sulfa-nlo-archive/skdt/s1/ar1083/queue/AR1083-S18SCAN-SA_NO3-optic_hse_nbs{462,693,231}-r1/` | s1:/data/queue/AR1083-S18SCAN-SA_NO3-optic_hse_nbs{462,693,231}-r1 (the same 6 files; 13:40 IST) | 6 + 6 + 6 | fba5e691 / 04e7689a / b051825d |

Each piserver MD5SUMS is C-sorted over every file in its folder and was checked with `md5sum -c` on piserver. The
msi MD5SUMS were also checked on msi. The nbs759 lines were added before INPUTS_MD5.txt, and the old lines are unchanged.
The two s1 MD5SUMS are C-sorted the same way and were checked with `md5sum -c` on s1 and on the Pi. The KDP_c expedge
MD5SUMS equals a fresh md5 list of every regular file in the piserver run folder (EVK/GSR symlinks excluded). Nothing was
copied of P9 optic_pbe (running on s1), its optic_pbe/±300 inputs or `p9_progress.txt`.

17 Nov 03:00 IST: every MD5SUMS touched (four piserver folders updated, two new; msi SA_H2PO4 new, msi queue) was
rewritten C-sorted over every file in its folder, checked with `md5sum -c` on the Pi and, read from the Pi, with
`md5sum -c -` in the source folder on piserver or msi (nothing was written on piserver). All old lines are unchanged
except KDP_a production `INPUTS_DIFF.txt`/`INPUTS_MD5.txt`: piserver now holds the M6 versions (637964bb / d574552e,
= repo), which add the m6 entries to the old ones (9e017dc6 / 32def220), and the archive copies were replaced. The
msi queue MD5SUMS got the six AR1083-SA_H2PO4-optic_hse lines appended, in C order after the old ones. Nothing was
copied of the running msi optic_pbe, of the running KDP_b lin13, of the KDP_b inputs not yet run, or of
`stopped_fulllist_20261116/`.

17 Nov 07:00 IST (S1-8): the three new MD5SUMS are C-sorted over every file in their folder, were checked with
`md5sum -c` on the Pi and, read from the Pi, with `md5sum -c -` in the source folders on s1 (run folder and the two
queue folders; nothing was written there). The run-folder list also equals, line for line, an md5 list made on s1 before
the copy. Copied by rsync with an explicit file list; nothing was copied of the running optic_hse_plus300meV (its log,
time, linopt, OPTIC.nc, run_meta and mem files), of the ±300 inputs, of `s18_progress.txt` (still written by the
stamper) or of the EVK/GSR symlinks.

17 Nov 11:45 IST: each touched MD5SUMS (s1 SA_NO3 run folder, two new s1 queue folders, msi SA_H2PO4 run folder, piserver
KDP_b) was rewritten C-sorted over every file in its folder; the msi queue MD5SUMS got the six AR1083-SA_H2PO4-optic_pbe
lines appended, in C order after the old ones. Each was checked with `md5sum -c` on the Pi and, read from the Pi, with
`md5sum -c -` in the source folder on s1, msi or piserver (nothing was written in those folders). The copied files also
equal, line for line, an md5 list made on the source before the copy. Copied by rsync with an explicit file list.
All old lines are unchanged except the s1 SA_NO3 `INPUTS_DIFF.txt`/`INPUTS_MD5.txt`: s1 now holds the versions that add
the s18scan entries (bea4ee19 / f8ec1436, = repo; the old ones c76819af / af059c9f are their leading bytes), and the
archive copies were replaced. Not copied: anything of the s1 S18SCAN jobs (nbs462 running; nbs231/693 inputs), msi
optic_hse_plus300meV (running) and the other msi inputs, piserver P7 hse shg123 (running, with its runner/run_meta/mem
files) and the KDP_b inputs not yet run, `s18_progress.txt`, and the EVK/GSR symlinks.

17 Nov 13:40 IST (S18SCAN): the s1 SA_NO3 run-folder MD5SUMS was rewritten C-sorted over every file in the folder (576
lines); its 330 old lines are unchanged, and the 246 added lines (82 per scan run) equal, line for line, an md5 list made
on s1 before the copy. The three new queue MD5SUMS (6 lines each) are C-sorted the same way and equal the s1 lists made
before the copy. Each was checked with `md5sum -c` on the Pi and, read from the Pi, with `md5sum -c -` in the source
folder on s1 (all 576 run-folder lines and the three queue folders; nothing was written on s1). The s1 `INPUTS_DIFF.txt`/
`INPUTS_MD5.txt` still equal the archive copies (bea4ee19 / f8ec1436). Copied by rsync with an explicit file list. Not copied:
anything of P9 (running in its own folder), the cancelled first S18SCAN queue entries (no run), `s18_progress.txt`, and
the EVK/GSR symlinks.

18 Nov 03:00 IST (M4): an md5 list of the 328 run files (82 per run) and the 24 queue files (6 per job) was made on msi
before the copy; the files were copied by rsync with an explicit file list (none existed in the archive before). The msi
SA_H2PO4 run-folder MD5SUMS and the msi queue MD5SUMS were rewritten C-sorted over every file in their folders (496 and
51 lines). Their old lines (168 and 27) are unchanged, and the added lines (328 and 24) equal, line for line, the msi
lists. In the queue file the new lines fall, in C order, between the AR1083-SA_H2PO4-optic_hse and -optic_pbe lines
(the file was C-sorted before as well). Both were checked with `md5sum -c` on the Pi and, read from the Pi, with
`md5sum -c -` in the source folders on msi (all 496 and 51 lines; nothing was written there). The msi `INPUTS_MD5.txt`
still equals the archive and repo copy (135b6049). Not copied: anything of optic_hse_nbs759 (running: its input, log,
outputs, run_meta, mem and queue folder), and the EVK/GSR symlinks.

18 Nov 06:55 IST (M4 nbs759): an md5 list of its 82 run files and 6 queue files was made on msi before the copy. The
files were copied by rsync with an explicit file list (none existed in the archive before). The msi SA_H2PO4
run-folder MD5SUMS and the msi queue MD5SUMS were rewritten C-sorted over every file in their folders (578 and 57
lines; the same command reproduced the old files byte for byte before the copy). Their old lines (496 and 51) are
unchanged, and the added lines (82 and 6) equal, line for line, the msi lists. In the queue file the new lines fall, in
C order, between the AR1083-SA_H2PO4-optic_hse_nbs506 and -optic_hse_plus300meV lines. Both were checked with
`md5sum -c` on the Pi and, read from the Pi, with `md5sum -c -` in the source folders on msi (all 578 and 57 lines;
nothing was written there). The msi `INPUTS_MD5.txt` still equals the archive and repo copy (135b6049). Not copied:
the EVK/GSR symlinks. With nbs759 the M4 chain is complete in the archive.

18 Nov 08:45 IST (P7 KDP_b, the last piserver sulfa-nlo work): an md5 list of every regular file in the piserver run
folder (422 files, `find -type f`, C-sorted, the archive's `./name` format) was made on piserver before the copy. Its
140 lines for the files already archived equal the old archive MD5SUMS (cb28af4c) line for line. Of the 282 other
files, 222 belong to the 21 jobs not yet archived (14 per SHG job, 8 per linear job: in, log, time, OPTIC.nc, run_meta,
mem, runner out + 7 Chi*.out or 1 linopt), and 60 are the phase-2 inputs that never ran (15 forbidden SHG components
× 4 runs). The 222 were copied by rsync with an explicit file list (none existed in the archive before). The 60 un-run
inputs were not copied: all 96 piserver inputs equal the repo inputs (md5). The archive MD5SUMS was rewritten C-sorted
over every file in the folder (362 lines, 278eb9f9). It equals the piserver list without the 60 un-run inputs, line for
line, and its old 140 lines are unchanged and in the same order. It was checked with `md5sum -c` on the Pi (362 OK) and,
read from the Pi, with `md5sum -c -` in the piserver run folder (OK; nothing was written on piserver). Per job, the
archive now holds all 36 P6/P7 jobs: 8 files × 24 linear jobs, 14 × 12 SHG jobs, plus INPUTS_DIFF.txt/INPUTS_MD5.txt
(b082f72d / f967eb12 = repo). The two runner logs went to a new folder `piserver/ar1083/runner/` (MD5SUMS 5fbe7084,
checked on both ends). The piserver runner scripts (`tools/ar1083_piserver{,_next}.sh`, `_lanes.tsv`, `_next.tsv`,
`optic1083_job_piserver.sh`) equal the repo `vm/` copies (md5), so they were not copied. Not copied: the EVK/GSR
symlinks, `ref/KDP_b_ice` (the archived r1_final EVK/GSR; its md5 record is in `piserver/ar1083/ref/KDP_b_ice/`) and the
`next_state/` lock files.

OPTIC.nc md5:
- SA_ClO4 nbs253: 757da523
- SA_ClO4 nbs506: 56c07ada
- SA_ClO4 nbs759: 6192a960
- KDP_c optic_hse: 9dbe933d
- KDP_c optic_pbe: b71c1c3f
- KDP_c optic_hse_plus300meV: eacc17e5
- KDP_a optic_pbe: f1064f9f
- KDP_a optic_expedge: dce4b714
- KDP_c conv: ecut48 a7bd4d50, ecut52 401a969d, k45 7320c2af
- KDP_c conv broad: optic_pbe 254b5d10, b0p001 35987cce, b0p004 6521a551
- KDP_c conv nb11: nbs96 d59f15a4, nbs160 df478319
- KDP_c optic_expedge: 415d2bb7
- SA_ClO4 P9 optic_hse (nbs1012, s1): 320b2422
- KDP_c optic_hse_minus300meV: 3b903998
- KDP_c conv nb11: nbs240 f9a08f71, nbs320 c021a380
- KDP_a optic_hse 3319c033, optic_hse_plus300meV 3491e999, optic_hse_minus300meV 372b7da0
- SA_H2PO4 optic_hse (msi): da4c057b
- KDP_b optic_pbe_lin11 7a4bed53, lin22 24c9ec24, lin33 c91586fa, lin23 13a95406
- SA_NO3 S1-8 (s1): optic_hse 5f782782, optic_pbe ea9cfd02
- SA_NO3 S1-8 (s1): optic_hse_plus300meV bd01e605, optic_hse_minus300meV e0e6ba1c
- SA_H2PO4 optic_pbe (msi): 7c7b84b4
- KDP_b optic_pbe_lin13 a209d9eb, lin12 a786f194, shg123 a14c0388, shg213 7a5a345a, shg312 cd6becaa
- KDP_b optic_hse_lin11 fe1a97ad, lin22 07a36183, lin33 2f1c8ede, lin23 bb25fa2f, lin13 00c16425, lin12 68c875ca
- SA_NO3 S18SCAN (s1): optic_hse_nbs462 9b31dd23, optic_hse_nbs693 41724c4f, optic_hse_nbs231 98e0a5cf
- SA_H2PO4 M4 (msi): optic_hse_plus300meV 3445c1f3, optic_hse_minus300meV c1791ec4, optic_hse_nbs253 8bb1345c,
  optic_hse_nbs506 08e7eef4
- SA_H2PO4 M4 (msi): optic_hse_nbs759 a77ce22c
- KDP_b P7 optic_hse: shg123 4aad3355, shg213 43a4a248, shg312 4e14ebd8
- KDP_b P7 optic_hse_plus300meV: lin11 a91d2e2b, lin22 958442bd, lin33 d437d2b4, lin23 b4472be4, lin13 9e037f9e,
  lin12 c3c04ec5, shg123 fe8e4da2, shg213 d2f68f2b, shg312 586d3ea0
- KDP_b P7 optic_hse_minus300meV: lin11 08416ea8, lin22 79e58f38, lin33 c2c544f3, lin23 3bea0131, lin13 a76ee947,
  lin12 05dc1f8f, shg123 4a487764, shg213 cec35ee9, shg312 26818fd3

No WFK, 1WF, EVK or GSR files were copied. The msi check staging folder is `msi:/data/runs/validation/optic1083/reruns`.
It holds:
- copies of the piserver outputs (`data/piserver_*`, from the Pi archive, MD5SUMS checked on msi; 17 Nov: KDP_c
  production, nb11 and KDP_a production refreshed, `data/piserver_KDP_b_ice_production_ar1083` new);
- a copy of the P9 s1 outputs (`data/s1_SA_ClO4_production_ar1083`, from the Pi archive, MD5SUMS checked on msi);
- the 10.0.3 references in `ref/`: KDP_a_Fdd2_v1_final, KDP_c_midH_v1_final, KDP_c_midH_conv_{ecut48,ecut52,k45,broad,nb11}_v1_final,
  KDP_a_Fdd2_expedge_msi_10.0.3 and KDP_c_midH_expedge_msi_10.0.3 (from the repo, 44 files). Each has `MD5SUMS.pi`, checked on msi.
  17 Nov: the nb11 nbs240/nbs320 files were added to KDP_c_midH_conv_nb11_v1_final (88 files, MD5SUMS.pi now 176 lines),
  and KDP_b_ice_r1_final is new (8 files from `results/stage3/KDP_b_ice/production/`).
- 17 Nov: the analysis work copies `analysis_KDP_a_ar1083` and `analysis_SA_H2PO4_ar1083` (last section).
- 17 Nov 07:00 IST: `data/s1_SA_NO3_production_ar1083` (the S1-8 archive copy with its MD5SUMS, checked on msi) and the
  work copy `analysis_SA_NO3_ar1083` (S1-8 section below).
- 17 Nov 11:45 IST: `data/s1_SA_NO3_production_ar1083` (330 files) and `data/piserver_KDP_b_ice_production_ar1083` (140)
  refreshed from the Pi archive, MD5SUMS checked on msi; `data/piserver_KDP_a_Fdd2_production_ar1083` MD5SUMS = the Pi's and
  checked. `ref/KDP_b_ice_r1_final` extended to 22 files (the 6 ChiTotRe/Im of 123/213/312 and, for the hse information
  comparison, `optic_hse.in`/`.log` and its 6 linopt; MD5SUMS.pi a2ff4968). New `ref/SA_H2PO4_r3_c3rit_final` (44 files
  from `results/stage3/SA_H2PO4/production/`, md5 = the r3_c3rit_final archive; MD5SUMS.pi 2d544250). New work copy
  `analysis_KDP_b_ar1083` (last section).
- 17 Nov 13:40 IST: `data/s1_SA_NO3_production_ar1083` refreshed from the Pi archive (576 files; MD5SUMS 218a4181,
  checked on msi). The 246 S18SCAN files were copied from it into the work copy `analysis_SA_NO3_ar1083`, and checked
  there against the same MD5SUMS. `scripts/nband_scan_summary.py` (6a991b5b) and
  `validation/optic1083/reruns/scan_doubling.py` (4f3c5144) were added to the work copy (section "SA_NO3 nband_sum scan" below).
- 18 Nov 03:00 IST: the 116 analysis files of the four M4 runs (per run: input, log, OPTIC.nc, 20 ChiTotRe/Im, 6 linopt)
  were copied from the msi run folder into the work copy `analysis_SA_H2PO4_ar1083` and checked there against the
  archive MD5SUMS (d208353b). `scripts/nband_scan_summary.py` (6a991b5b) and
  `validation/optic1083/reruns/scan_doubling.py` (4f3c5144) were added to that work copy, and `repro_check/` holds the
  optic_hse reproduction (section "SA_H2PO4 ±0.3 eV and nband_sum scan" below).
- 18 Nov 06:55 IST: the 29 analysis files of M4 nbs759 (input, log, OPTIC.nc, 20 ChiTotRe/Im, 6 linopt) were copied from
  the msi run folder into the work copy `analysis_SA_H2PO4_ar1083` and checked there against the archive MD5SUMS
  (cdf0b9d5). The work copy's scripts, `system_info.json`, gs.abi, existing analysis outputs and the three-point scan
  files were checked against the repo md5s first (all equal). `repro_check/` gained the nbs506 reproduction (section
  "SA_H2PO4: the 759 point" below).
- 18 Nov 08:45 IST: `data/piserver_KDP_b_ice_production_ar1083` refreshed from the Pi archive (the 222 new files and
  MD5SUMS 278eb9f9; 362 files, `md5sum -c` on msi OK); the checks above read it in place. `ref/KDP_b_ice_r1_final`
  extended to 38 files (MD5SUMS.pi e41f4595, above). Work copy `analysis_KDP_b_ar1083`: the merged hse/±300 files (135,
  = the three new merge maps) and the 132 repo hse/±300 production files were added and checked on msi, and
  `systems/KDP_b_ice/system_info.json` was updated to the repo version (8dc5ac2b; it adds the 17 Nov dfpt_sciss history
  entry to fce60ef6). New work copy `bench_KDP_b_ar1083` (23 repo files, md5 checked) for the benchmarks (last section).
The SA_H2PO4 checks (optic_hse, optic_pbe, and on 18 Nov the ±0.3 eV, nbs253/506 and nbs759 runs) read msi's run folder
`/data/runs/ar1083/SA_H2PO4/production_ar1083` in place, as for M5.

## SA_ClO4 nband_sum scan on the (R+AR)/2 route (253/506/759)

`scripts/optic_analysis.py` (564aafe4) and `scripts/nband_scan_summary.py` (6a991b5b) were run on the msi py env, in a
work copy `msi:/data/runs/validation/optic1083/reruns/scan_SA_ClO4_ar1083`. The scripts, `systems/SA_ClO4/system_info.json`,
gs.abi and inputs there have the same md5 as the repo. Outputs are in `results/stage3/SA_ClO4/production_ar1083/`:
`optic_hse_nbs{253,506,759}_analysis.{json,txt}` and `nband_scan_summary_partial.{json,txt}`. The route is (R+AR)/2,
chi_scale 0.5, optic 10.8.3, at the NC scissor 0.0440294 Ha. The frame is the calculation frame (x ‖ a, z = x × y), d is
in pm/V, and max|d| is the modulus of the complex d.

| nband_sum | max\|d\| static (0.008163 eV) | max\|d\| 1064 nm | max\|d\| 1550 nm | Δn 1064 | Kleinman worst at lowest ω |
|---|---|---|---|---|---|
| 253 | 0.3212 (d21) | 0.3319 (d21) | 0.3268 | 0.13409 | 187.1 % (d14/d25/d36) |
| 506 | 0.1750 (d23) | 0.2407 (d23) | 0.2036 | 0.13062 | 137.5 % (d16/d21) |
| 759 | 0.1511 (d22) | 0.1863 (d23) | 0.1540 | 0.13044 | 126.4 % (d23/d34) |

Steps are relative to the larger nband_sum, as `nband_scan_summary.py` computes them:
- 1064 nm: 253 → 506 −37.9 %, and 506 → 759 −29.2 %.
- Static: 253 → 506 −83.5 %, and 506 → 759 −15.8 %.
- Single components change by up to 56 % (1064 nm) and 64 % (static) of max|d| from 506 to 759, d22 most. d21 and d36
  change sign along the scan, and d34 does too in the static values.
- Δn(1064) moves −0.14 % from 506 to 759.

What this shows: on the (R+AR)/2 route, as on route R, max|d| still moves a lot between 506 and 759. The 1.5× step
changes max|d|(1064) by 29 %, about six times the 5 % limit, and the components change order. Δn is stable (−0.14 %).

What it does not show: the plan's §7.2 (a) criterion, max|d| < 5 % over the last doubling, cannot be applied yet. The
doubling of 506 is 1012, which has no 10.8.3 run. The data give no convergence verdict either way, at 759 or at 1012.
The script's line "last doubling 253 -> 759 … FAILS" is its tie-break pick (253 and 506 are equally far from 759/2). That
is a 3× step, not the plan's doubling, and it is not a verdict. (23:00 IST: the 1012 point now exists and §7.2 (a) is
applied in the next section.)

For comparison only, the route-R scan of 15 Nov at the US scissor 0.0439566 Ha (`results/stage3/SA_ClO4/production/nband_scan_summary.json`)
gave 0.4002 / 0.3831 / 0.3088 / 0.2446 pm/V at 253/506/759/1012 for 1064 nm.

## SA_ClO4 nband_sum scan with the 1012 point: plan §7.2 (a) (23:00 IST)

**Verdict: FAIL at all three points.** max|d| changes by +8.0 % (static), −8.9 % (1550 nm) and −33.2 % (1064 nm) over
the last doubling, 506 → 1012. The limit is 5 %. SA_ClO4 SHG is not band-converged at nband_sum 1012 on the (R+AR)/2
route either. Route R gave the same verdict (1064 nm 506 → 1012 −56.64 %, `results/summary.csv` SA_ClO4
`nband_sum_scan_rel_change_max_abs_d_1064nm`). Δn is converged.

The 1012 point is P9 optic_hse on s1 (checks above: PASS). It used the same archived EVK/GSR as M5 (a75d12c0/23207222/
7a6f6a05/32211a4c), the NC scissor 0.0440294 Ha and the 8 point-group-2 components. Its input differs from nbs759 only
in nband_sum (`diff` of the repo inputs). 1012 is the top of this EVK: nband 1116, converged 1012.

Method, as for 253/506/759: `scripts/optic_analysis.py` (564aafe4) and `scripts/nband_scan_summary.py` (6a991b5b) ran on
the msi py env in the same work copy `msi:/data/runs/validation/optic1083/reruns/scan_SA_ClO4_ar1083`. The command was
`python -I scripts/optic_analysis.py results/stage3/SA_ClO4/production_ar1083/<stem>.in --system-info
systems/SA_ClO4/system_info.json --json …`. Rerun on nbs759, it reproduced the repo's `optic_hse_nbs759_analysis.json`
and `.txt` byte for byte. The P9 files copied into the work copy have the s1 md5s. Outputs in
`results/stage3/SA_ClO4/production_ar1083/`:
- `optic_hse_analysis.{json,txt}`, the 1012 point (md5 5a7d2991 / 7cf163b2);
- `nband_scan_summary.{json,txt}`, all four points (3275372c / a7e12a7b);
- `nband_scan_summary_partial.{json,txt}`, kept unchanged.

The steps at static and 1550 nm and per component come from a new script, `reruns/scan_doubling.py` (4f3c5144). It
reads the same analysis JSONs and fits nothing. Its output is `reruns/scan_SA_ClO4_ar1083_steps.{json,txt}`
(a4bd950c / 04a65e84). The definition of a component change, |d_b − d_a| / max|d|_b, reproduces the 506 → 759 figures
in the section above (56 % at 1064 nm, 64 % static, both d22).

The route, frame and units are as in the section above.

| nband_sum | max\|d\| static (0.008163 eV) | max\|d\| 1550 nm | max\|d\| 1064 nm | Δn 1064 | Kleinman worst at lowest ω |
|---|---|---|---|---|---|
| 253 | 0.3212 (d21) | 0.3268 (d21) | 0.3319 (d21) | 0.13409 | 187.1 % (d14/d25/d36) |
| 506 | 0.1750 (d23) | 0.2036 (d23) | 0.2407 (d23) | 0.13062 | 137.5 % (d16/d21) |
| 759 | 0.1511 (d22) | 0.1540 (d23) | 0.1863 (d23) | 0.13044 | 126.4 % (d23/d34) |
| **1012** | **0.1902 (d22)** | **0.1869 (d22)** | **0.1807 (d22)** | **0.13038** | **109.5 % (d23/d34)** |

§7.2 (a), the last doubling 506 → 1012. The step is relative to the 1012 value, as `nband_scan_summary.py` computes it:

| Point | max\|d\| 506 | max\|d\| 1012 | Change | Limit | Verdict |
|---|---|---|---|---|---|
| static (0.008163 eV) | 0.1750 (d23) | 0.1902 (d22) | +8.02 % | 5 % | **FAIL** |
| 1550 nm | 0.2036 (d23) | 0.1869 (d22) | −8.94 % | 5 % | **FAIL** |
| 1064 nm | 0.2407 (d23) | 0.1807 (d22) | −33.20 % | 5 % | **FAIL** |

- **Δn(1064):** −0.19 % from 506 to 1012 (0.13062 → 0.13038). Converged.
- **Kleinman (an uncertainty under §7.2 (a), not a criterion), at 1012:** d16/d21 57.1 %, d23/d34 109.5 % and
  d14/d25/d36 59.9 %. Route R at 1012 gave 57.1 / 108.6 / 59.8 % (summary.csv, same row).
- **Components, 506 → 1012** (|Δd| as % of max|d| at 1012):

  | Point | d22 | d21 | d23 | d16 | d36 | d14 | d25 | d34 |
  |---|---|---|---|---|---|---|---|---|
  | 1064 nm | 81.6 | 67.0 | 57.1 | 28.3 | 27.8 | 12.7 | 10.0 | 4.0 |
  | static | 71.6 | 59.2 | 47.0 | 24.5 | 22.3 | 10.0 | 8.9 | 0.7 |
  | 1550 nm | 75.6 | 62.3 | 51.0 | 26.0 | 24.5 | 11.1 | 9.3 | 1.2 |

  The largest component moves from d23 to d22 at all three points (1064 nm: d22 −0.0333 → −0.1807, d23 +0.2406 →
  +0.1374 pm/V, Re). Re d21 changes sign (+0.0521 → −0.0691 at 1064 nm).
- **759 → 1012, a 1.33× step (information only):**
  - max|d| changes −3.10 % (1064 nm), +17.60 % (1550 nm) and +20.57 % (static).
  - d21, d22 and d23 still move by 20–27 % of max|d|, and d34 by 14–16 %. Re d34 changes sign at 1550 nm.
  - d14, d25 and d36 move by ≤ 1.7 %, and d16 by 8–9 %.

  The small 1064-nm step is a crossover, not convergence: d23 falls as d22 rises past it.

Caveats:
- P9 ran on s1 at 4 ranks and M5 on msi at 1 rank. Both used the same optic binary, md5 c038e3cd: the msi build, copied
  to s1. s1 validation (e) found KDP_a nb160 `.FALSE.` byte-identical at 4 vs 1 rank on s1 and at s1 4 ranks vs msi 1
  rank, 35/35 files each (`RESULT_s1_c2d.md`). That the machine and rank count do not move the SA_ClO4 numbers is
  inferred from that test; it was not tested on SA_ClO4 itself.
- The scan uses the HSE (NC) scissor only. P9's optic_pbe and ±300 meV runs are still queued or running on s1, and are
  not part of this scan.
- `nband_scan_summary.py` prints "FAILS" for the Kleinman line as PLAN 6.3 is written. Under §7.2 (a) that line is an
  uncertainty, not a verdict.

## M6 KDP_a and M4 SA_H2PO4 optic_hse on the (R+AR)/2 route: headline values (17 Nov 03:00 IST)

Both runs passed the checks above. `scripts/optic_analysis.py` (564aafe4) ran on the msi py env, the way the 1012 SA_ClO4
analysis was made, in the work copies `msi:/data/runs/validation/optic1083/reruns/analysis_{KDP_a,SA_H2PO4}_ar1083`.
Each holds `scripts/optic_analysis.py`, `systems/<ID>/system_info.json` (KDP_a aac572b6, SA_H2PO4 5a348b1f),
`systems/<ID>/03_abinit_optics/gs.abi` (e651195c, 77f05e7e), for KDP_a `structures/ordered/kdp_models.json`
(1ec1fe57), and in `results/stage3/<ID>/production_ar1083/` the run's input, log, OPTIC.nc, ChiTotRe/Im and linopt.
Every file there has the md5 of the repo or of the archive copy. The command was `python -I scripts/optic_analysis.py
results/stage3/<ID>/production_ar1083/optic_hse.in --system-info systems/<ID>/system_info.json --json …`, and stderr
was empty. Outputs:
- `results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.{json,txt}` (6105ddfb / 5d5bb5a2);
- `results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.{json,txt}` (0c13fb5e / 72d51042).

The 10.0.3 side is `results/summary.csv` (production rows; route R, US scissor). summary.csv has no static d for these
two runs, because the archived analysis JSONs predate the script's static output. For that point the same script was
run, in the same work copies, on the repo's 10.0.3 production files (`results/stage3/<ID>/production/`: input, log,
36 ChiTotRe/Im, 6 linopt). Outputs: `reruns/ref1003_KDP_a_production_optic_hse_analysis.{json,txt}` (63490021 /
ccb1af71) and `reruns/ref1003_SA_H2PO4_production_optic_hse_analysis.{json,txt}` (815ec4ec / 8a737ab3). They
reproduce every summary.csv production value below to the printed digit.

**KDP_a d36**, Re, pm/V, in the KDP tetragonal frame (x_t ‖ a_t, y_t ‖ b_t, z ‖ c = R (45° about c) × the Fdd2
calculation frame; R matches `kdp_models.json`). Im d36 ≤ 4.2e-3 pm/V on the new route.

| Point | 10.8.3 (R+AR)/2, NC scissor 0.0665493 Ha | 10.0.3 R, US scissor 0.0680757 Ha | Change |
|---|---|---|---|
| static (0.008163 eV) | 0.3740 | 0.3702 (ref1003 re-analysis; no summary.csv row) | +1.04 % |
| 1550 nm | 0.3863 | 0.4533 (summary.csv `d36_1550nm_production`) | −14.78 % |
| 1064 nm | **0.4008** (\|d36\|/0.39 = 1.028) | 0.5035 (`d36_1064nm_production`; 1.291) | −20.41 % |

- d14 = d25 0.3645 / 0.3764 / 0.3904 pm/V (static / 1550 / 1064). 10.0.3: 0.3607 / 0.4419 / 0.4909.
- Δn(1064) is 0.05126 (10.0.3: 0.05111) and Δn(532) 0.05257 (0.05241).
- Kleinman at the lowest ω: d15/d31 7.1 % and d24/d32 0.7 %. 10.0.3 (re-analysis): 7.2 % and 0.8 %.

**SA_H2PO4 max|d|**, the modulus of the complex d, pm/V, in the calculation frame x ‖ a, y ‖ b, z = x × y (Pc, point
group m).

| Point | 10.8.3 (R+AR)/2, NC scissor 0.044926 Ha | 10.0.3 R, US scissor 0.044896 Ha | Change |
|---|---|---|---|
| static (0.008163 eV) | 0.7821 (d11) | 0.7841 (d11; ref1003 re-analysis; no summary.csv row) | −0.26 % |
| 1550 nm | 0.8141 (d11) | 0.9846 (d11; `max_abs_d_1550nm_production`) | −17.32 % |
| 1064 nm | **0.8522** (d11) | 1.1102 (d11; `max_abs_d_1064nm_production`) | −23.24 % |

- **Δn:** 0.14303 at 1064 nm (10.0.3: 0.14305), 0.15624 at 532 nm (0.15626), 0.13926 static (0.13927). The principal
  n at 1064 nm are 1.60487, 1.69920 and 1.74791.
- **Re d at 1064 nm** (pm/V): d11 −0.8521, d12 0.3737, d13 0.3787, d15 0.6037, d24 −0.0628, d26 0.2250, d31 0.4106,
  d32 −0.1854, d33 −0.0130, d35 0.3114. The forbidden components are 0.
- **Kleinman at the lowest ω:** d15/d31 34.1 %, d12/d26 38.8 %, d24/d32 57.9 % and d13/d35 22.7 %. 10.0.3: 34.0, 38.8,
  58.1 and 22.7 %.
- **Ratio to KDP_a d36, same protocol** (10.8.3 (R+AR)/2, NC scissor, both above): 2.126 (1064 nm), 2.107 (1550 nm) and
  2.091 (static). The 10.0.3 ratios in summary.csv are 2.205 and 2.172.

What this shows:
- **Static values hardly change.** At the static point the route does not matter (R+AR = 2R at ω → 0, tested above),
  and the d values move by +1.04 % (KDP_a) and −0.26 % (SA_H2PO4). KDP_a's NC scissor is 0.0415 eV lower than the US
  one, and SA_H2PO4's 0.0008 eV higher.
- **Finite-frequency values fall.** The new route removes most of the dispersion that route R showed. From static to
  1064 nm, KDP_a d36 rises +7.1 % (route R +36.0 %) and SA_H2PO4 max|d| +9.0 % (route R +41.6 %).
- **The ratio to KDP drops slightly.** It falls by 3.6 % at 1064 nm (2.205 → 2.126) and 3.0 % at 1550 nm.
- **The Kleinman spreads are those of route R.** At ω → 0 the two routes coincide, so the SA_H2PO4 spread (up to 57.9 %)
  does not come from the anti-resonant terms missing from route R.

What it does not show:
- No band convergence on this route. SA_H2PO4's (R+AR)/2 scan (nbs 253/506/759, M4) and optic_pbe are queued or running
  on msi. (18 Nov 03:00 IST: the scan 253/506/1012 now exists; see the section "SA_H2PO4 ±0.3 eV and nband_sum scan".) The ±0.3 eV runs of KDP_a passed their checks, but they were not analysed here. KDP_c optic_hse (R+AR)/2 has
  passed its checks, but it has not been analysed either.
- KDP_a's static change mixes the scissor change (US → NC) with the route.

## S1-8 SA_NO3 optic_hse and optic_pbe on the (R+AR)/2 route: headline values and the SAN benchmark (17 Nov 07:00 IST)

Both runs passed the checks above (static; R vs archive and linopt vs production N/A). `scripts/optic_analysis.py`
(564aafe4) ran on the msi py env in the work copy `msi:/data/runs/validation/optic1083/reruns/analysis_SA_NO3_ar1083`,
as for M4/M6. It holds `scripts/optic_analysis.py`, `scripts/optics_tools.py` (1196a3fe),
`systems/SA_NO3/system_info.json` (e9ace0c3), `systems/SA_NO3/03_abinit_optics/gs.abi` (99af1775), the 166 S1-8 files in
`results/stage3/SA_NO3/production_ar1083/` (md5 = the s1 archive MD5SUMS, checked there) and the M6 KDP_a analysis JSON
(6105ddfb). The command was `python -I scripts/optic_analysis.py results/stage3/SA_NO3/production_ar1083/<stem>.in
--system-info systems/SA_NO3/system_info.json --json …`; stderr was empty. Outputs:
- `results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.{json,txt}` (81730d4e / 4c6736f8);
- `results/stage3/SA_NO3/production_ar1083/optic_pbe_analysis.{json,txt}` (268a8910 / 3ce0189f).

Settings: PBE+D3(BJ) fixed-cell geometry at the X-ray cell (COD 1577091, Chem. Sci. 2026), k 5×5×4 (100 k full BZ),
ecut 42 Ha, broadening 0.002 Ha, V2 EVK with nband 1020 (nbdbuf 96), **nband_sum 924 = 11 × nocc (84) = every converged
band of the EVK**. optic_hse: NC scissor 0.0597507 Ha (1.6259 eV, `results/stage2/SA_NO3/scissor_nc.json`); optic_pbe:
scissor 0. Frame: the calculation frame x ‖ a, y ‖ b, z = x × y (Cc, point group m, mirror ⊥ y); d in pm/V; max|d| is the
modulus of the complex d.

**Band convergence: not tested.** SA_NO3 has no nband_sum scan on this route (or on route R): 924 is the top of this EVK,
so every number below is at a single band count. SA_ClO4 on this route moved by −33 % (1064 nm) from 506 to 1012 bands,
so a band error of tens of per cent cannot be excluded for SA_NO3. (13:40 IST: the scan 231/462/693/924 now exists; see
the section "SA_NO3 nband_sum scan: plan §7.2 (a)".)

| Point | max\|d\| hse (NC) | max\|d\| pbe (scissor 0) | Δn hse | Δn pbe |
|---|---|---|---|---|
| static (0.008163 eV) | 0.8408 (d11) | 1.7522 (d33) | 0.18281 | 0.22923 |
| 1550 nm | 0.8923 (d11) | 1.9673 (d33) | — | — |
| 1064 nm | **0.9578** (d11) | 2.2600 (d33) | **0.18783** | 0.24088 |
| 532 nm | — | — | 0.20499 | 0.28600 |
| 546 nm | — | — | 0.20372 | 0.28234 |

- **Re d at 1064 nm, hse** (pm/V): d11 −0.9577, d12 0.7682, d13 −0.4032, d15 −0.5916, d24 −0.4388, d26 0.6412,
  d31 −0.5692, d32 −0.4746, d33 0.9431, d35 −0.5565; |Im d| ≤ 0.017. d33 is within 1.5 % of d11, and with scissor 0 it is
  the largest.
- **Forbidden components** (d14, d16, d21, d22, d23, d25, d34, d36): not computed, fixed to 0 by point group m (mirror ⊥ y;
  `s18/no3_allowed.json` = ABINIT's symrel). The 10 computed components are the allowed set.
- **Principal n, hse:** 1.57019 / 1.74195 / 1.75802 (1064 nm); 1.58614 / 1.77544 / 1.79112 (532 nm); 1.56526 / 1.73194 /
  1.74807 (static). IPA, no local fields.
- **Kleinman at the lowest ω, hse:** d15/d31 2.9 %, d12/d26 17.6 %, d24/d32 6.3 %, d13/d35 29.6 % (worst). pbe: 7.1,
  13.6, 9.8 and 22.6 %.
- **Dispersion, static → 1064 nm:** max|d| +13.9 % (hse), +29.0 % (pbe). The scissor lowers max|d| to 0.42 × pbe at
  1064 nm (0.48 × static).

**SAN benchmark** (PLAN 6.6, HANDOVER Stage 3: "nitrate powder SHG within a factor of 2 of experiment"). Measured:
2.5 × KDP, modified Kurtz-Perry at 1064 nm, 150–200 µm (Zhang et al., Chem. Sci. 2026, 17, 9930, doi:10.1039/d5sc09306f,
Fig. 5c). Script `s18/san_powder_benchmark.py` (efd951c4), msi py env, same work copy. Output `s18/san_powder_benchmark.{json,txt}`
(9ae95f52 / d4469c76). Formula: `scripts/optics_tools.py` `powder()` and `tensor()`, imported unchanged, i.e.
⟨d_par²⟩ = ⟨(ê·d:êê)²⟩ over 40,000 field directions (Fibonacci sphere) of the full Re d tensor, the non-phase-matched
powder d_eff²; ratio = ⟨d_par²⟩(SA_NO3) / ⟨d_par²⟩(KDP). The average is rotation-invariant, so each tensor enters in its
own calculation frame. Self-test 12/35 and 1/7 reproduced. An exact (1/105 pairing-sum) evaluation on msi agrees to 5 digits.
KDP = **KDP_a (Fdd2), same protocol** (10.8.3 (R+AR)/2, NC scissor 0.0665493 Ha, nband_sum 440, M6). KDP_b is not yet
available on this route; KDP_c (midpoint H) is a pipeline check only and is not used.

| Point | ⟨d_par²⟩ SA_NO3 (pm/V)² | ⟨d_par²⟩ KDP_a (pm/V)² | **powder ratio** | / 2.5 | within ×2 (1.25–5.0) | max\|d\| / d36(KDP_a) |
|---|---|---|---|---|---|---|
| 1064 nm | 0.37325 (rms 0.611) | 0.06221 (rms 0.249) | **6.00** | 2.40 | **no** | 0.9578 / 0.4008 = 2.390 |
| 1550 nm | 0.31306 | 0.05759 | 5.44 | 2.17 | no | 2.310 |
| static | 0.27041 | 0.05384 | 5.02 | 2.01 | no (by 0.4 %) | 2.248 |

With Im d included the 1064-nm ratio is 6.001; ⟨d_perp²⟩ gives 5.54.

What this shows: at nband_sum 924 the computed SAN powder SHG is 6.0 × KDP_a at 1064 nm, 2.4 times the measured 2.5.
That is outside the HANDOVER factor-of-2 window at all three points (static 5.02 by 0.4 %).

What it does not show:
- A band-converged value. SA_NO3 has no band scan, and band changes of the size SA_ClO4 showed would move the ratio by
  more than the margin. (13:40 IST: the scan moves the 1064-nm ratio by +1.1 % over 462 → 924 and −5.2 % over 693 → 924;
  see the section "SA_NO3 nband_sum scan: plan §7.2 (a)".)
- The phase-matching regime. The measurement is at 150–200 µm and rises with particle size (phase-matchable, as KDP is),
  whereas ⟨d_par²⟩ is the non-phase-matched average the plan prescribes for both. The size of that model difference is
  not estimated here.
- KDP_b: the second ordered model needed by PLAN 6.6 is pending. Local fields (DFPT, §6.5) are not included. (18 Nov
  08:45 IST: KDP_b is now done; against it the ratio is 6.38 at 1064 nm. See the last section.)
- Δn: the computed n_max − n_min at 546 nm is 0.2037 against the measured 0.112, an apparent value for a plate of unstated
  orientation. In a biaxial crystal the apparent value of a plate can lie anywhere from 0 to n_max − n_min, so this is not
  a test without the plate orientation (PLAN 6.6: compare with the range over plate orientations). No verdict is given here.
- The ±0.3 eV scissor runs (+300 running, −300 queued on s1) are not part of this analysis (they are in the next
  section, 11:45 IST).

## SA_NO3 and KDP_a ±0.3 eV, SA_H2PO4 optic_pbe and KDP_b optic_pbe on the (R+AR)/2 route (17 Nov 11:45 IST)

All runs passed the checks above. `scripts/optic_analysis.py` (564aafe4) ran on the msi py env with `python -I`, as in
the sections above; stderr was empty every time. Work copies in `msi:/data/runs/validation/optic1083/reruns/`:
- `analysis_SA_NO3_ar1083`, plus the 164 ±300 files and the current INPUTS_* (md5 = the s1 archive MD5SUMS). Outputs
  `results/stage3/SA_NO3/production_ar1083/optic_hse_plus300meV_analysis.{json,txt}` (bc4fd850 / 4feba01f) and
  `optic_hse_minus300meV_analysis.{json,txt}` (3e10a96f / 542b843c). Rerun on optic_hse, the script reproduced the
  repo's `optic_hse_analysis.{json,txt}` byte for byte (81730d4e / 4c6736f8).
- `analysis_KDP_a_ar1083`, plus in, log, OPTIC.nc, 10 ChiTotRe/Im and 6 linopt of each M6 ±300 run (from
  `data/piserver_KDP_a_Fdd2_production_ar1083`, md5 = the archive). Outputs
  `results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_plus300meV_analysis.{json,txt}` (b68b66c7 / 9a464326) and
  `optic_hse_minus300meV_analysis.{json,txt}` (9cec87e9 / fc663df5). optic_hse reproduced byte for byte (6105ddfb / 5d5bb5a2).
- `analysis_SA_H2PO4_ar1083`, plus optic_pbe in, log, OPTIC.nc, 20 ChiTotRe/Im and 6 linopt (msi run folder, md5 = the
  archive). Output `results/stage3/SA_H2PO4/production_ar1083/optic_pbe_analysis.{json,txt}` (43bb8e41 / 442b7559). The
  10.0.3 side: the same script on the 44 repo production optic_pbe files (= r3_c3rit_final),
  `reruns/ref1003_SA_H2PO4_production_optic_pbe_analysis.{json,txt}` (e234b897 / cf1688c9); it reproduces the archived
  `results/stage3/SA_H2PO4/production/optic_pbe_analysis.json` at 1064 and 1550 nm (1.7741 / 1.5502).
- `analysis_KDP_b_ar1083` (new): `scripts/optic_analysis.py`, `systems/KDP_b_ice/system_info.json` (fce60ef6),
  `systems/KDP_b_ice/03_abinit_optics/gs.abi` (b0fbf73f), `structures/ordered/kdp_models.json` (1ec1fe57), the merged P6 run
  (below) and the 44 repo production optic_pbe files (= r1_final). 10.0.3 side:
  `reruns/ref1003_KDP_b_production_optic_pbe_analysis.{json,txt}` (5a2c86cb / d7418b99); it reproduces the archived
  `results/stage3/KDP_b_ice/production/optic_pbe_analysis.json` (d36 0.9919 / 0.8688 at 1064 / 1550 nm).

SAN benchmark at ±0.3 eV: `s18/san_powder_benchmark.py` (efd951c4, unchanged; `optics_tools.py` 1196a3fe) in the SA_NO3 work
copy, with the two KDP_a ±300 analysis JSONs copied in. Rerun on the production pair it reproduced
`s18/san_powder_benchmark.{json,txt}` byte for byte (9ae95f52 / d4469c76). Outputs: SA_NO3 ±0.3 eV against KDP_a at its
NC scissor, `s18/san_powder_benchmark_plus300meV.{json,txt}` (1971c944 / ca44390a) and `_minus300meV` (7fbe69e3 /
af976a55); both shifted by the same ±0.3 eV (like-for-like pair, M6 ±300),
`s18/san_powder_benchmark_plus300meV_vs_KDP_a_plus300meV.{json,txt}` (b7cf9345 / e3d877c6) and
`_minus300meV_vs_KDP_a_minus300meV` (e5f337c1 / c15257b2).

### SA_NO3: scissor sensitivity (S1-8, nband_sum 924)

max|d| is the modulus of the complex d, pm/V, in the calculation frame x ‖ a, y ‖ b, z = x × y (Cc, point group m); the
largest component is d11 at every point and scissor.

| Point | −0.3 eV (0.0487259 Ha) | NC 0.0597507 Ha (production) | +0.3 eV (0.0707755 Ha) |
|---|---|---|---|
| max\|d\| static (0.008163 eV) | 0.9438 (+12.26 %) | 0.8408 | 0.7501 (−10.78 %) |
| max\|d\| 1550 nm | 1.0078 (+12.94 %) | 0.8923 | 0.7920 (−11.24 %) |
| max\|d\| 1064 nm | 1.0902 (+13.82 %) | 0.9578 | 0.8446 (−11.82 %) |
| Δn 1064 nm | 0.19548 (+4.07 %) | 0.18783 | 0.18085 (−3.72 %) |
| Δn 532 nm | 0.21544 (+5.10 %) | 0.20499 | 0.19573 (−4.52 %) |
| Δn static | 0.18973 (+3.78 %) | 0.18281 | 0.17644 (−3.49 %) |

- **Re d at 1064 nm** (pm/V), −0.3 eV: d11 −1.0900, d12 0.8652, d13 −0.4772, d15 −0.7102, d24 −0.5266, d26 0.7274,
  d31 −0.6816, d32 −0.5718, d33 1.0859, d35 −0.6454 (|Im d| ≤ 0.022). +0.3 eV: d11 −0.8445, d12 0.6895, d13 −0.3461,
  d15 −0.4970, d24 −0.3653, d26 0.5693, d31 −0.4867, d32 −0.3954, d33 0.8282, d35 −0.4827 (|Im d| ≤ 0.014).
- **Principal n at 1064 nm:** 1.58209 / 1.76137 / 1.77758 (−0.3 eV); 1.55891 / 1.72385 / 1.73976 (+0.3 eV).
- **Kleinman at the lowest ω:** −0.3 eV d15/d31 3.2, d12/d26 17.0, d24/d32 6.4, d13/d35 28.2 %; +0.3 eV 1.0, 18.4, 6.6,
  30.3 % (NC: 2.9, 17.6, 6.3, 29.6 %).

### KDP_a: scissor sensitivity (M6, nband_sum 440)

Re d36, pm/V, in the KDP tetragonal frame (R (45° about c) × the Fdd2 calculation frame, as above).

| Point | −0.3 eV (0.0555246 Ha) | NC 0.0665493 Ha (production) | +0.3 eV (0.0775741 Ha) |
|---|---|---|---|
| d36 static (0.008163 eV) | 0.4083 (+9.16 %) | 0.3740 | 0.3438 (−8.09 %) |
| d36 1550 nm | 0.4224 (+9.35 %) | 0.3863 | 0.3544 (−8.24 %) |
| d36 1064 nm | 0.4391 (+9.57 %) | 0.4008 | 0.3670 (−8.41 %) |
| Δn 1064 nm | 0.05235 (+2.13 %) | 0.05126 | 0.05022 (−2.04 %) |
| Δn 532 nm | 0.05376 (+2.27 %) | 0.05257 | 0.05144 (−2.16 %) |

- d14 = d25 at 1064 nm: 0.4278 / 0.3904 / 0.3572; Im d36 ≤ 4.8e-3. Kleinman d15/d31 7.0 / 7.1 / 7.3 %, d24/d32 0.7 % at all three.
- 10.0.3 route R at the US scissor 0.0680757 Ha ± 0.3 eV (summary.csv `d36_1064nm_production` note): 0.5546 / 0.5035 /
  0.4590 (+10.1 / −8.8 %).

### SAN powder ratio with the ±0.3 eV scissors

⟨d_par²⟩(SA_NO3) / ⟨d_par²⟩(KDP_a), Re d, the formula of the S1-8 section. Measured 2.5 × KDP; window 1.25–5.0.

| SA_NO3 scissor | KDP_a scissor | 1064 nm | 1550 nm | static | 1064 nm / 2.5 | inside ×2 at 1064 nm |
|---|---|---|---|---|---|---|
| NC (production) | NC | 5.999 | 5.436 | 5.022 | 2.40 | no |
| +0.3 eV | NC | 4.519 | 4.168 | 3.905 | 1.81 | **yes** (all three points) |
| −0.3 eV | NC | 8.105 | 7.193 | 6.541 | 3.24 | no |
| +0.3 eV | +0.3 eV | 5.420 | 4.979 | 4.649 | 2.17 | no (by 8.4 %); 1550 nm and static inside |
| −0.3 eV | −0.3 eV | 6.716 | 5.986 | 5.463 | 2.69 | no |

⟨d_perp²⟩ ratios at 1064 nm: 4.187 / 7.468 / 5.003 / 6.212 (rows 2–5). max|d| / d36(KDP_a) at 1064 nm: 2.108 / 2.720 /
2.301 / 2.483.

What this shows:
- A ±0.3 eV scissor moves SA_NO3 max|d| by +13.8 / −11.8 % at 1064 nm and Δn by +4.1 / −3.7 %. KDP_a moves less
  (+9.6 / −8.4 %; Δn ±2.1 %), as it did on route R (+10.1 / −8.8 %).
- The powder verdict depends on how the scissor error is assumed to act. Only an SA_NO3 scissor 0.3 eV larger than the NC
  value, with KDP_a kept at its NC scissor, brings the ratio inside the window (4.52 at 1064 nm). If both scissors shift
  together (the like-for-like pair), the 1064-nm ratio stays outside, 5.42 (+0.3 eV) and 6.72 (−0.3 eV), because KDP_a
  moves in the same direction; it changes the production ratio by −9.7 / +11.9 %. With KDP_a fixed, the SA_NO3 shift alone
  changes it by −24.7 / +35.1 %.

What it does not show:
- Which scissor is right. ±0.3 eV is the plan's sensitivity range, not an error bar.
- Band convergence: the SA_NO3 band scan (S18SCAN 462/693/231) is running on s1; a band error of the SA_ClO4 size would
  move the ratio by more than the scissor does. (13:40 IST: done; the band changes are smaller than the ±0.3 eV scissor
  changes. See the section "SA_NO3 nband_sum scan: plan §7.2 (a)".)

### SA_H2PO4 optic_pbe (M4, scissor 0, nband_sum 1012)

max|d| (modulus of the complex d), pm/V, calculation frame x ‖ a, y ‖ b, z = x × y (Pc, point group m); d11 is the largest
at every point on both routes.

| Point | 10.8.3 (R+AR)/2 | 10.0.3 R (ref1003 re-analysis) | Change |
|---|---|---|---|
| static (0.008163 eV) | 1.1917 | 1.1946 | −0.24 % |
| 1550 nm | 1.2537 | 1.5502 | −19.12 % |
| 1064 nm | 1.3252 | 1.7741 | −25.31 % |

- Re d at 1064 nm (pm/V): d11 −1.3251, d12 0.6647, d13 0.6142, d15 0.9886, d24 0.1488, d26 0.3748, d31 0.7721, d32 0.2398,
  d33 −0.3439, d35 0.6546 (|Im d| ≤ 0.063).
- Δn 0.17068 (1064 nm), 0.19930 (532 nm), 0.16338 (static), equal to 10.0.3 to the printed digit (the linopt check).
  Principal n at 1064 nm 1.66464 / 1.78396 / 1.83532.
- Kleinman at the lowest ω: d15/d31 28.7, d12/d26 41.8, d24/d32 55.2, d13/d35 5.8 % (10.0.3: 28.6, 41.8, 55.3, 5.8 %).
- The NC scissor lowers max|d| to 0.643 × pbe at 1064 nm (0.8522 / 1.3252) and 0.656 × at the static point.
- The −0.24 % static change is the odd-in-ω part of R at ω1 (check above: (R+AR)/R 1.9954 for d11), not a route effect.

### KDP_b optic_pbe (P6, one-component jobs merged; scissor 0, nband_sum 880)

Merge as `p6/SPLIT.md` says: in the work copy, the 6 linopt files and the 21 Chi*.out files of the three SHG jobs were
copied with `_lin<ij>` / `_shg<ijk>` dropped from their names, md5 unchanged. The map (md5, merged name, source name; 45
lines, with the 9 inputs and 9 logs kept under their own names) is `p6/MERGE_MAP_optic_pbe.tsv` (debea622). There is no
merged input or OPTIC.nc. The analysis reads `--optic-input optic_pbe_shg123.in` (the 9 inputs differ only in the
component lines: scissor 0, broadening 0.002 Ha, nband_sum 880, `do_antiresonant .FALSE.`; so the JSON's
`optic_parameters.num_nonlin_comp` is 1) and `--optic-log` with the 9 job logs (each optic 10.8.3 with the
"Will not use the antiresonant approximation (… nlinopt …)" line), so the route is (R+AR)/2, chi_scale 0.5. The
ChiTot-vs-OPTIC.nc consistency was made per job (above, ≤ 9.7e-8), not in the merged analysis. The 15 SHG components
forbidden in point group 222 were not run (phase 2) and are set to 0 by the script's symmetry fill; they are exactly 0
in the archived 10.0.3 run. Command: `python -I scripts/optic_analysis.py results/stage3/KDP_b_ice/production_ar1083
--root optic_pbe --optic-input results/stage3/KDP_b_ice/production_ar1083/optic_pbe_shg123.in --optic-log <the 9 logs>
--system-info systems/KDP_b_ice/system_info.json --json …/optic_pbe_analysis.json`. Output
`results/stage3/KDP_b_ice/production_ar1083/optic_pbe_analysis.{json,txt}` (2273006b / 159183a4).

Re d36, pm/V, KDP tetragonal frame = calculation frame (P2₁2₁2₁ ice-rule model, R = 1, as the KDP_b production rows).

| Point | 10.8.3 (R+AR)/2 | 10.0.3 R | Change |
|---|---|---|---|
| static (0.008163 eV) | 0.6770 | 0.6785 (ref1003 re-analysis) | −0.22 % |
| 1550 nm | 0.7092 | 0.8688 (archived `optic_pbe_analysis.json`) | −18.36 % |
| 1064 nm | **0.7485** | **0.9919** (archived; summary.csv `KDP_b_ice,d36_1064nm_production` note "PBE no-scissor 0.9919") | **−24.54 %** |

- d14 / d25 at 1064 nm: 0.7371 / 0.7299 (10.0.3: 0.9756 / 0.9668); Im d36 1.0e-2. |d36|/0.39 = 1.919 (no scissor).
- Kleinman d14/d25/d36 at the lowest ω: 2.4 % (10.0.3 2.4 %).
- Δn 0.04311 (1064 nm), 0.04422 (532 nm), 0.04275 (static), equal to 10.0.3; principal n at 1064 nm 1.57034 / 1.61339 /
  1.61345.

What this shows: with scissor 0 the route change acts as at the HSE scissors. The static values hold (−0.22 % KDP_b,
−0.24 % SA_H2PO4, the ω1 odd part), and the finite-frequency values fall: KDP_b d36 −24.5 % and SA_H2PO4 max|d| −25.3 % at
1064 nm, close to KDP_a hse (−20.4 %) and SA_H2PO4 hse (−23.2 %).

What it does not show: KDP_b at its NC scissor (P7 hse: the 6 linear jobs are checked, shg123 is running, ±300 queued),
so there is still no KDP_b (R+AR)/2 reference for the ratios or the SAN benchmark. (18 Nov 08:45 IST: now done; see the
last section, "KDP_b optic_hse and ±0.3 eV (P7)".)

## SA_NO3 nband_sum scan: plan §7.2 (a) (17 Nov 13:40 IST)

**Verdict: PASS at all three points.** Over the last doubling, 462 → 924, max|d| changes by +0.00 % (static), +1.08 %
(1550 nm) and +2.41 % (1064 nm), against the 5 % limit. Δn is converged (−0.45 %). This differs from SA_ClO4, which
failed on the same route (−33.2 % at 1064 nm). The tensor's shape is less converged than max|d|, though: single
components still move by up to 17 % of max|d|. See the components and caveats below.

The scan has four points: the three S18SCAN runs (checks above: PASS) and S1-8 optic_hse at nband_sum 924 (PASS,
07:00 IST). All four read the same V2 EVK/GSR (s1 `/data/runs/ar1083/evk/SA_NO3`: f87ac49b/4526f58e/30a66c60/1b2a7384)
with the NC scissor 0.0597507 Ha and the 10 point-group-m components. The scan inputs differ from `optic_hse.in` only in
nband_sum. 924 = 11 × nocc (84) is every converged band of the 1020-band EVK (nbdbuf 96), so 924 is the top of this EVK.
462 is its half; 693 = 8.25 × nocc and 231 = 2.75 × nocc. All four ran on s1 at 4 ranks with optic c038e3cd, so the
scan mixes no machines or rank counts.

Method, as for the SA_ClO4 scan: everything ran on the msi py env with `python -I` in the work copy
`msi:/data/runs/validation/optic1083/reruns/analysis_SA_NO3_ar1083`, and stderr was empty every time.
- `scripts/optic_analysis.py` (564aafe4): `python -I scripts/optic_analysis.py
  results/stage3/SA_NO3/production_ar1083/<stem>.in --system-info systems/SA_NO3/system_info.json --json …`. Rerun on
  optic_hse (924), it reproduced the repo's `optic_hse_analysis.{json,txt}` byte for byte (81730d4e / 4c6736f8).
- `scripts/nband_scan_summary.py` (6a991b5b): `python -I scripts/nband_scan_summary.py SA_NO3 --dir production_ar1083
  --json …`.
- `reruns/scan_doubling.py` (4f3c5144): `--pairs 462:924,693:924,462:693,231:462`.

Both scan scripts read only `optic_hse_nbs*_analysis.json` and `optic_hse_analysis.json`. The ±0.3 eV analyses in the
same folder are not part of the scan; the scripts' one-scissor check would stop on them. Outputs:
- `results/stage3/SA_NO3/production_ar1083/optic_hse_nbs{231,462,693}_analysis.{json,txt}` (aa49e17e / 28b83509,
  19e2c66b / 305cfad2, 3f46432d / eb925201);
- `results/stage3/SA_NO3/production_ar1083/nband_scan_summary.{json,txt}` (2ecd5791 / 46bae700);
- `reruns/scan_SA_NO3_ar1083_steps.{json,txt}` (91769996 / a7138ddd).

The route is (R+AR)/2 (chi_scale 0.5, optic 10.8.3). The frame is the calculation frame (x ‖ a, y ‖ b, z = x × y; Cc,
point group m), d is in pm/V, and max|d| is the modulus of the complex d.

| nband_sum | max\|d\| static (0.008163 eV) | max\|d\| 1550 nm | max\|d\| 1064 nm | Δn 1064 | Kleinman worst at lowest ω |
|---|---|---|---|---|---|
| 231 | 0.7686 (d11) | 0.8198 (d11) | 0.8853 (d11) | 0.19752 | 115.2 % (d15/d31) |
| 462 | 0.8407 (d12) | 0.8827 (d12) | 0.9347 (d12) | 0.18868 | 55.3 % (d13/d35) |
| 693 | 0.8319 (d11) | 0.8861 (d33) | 0.9584 (d33) | 0.18801 | 34.2 % (d13/d35) |
| **924** | **0.8408 (d11)** | **0.8923 (d11)** | **0.9578 (d11)** | **0.18783** | **29.6 % (d13/d35)** |

§7.2 (a) is applied over the last doubling, 462 → 924. The step is relative to the 924 value, as `nband_scan_summary.py`
computes it:

| Point | max\|d\| 462 | max\|d\| 924 | Change | Limit | Verdict |
|---|---|---|---|---|---|
| static (0.008163 eV) | 0.8407 (d12) | 0.8408 (d11) | +0.00 % (+0.004 %) | 5 % | **PASS** |
| 1550 nm | 0.8827 (d12) | 0.8923 (d11) | +1.08 % | 5 % | **PASS** |
| 1064 nm | 0.9347 (d12) | 0.9578 (d11) | +2.41 % | 5 % | **PASS** |

- **Δn, 462 → 924:** −0.45 % at 1064 nm (0.18868 → 0.18783), −0.42 % at 532 nm (0.20586 → 0.20499) and −0.46 % at the
  lowest ω. From 693 to 924 it moves −0.09 %. Converged.
- **Kleinman (an uncertainty under §7.2 (a), not a criterion), at 924:** d15/d31 2.9 %, d12/d26 17.6 %, d24/d32 6.3 % and
  d13/d35 29.6 %. Over 231/462/693/924 the four spreads run:

  | Pair | 231 | 462 | 693 | 924 |
  |---|---|---|---|---|
  | d15/d31 | 115.2 | 11.2 | 8.1 | 2.9 |
  | d12/d26 | 49.6 | 23.5 | 20.7 | 17.6 |
  | d24/d32 | 83.8 | 26.8 | 6.0 | 6.3 |
  | d13/d35 | 95.0 | 55.3 | 34.2 | 29.6 |

  The worst spread falls with bands.
- **Components, 462 → 924** (|Δd| as % of max|d| at 924):

  | Point | d12 | d13 | d26 | d11 | d32 | d31 | d35 | d33 | d24 | d15 |
  |---|---|---|---|---|---|---|---|---|---|---|
  | 1064 nm | 17.4 | 12.3 | 9.4 | 8.8 | 7.9 | 7.1 | 3.6 | 3.0 | 3.0 | 0.6 |
  | static | 17.7 | 12.8 | 8.7 | 8.7 | 8.8 | 8.0 | 3.7 | 3.8 | 2.7 | 0.7 |
  | 1550 nm | 17.5 | 12.5 | 9.0 | 8.7 | 8.4 | 7.6 | 3.6 | 3.4 | 2.8 | 0.6 |

  No Re d changes sign. The largest component moves from d12 at 462 to d11 at 924, at all three points; at 693 it is
  d11 (static) and d33 (1550 and 1064 nm). At 1064 nm (Re, pm/V), d12 goes from +0.9346 to +0.7682 and d11 from
  −0.8732 to −0.9577. max|d| meets the limit partly because the components cross. Measured on the component that is
  largest at 924 (d11), the doubling step is 8.7–8.8 %.
- **693 → 924, a 1.33× step (information only):**
  - max|d| changes −0.06 % (1064 nm), +0.70 % (1550 nm) and +1.05 % (static).
  - d12 moves by 8.3–8.4 % of max|d|, d31 by 7.1–7.4 % and d26 by 4.0–4.3 %. The rest move by ≤ 2.4 %, d11 by 0.8–1.1 %
    and d33 by 1.4–1.6 %.
  - Re d12(1064) falls steadily, 0.9346 → 0.8482 → 0.7682 (−0.086 and −0.080 pm/V per 231 bands), so d12 is not
    converged at 924.
  - The largest component, d11, is close to converged: −0.8732 → −0.9496 → −0.9577 at 1064 nm (8.0 %, then 0.8 % of
    max|d|).
- **231 → 462 (information only):** max|d| changes +5.29 % (1064 nm), +7.13 % (1550 nm) and +8.58 % (static).
  Components change by up to 92 % of max|d| (d33: +0.0518 → +0.9144 at 1064 nm), and Re d15 changes sign. At 2.75 × nocc
  the tensor is far from converged; the 231 values are not usable.

**SAN powder ratio against band count.** `s18/san_powder_benchmark.py` (efd951c4, unchanged; `optics_tools.py` 1196a3fe)
ran in the same work copy, for each scan analysis JSON against KDP_a at its NC scissor. The KDP_a reference is M6 optic_hse
(6105ddfb, nband_sum 440), the same for every row. Rerun on the production pair, the script reproduced
`s18/san_powder_benchmark.{json,txt}` byte for byte (9ae95f52 / d4469c76). Outputs
`s18/san_powder_benchmark_nbs{231,462,693}.{json,txt}` (449de2ca / 45a7bcc0, feef67ca / 6ccc080a, dfa4260c / 96296b8f).
The formula is that of the S1-8 section: ⟨d_par²⟩(SA_NO3) / ⟨d_par²⟩(KDP_a), with Re d. Measured: 2.5 × KDP; window
1.25–5.0.

| nband_sum | 1064 nm | 1550 nm | static | ⟨d_perp²⟩ ratio 1064 nm | rms d_eff 1064 nm (pm/V) | max\|d\| / d36(KDP_a) 1064 nm | inside ×2 at 1064 nm |
|---|---|---|---|---|---|---|---|
| 231 | 2.349 | 2.131 | 1.977 | 2.481 | 0.3822 | 2.209 | yes (point not converged) |
| 462 | 5.931 | 5.378 | 4.970 | 6.147 | 0.6074 | 2.332 | no (static inside, by 0.6 %) |
| 693 | 6.310 | 5.714 | 5.276 | 6.028 | 0.6265 | 2.391 | no |
| **924** | **5.999** | **5.436** | **5.022** | **5.537** | **0.6109** | **2.390** | **no** |

Steps of the powder ratio, relative to the larger nband_sum:
- 1064 nm: 462 → 924 +1.14 %, 693 → 924 −5.17 % and 462 → 693 +6.01 %.
- 1550 nm: +1.07 % and −5.12 % (462 → 924, 693 → 924).
- Static: +1.05 % and −5.04 %.

With Im d the 1064-nm ratios are 5.933, 6.312 and 6.001 (462, 693, 924). The ⟨d_perp²⟩ ratio moves more, by −11.0 % from
462 to 924, because it weights the components differently.

What this shows:
- Under §7.2 (a), SA_NO3 max|d| is band-converged at nband_sum 924. It moves by ≤ 2.41 % over the doubling and by ≤ 1.05 %
  over 693 → 924, at all three points. Δn is converged (−0.45 %).
- The SAN powder ratio stays at 5.9–6.3 × KDP_a (1064 nm) from 462 to 924 bands and does not approach the window
  (≤ 5.0). Its band dependence (+1.1 % over the doubling, −5.2 % over the last step) is smaller than its scissor
  dependence. The ±0.3 eV scissors move it by −24.7 / +35.1 % with KDP_a fixed, and by −9.7 / +11.9 % for the
  like-for-like pair (section above). Band count does not explain the computed 6.0 against the measured 2.5.

What it does not show:
- Convergence of the tensor element by element. Components still move by up to 17.4 % of max|d| (d12) over the doubling
  and by 8.4 % over 693 → 924, and d12 keeps falling at a near-constant rate. Quantities that weight the components
  differently from max|d| carry that band uncertainty. Examples: the 693 → 924 powder-ratio step (−5.2 %), the
  ⟨d_perp²⟩ ratio (−11.0 % over the doubling) and d12-dominated effective coefficients.
- A point above 924. It is the top of the V2 EVK, and more bands would need a new NSCF + DDK chain with more nband.
- The EVK md5 at run time. The four files have the size and mtime of the preflight-checked set (the run_meta paragraph
  above); they were not md5-summed again.
- `nband_scan_summary.py` prints "FAILS" for the Kleinman line as PLAN 6.3 is written. Under §7.2 (a) that line is an
  uncertainty (29.6 % at 924, falling with bands), not a verdict.

## SA_H2PO4 ±0.3 eV and nband_sum scan on the (R+AR)/2 route: plan §7.2 (a) (18 Nov 03:00 IST)

**Verdict: PASS at all three points.** Over the last doubling, 506 → 1012, max|d| changes by +3.97 % (static), +4.00 %
(1550 nm) and +4.05 % (1064 nm), against the 5 % limit. Δn is converged (−0.55 %). d11 is the largest component at
every band count and point, so no component crossover helps the pass. The margin is about one percentage point, though,
and single components still move by up to 30 % of max|d|. See the components and caveats below. **The prepared nb14
contingency (`results/stage3/SA_H2PO4/nb14_ar1083`, `validation/s2_lane2/`) was therefore not submitted:** its trigger in
`reports/PLAN_quality_novelty_2026-11-17.md` is a failed M4 band check over 506 → 1012.

All runs passed the checks above (static; R and linopt vs archive N/A, scissor changed). The scan has three points: the
M4 runs nbs253 and nbs506 and M4 optic_hse at 1012 (17 Nov 03:00 IST, PASS). nbs759 (information only, not part of the
§7.2 (a) step) was still running on msi at 03:00 IST and is not in this section; it is in "SA_H2PO4: the 759 point" below. All three read the same archived EVK/GSR
(r3-final-20261115: 1b08abc2/f150d243/7333907e/6fcb9cff = `m1/archive_md5_pi.txt`, checked on msi by
`M4_STAGE_CHECK.txt`), with the NC scissor 0.044926 Ha and the 10 point-group-m components. The scan inputs differ from `optic_hse.in` only in `nband_sum`. 1012 = 11 × nocc (92) is every converged band
of the 1116-band EVK, so 1012 is the top of this EVK. All of them ran on msi at 1 rank with optic c038e3cd, so the scan
mixes no machines or rank counts.

Method, as for the SA_ClO4 and SA_NO3 scans: everything ran on the msi py env with `python -I` in the work copy
`msi:/data/runs/validation/optic1083/reruns/analysis_SA_H2PO4_ar1083`, and stderr was empty every time.
- `scripts/optic_analysis.py` (564aafe4): `python -I scripts/optic_analysis.py
  results/stage3/SA_H2PO4/production_ar1083/<stem>.in --system-info systems/SA_H2PO4/system_info.json --json …`. Rerun on
  optic_hse (1012) into `repro_check/`, it reproduced the repo's `optic_hse_analysis.{json,txt}` byte for byte
  (0c13fb5e / 72d51042).
- `scripts/nband_scan_summary.py` (6a991b5b): `python -I scripts/nband_scan_summary.py SA_H2PO4 --dir production_ar1083
  --json …`.
- `reruns/scan_doubling.py` (4f3c5144): `--pairs 506:1012,253:506`.

Both scan scripts read only `optic_hse_nbs*_analysis.json` and `optic_hse_analysis.json`; the ±0.3 eV and optic_pbe
analyses in the same folder are not part of the scan. Outputs:
- `results/stage3/SA_H2PO4/production_ar1083/optic_hse_nbs{253,506}_analysis.{json,txt}` (f6ffb123 / 78a47dea,
  d43572db / 35e4d592);
- `results/stage3/SA_H2PO4/production_ar1083/optic_hse_{plus,minus}300meV_analysis.{json,txt}` (33eca53a / ec0d5114,
  887628f3 / 12ce2e87);
- `results/stage3/SA_H2PO4/production_ar1083/nband_scan_summary.{json,txt}` (65280895 / 45a17cdf), three points;
- `reruns/scan_SA_H2PO4_ar1083_steps.{json,txt}` (4c2e3d91 / 0431b2e7).

When nbs759 ends, rerunning the two scan scripts with its analysis in the folder adds the 759 row and the 759 steps.
It does not change the 506 → 1012 numbers, which come from the same two JSONs. The four-point outputs should get new
names so that the files above stay as cited.

The route is (R+AR)/2 (chi_scale 0.5, optic 10.8.3). The frame is the calculation frame (x ‖ a, y ‖ b, z = x × y; Pc,
point group m), d is in pm/V, and max|d| is the modulus of the complex d.

| nband_sum | max\|d\| static (0.008163 eV) | max\|d\| 1550 nm | max\|d\| 1064 nm | Δn 1064 | Kleinman worst at lowest ω |
|---|---|---|---|---|---|
| 253 | 0.7048 (d11) | 0.7344 (d11) | 0.7700 (d11) | 0.15126 | 86.6 % (d13/d35) |
| 506 | 0.7511 (d11) | 0.7815 (d11) | 0.8177 (d11) | 0.14382 | 58.1 % (d24/d32) |
| **1012** | **0.7821 (d11)** | **0.8141 (d11)** | **0.8522 (d11)** | **0.14303** | **57.9 % (d24/d32)** |

§7.2 (a) is applied over the last doubling, 506 → 1012. The step is relative to the 1012 value, as `nband_scan_summary.py`
computes it:

| Point | max\|d\| 506 | max\|d\| 1012 | Change | Limit | Verdict |
|---|---|---|---|---|---|
| static (0.008163 eV) | 0.7511 (d11) | 0.7821 (d11) | +3.97 % | 5 % | **PASS** |
| 1550 nm | 0.7815 (d11) | 0.8141 (d11) | +4.00 % | 5 % | **PASS** |
| 1064 nm | 0.8177 (d11) | 0.8522 (d11) | +4.05 % | 5 % | **PASS** |

- **Δn, 506 → 1012:** −0.55 % at 1064 nm (0.14382 → 0.14303), −0.51 % at 532 nm (0.15703 → 0.15624) and −0.56 % at the
  lowest ω (0.14004 → 0.13926). Converged.
- **Route R for comparison** (10.0.3, US scissor 0.044896 Ha; summary.csv `nband_sum_scan_rel_change_max_abs_d_1064nm`):
  +4.12 % at 1064 nm over the same doubling. That scan also had 759: +4.18 % over 506 → 759, then −0.06 % over 759 → 1012.
- **Kleinman (an uncertainty under §7.2 (a), not a criterion), at 1012:** d15/d31 34.1 %, d12/d26 38.8 %, d24/d32 57.9 % and
  d13/d35 22.7 %. Over 253/506/1012 the four spreads run:

  | Pair | 253 | 506 | 1012 |
  |---|---|---|---|
  | d15/d31 | 66.4 | 49.9 | 34.1 |
  | d12/d26 | 24.8 | 42.1 | 38.8 |
  | d24/d32 | 32.8 | 58.1 | 57.9 |
  | d13/d35 | 86.6 | 42.4 | 22.7 |

  Two spreads fall with bands and two do not, as on route R (summary.csv, same row). The worst, d24/d32, involves the
  component that moves most (below).
- **Components, 506 → 1012** (|Δd| as % of max|d| at 1012):

  | Point | d32 | d33 | d24 | d13 | d31 | d12 | d11 | d26 | d15 | d35 |
  |---|---|---|---|---|---|---|---|---|---|---|
  | 1064 nm | 30.3 | 20.1 | 13.5 | 11.7 | 9.5 | 6.9 | 4.0 | 3.2 | 2.5 | 1.9 |
  | static | 28.6 | 19.7 | 11.9 | 11.6 | 9.7 | 7.1 | 4.0 | 2.7 | 2.8 | 1.9 |
  | 1550 nm | 29.3 | 19.9 | 12.6 | 11.6 | 9.6 | 7.0 | 4.0 | 3.0 | 2.7 | 1.9 |

  At 1064 nm (Re, pm/V): d32 −0.4437 → −0.1854, d33 −0.1842 → −0.0130, d24 −0.1779 → −0.0628, d13 +0.4782 → +0.3787,
  d31 +0.3296 → +0.4106, d11 −0.8176 → −0.8521. Re d33 changes sign at the static point (−0.1108 → +0.0435) and at
  1550 nm (−0.1416 → +0.0201). d32 is not monotonic over the scan (1064 nm: −0.2736 / −0.4437 / −0.1854 at 253/506/1012).
- **253 → 506 (information only):** max|d| changes +6.16 % (static), +6.02 % (1550 nm) and +5.84 % (1064 nm), each above
  5 %. Components change by up to 23.6 % of max|d| (d35, 1064 nm; d13 23.2 %, d32 20.8 %), with no sign change.

### SA_H2PO4: scissor sensitivity (M4, nband_sum 1012)

max|d| is the modulus of the complex d, pm/V, in the calculation frame (Pc, point group m); the largest component is d11
at every point and scissor. The KDP_a reference is M6 (10.8.3 (R+AR)/2, Re d36 in the KDP tetragonal frame, nband_sum
440), the same protocol. Each ratio is max|d| / Re d36_t at the same point, both read from the analysis JSONs.

| Point | −0.3 eV (0.0339012 Ha) | NC 0.044926 Ha (production) | +0.3 eV (0.0559508 Ha) |
|---|---|---|---|
| max\|d\| static (0.008163 eV) | 0.8649 (+10.58 %) | 0.7821 | 0.7116 (−9.02 %) |
| max\|d\| 1550 nm | 0.9025 (+10.86 %) | 0.8141 | 0.7390 (−9.22 %) |
| max\|d\| 1064 nm | 0.9474 (+11.17 %) | 0.8522 | 0.7717 (−9.45 %) |
| Δn 1064 nm | 0.14873 (+3.98 %) | 0.14303 | 0.13786 (−3.62 %) |
| Δn 532 nm | 0.16432 (+5.17 %) | 0.15624 | 0.14918 (−4.52 %) |
| Δn static | 0.14436 (+3.66 %) | 0.13926 | 0.13457 (−3.37 %) |
| max\|d\| / d36(KDP_a at NC), 1064 nm | 2.364 | 2.126 | 1.925 |
| max\|d\| / d36(KDP_a shifted the same), 1064 nm | 2.157 (d36 0.4391) | 2.126 | 2.102 (d36 0.3670) |

- **Re d at 1064 nm** (pm/V), −0.3 eV: d11 −0.9473, d12 0.4246, d13 0.4228, d15 0.6729, d24 −0.0472, d26 0.2528,
  d31 0.4698, d32 −0.1550, d33 −0.0560, d35 0.3672 (|Im d| ≤ 0.012). +0.3 eV: d11 −0.7716, d12 0.3330, d13 0.3386,
  d15 0.5409, d24 −0.0740, d26 0.2018, d31 0.3638, d32 −0.1995, d33 0.0174, d35 0.2680 (|Im d| ≤ 0.009). Re d33, the
  smallest component, changes sign between the two.
- **Principal n at 1064 nm:** 1.61810 / 1.71744 / 1.76683 (−0.3 eV); 1.59240 / 1.68224 / 1.73026 (+0.3 eV).
- **Kleinman at the lowest ω:** −0.3 eV d15/d31 32.9, d12/d26 39.3, d24/d32 57.0, d13/d35 19.1 %; +0.3 eV 34.4, 38.5,
  57.4, 25.1 % (NC: 34.1, 38.8, 57.9, 22.7 %).
- **Ratio to KDP_a, changes:** with KDP_a at its NC scissor, +11.17 / −9.45 % at 1064 nm (the salt's own change). With
  both shifted by the same ±0.3 eV, +1.45 / −1.13 % at 1064 nm, +1.38 / −1.07 % at 1550 nm and +1.30 / −1.01 % static.
- **Route R** (10.0.3, US scissor 0.044896 Ha ± 0.3 eV; summary.csv `max_abs_d_1064nm_production` note): 1.2423 / 1.1102 /
  0.9985 pm/V, +11.90 / −10.06 %.

What this shows:
- Under §7.2 (a), SA_H2PO4 max|d| is band-converged at nband_sum 1012 on the (R+AR)/2 route: +3.97 / +4.00 / +4.05 % over
  506 → 1012 at the three points, the same largest component (d11) throughout. Δn is converged (−0.55 %). The step is
  close to route R's (+4.12 %).
- A ±0.3 eV scissor moves max|d| by +11.2 / −9.5 % at 1064 nm and Δn by +4.0 / −3.6 %, between KDP_a (+9.6 / −8.4 %) and
  SA_NO3 (+13.8 / −11.8 %). The ratio to KDP_a hardly moves when both scissors shift together (+1.5 / −1.1 %).

What it does not show:
- A converged value with a margin. The step per doubling falls only from +5.84 % (253 → 506) to +4.05 % (506 → 1012) at
  1064 nm, and max|d| rises at each step (0.7700 / 0.8177 / 0.8522). The criterion is met by about one percentage point,
  and the scan gives no bound on the change beyond 1012 (the top of this EVK). The 759 point will show the step over the
  last third; on route R that step was −0.06 %. For comparison only, the 10.0.3 nb14 PBE scan (scissor 0, route R,
  1420-band EVK) moved max|d| by 0.73 % over 552 → 1288 (summary.csv `conv_bands_maxd_rel_change_552_1288`).
- Convergence of the tensor element by element. d32 moves by 30 % of max|d| over the doubling (|Re d32| at 1064 nm falls
  from 0.444 to 0.185 pm/V) and is not monotonic, d33 by 20 % with a sign change at the static point and 1550 nm, d24 by
  13.5 % and d13 by 11.7 %. Quantities that weight these components carry that band uncertainty. Examples: d_eff in
  directions where d32, d24 or d33 dominate, phase-matching d_eff, and the d24/d32 Kleinman pair.
- The EVK md5 at run time. The four EVK/GSR files have the mtimes of the stage-checked set (run_meta paragraph above);
  they were not md5-summed again.
- `nband_scan_summary.py` prints "FAILS" for the Kleinman line as PLAN 6.3 is written. Under §7.2 (a) that line is an
  uncertainty (57.9 % at 1012), not a verdict.

### SA_H2PO4: the 759 point and the four-point scan (information only; 18 Nov 06:55 IST)

M4 nbs759 is the information-only scan point named above. Its static check passes (ω = 0: 0.0091 %, 111; table at the
top). It adds a 759 row and the 759 steps. It changes neither the §7.2 (a) step 506 → 1012 nor its PASS: in the
four-point outputs the 506 → 1012 and 253 → 506 blocks and the verdict lines are identical, line for line, to the
three-point files. Like the other three points it read the archived EVK/GSR at the NC scissor 0.044926 Ha, with the
10 point-group-m components, on msi at 1 rank with optic c038e3cd. Its input differs from `optic_hse.in` only in
`nband_sum`.

Method, as for the three-point scan: msi py env, `python -I`, in the work copy `analysis_SA_H2PO4_ar1083`, with stderr
empty every time.
- `scripts/optic_analysis.py` (564aafe4) on `optic_hse_nbs759.in` gave `optic_hse_nbs759_analysis.{json,txt}` (06635efd /
  d91f8f14). As a reproduction check it was rerun on nbs506 into `repro_check/`, and it reproduced the repo's
  `optic_hse_nbs506_analysis.{json,txt}` byte for byte (d43572db / 35e4d592).
- `scripts/nband_scan_summary.py` (6a991b5b) with `--json …/nband_scan_summary_4pt.json` gave
  `results/stage3/SA_H2PO4/production_ar1083/nband_scan_summary_4pt.{json,txt}` (50be020e / 602b1914).
- `reruns/scan_doubling.py` (4f3c5144) with `--pairs 506:1012,759:1012,506:759,253:506` gave
  `reruns/scan_SA_H2PO4_ar1083_4pt_steps.{json,txt}` (05da8b77 / a8877aaa).
- The cited three-point files are unchanged: `nband_scan_summary.{json,txt}` (65280895 / 45a17cdf) and
  `reruns/scan_SA_H2PO4_ar1083_steps.{json,txt}` (4c2e3d91 / 0431b2e7).

Route (R+AR)/2 (chi_scale 0.5, optic 10.8.3). Calculation frame (x ‖ a, y ‖ b, z = x × y; Pc, point group m). d in
pm/V; max|d| is the modulus of the complex d.

| nband_sum | max\|d\| static (0.008163 eV) | max\|d\| 1550 nm | max\|d\| 1064 nm | Δn 1064 | Kleinman worst at lowest ω |
|---|---|---|---|---|---|
| 253 | 0.7048 (d11) | 0.7344 (d11) | 0.7700 (d11) | 0.15126 | 86.6 % (d13/d35) |
| 506 | 0.7511 (d11) | 0.7815 (d11) | 0.8177 (d11) | 0.14382 | 58.1 % (d24/d32) |
| **759** | **0.7834 (d11)** | **0.8152 (d11)** | **0.8533 (d11)** | **0.14319** | **60.9 % (d24/d32)** |
| 1012 | 0.7821 (d11) | 0.8141 (d11) | 0.8522 (d11) | 0.14303 | 57.9 % (d24/d32) |

Each step is relative to the larger nband_sum, as `nband_scan_summary.py` computes it. The component column gives the
largest |Δd| at 1064 nm, as a % of max|d| at the larger nband_sum.

| Step | static | 1550 nm | 1064 nm | Δn 1064 | Largest component change, 1064 nm |
|---|---|---|---|---|---|
| 253 → 506 | +6.16 % | +6.02 % | +5.84 % | −5.17 % | d35 23.6 % |
| 506 → 759 | +4.13 % | +4.14 % | +4.17 % | −0.44 % | d32 16.4 % |
| **759 → 1012** | **−0.16 %** | **−0.15 %** | **−0.12 %** | **−0.11 %** | d32 13.9 % |
| 506 → 1012 (§7.2 (a), unchanged) | +3.97 % | +4.00 % | +4.05 % | −0.55 % | d32 30.3 % |

- **Components, 759 → 1012, 1064 nm** (% of max|d| at 1012): d32 13.9, d33 7.5, d24 4.9, d31 3.5, d13 1.9, d15 1.2,
  d26 1.1, d12 1.0, d35 0.4, d11 0.1.
- **Re d at 1064 nm over 253 / 506 / 759 / 1012** (pm/V):
  - d11: −0.7699 / −0.8176 / −0.8532 / −0.8521;
  - d32: −0.2736 / −0.4437 / −0.3040 / −0.1854 (not monotonic);
  - d33: −0.2387 / −0.1842 / −0.0765 / −0.0130;
  - d24: −0.1863 / −0.1779 / −0.1047 / −0.0628;
  - d13: +0.6681 / +0.4782 / +0.3945 / +0.3787;
  - d31: +0.2159 / +0.3296 / +0.3807 / +0.4106.
- **Re d33 sign:** at the static point it is −0.1108 / −0.0144 / +0.0435 (506 / 759 / 1012), and at 1550 nm −0.1416 /
  −0.0403 / +0.0201. So the sign change found over 506 → 1012 happens between 759 and 1012.
- **Kleinman spreads at 759:** d15/d31 40.4 %, d12/d26 43.1 %, d24/d32 60.9 %, d13/d35 27.1 %. At 1012 they are 34.1,
  38.8, 57.9 and 22.7 %.
- **Route R for comparison** (10.0.3, US scissor 0.044896 Ha; the section above, from summary.csv): +4.18 % over
  506 → 759 and −0.06 % over 759 → 1012 at 1064 nm. Here the same steps are +4.17 % and −0.12 %.

What this shows: max|d| levels off at the top of the scan. The +4.05 % of the §7.2 (a) step (1064 nm) comes over
506 → 759 (+4.17 %). From 759 to 1012, max|d| changes by only −0.12 % (static −0.16 %, 1550 nm −0.15 %), with d11
largest throughout. Route R showed the same pattern. Δn moves −0.11 % over 759 → 1012.

What it does not show:
- A bound beyond 1012, the top of this EVK. That is the job of the nb14 extension on s2 (644 / 1012 / 1288 bands on the
  1420-band EVK).
- Element-by-element convergence. Over 759 → 1012, d32 still moves by 13.9 % of max|d| and is not monotonic over the
  scan. d33 moves by 7.5 % and changes sign at the static point and at 1550 nm, and d24 moves by 4.9 %. The caveats of
  the section above on quantities that weight d32, d33 or d24 still apply.
- `nband_scan_summary.py` still prints "FAILS" for the Kleinman line (57.9 % at 1012). Under §7.2 (a) that line is an
  uncertainty, not a verdict.

## KDP_b optic_hse and ±0.3 eV (P7) on the (R+AR)/2 route: headline values, KDP benchmarks, ratios to KDP_b, SAN against KDP_b (18 Nov 08:45 IST)

All 21 P7 jobs passed the checks above (nine SHG jobs static PASS at ω = 0, 0.0072–0.0080 %; R and linopt vs archive N/A,
scissor changed; consistency OK for all 21). With them, both ordered KDP models exist on the 10.8.3 (R+AR)/2 route at their
NC scissors: KDP_a (Fdd2, M6) and KDP_b (P2₁2₁2₁ ice-rule model, P6/P7).

**Method.** As for P6 optic_pbe (section above), on the msi py env with `python -I`, nice 10 and one thread. stderr was empty
every time.
- **Merge.** In the work copy `analysis_KDP_b_ar1083`, per run, the 6 linopt and 21 Chi*.out files of the 9 jobs were
  copied with `_lin<ij>` / `_shg<ijk>` dropped from their names, md5 unchanged. The 9 inputs and 9 logs keep their names.
  Maps (md5, merged name, source; 45 lines each): `p6/MERGE_MAP_optic_hse.tsv` (db111786),
  `_plus300meV.tsv` (d69321b2) and `_minus300meV.tsv` (532df38d). The same generator reproduces
  `MERGE_MAP_optic_pbe.tsv` (debea622) byte for byte.
- **Analysis.** `scripts/optic_analysis.py` (564aafe4): `python -I scripts/optic_analysis.py
  results/stage3/KDP_b_ice/production_ar1083 --root <run> --optic-input …/<run>_shg123.in --optic-log <the 9 logs>
  --system-info systems/KDP_b_ice/system_info.json --json …`. The route is (R+AR)/2 (chi_scale 0.5; all 9 logs show optic
  10.8.3 and the AR line). The 15 SHG components forbidden in 222 are set to 0 by the symmetry fill.
- **Reproduction check.** With the current repo `system_info.json` (8dc5ac2b), the script reproduces the cited
  `optic_pbe_analysis.{json,txt}` (2273006b / 159183a4) and `reruns/ref1003_KDP_b_production_optic_pbe_analysis.{json,txt}`
  (5a2c86cb / d7418b99) byte for byte (`repro_check/`).
- **Outputs:** `results/stage3/KDP_b_ice/production_ar1083/optic_hse_analysis.{json,txt}` (eeae75c7 / 69a6ffd5),
  `optic_hse_plus300meV_analysis.{json,txt}` (f65264e6 / 7f41457a) and `optic_hse_minus300meV_analysis.{json,txt}`
  (55aa42b8 / 72ded113).
- **10.0.3 side.** The same script on the 132 repo hse/±300 production files (= r1_final):
  `reruns/ref1003_KDP_b_production_optic_hse{,_plus300meV,_minus300meV}_analysis.{json,txt}` (4b0d5586 / 34ca315e,
  0d669816 / 9954ff2c, b6f46cd6 / dea93a0d). They reproduce the archived `results/stage3/KDP_b_ice/production/
  optic_hse*_analysis.json` exactly at 1064 and 1550 nm (d36 and Δn), and summary.csv (0.5267 / 0.4734 pm/V;
  ±0.3 eV 0.4793 / 0.5804). The static values below come from these re-analyses (summary.csv has no static row).
- **Benchmarks and ratios.** `p6/kdpb_benchmarks.py` (142b1172, new) in a new work copy `bench_KDP_b_ar1083` (23 repo
  files, md5 checked). It imports `block()`, `dtensor()`, `MEASURED`, `FACTOR` and `POINTS` from
  `s18/san_powder_benchmark.py` (efd951c4) and `powder()`/`tensor()` from `scripts/optics_tools.py` (1196a3fe), all
  unchanged. That script's own `main()` stops on any reference other than KDP_a_Fdd2, so it is not called. Regression
  first: against KDP_a, the same code path reproduces the five s18 SAN files exactly (30 values). Output
  `p6/kdpb_benchmarks.{json,txt}` (e956cd44 / d0d8ccf1).
- **Phase-matched ratio.** `p6/kdpb_san_phase_matched.py` (f7235730, new) imports the `san_phase_matched.py` (abeb0eb3)
  functions unchanged, with the same numerics (Fibonacci 2,000,000, meridian nphi 2880). `san_phase_matched.py` and
  `analysis/quality_2026-11-17/pm_tables.py` accept only KDP_a_Fdd2 as the KDP reference (name check, hard-coded
  `KDP_REFS`). Their functions take any eps and d, though, so KDP_b's 222 tensor and biaxial n enter as computed.
  Self-test PASS. Regression vs `san_phase_matched.json` (SA_NO3, KDP_a_Fdd2): relative deviation 0.0. Runtime 66 s,
  max RSS 107 MB. Output `p6/kdpb_san_phase_matched.{json,txt}` (b5274f1d / ee662b2d).

**KDP_b d36**, Re, pm/V, KDP tetragonal frame = calculation frame (P2₁2₁2₁ ice-rule model, R = 1, as the KDP_b
production rows). Settings: nband_sum 880, k 5×5×5, ecut 42 Ha, broadening 0.002 Ha.

| Point | 10.8.3 (R+AR)/2, NC scissor 0.0642709 Ha | 10.0.3 R, US scissor 0.0659144 Ha | Change |
|---|---|---|---|
| static (0.008163 eV) | 0.3900 | 0.3855 (ref1003 re-analysis) | +1.15 % |
| 1550 nm | 0.4031 | 0.4734 (summary.csv `d36_1550nm_production`) | −14.85 % |
| 1064 nm | **0.4186** (\|d36\|/0.39 = 1.073) | 0.5267 (`d36_1064nm_production`; 1.351) | **−20.52 %** |

- **d14 / d25** (static / 1550 / 1064 nm): 0.3844 / 0.3973 / 0.4125 and 0.3801 / 0.3929 / 0.4080 pm/V. In point group
  222 all three are independent. The 10.0.3 values at 1064 nm are 0.5193 / 0.5139.
- **Im d36** at 1064 nm: 4.5e-3 pm/V.
- **Kleinman spread d14/d25/d36** at the lowest ω: 2.5 % (10.0.3: 2.5 %).
- **Dispersion, static → 1064 nm:** +7.4 % (route R: +36.6 %).
- **NC scissor vs scissor 0:** d36 is lowered to 0.559 × the P6 optic_pbe value at 1064 nm (0.4186 / 0.7485).
- **Δn** (IPA, no local fields or lattice term): 0.03850 (1064 nm), 0.03925 (532 nm), 0.03920 (546 nm), 0.03825 (static).
  10.0.3 gives 0.03839 / 0.03914 / 0.03815, all +0.27 %. That is the scissor change: the linear part does not depend
  on the route (P6 linopt check PASS).
- **Principal n at 1064 nm:** 1.51434 / 1.55277 / 1.55283. KDP_b is nearly uniaxial (n_y − n_x = 6e-5; 2V_X 4.6°).

**Scissor sensitivity** (10.8.3, nband_sum 880; Re d36 in pm/V):

| Point | −0.3 eV (0.0532461 Ha) | NC 0.0642709 Ha (production) | +0.3 eV (0.0752957 Ha) |
|---|---|---|---|
| d36 static | 0.4257 (+9.15 %) | 0.3900 | 0.3579 (−8.22 %) |
| d36 1550 nm | 0.4408 (+9.36 %) | 0.4031 | 0.3693 (−8.37 %) |
| d36 1064 nm | 0.4588 (+9.59 %) | 0.4186 | 0.3828 (−8.55 %) |
| Δn 1064 nm | 0.03921 (+1.86 %) | 0.03850 | 0.03781 (−1.79 %) |
| Δn 532 nm | 0.04001 (+1.95 %) | 0.03925 | 0.03851 (−1.87 %) |

- d14 / d25 at 1064 nm: 0.4524 / 0.4478 (−0.3 eV) and 0.3771 / 0.3726 (+0.3 eV). Kleinman spread 2.4 / 2.5 / 2.7 %.
- 10.0.3 route R at the US scissor ± 0.3 eV, 1064 nm: 0.5804 / 0.5267 / 0.4793 (+10.2 / −9.0 %). Route change
  10.0.3 → 10.8.3 at ±0.3 eV: −20.95 / −20.13 % (1064 nm); +1.16 / +1.13 % static.
- KDP_a (M6) on this route: +9.6 / −8.4 % at 1064 nm. The two models respond to the scissor alike.

**KDP benchmarks** (HANDOVER go/no-go: KDP d36 within a factor of 2 of 0.39 pm/V and Δn within ±30 %; PLAN 6.6: d36
0.39 pm/V, literature 0.38–0.41; Δn primary test 0.042 ± 30 % at 532 nm).

| Model (NC scissor) | d36 1064 nm | / 0.39 | factor-2 window 0.195–0.78 | Δn 532 nm | vs 0.042 | ±30 % |
|---|---|---|---|---|---|---|
| **KDP_b** (P2₁2₁2₁) | **0.4186** | **1.073** | **PASS** | 0.03925 | −6.6 % | **PASS** |
| KDP_a (Fdd2) | 0.4008 | 1.028 | PASS | 0.05257 | +25.2 % | PASS |

- KDP_b d36 lies 2.1 % above the top of the literature range (0.41). At ±0.3 eV it is 0.4588 / 0.3828 (1.176 / 0.982 ×
  0.39), inside the factor-2 window at every scissor.
- KDP_b / KDP_a d36: 1.045 (1064 nm), 1.044 (1550 nm), 1.043 (static).
- Δn(1064) 0.03850 sits inside PLAN 6.6's 1064-nm window (0.024–0.044). That window assumes the ph.x lattice term is
  added, which is not done here. KDP_a's Δn(1064) is 0.05126.

**"≥ 0.3 × KDP" against both ordered models** (PLAN 6.6 / D7). max|d| (modulus of the complex d, salt calculation frame)
/ Re d36_t of KDP at the same point. Same protocol: 10.8.3 (R+AR)/2, NC scissors.

| Ratio | 1064 nm | 1550 nm | static | ≥ 0.3 |
|---|---|---|---|---|
| SA_NO3 / KDP_b (0.9578 / 0.4186) | **2.288** | 2.214 | 2.156 | PASS |
| SA_NO3 / KDP_a (0.9578 / 0.4008) | 2.390 | 2.310 | 2.248 | PASS |
| SA_H2PO4 / KDP_b (0.8522 / 0.4186) | **2.036** | 2.020 | 2.006 | PASS |
| SA_H2PO4 / KDP_a (0.8522 / 0.4008) | 2.126 | 2.107 | 2.091 | PASS |

- **±0.3 eV, like-for-like** (both scissors shifted, 1064 nm): SA_NO3 / KDP_b 2.206 (+0.3) and 2.376 (−0.3); SA_H2PO4 /
  KDP_b 2.016 and 2.065.
- **±0.3 eV, sample-only** (KDP_b at NC): SA_NO3 2.018 / 2.604; SA_H2PO4 1.843 / 2.263. The smallest ratio anywhere in
  `kdpb_benchmarks.json` is 1.825 (SA_H2PO4 +0.3 eV sample-only, static, vs KDP_b). Every ratio passes the rule by more
  than a factor of 6.
- **Information:** the SA_H2PO4 powder ⟨d_par²⟩ ratio (the HANDOVER go/no-go column is "powder SHG × computed KDP") is
  2.490 vs KDP_b and 2.341 vs KDP_a at 1064 nm. At ±0.3 eV it is 2.423 / 2.579 like-for-like vs KDP_b, and 2.024 / 3.102
  sample-only.

**SAN powder ratio against KDP_b** (⟨d_par²⟩, Re d, the formula of the S1-8 section). Measured 2.5 × KDP; window
1.25–5.0.

| SA_NO3 scissor | KDP scissor | vs KDP_b: 1064 nm | 1550 nm | static | 1064 nm / 2.5 | vs KDP_a: 1064 nm |
|---|---|---|---|---|---|---|
| NC (production) | NC | **6.381** | 5.772 | 5.326 | 2.55 | 5.999 |
| +0.3 eV | +0.3 eV | 5.755 | 5.278 | 4.922 | 2.30 | 5.420 |
| −0.3 eV | −0.3 eV | 7.167 | 6.377 | 5.811 | 2.87 | 6.716 |
| +0.3 eV | NC | 4.807 | 4.426 | 4.141 | 1.92 | 4.519 |
| −0.3 eV | NC | 8.620 | 7.638 | 6.935 | 3.45 | 8.105 |

- **Production pair at 1064 nm:** with Im d 6.383; ⟨d_perp²⟩ ratio 5.156.
- **⟨d_par²⟩ at 1064 nm:** SA_NO3 0.37325, KDP_b 0.05850, KDP_a 0.06221 (pm/V)².
- **Why KDP_b gives the larger ratio:** its d36 is 4.5 % larger than KDP_a's, but its ⟨d_par²⟩ is 6.0 % smaller. 222 is
  non-polar, so KDP_b has only d14, d25 and d36 (⟨d_par²⟩ ≈ 12/35 d²). KDP_a (mm2) also carries the ordering polar
  components d31, d15 and d33 (tetragonal frame).

**Phase-matched (information only):**

| Ratio, S_PM | Value | ×2.5 | Type I | Type II |
|---|---|---|---|---|
| SA_NO3 / KDP_b (both NC) | **0.398** | 0.16 | 0.812 | 0.366 |
| SA_NO3 / KDP_a (both NC; = `san_phase_matched.json`) | 0.700 | 0.28 | — | — |

- ±0.3 eV like-for-like: 0.379 (+0.3) / 0.423 (−0.3). Sample-only: 0.319 / 0.503.
- KDP_b / KDP_a in the PM regime: 1.758. With KDP_b's nearly uniaxial indicatrix (2V_X 4.6° against 71.0° for KDP_a),
  its type-II integral J_II is 1.85 times KDP_a's (type I: 1.09 times).

What this shows:
- **KDP_b passes the KDP benchmark** on this route. d36(1064) is 0.4186 pm/V, 1.073 × the experimental 0.39 (factor-2
  rule PASS; 2.1 % above the literature range). Δn(532) 0.03925 is −6.6 % from 0.042 (±30 % PASS). Like KDP_a, the route
  change removes most of route R's dispersion: −20.5 % at 1064 nm, +1.2 % static.
- **The "≥ 0.3 × KDP" rule now has both ordered models**, and it passes against both by a wide margin. max|d|/d36(KDP_b)
  is 2.288 (SA_NO3) and 2.036 (SA_H2PO4) at 1064 nm. The ratios to KDP_b are 4.3 % lower than those to KDP_a, because
  KDP_b's d36 is 4.5 % higher. Over all ±0.3 eV combinations the smallest ratio is 1.825.
- **The SAN benchmark stays outside the ×2 window against KDP_b**, further than against KDP_a: 6.38 × KDP_b at 1064 nm
  (2.55 × the measured 2.5), against 6.00 × KDP_a. Only the sample-only +0.3 eV variant comes inside (4.81). The
  like-for-like ±0.3 eV pairs stay outside at 1064 nm (5.76 / 7.17); the +0.3 eV pair is inside only at the static
  point (4.92).

What it does not show:
- **Band convergence of KDP_b.** 880 = 11 × nocc. The F11 choice rests on the route-R band test, which was made on
  KDP_c (summary.csv KDP_c rows: "F11; band test passed"). It does not carry over automatically, and no KDP_b band scan
  exists on either route.
- **Local fields and the lattice term.** Δn and d are IPA. PLAN 6.6's 1064-nm Δn window assumes the ph.x lattice term.
- **The measurement regime.** The SAN measurement is phase-matchable. The phase-matched ratio (0.40 vs KDP_b, 0.70 vs KDP_a)
  depends strongly on the KDP model's indicatrix. It is information only; the plan criterion stays the non-PM ⟨d_par²⟩
  ratio.
- **Which scissor is right.** ±0.3 eV is a sensitivity range, not an error bar.

## SA_ClO4 A8 wave 1 on the D2-A2 EVKs: per-rerun checks, G1.5 continuity and plan §7.2 (a) 1012 → 2024 (25 Nov 16:20 IST)

Full record: `a8/W1_RESULT.md` (driver `a8/scripts/run_a8w1_msi.sh`, outputs `a8/w1/`). 24 one-SHG-component jobs
(6 per root also one linear component), snlo-s4 c2d-highmem-32, optic c038e3cd, 1 rank each; merged per root without
changing any bytes (`a8/scripts/merge_a8.py`, `results/stage3/SA_ClO4/a8_ar1083/MERGE_MAP_*.tsv`).

| Run (machine, optic build) | Scissor (Ha) | Check | Number | Limit | Verdict |
|---|---|---|---|---|---|
| SA_ClO4 A8 hse nbs2024, 8 jobs (s4, c038e3cd; 3.80–4.53 h each) | 0.0440294 (NC) | static, whole root | 0.0205 % (233) at ω = 0; 0.220 % at ω1 | 0.4 % | PASS |
| | | static, per job as written | 323 (d34, ~4 % of the largest 2R): 1.04 % at ω = 0; others ≤ 0.083 % | 0.4 % | 323 over as written (own normalisation); whole root decides |
| SA_ClO4 A8 hse nbs1012, 8 jobs (s4; 0.97–1.12 h) | 0.0440294 (NC) | static, whole root | 0.0259 % (233) at ω = 0; 0.290 % at ω1 (= P9) | 0.4 % | PASS (323 per job 0.56 %) |
| | | G1.5 (i-b) vs P9 (22 files; d, n, Δn) | files 1.3e-7 linear, 9.4e-7 SHG; d ≤ 1.3e-7 rel; n, Δn identical | 1e-6 / 1e-5 / 1e-4 / 1e-5 | **PASS** |
| SA_ClO4 A8 hseUS nbs1012, 8 jobs (s4; 0.97–1.12 h) | 0.0439566 (unchanged, 10.0.3 production) | static, whole root | 0.0260 % (233) at ω = 0; 0.290 % at ω1 | 0.4 % | PASS (323 per job 0.59 %) |
| | | R vs archive = G1.5 (i-a) (16 files) | 4.6e-7 (312) | 1e-6 (G1.5: 1e-3) | **PASS** |
| | | linopt vs archive (6 files) | values 1.3e-7 | 1e-6 | PASS (values) |

**§7.2 (a), 1012 → 2024 (hse, NC scissor): FAIL at all three points.** max|d| 0.1902 → 0.2299 pm/V static (+17.24 %),
0.1869 → 0.2279 at 1550 nm (+18.01 %), 0.1807 → 0.2235 at 1064 nm (+19.15 %); d22 largest at both; d21/d22/d23 move
by 13–24 % of max|d|, no sign change. Δn(1064) 0.13038 → 0.13034 (−0.03 %): converged. Kleinman at 2024: d16/d21
13.0 %, d23/d34 107.8 %, d14/d25/d36 59.4 %. The 1012 → 2024 step reverses the 506 → 1012 one (−33.20 % at 1064 nm).
