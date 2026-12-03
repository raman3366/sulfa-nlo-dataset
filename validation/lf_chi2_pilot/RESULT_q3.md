# LF χ(2) pilot, Q3 salt part, SA_NO3: result (1 Dec 2026)

PLAN.md §6.5 pilot, Q3 salt part (DESIGN_Q3_SA_NO3.md). R_LF = d_DFPT / d_IPA,static. Both sides use LDA (PseudoDojo
NC-SR LDA v0.4, commit ed48f671) with no scissor. The geometry is SA_NO3's PBE+D3(BJ) production geometry, at ecut
42 Ha, k 5×5×4 Γ and ngfft 96. Runs: snlo-s6 (gcp-skdt-3), pulled with md5 to `/root/sulfa-nlo-archive/skdt3/s6/q3_SA_NO3/runs`
(MD5SUMS.pull 64d3722d, queue ed9a7612).
Analysis: msi, 1 Dec 2026, `/data/runs/validation/lf_chi2_pilot/q3_analysis/ruling_20261201/`, at nice 10 with 1 BLAS
thread; each run took < 1 s. Its Pi archive, which the rows cite, is `/root/sulfa-nlo-archive/msi/q3_analysis_ruling_20261201/`
(not made yet; next step 2). Frame: the SA_NO3 calculation frame, x ∥ a, y ∥ b, z = x × y (Cc, point group m, mirror
⊥ y). Voigt d_il, with l: 11→1, 22→2, 33→3, 23→4, 13→5, 12→6.

**Status.** Nothing is committed, and nothing is appended to summary.csv. The rows wait for the independent verifier
(DESIGN_Q3 §5 Pass line, as in step 1).

## In short

- **Verdict as written: `FAIL: G11_sign`.** G1–G9 pass; G10 is reported (within 5 %). G11 fails on d_111 only.
- **Ruling G11-A** (Anantha, 1 Dec 2026, `reports/decisions/2026-12-01_G11_Q3_ruling.md`, md5 f0a36d3d).
  - `analyse_q3.py --g11-ruling` keeps G11 false. Its verdict reads "G11 fails as written; ruling G11-A … convention
    check clean (computed here, g11_ruling) … R1/R2/R8 written".
  - Under the ruling: **PASS** (G1–G9 pass; G11 fails as written, with a clean convention check and the flip stated
    beside R_LF).
- **R_LF,KP(SA_NO3) = 0.5259** (powder, nband_sum 924). KDP_a's is 0.6999 (ruling R3).
- **T = 0.7514 and |T − 1| = 0.2486 > 0.20:** ratios to KDP do not cancel local fields (static, LDA).
  - T² = 0.5645, the factor on the powder intensity ratio.
  - This is a diagnostic (DESIGN §8 A (i)); no go/no-go number changes.
- **The flip:** d11 = d_111 is +0.446296 pm/V in DFPT and −1.675838 pm/V in IPA, so R_LF(d11) = −0.2663.
  - |d_DFPT| is 41.4 % of the largest DFPT |d|; |d_IPA| is 99.6 % of the largest IPA |d|.
  - The other 9 m components keep their sign.

## Gates (DESIGN_Q3_SA_NO3.md §5, fixed before the runs)

| gate | result | numbers |
|---|---|---|
| G1 psp | PASS | CHECK_LDA04_Q3 PASS. All 12 .abo files, restart segments included, use the five LDA v0.4 files, with pspxc −1012, nelect 168 and ixc −1012. STAGED_MD5_OK comes before every program start, and IPA_TREE_OK is present |
| G2 structure | PASS | spglib gives Cc #9, m, 2 operations. Input copies = generated md5. Every .abo shows #9, nsym 2, its ngfft, and nkpt as generated |
| G3 convergence | PASS | DFPT DS1–DS6 are converged in all 4 runs. IPA GS vres2 9.30e-19 < 1e-18. NSCF final segment (6 segments): residm 9.995e-21 ≤ 1e-20, with nband − nbdbuf = 1020 − 96 = 924. A1 and the three guarded optic runs (scissor 1e-10 Ha, md5 = pin) are complete |
| G4′ DFPT tensor | PASS | (a) The projection changes the allowed elements by 0. (b) Reported: the full-route m-forbidden part is 3.0e-4 / 6.2e-5 / 2.9e-5 of the largest (3×3×2 / 4×4×3 / 5×5×4) and 6.2e-5 at 48 Ha. (c) PEAD invariance 4.7e-11 ≤ 1e-6. (d) anaddb Voigt − Cartesian 3.3e-7 / 4.95e-7 pm/V (full / PEAD) ≤ 5e-7 |
| G5 same density | PASS | E(IPA GS) − E(main DS1) = −1.0e-11 Ha (limit 1e-8) |
| G6 A1 star spread | PASS | 0.0 Ha (100 k, 33 stars, bands ≤ 924) |
| G7 memory | PASS | Dry gate: 27.03 GB predicted ≤ 32 GB (margin 1.15). Main's measured summed peak was 27,243,540 kB. No memkill, no SIGTERM |
| G8 k, 4×4×3 → 5×5×4 | PASS | d: largest change 0.053 % (limit 5 %). ε xx/yy/zz/xz ≤ 5.05e-5 |
| G9 ecut, 42 → 48 Ha | PASS | d ≤ 0.022 % (limit 3 %). ε ≤ 6.53e-6 |
| G10 IPA bands (reported) | within 5 % | Largest \|d_IPA\| (d12 / d33 / d33 at 462 / 693 / 924): −2.01 % from 462 to 924, −1.88 % from 693 to 924 |
| G11 sign | **FAIL as written; ruled** | d_111 flips. 111, 122, 113, 223, 212, 311, 322 and 333 are ≥ 10 % of the largest DFPT \|d\|; the other 7 agree |

## Convention check (computed in `analyse_q3.py`, JSON key `g11_ruling`)

- The flip set {111} matches none of the sets that a frame or sign convention would flip:
  - a global sign or normalisation error flips all 10 components;
  - x → −x flips {111, 122, 133, 212, 313};
  - z → −z flips {113, 223, 311, 322, 333};
  - both together flip all 10.
  - y → −y is the mirror itself and flips none.
- d_111 keeps its sign in every DFPT run and at every IPA band sum:
  - DFPT, full projected and PEAD at 3×3×2, 4×4×3 and 5×5×4 (42 Ha) and at 4×4×3 (48 Ha): +0.4206 to +0.4464 pm/V
    (full route 0.44619–0.44636).
  - IPA at nband_sum 462 / 693 / 924: −1.5146 / −1.6761 / −1.6758 pm/V.
- The AlP optic/DFPT normalisation (G11's reference) is positive in all 30 runs and routes. At k6, nband_sum 38,
  R/DFPT = +1.155.
- Result: clean. The flip is treated as the local-field (DFPT) vs IPA difference of d_111.

## Reported items

**R1.** R_LF per component (≥ 10 % of the largest DFPT |d|; numerator full DFPT projected onto m; nband_sum 924):

| component | d11 | d12 | d15 | d24 | d26 | d31 | d32 | d33 |
|---|---|---|---|---|---|---|---|---|
| R_LF | −0.2663 | 0.7553 | 0.2128 | 0.1112 | 0.8782 | 0.2298 | 0.1021 | 0.1074 |
| PEAD numerator | −0.2606 | 0.7364 | 0.2137 | 0.1158 | 0.8562 | 0.2308 | 0.1063 | 0.0985 |

- d13 and d35 are 9.9 % of the largest DFPT |d|, so they are outside the set. Their R_LF are 0.1257 and 0.0953, with
  the same signs on both sides.
- Per-component band trends are in the JSON (R1) and in the row note.

**R2.**
- R_LF,KP = 0.5259. ⟨d_par²⟩ is 0.406394 for DFPT and 1.469390 for IPA, in (pm/V)².
- Band trend at nband_sum 462 / 693 / 924: 0.5291 / 0.5112 / 0.5259.
- With the PEAD numerator: 0.5131.
- The largest DFPT |d| is d12 = d26 (1.078443 pm/V, tied under Kleinman): R_LF 0.7553 / 0.8782.

**R3.** IPA Kleinman ratios at nband_sum 924:
- d15/d31 = 1.0801, d24/d32 = 0.9184, d12/d26 = 1.1627, d13/d35 = 0.7582.
- The m-forbidden IPA elements are exactly 0.

**R4.** Full − PEAD at 5×5×4 runs from −5.15 % to +9.05 % across components. It shrinks with k: for d12 it is +6.9 /
+4.0 / +2.6 % at 3×3×2 / 4×4×3 / 5×5×4.

**R5.**
- LDA ε∞ (DS4): 2.58057 / 2.84447 / 2.58852, with xz 0.27120. That is +1.78 / +1.60 / +1.74 / +1.17 % against PBE at
  scissor 0.
- LDA gap: 3.567 eV fundamental and 3.570 eV direct. The PBE NC k_opt gap is 3.715 eV.

**R6.** R1_LDA = 1.3616 / 1.3497 / 1.3498, against R1_PBE = 1.3551 / 1.3417 / 1.3413. The differences are +0.49 /
+0.60 / +0.64 %, all ≤ 3 %, so no LDA → PBE transfer limit is stated.

**R7.**
- R1_PBE changes by −3.96 / −4.57 / −3.68 % from scissor 0 to the HSE scissor. For KDP_a the change is −0.63 / −0.89 /
  −0.78 %.
- The indicative bound on T is −3.33 / −3.67 / −2.90 %.

**R8.**
- T_KP = 0.7514.
- T at matched band fractions (924/440, 693/330, 462/220): 0.7514 / 0.7304 / 0.7720.
- T with both PEAD numerators: 0.7502.
- T_max = 1.0479 (d12) and 1.2184 (d26). This number depends on the frame and component choice, so it is information
  only.
- `usable_under_ruling_G11_A` is true. `usable_only_after_verdict_PASS` stays false, because the verdict as written
  fails.

## The script change (`analyse_q3.py`)

- `--g11-ruling reports/decisions/2026-12-01_G11_Q3_ruling.md` is md5-pinned (RULING_G11). It also reads AlP's
  `norm_summary.json`, which is pinned too (RULING_DATA). Both are listed in `--list-refs`.
- When G11 fails, the option computes the convention check:
  - the patterns from the diagonal axis-sign operations;
  - stability by sign, with the magnitude spreads printed as information;
  - the AlP sign.
- Only when the check is clean does it write R1/R2/R8, through the same code as the G11-pass branch. The single
  addition is the key `sign_flips_stated_beside_R_LF_(ruling G11-A)` in R1, R2 and R8.
  - Checked: these R1/R2/R8 equal the lead's ignore-G11 information copy key for key.
  - It adds `verdict_under_ruling` and `R8.usable_under_ruling_G11_A`.
- **Without the option the output is unchanged.**
  - The rerun on msi (`OUT_noopt.json`, a44ff3fb) differs from the committed RESULT_q3_SA_NO3.json (82c339d3) only in
    `script_md5`.
  - With the old script md5 put back, its md5 is 82c339d3.
- `--selftest-kdpa` on the step-1 archive on msi: `SELFTEST_KDPA PASS (74/74)`.

## Files

| file | md5 |
|---|---|
| `analyse_q3.py` (was 92e7c7f2 at 5a4a3c3) | 4332acf5 |
| `RESULT_q3_SA_NO3.json` (`--g11-ruling` run; replaces 82c339d3) | f8b589f6 |
| `make_q3_rows_candidate.py` (after the verifier fixes of 1 Dec; was 15843481) | 6bddd414 |
| msi `ruling_20261201/MD5SUMS.msi` (outputs, logs, GNU time, refs list) | fdaffc7c |
| msi `OUT_noopt.json` / `OUT_selftest_kdpa.json` | a44ff3fb / c8b6729e |
| main `q3_k554.abo` (s6, Pi archive) | f37cb894 |

## Candidate summary.csv rows (not appended)

`make_q3_rows_candidate.py` writes 5 INFORMATION rows for SA_NO3. They use summary.csv's header, CRLF line ends, and
the frame and the flip, with the convention check in the notes. Their source is the RESULT JSON with its md5.

| quantity | value |
|---|---|
| `R_LF_static_LDA_KP_powder` | 0.5259 |
| `R_LF_static_LDA_KP_ratio_T_to_KDP_a` | 0.7514 |
| `R_LF_static_LDA_d11_d12_d15_d24_d26_d31_d32_d33` | −0.2663/0.7553/0.2128/0.1112/0.8782/0.2298/0.1021/0.1074 |
| `d_static_DFPT_LDA_full_mproj_d11_d12_d13_d15_d24_d33` | 0.446296/1.078443/−0.106613/−0.279009/−0.114058/0.180701 pm/V |
| `d_static_IPA_LDA_nbs924_d11_d12_d13_d15_d24_d26_d31_d32_d33_d35` | −1.675838/1.427897/−0.848268/−1.311307/−1.025654/1.228074/−1.214102/−1.116836/1.682273/−1.118852 pm/V |

- Step 1's d36/d14 row has no analogue for point group m, since there is no tetragonal frame. T_max is given in row 2's
  note.
- Verifier fixes (1 Dec 2026) in the generator; no value changed:
  - The G4′(d) clause (notes of rows 1, 3 and 4) said "anaddb Voigt − Cartesian <= 4.9e-07 pm/V". The `:.1e` format
    rounded the bound below the PEAD value it bounds (4.95e-7). It now gives both routes and the limit: "max |diff|
    3.31e-07/4.95e-07 pm/V (full/PEAD), limit 5e-07 pm/V".
  - source_file now names the Pi archive of the msi analysis folder, with the msi path in brackets: "analysis
    /root/sulfa-nlo-archive/msi/q3_analysis_ruling_20261201 (MD5SUMS.msi fdaffc7c) [msi:…/q3_analysis/ruling_20261201]".
    - The default run stops unless that archive is a verified copy: MD5SUMS.msi md5 = fdaffc7c (read on msi), every
      line it lists passes, and its RESULT JSON and `analyse_q3.py` lines equal f8b589f6 and 4332acf5.
    - Tested on scratch copies: an exact rsync copy gives MSI_ARCHIVE_MD5_OK; a copy with one log changed is refused.
  - The new trial differs from the old one (38d7ca04) only in these two strings.
- **The official `RESULT_q3_rows_candidate.csv` is not written yet.** The generator refuses it until two things hold:
  - HEAD holds every file it cites. Three of the 26 are missing from HEAD: this JSON, `analyse_q3.py` and the generator.
  - The msi archive above exists and passes its md5 check.
- The trial `--test` copy (placeholder git_commit bb21def, md5 d9fcabe3) passed `tools/append_rows.py` as a dry run:
  "5 rows OK for append (dry run)". summary.csv was unchanged (c455aa8e, 617 lines).
- Next steps for the lead:
  1. Commit.
  2. Archive the msi folder on the Pi, with md5 checked on both ends (as step 1 did, `msi/lf_step1_analysis_20261129`):
     - `rsync -a msi:/data/runs/validation/lf_chi2_pilot/q3_analysis/ruling_20261201/ /root/sulfa-nlo-archive/msi/q3_analysis_ruling_20261201/`
     - md5 of MD5SUMS.msi must be fdaffc7c on both ends, and each file it lists must pass.
     - A plain `md5sum -c MD5SUMS.msi` in the archive fails on one line, `../repo/validation/lf_chi2_pilot/analyse_q3.py`
       (msi's repo copy). Check that line against the repo's `analyse_q3.py` (4332acf5) instead; the generator does this.
  3. Run `python3 -I validation/lf_chi2_pilot/make_q3_rows_candidate.py`. It writes the official file at the new HEAD
     and checks the archive from step 2.
  4. Run the independent verifier.
  5. Run `tools/append_rows.py … --yes`.
  6. Add the PROGRESS.md rows.
