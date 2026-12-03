# LF χ(2) pilot, step 1, KDP_a: result (29 Nov 2026)

PLAN.md §6.5 pilot, step 1, KDP_a part (DESIGN_step1.md). R_LF = d_DFPT / d_IPA,static. Both sides use LDA
(PseudoDojo NC-SR LDA v0.4, commit ed48f671) with no scissor, on the KDP_a PBE+D3(BJ) geometry, at ecut 42 Ha,
k 6×6×6 Γ and ngfft 96. The analysis ran on msi on 29 Nov 2026, ~02:19–02:24 UTC, at nice 10 with 1 BLAS thread.
Each script took under 1 s.

**Status.** The IPA chain (piserver, 24–27 Nov) and the DFPT side (s2/s5, 20–24 Nov) are complete and archived on the
Pi. Neither analyse_step1.py nor any gate was changed. Anantha's G4 decision (25 Nov, `G4_review_20261124/DECISION.md`)
is applied by a separate script, `apply_g4_mm2_step1.py`. RUN.md §8 asks for an independent verifier before R_LF is
reported. That check has not been done, and results/summary.csv has not been touched.
*(Verifier, 29 Nov: independent recompute from the archived files matches every number here; the small text fixes
are listed in the verifier's report: G10 label, resource notes, frame of the production tensor, row notes; no value
changed.)*

## In short

- **analyse_step1.py verdict, as written:** `FAIL: G4_dfpt_tensor`. Every other gate passes: G1–G3, G5–G9 and G11.
  G10 is reported and lies outside 5 %.
- **Under the G4 decision: PASS.** G4 is recorded as "FAIL as written (full-route mm2-forbidden part 5.8e-4 of the
  largest at 6³ > 1e-4); explained ABINIT usepead-0 artefact; mm2-projected tensor used (allowed components
  unchanged)". The projection changes no allowed component by more than 1.1e-16 pm/V.
- **R_LF(KDP_a)**, nband_sum 440, numerator = full DFPT projected onto mm2:

| quantity | frame | DFPT (pm/V) | IPA static (pm/V) | R_LF |
|---|---|---|---|---|
| d36 | tetragonal (R = −45° about c) | 0.515132 | 0.714728 | **0.7207** |
| d14 = d25 | tetragonal | 0.515132 | 0.698878 | **0.7371** |
| KP powder, (⟨d_par²⟩ ratio)^½ | frame-independent | ⟨d_par²⟩ 0.098257 (pm/V)² | 0.200561 (pm/V)² | **0.6999** (intensity ratio 0.4899) |
| d15 = d113 | Fdd2 (x ∥ a_o, y ∥ b_o, z ∥ c) | 0.609147 | 0.559451 | 1.0888 |
| d31 = d311 | Fdd2 | 0.609147 | 0.587282 | 1.0372 |
| d24 = d223 | Fdd2 | −0.421117 | −0.838305 | 0.5023 |
| d32 = d322 | Fdd2 | −0.421117 | −0.842175 | 0.5000 |
| d33 (5.4 % of the largest DFPT \|d\|, outside R1) | Fdd2 | +0.032907 | −0.227704 | −0.1445 |

- **What this shows.** Local fields lower KDP_a's d36/d14 by 26–28 % and the powder rms d by 30 % (LDA gap, static).
  The effect varies strongly from component to component in the Fdd2 frame. The cause is the polar (ferroelectric)
  part of the tensor, which changes sign between IPA and DFPT (§3).

## 1. Inputs and provenance

| what | where (Pi archive; original machine path) | md5 |
|---|---|---|
| DFPT dry/main/ec48 (249 files) | `/root/sulfa-nlo-archive/lf_step1_KDPa_20261124/runs` (s2 hold snapshot + s5 final snapshot); `MD5SUMS.pi` checked again today: PI_DFPT_ARCHIVE_OK | MD5SUMS.pi cc406937 |
| main 6³ .abo | `…/runs/main/dfpt/step1_k6.abo` (snlo-s5 `/data/runs/validation/lf_chi2_pilot/step1/main/dfpt`) | 62960527 |
| dry 3³ / 4³, ec48 .abo | `…/runs/dry/dfpt/step1_k3.abo`, `step1_k4.abo`, `…/runs/ec48/dfpt/step1_k4_ec48.abo` | edc0dd5a / 6604ac99 / bd853534 |
| IPA chain (265 files) | `/root/sulfa-nlo-archive/piserver/runs/validation/lf_chi2_pilot/step1/ipa/run` (piserver `/data/runs/validation/lf_chi2_pilot/step1/ipa/run`); IPA_SMALL_MD5SUMS without EVK checked again: PULL_IPA_OK | IPA_SMALL_MD5SUMS 5f6c90cd |
| ipa_gs / ipa_nscf_ibz / ipa_a1 .abo | same folder | 3f5a2e1d / f5a0d23b / e090f1a9 |
| nscf_ibzo_GSR.nc, starspread_A1.txt, IPA_CHECK.json | same folder | 0b7daa05 / a9bdc96f / 4dd59561 |
| ChiTotRe nbs440: 113, 223, 311, 322, 333 | `optic_ipa_nbs440_000{1_0001_0003,2_0002_0003,3_0001_0001,3_0002_0002,3_0003_0003}-ChiTotRe.out` | c470b549 / 5b577e2b / a4a47b88 / d73fbfd3 / 5c833732 |
| IPA inputs on piserver | `ipa_gs.abi`, `ipa_nscf_ibz.abi`, `ipa_a1.abi`, `optic_ipa_nbs{440,330,220}.in` = `inputs_step1/MD5SUMS.txt` (all 6 equal) | – |

**On msi** (`/data/runs/validation/lf_chi2_pilot/step1_analysis_20261129/`, a new folder; the 24 Nov folder was left
as it was):
- copies of the repo refs (`--list-refs`), the DFPT runs and the IPA run, each checked by md5 on msi: MSI_REFS_OK,
  MSI_DFPT_COPY_OK, MSI_COPY_OK (514 files);
- `analyse_step1.py` (9f41f842, = MD5SUMS_step1), rc 0;
- `apply_g4_mm2_step1.py` (75fe04b2) with `g4_review.py` (0277cfef), rc 0.

**Outputs** (repo; archive copy in `/root/sulfa-nlo-archive/msi/lf_step1_analysis_20261129/`, MD5SUMS.msi b40db785,
ARCHIVE_MD5_OK):
- `RESULT_step1_KDPa.json` dfa54702 (this replaces e9025ec1 of 24 Nov);
- `RESULT_step1_KDPa_mm2.json` fb2ee3c1;
- logs and md5 lists in `step1_analysis_20261129/`.

The ARM-check records (RUN.md §7, first block: `ARMCHK_VERDICT.json` md5 cd1c6b9c on piserver, verdict PASS,
placement GO by the lead's override) have not yet been pulled to the Pi archive.

## 2. Gates (DESIGN_step1.md §5, as fixed before the runs)

| gate | result | numbers |
|---|---|---|
| G1 psp | PASS | CHECK_LDA04 PASS. All 7 .abo files use the LDA v0.4 H/O/P/K-sp files with pspxc −1012, nelect 80 and ixc −1012. STAGED_MD5_OK is in the dry, main and ec48 logs |
| G2 structure | PASS | Generator selftest passes. spglib gives Fdd2 #43, mm2, 4 operations. All 7 .abo files show #43 with nsym 4. The DFPT input copies match the generated md5. The nkpt per dataset is correct |
| G3 convergence | PASS | Every DFPT dataset reaches its tolerance. ipa_gs: vres2 2.64e-19 < 1e-18 at step 19. NSCF: residm 9.999e-21 ≤ 1e-20 (bands ≤ 440, nbdbuf 44). ipa_a1 completed |
| G4 DFPT tensor | **FAIL as written; decided** | See the table below |
| G5 same density | PASS | E(ipa_gs) = E(main DS1) = −208.60044893136 Ha, difference 0.0 (limit 1e-8 Ha) |
| G6 A1 star spread | PASS | 0.00e+00 Ha (216 k, 46 stars, bands ≤ 440); limit 1e-10 Ha |
| G7 memory | PASS | Dry gate: prediction 7.734 GB × 1.15 ≤ 13.5 GB. Measured 6³ summed peak 7,772,472 kB. No MEMLIMIT stop. For information, IPA A1 (1 rank, piserver; IPA_CHECK.json): summed RSS peak 15,546,224 kB, swap peak 4,355,484 kB, RSS + swap peak 19,264,364 kB (guard 28,000,000 kB); no memkill |
| G8 k, 4³ → 6³ | PASS | d15 −0.112 %, d24 −0.155 % (limit 5 %). ε +0.020/+0.021/+0.019 % (limit 0.5 %) |
| G9 ecut, 42 → 48 Ha at 4³ | PASS | d15 −4.4e-7, d24 −1.26e-5 relative. ε ≤ 3.4e-7 |
| G10 IPA bands (reported) | outside 5 %, so the trend is stated | Largest \|d_IPA\| over components (d24, d24, d32): 0.9064745 / 0.857254 / 0.842175 pm/V at nband_sum 220/330/440. That is −7.09 % from 220 to 440 and −1.76 % from 330 to 440 |
| G11 sign | PASS | d113, d223, d311, d322 have the same signs (components ≥ 10 % of the largest DFPT \|d\|, Fdd2 frame) |

**G4 details:**
- The full route has permutation spread 0. Its mm2-forbidden part (d111, d133 class, d222, d233 class) is
  1.60e-3 / 1.75e-3 / 5.79e-4 / 1.76e-3 of the largest at 3³ / 4³ / 6³ / 4³ at 48 Ha. The limit is 1e-4.
- PEAD: forbidden part ≤ 2.0e-16.
- anaddb Voigt minus Cartesian: ≤ 4.84e-7, within the 5e-7 limit.
- At 6³ the forbidden part is 3.52963e-4 pm/V: 0.058 % of d15, 0.084 % of d24 and 1.07 % of d33.
- The Cartesian operations read from step1_k6.abo are diag(±1, ±1, 1), with off-diagonal terms ≤ 1.6e-16.

**Verdict under the decision.** Step 1 passes (DESIGN_step1 §5 "Pass"). G1–G3, G5–G9 and G11 hold, G4 is recorded as
decided, and G10 is reported. R_LF(KDP_a) becomes the reference for the salt part.

## 3. Reported items

- **R1, per Fdd2 component:** see the table above.
  - The PEAD numerator gives 1.0663 / 1.0158 / 0.4861 / 0.4838 (d15/d31/d24/d32).
  - Band trend at nband_sum 220/330/440:

    | component | 220 | 330 | 440 | 330 → 440 |
    |---|---|---|---|---|
    | d15 | 1.0685 | 1.1125 | 1.0888 | −2.13 % |
    | d31 | 0.9272 | 1.0072 | 1.0372 | +2.98 % |
    | d24 | 0.4646 | 0.4912 | 0.5023 | +2.26 % |
    | d32 | 0.5257 | 0.5215 | 0.5000 | −4.11 % |

- **R2, tetragonal frame and powder:**

  | quantity | 220 | 330 | 440 | 330 → 440 | 220 → 440 |
  |---|---|---|---|---|---|
  | R_LF d36 | 0.7066 | 0.7295 | 0.7207 | −1.20 % | +2.00 % |
  | R_LF d14 | 0.6977 | 0.7334 | 0.7371 | +0.50 % | +5.64 % |
  | R_LF,KP | 0.6854 | 0.6999 | 0.6999 | +0.01 % | +2.13 % |

  - PEAD numerator: d36 0.7024, d14 0.7183, KP 0.6840 (0.9745 × the full-route value for d36 and d14, 0.9772 × for KP).
  - The projection changes R_LF,KP by −1.0e-7 relative and d36/d14 by 0.
- **The polar part changes sign.** In the tetragonal frame the mm2 tensor is d14 = d25 and d36 (the −42m-like part),
  plus a polar part d31 = d32, d15 = d24 and d33.
  - DFPT: d31_t = d15_t = +0.094015 pm/V and d33 = +0.032907 pm/V.
  - IPA: d31_t = −0.127447, d15_t = −0.139427 and d33 = −0.227704 pm/V.
  - So local fields reverse the sign of the polar part. In the Fdd2 frame this is why R_LF is about 1.04–1.09 for
    d15/d31 but about 0.50 for d24/d32: d15_o and d24_o are sums and differences of the −42m and polar parts.
  - The same IPA sign pattern (|d24| > |d15|, d33 < 0) appears in the production PBE IPA tensor at the HSE scissor
    (results/stage3/KDP_a_Fdd2/production/optic_hse_analysis.json, 1064 nm, Fdd2 frame: d15 0.390, d24 −0.592, d31 0.417,
    d32 −0.590, d33 −0.160 pm/V).
  - The DFPT pattern (d15 > |d24|, d33 > 0) appears in Trinquet's LDA DFPT for mp-23959 (R7).
  - So the flip lies between the two methods, not in a parser or frame. All four large Fdd2 components keep their
    sign, which rules out a global convention error, the case G11 guards against.
- **R3, IPA Kleinman ratios at ω → 0:**

  | nband_sum | d15/d31 | d24/d32 |
  |---|---|---|
  | 440 | 0.9526 | 0.9954 |
  | 330 | 0.9053 | 1.0616 |
  | 220 | 0.8677 | 1.1317 |

  - IPA mm2-forbidden part: exactly 0 in all 18 components at nband_sum 440.
- **R4, full − PEAD and PEAD's k trend:**
  - Full − PEAD at 6³: d15 +2.11 %, d24 +3.35 %, d33 −4.78 %.
  - At 4³: +4.84 / +7.73 / −9.10 %. At 3³: +8.75 / +14.15 / −12.72 %.
  - PEAD d15 at 3³ / 4³ / 6³: 0.561890 / 0.581685 / 0.596567 pm/V.
- **R5, LDA against PBE:**
  - LDA ε∞ (DS4, 6³): 2.41622 / 2.44654 / 2.30140. That is +1.17 / +1.17 / +1.73 % against PBE at scissor 0
    (2.38818 / 2.41829 / 2.26223). The off-diagonal terms are 0.
  - LDA gap from the NSCF (46 IBZ k): 5.4931 eV fundamental, 5.5235 eV smallest direct. The PBE ABINIT k_opt gap is
    5.7615 eV.
- **R6, R1_LDA = (ε_IPA(ω1) − 1)/(ε_DFPT − 1):**
  - LDA: 1.1575 / 1.1802 / 1.1789. PBE at scissor 0: 1.1411 / 1.1652 / 1.1621.
  - Difference: +1.44 / +1.29 / +1.44 %. None is above 3 %, so no LDA → PBE transfer limit is stated.
- **R7, context (Trinquet mp-23959):**
  - LDA v0.3, 44 Ha, MP cell: d15 = d31 = 0.4773, d24 = d32 = −0.3486, d33 = 0.0475 pm/V; ε∞ 2.2346 / 2.3004 / 2.2638.
  - Their geometry, pseudopotentials and probably their a/b labels differ from ours.
- **R8, gap dependence:** only linear evidence is available.
  - R1 (PBE, KDP_a) changes by −0.63 / −0.89 / −0.78 % from scissor 0 to the NC HSE scissor (0.0665493 Ha).
  - Step 1 measures R_LF at the LDA gap only.

## 4. Candidate summary.csv rows (not appended)

`RESULT_step1_rows_candidate.csv` (md5 80b862e2; 53a43e96 before the verifier's note fixes) holds 5 INFORMATION rows
for KDP_a_Fdd2. It was written by `make_step1_rows_candidate.py` (b5ae8e5c; 843c657e before) from the two JSON files. It uses summary.csv's header and column order, CRLF
line ends and git_commit ded8471.

| quantity | value |
|---|---|
| `R_LF_static_LDA_d36_d14` | 0.7207/0.7371 |
| `R_LF_static_LDA_KP_powder` | 0.6999 |
| `R_LF_static_LDA_d15_d31_d24_d32` | 1.0888/1.0372/0.5023/0.5000 |
| `d_static_DFPT_LDA_full_mm2proj_d15_d24_d33` | 0.609147/−0.421117/0.032907 pm/V |
| `d_static_IPA_LDA_nbs440_d15_d31_d24_d32_d33` | 0.559451/0.587282/−0.838305/−0.842175/−0.227704 pm/V |

- Each row states its frame, the projection note (DECISION.md) and the G10 band trend.
- DESIGN_step1 §5 says these are information rows that the lead adds, not go/no-go numbers.
- Append them only after the independent verifier (RUN.md §8).

## 5. What comes next: the Q3 salt part

**The plan:**
- DESIGN_step1 §5 and §8; DESIGN.md §4.3; PLAN §6.5; PLAN_quality 2.3; reports/resume_2026-11-24/PLAN.md §1.1 and §2.
- With R_LF(KDP_a) in hand, the salt part gets its own design, verified before any run.
- PLAN §6.5's test is R_LF(salt)/R_LF(KDP): if it differs from 1 by more than ~20 %, ratios to KDP do not cancel
  local fields, and the full §6.5 set (menu 3.2) is worth asking for.

**The salt:** SA_NO3 (menu 2.3; T2 passed).
- Cc, point group m.
- 48 atoms, nelect 168, nocc 84.
- k_optics 5×5×4, nband_sum 924 (converged), 1020 bands in the NSCF.

**What it needs:**
1. A design document (step 1, salt part) with acceptance fixed before any run, and an independent verify. From the G4
   decision and VERIFY.md §6 item 4:
   - project the full route onto point group m and report the forbidden part from the start (no 1e-4 gate on the full
     route);
   - drop the permutation clause, which is vacuous;
   - gate PEAD on point-group invariance of the 27 reduced elements.
2. PseudoDojo LDA v0.4 C, N and S psp8 files at ed48f671 (D11), fetched with the same fatal checks as
   `fetch_lda04.sh`. H and O are already in `psp/ONCVPSP-LDA-PDv0.4_ed48f67/`.
3. A `--system SA_NO3` mode in `make_step1_inputs.py`: the structure block from SA_NO3's production inputs, with only
   the psp folder and ixc −1012 changed.
4. Compute, from DESIGN_step1 §8 (estimates):
   - the DFPT side is > 200 core-h and > 40 GB disk;
   - the band-converged IPA chain needs a whole 32-vCPU-class machine, because A1's memory per rank grows with
     nband² × nk;
   - neither piserver nor msi can take it (the KDP_a NSCF alone took 62.0 h on piserver; msi has 7 GiB);
   - the resume plan places it on a 32-vCPU GCP slot from gcp-skdt-1's leftover, if room ≥ the salt part's high
     estimate (PLAN_quality 2.3).
5. A choice of comparison metric for the ~20 % test (question 2 below). KDP_a's per-component R_LF ranges from 0.50 to
   1.09, so a per-component ratio is not one number, and SA_NO3 (m) shares no component set with KDP (mm2).

## 6. Open questions

> **Ruling R3 (Anantha, 29 Nov 2026, `reports/decisions/2026-11-29_DECISIONS.md`):** questions 1 and 2 are decided as recommended: G11 is kept as implemented, with the sign flips (d33, tetragonal d31_t / d15_t) stated beside R_LF; the salt-part reference is R_LF,KP = 0.6999 (powder), the ~20 % test is on the d ratio (not the intensity), and d36/d14 (0.7207/0.7371) are shown beside it. The five candidate rows carry these labels (note added by the independent verifier, 29 Nov).

1. **For Anantha: G11 scope.**
   - G11 as implemented checks components ≥ 10 % of the largest DFPT |d| in the Fdd2 frame, and it passes.
   - d33 is 27 % of the largest IPA |d| and 5.4 % of the largest DFPT |d|, and it has opposite signs on the two sides.
   - The tetragonal-frame polar part (d31_t = d15_t, 18 % of the DFPT d36) also flips sign.
   - My reading: this is a physical local-field effect on a small polar part, not a convention error, since all four
     large components agree and the sign patterns match production IPA and Trinquet's DFPT.
   - Recommendation: keep G11 as implemented and state the flip beside R_LF. Changing how G11 is read after seeing the
     results is his decision (DESIGN_step1 §6 item 2).
2. **For Anantha (or the lead, if he sees it as a design detail): which R_LF is the salt-part reference?**
   - Recommendation: R_LF,KP (0.6999), because it does not depend on the frame and it matches the go/no-go powder
     metric.
   - Show d36/d14 (0.7207/0.7371) beside it.
3. **For the lead:**
   - run the independent verifier (RUN.md §8);
   - then decide on appending the 5 rows;
   - add the PROGRESS.md rows (RUN.md §9);
   - commit;
   - pull the ARM-check records (RUN.md §7, first block).
4. **For the lead: the piserver WFK files** (`a1o_WFK` ~27.9 GB, `nscf_ibzo_WFK`, `gso_WFK`, armchk runF/runI).
   - The archive check and this analysis are now done.
   - Deleting them by named patterns (D11) is the lead's decision. Nothing was deleted.
5. **Bearing on go/no-go Q1:**
   - R_LF(KDP_a) alone does not change the SA_NO3/KDP powder ratio (6.0×). Only R_LF(SA_NO3)/R_LF(KDP_a) would.
   - As evidence for "IPA overestimates", the KDP_a figure is a local-field reduction of 30 % in rms d, i.e. 51 % in
     powder intensity.
