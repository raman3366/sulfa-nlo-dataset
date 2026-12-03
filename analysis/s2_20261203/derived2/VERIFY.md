# VERIFY: S2 track derived2 (independent verifier, 3 Dec 2026)

**Verdict: READY-WITH-FIXES.** All 36 candidate values reproduce exactly from the primary sources. No value is wrong.
One row's name and its readings in the README, budget_map.md and the note of row #2 give the scissor effect on T the
wrong sign (fix F-1). The other items are minor notes.

## What was checked, and how

- **Source md5.** All 33 files cited by the builder (optic analysis JSONs, scissor_nc.json files, the Q3 / step-1
  RESULT JSONs, san_powder_benchmark.json, kdpb_benchmarks.json, compare_SA_H2PO4_k.json, the lf/shg/literature track
  JSONs, optics_tools.py, GONOGO_TABLE.md, the lf README) match their pinned md5 in the repository. summary.csv has
  1099 lines, md5 ee8449aa. The inputs used are tracked and unmodified at HEAD d4536bd.
- **Generators.**
  - `python3 -I make_rows.py --check` on the Pi printed "check OK". candidate_rows.csv (64a1879d), the map and the
    README row table were unchanged.
  - The builder's `compute_derived2.py --check` was run on piserver in a mirror I staged myself
    (`/data/work/s2_20261203/verify_derived2/mirror`, 36 files, md5 equal on both ends). It reproduced
    derived2_values.json byte for byte.
  - The builder's piserver copies of derived2_values.json and independent_check.json have the same md5 as the repo
    copies (34b2ef75, d6f18f37).
- **Own recomputation.** `analysis/s2_20261203/verify_derived2/verify_derived2.py` (md5 f2273f3e) uses the standard
  library only and imports neither the builder's code nor optics_tools.py. It ran on piserver; the output
  verify_out.json (f695e7aa) was pulled back with md5 equal on both ends.
  - <d_par^2> is computed two ways that must agree to 1e-12 relative for all 17 optic tensors: direct numerical
    integration over the sphere (Gauss-Legendre 10 x 24 phi, exact for the degree-6 integrand), and the pairing
    formula.
  - The Kleinman l = 1 / l = 3 split is done by explicit projection: |D3| is the norm of D - D1, not a difference of
    squares.
  - The Zhang |D|^2 is also checked against the closed form d11^2 + 3(d12^2 + d13^2 + d15^2 + d24^2) + d33^2.
  - Each optic JSON's scissor is checked against its scissor_nc.json, and each shift is -/+0.3000 eV within 3e-6 eV.
    nband_sum, point group, route (R+AR)/2, do_antiresonant .FALSE., optic 10.8.3 and lambda = 1064.000 nm are checked
    too.
- **Rounding.** Every value was rounded once, both half-up and half-even.
  - Result: **36/36 strings equal the candidates, under both rules, with no near-tie.**
- **Candidate file.**
  - The header equals summary.csv line 1. The file is ASCII with CRLF only. Every row carries date 2026-12-03 and
    PENDING_COMMIT.
  - Every (system, quantity) is unique. None is in summary.csv L2-L1099, in `analysis/s2_20261203/inputs/` or in
    `literature2/` candidate_rows.csv.
- **Literature inputs.**
  - The six Zhang components were re-read in the Europe PMC full text
    (`analysis/s2_20261202/literature/verify_sources/epmc_zhang2026/fulltext.xml`): "-1.87, 0.66, -0.08, 0.14, -0.72
    and -0.07 pm V-1" for d11, d12, d13, d15, d24, d33 at 1064 nm. This equals L1082-L1087.
  - The measured value "2.5 times that of KDP" at 150-200 um equals L188.

## Values (full precision from my code, then the row value)

| # | quantity (short) | verifier full precision | row |
|---|---|---|---|
| 1 | T^2 | 0.564537 | 0.5645 |
| 2 | T^2-scaled powder estimate vs KDP_a | 3.386932 | 3.39 |
| 3 | estimate / measured | 1.354773 | 1.35 |
| 4 | IPA powder vs KDP_a / measured | 2.399796 | 2.40 |
| 5 | IPA powder vs KDP_b / measured | 2.552300 | 2.55 |
| 6 | R7 difference (xx/yy/zz) | -3.331175 / -3.672188 / -2.903448 | -3.33/-3.67/-2.90 |
| 7-11 | Zhang <d_par^2>, d_eff,rms, \|D1\|, \|D3\|, \|D1\|/\|D3\| | 0.546954, 0.739564, 1.118910, 2.278122, 0.491155 | 0.54695, 0.7396, 1.1189, 2.2781, 0.491 |
| 12 | ours \|D1\|/\|D3\| | 0.265645 | 0.266 |
| 13-15 | Zhang/ours: powder, vector, septor | 1.465398, 1.840382, 0.995385 | 1.465, 1.840, 0.995 |
| 16-18 | against our first/second-member variants | 1.536249/1.412754, 2.411410/1.643836, 0.973431/1.003508 | as rows |
| 19-30 | like-for-like +/-0.3 eV (12 rows) | e.g. SA_NO3 vs KDP_a max\|d\|/d36 +3.873375/-3.714477, powder +11.942452/-9.657326; SA_ClO4 vs KDP_b powder -6.131835/+9.960509 | all 12 as rows |
| 31, 32 | KDP model spread | -4.269017, +6.354859 | -4.27, 6.35 |
| 33 | max \|QE - ABINIT\| | 1.219897 (KDP_b_ice) | 1.22 |
| 34 | SA_H2PO4 route-R d31 k-mesh change | 14.632381 | 14.63 |
| 35, 36 | SA_H2PO4 powder band steps | 3.343767, 3.478443 | 3.34, 3.48 |

The values in the notes were also recomputed, and every one matches at its printed precision:
- the input-rounding ranges: Zhang <d_par^2> 0.54085-0.55314, ratios 1.449-1.482 / 1.815-1.866 / 0.988-1.002;
- the variant estimates 3.200 / 3.576 / 3.377;
- t = (-1.29, 0, -0.65);
- our Kleinman variants 0.198 / 0.300;
- the ratio triples r(-0.3/0/+0.3) of rows #19-#30;
- the per-system QE - ABINIT points (rows give 0.97 / -1.22 / -0.83 / -0.24 / +0.87 / +0.29; the map's full-precision
  SA_ClO4 -0.23 differs only by the 2-decimal rounding of L305 / L809);
- the band ratios 2.262683 / 2.259530 / 2.340959;
- the k-mesh component changes (d24 +4.42 %, the largest of the others above 10 % of max).

Cross-checks against printed numbers all hold:
- L619 note (T^2 0.5645; R7 triple);
- L187 note (2.40);
- GONOGO_TABLE.md lines 63/64 (2.40 and 2.55 x measured) and line 71 (0.490);
- L189 note (6.716 / 5.999 / 5.420), L195 note (2.157 / 2.126 / 2.102, +1.5/-1.1 %), L203 note (7.167 / 5.755),
  L204 note (2.376 / 2.206), L205 note (2.065 / 2.016);
- L67 note (+14.6 %, 17 % of max);
- the L845 note and the lf README (1.22 points).

**No difference beyond rounding.** The L192 note prints the like-for-like pair in the reverse order, as the builder
reports.

## Required fix

**F-1. Row #6 `R_LF_static_LDA_KP_ratio_T_indicative_scissor_change_xx_yy_zz`: the name and its readings give the
scissor effect on T the wrong sign.**

Facts:
- The value is the difference of the relative changes of R1 = (eps_IPA(w1) - 1)/(eps_DFPT - 1). That is IPA over
  local-field, the inverse of a linear R_LF (RESULT_q3 R7 statement; DESIGN.md section 4 defines it the same way).
- R1 falls at the HSE scissor, by -3.96 % for SA_NO3 and -0.63 % for KDP_a (xx). So the linear local-field reduction
  weakens, and more in SA_NO3 than in KDP_a.
- The linear analogue of T, (1/R1)_SA / (1/R1)_KDP, therefore **rises**, by +3.47 / +3.85 / +3.01 % per axis label.
  This is my arithmetic from the same RESULT_q3 fields; it is in verify_out.json and is not a row.
- RESULT_q3 and DESIGN_Q3 use the ~3 % as the magnitude of an "indicative bound on T" ("the salt's scissor-0 R_LF
  carries a few % more gap uncertainty"). The L619 note calls it "indicative gap bound on T".

The problem: the row name ("T_indicative_scissor_change", with negative values) and these three texts read it as T
falling by 3-4 %:
- README Findings, item 1: "The R7 linear evidence puts the scissor effect on T at about -3 to -4 % per axis label";
- budget_map.md entry 6(c), "the indicative scissor change of T";
- the README Formulas line "R7 indicative change of T".

If the linear evidence transfers at all, it points the other way: T, and so T^2 and the estimate of row #2, would be
larger at the HSE scissor.

Fix:
- Rename the row, for example to `R_LF_static_LDA_KP_ratio_T_indicative_gap_bound_R1_xx_yy_zz` (the L619 wording),
  keeping the value.
- Its note must say that:
  - R1 is IPA over local-field;
  - the negative sign is the sign of the R1 difference, not the direction of T;
  - the magnitude (~3 %) is the indicative bound.
- Correct the README Findings and Formulas lines, budget_map.md entry 6, and the pointer in assumption (1) of row #2's
  note.
- If the text is to state the direction (+3.0 to +3.8 % in the linear analogue), that number needs its own row (pure
  arithmetic on RESULT_q3 R7 fields).

## Minor notes (no change required)

1. **Item 2, the README's "the conclusion does not depend on how Kleinman pairs are matched".** The two member-split
   variants alone cannot show this: if Zhang printed the first members of a non-Kleinman tensor in an unknown in-plane
   frame, their full-tensor invariants are not determined by six numbers. The rows' notes state the assumption
   correctly.
   - My information check (`verify_derived2/frame_scan_check.py`, md5 6ef60879, piserver; frame_scan_out.json
     fd3dd128) supports the conclusion without the Kleinman assumption.
     - Our largest |d_par(n)| over all directions is 1.499 pm/V, along (0.892, 0, 0.453) in the ac plane. Since
       d11' = d_par(new x) in any frame, no rotation, axis-sense or absolute-structure change of our tensor can give
       |d11| = 1.87.
     - The best rotation about b misses Zhang's six printed components by at least 0.68 pm/V (max |dev|), and by 0.68
       even with one free uniform factor.
   - If the paper wants the frame-only statement free of the completion assumption, the max |d_par| (1.499 pm/V) needs
     a row. Owner question 2's proposed sentence should carry the completion assumption, or rest on that row.
2. **The T^2-scaled estimate (#2).** T is static, but P_IPA is taken at 1064 nm, as the measurement is. The static-point
   variant (L187 note: lowest-omega ratio 5.02 x T^2, about 2.84) is not listed among the note's variants. Adding it
   would make assumption (1) concrete. Under F-1, the linear evidence would raise the estimate if it transfers.
3. **Rows #19-#30 level_of_theory.** It says "|d36| of KDP"; the code (as L625) uses |Re d36_t|. The difference is
   about 1e-4 relative and changes no rounding. Writing |Re d36_t| as L625 does would be exact.
4. **Row #33.** Its unit is "%" for percentage points; no summary.csv row has a points unit, and the level_of_theory
   explains it. It and rows #31/#32 are filed under system KDP_b_ice; L149 is a precedent for system "all" on
   cross-system rows. This is the lead's choice.
5. **Row #32's note.** It gives <d_par^2> 0.062213 / 0.058496 "(d_eff,rms rows L633, L634)". These are the squares of
   those rows, as their notes state; saying "squares of" would read better.
6. **Row #34 (route R).** The note could add that route-R absolute d carry the L149 normalisation, and that only the
   relative change between the two k meshes is used.
7. **Decision documents.** These are cited by path without md5, which is the builder's stated deviation. Precedent rows
   L625+ cite S2_start.md with md5 bb411a5f, and the file has since changed. Acceptable as stated.
8. **Optional for the band entry.** The SA_H2PO4 powder ratio beyond 1012 bands (the nb14 EVK, 1012 -> 1288, where L242
   gives max|d| -1.04 %) is not a row. It would complement #35/#36 if the budget table prints a "beyond production"
   step.

## Deliverables against the task list

- **Item 1.** Done: T^2, the estimate labelled ESTIMATE with its four assumptions, the ratio to the measurement, and
  the IPA over measured for both models. The optB88 variant and the KDP_b T are not made, with reasons; this is
  acceptable.
- **Item 2.** Done: the L694-L696 invariants for Zhang, the ratios, and the member variants. The completion assumption
  and its reason are stated (point group m, y || b). The README states plainly that "so the protocol is the likely
  cause" is not tested.
- **Item 3.**
  - budget_map.md covers all seven entries. Every L-number cited was checked against summary.csv; system, quantity and
    values match: L189, L195, L330, L190, L202, L74, L778-L782, L353, L548, L191, L196, L322, L241, L242, L192, L680,
    L679, L787-L795, L783-L786, L57, L68, L60, L67, L59, L63, L61, L848-L853, L150-L153, L161, L162, L878-L889,
    L796-L843, L844-L847, L305, L311, L618-L620, L520, L625-L634, L186, L175, L329, L690, L691, L583, L603.
  - The Gamma-only Delta_HSE entry has no number, with its reason (D-11).
- **Item 4.** Decided against, with reasons; acceptable.
- **Owner questions.** Present. Question 2 should be updated as in minor note 1.

## Files written by the verifier

- `analysis/s2_20261203/verify_derived2/verify_derived2.py` (f2273f3e), `verify_out.json` (f695e7aa)
- `analysis/s2_20261203/verify_derived2/frame_scan_check.py` (6ef60879), `frame_scan_out.json` (fd3dd128)
- `analysis/s2_20261203/derived2/VERIFY.md` (this file)
- piserver work folder: `/data/work/s2_20261203/verify_derived2/` (mirror and outputs; left in place)
