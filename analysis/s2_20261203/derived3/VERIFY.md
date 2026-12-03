# VERIFY: S2 track derived3 (independent verifier, 3 Dec 2026)

**Verdict: READY-WITH-FIXES.** All 50 candidate values reproduce exactly from the primary sources, under both half-up
and half-even rounding. No value is wrong. Two text fixes are needed before the rows are appended:

- **F-1:** the reading of the "Kurtz–Perry" coefficient set in the notes of rows 21–34 and in README §7.2 / §9.1 is
  wrong.
- **F-2:** the extrapolation rule printed for the AlP optic rows 11–15 does not match the one used; row 12's third
  decimal depends on it.

The other items are minor notes. Nothing outside `derived3/VERIFY.md` and `analysis/s2_20261203/verify_derived3/` was
written. summary.csv was not touched, and nothing was committed.

## What was checked, and how

- **Source md5.** All files cited by the builder match their pins. summary.csv has 1333 lines, md5 42d4c4f7. The
  inputs are tracked and unmodified at HEAD.
  - `validation/optic_antiresonant/normalisation/RESULT.md` is 18427461. Its entry in that folder's MD5SUMS.txt is
    0c1e40e3, because the file was edited in be31188 (as the builder states).
  - norm_summary.json matches its MD5SUMS entry. All 72 raw AlP files that I parsed match runs/MD5SUMS.txt.
- **Generators.**
  - `python3 -I make_rows.py --check` on the Pi printed "check OK". candidate_rows.csv (202e0f85), the map and the
    README table were unchanged.
  - I staged my own mirror on piserver from the Pi repo: `/data/work/s2_20261203/verify_derived3/mirror`, 102 files,
    md5 equal on both ends (manifest `verify_derived3/staged.md5`). In it, `compute_derived3.py --check` reproduced
    derived3_values.json byte for byte (6e9c4f8d).
  - The builder's `independent_check.py` re-run gives 225/225 PASS. Its JSON differs from the repo copy only in the
    values-file path label.
  - The builder's piserver `staged.md5` still lists the pre-edit md5 of compute_derived3.py (3cde5e46) and
    independent_check.py (9c25c93b). The mirror copies equal the repo (831b0507, e5d80c5b), so this has no effect.
- **Own recomputation.** `verify_derived3/verify_derived3.py` (md5 a85977ed) uses numpy and scipy. It imports neither
  the builder's code nor optics_tools.py. It ran on piserver; `verify_out.json` (8370fb5a) was pulled back with md5
  equal on both ends. 83/83 internal checks pass.
  - **Powder averages.** Explicit isotropic 6th- and 4th-rank tensors from the 15 / 3 pairings give exact values. A
    seeded Monte Carlo over random orthonormal (field, transverse) pairs agrees to < 5e-3. It confirms that
    ⟨d⊥²⟩ = (⟨|P|²⟩ − ⟨d∥²⟩)/2 per transverse direction.
  - **Parallel rows of record reproduced:** L694, L187, L203, L629–L632, L633–L637, L618, L520, L619, L1119, L1120 and
    L166, plus the L621 / L622 / L522 / L523 / L642 components.
  - **Q3 R8 fields.** They use the 40,000-direction Fibonacci average. The exact T differs from it by 3e-8 relative
    (0.75135650 against 0.75135652). No row is affected.
  - **AlP.** abinit DS4 / DS7 / DS8, anaddb, ChiTotRe (nlinopt), ChiSHGTotRe (nonlin2 .TRUE. / .FALSE.) and linopt
    Re ε are parsed for all 10 runs. Every optic input was checked for nband_sum, do_antiresonant and scissor 0.
  - **M11.** Γ blocks are parsed by regex: PBE at l. 536, final HSE06 at l. 1274 (before "EXX self-consistency
    reached", l. 1321). Δ_HSE 1.6259 and the gaps 3.7146 / 5.3405 eV equal L153 and scissor_nc.json. The A6 §7
    top-10 / bottom-10 spreads 0.443 / 0.246 eV are reproduced.
  - **M9.** 300,000 Fibonacci directions plus Nelder–Mead. The tangential gradient at the optimum is ≤ 5e-8. L1156
    (SA_NO3 1.4992) is reproduced. The SA_ClO4 optimum is the 2-fold image of the builder's direction, with the same
    value.
  - **M5.** Kleinman sets are rebuilt by grouping the computed components by index multiset. L175, L186, L245, L329,
    L690 and L691 are reproduced.
- **Candidate file.**
  - The header equals summary.csv line 1. The file is ASCII, with CRLF only (51 line ends) and no empty field.
  - Every row carries date 2026-12-03 and PENDING_COMMIT.
  - The 50 (system, quantity) pairs are unique. None is in summary.csv, nor in the derived2, inputs, literature2,
    literature3 or protocol candidate files.
  - The protocol track holds `all|protocol_lf_pilot_T_minus_1_limit` (20 %), so not duplicating it is correct.
- **Literature (rows 17–19).** I re-fetched the three arXiv preprints with a generic client. Their md5 equal
  lit_anchor.json: 2fd017e2, 0da34f74, 88957202.
  - Dal Corso Table I: "AlP 10.19 (10.33) 3.5 (3.6) 8.2 (7.5) 39 (—)", 28 special k-points.
  - Veithen Table I, AlP: 21 (present), 19 (Ref. 9 = Dal Corso), 19 (finite fields) and 21 (SOS). The text gives
    16×16×16 k, 10 hartree and Troullier–Martins.
  - Cheng SI page 25: Eq. (10) and Eq. (11) as recorded.

## Values (my full precision, then the row)

| # | short | verifier | row |
|---|---|---|---|
| 1 | max\|d_DFPT\|/max\|d_IPA\| (d12 / d33) | 0.641063 | 0.6411 |
| 2 | factor on max\|d\|/d36 | 0.889453 | 0.8895 |
| 3 | T d12 / d26 | 1.047907 / 1.218414 | 1.0479/1.2184 |
| 4 | T matched | 0.751356 / 0.730352 / 0.772013 | 0.7514/0.7304/0.7720 |
| 5–6 | T PEAD; \|T − 1\| | 0.750239; 0.248644 | 0.7502; 0.2486 |
| 7–8 | static powder ratio; × T² | 5.022436; 2.835349 | 5.022; 2.835 |
| 9–10 | AlP d14 full / PEAD | 20.781067 / 19.825471 | 20.78 / 19.83 |
| 11–13 | R/DFPT, (R+AR)/DFPT, (R+AR)/R | 1.148001, 2.296424, 1.9999996 | 1.148, 2.296, 2.000 |
| 14–15 | ranges over 10 runs | 1.095249–1.205045; 2.190506–2.410097 | 1.095/1.205; 2.191/2.410 |
| 16 | (ε − 1) IPA/DFPT | 1.105057 | 1.105 |
| 20 | anchors | 1.065696 / 0.989575 | 1.066/0.990 |
| 21–25 | ⟨d∥²⟩ + ⟨d⊥²⟩ | 0.574357, 0.224266, 0.018983, 0.098532, 0.097500 | as rows |
| 26–31 | total-power ratios | 5.829139, 5.890818, 2.276072, 2.300156, 0.192655, 0.194694 | as rows |
| 32–34 | pilot R_tot, T_tot | 0.488111, 0.711336, 0.686189 | 0.4881, 0.7113, 0.6862 |
| 35–39 | Kleinman / max\|d\| (%) | 16.672, 23.805, 26.375, 5.113, 2.526 | 16.7, 23.8, 26.4, 5.1, 2.5 |
| 40–41 | max\|d∥\| | 1.095838, 0.241593 | 1.0958, 0.2416 |
| 42–45 | M11 (eV) | 0.2458/0.1003; −0.2996 (82→87)/+0.0465 (83→86); 0.3785/0.1003; −0.4323 (79→87)/+0.0465 | as rows |
| 46–48 | R1 LDA, PBE, diff (%) | 1.361644/1.349737/1.349816; 1.355060/1.341669/1.341270; +0.4859/+0.6014/+0.6372 | as rows |
| 49–50 | KDP_a d36_t/d14_t DFPT, IPA | 0.515132/0.515132; 0.714728/0.698878 | as rows |

Every figure in the notes that I recomputed matches, apart from those listed under F-1 and minor note 2. These include:

- the M1 variants: 0.8623 / 0.8890, PEAD 0.8899 / 0.8626 / 0.8894, d11 side 0.8929, and the band trend 0.6290 / 0.6282;
- the M5 per-set percentages;
- the M11 band lists, shifts and window edges: nearest band 0.0232 eV from a 0.5 eV edge, ≥ 0.02 as claimed;
- the AlP band and k trends;
- the d∥ directions (up to sign, or the 2-fold image).

Nearest rounding tie: row 15, minimum 2.190506 (0.006 of a last-digit unit). It is robust: the first-row variant,
2.190616, also gives 2.191.

## Fixes required

**F-1. The coefficient set printed as Kurtz–Perry: wrong reading, frame-dependent numbers in the notes** (rows 21–34
notes; README §7 point 2 and §9 question 1; `lit_anchor.json` "reading_of_the_cyclic_sum").

- **The reading.** Cheng Eq. (10), as printed (SI p. 25) and as quoted in lit_anchor.json "terms", sums the 13/105
  cross term over "abc, cyclic", i.e. three terms. The builder instead sums over all six orderings of distinct
  (a, b, c), to match Cheng's own mm2 Eq. (11) (26/105).
- **Six orderings: not an orientation average.** Read that way, the expression is not rotation-invariant
  (`verify_derived3/kp_set_test.py`, e3eb0368: up to 17 % change under random rotations).
  - Over 20,000 random frames (`kp_set_frames.py`, 76cb4ddc): SA_NO3 0.600–0.799, KDP_a 0.102–0.135 and KDP_b
    0.101–0.134 (pm/V)².
  - So the Cheng-set numbers in the notes are artefacts of the calculation frame: 0.695547, 0.280063, 0.020388,
    0.102536, 0.121866; the ratios 6.7835 / 5.7075 / 2.7314 / 2.2981 / 0.1988 / 0.1673; R_LF 0.4630 / 0.7122; T 0.6501.
- **Cyclic sum (as printed): an exact combination.** Read literally, the set is rotation-invariant. It equals exactly
  (11/12)⟨d∥²⟩ + (7/4)⟨d⊥²⟩ of the Kleinman-symmetrised tensor (residual 1e-15 on 200 random tensors). Checks: lone
  d33 gives 19/105, a lone d14-type tensor 5/7, a lone d31-type tensor 44/105.
  - README §7.2's sentence "No combination a·⟨d∥²⟩ + b·⟨d⊥²⟩ reproduces the set" is therefore wrong.
  - Under the literal reading the salt/KDP_a ratios are 5.829 / 2.277 / 0.177, which is +0.006 / +0.034 / −8.3 % from
    the total-power rows 26 / 28 / 30.
  - Against KDP_b they are 5.791 / 2.262 / 0.175, which is −1.7 / −1.7 / −9.9 % from rows 27 / 29 / 31.
  - Cheng's mm2 Eq. (11) (26/105) is inconsistent with their Eq. (10).
- **Fix.**
  - In the notes of rows 21–34, remove the six-ordering Cheng-set numbers, or label them frame-dependent and give the
    cyclic values.
  - Rewrite README §7.2 and §9 question 1 with the facts above. The owner question becomes: longitudinal, ∥ + ⊥, or
    the literal KP set (11/12, 7/4). For SA_NO3 / SA_H2PO4 against KDP_a, the last two agree to 0.04 %.
  - Correct lit_anchor.json's "reading_of_the_cyclic_sum" (it is a builder file, so this is the builder's change).
  - Row values are unaffected.

**F-2. AlP extrapolation rule (rows 11–15, level_of_theory "R linearly extrapolated to omega = 0 from the first two
grid rows (R+AR is even in omega)"; README §4 M3).**

- **The rule used.** The R+AR values (e.g. 47.7222 pm/V) are also linearly extrapolated: norm_summary.json chi_w0, as
  in RESULT.md §5's table.
- **What the printed wording gives.** The wording implies R+AR taken at the first grid row (RESULT.md §4: "first row
  = static"). That gives row 12 = 2.296586, which rounds to **2.297**, not 2.296. The even-function estimate
  (4χ(ω1) − χ(2ω1))/3 gives 2.296532, which also rounds to 2.297.
- **Fix.** State that both R and R+AR are linearly extrapolated from the first two grid rows, and give the first-row
  value 2.2966 in row 12's note. Rows 13 (2.000) and 15 (2.191/2.410) are unchanged under either rule. L149 prints 2.30.

## Minor notes (no change required)

1. **"Total power" = ⟨d∥²⟩ + ⟨d⊥²⟩ is a forward-detection, no-analyser model.** The quantity names say par_plus_perp,
   and the LOT defines it.
   - The dipole-integrated power ⟨|P|²⟩ = ⟨d∥²⟩ + 2⟨d⊥²⟩ would give NO3 / H2PO4 / ClO4 against KDP_a 5.751 / 2.246 /
     0.173 (against KDP_b 5.681 / 2.219 / 0.171). These are not rows; the owner may want this option named in
     question 1.
2. **Row 1's note says "d33 0.9432", the modulus at 1064 nm.** L180's note prints "d33 0.9431", which is Re. Both are
   right for their definitions.
3. **M11 LOT line numbers 534 / 1272** are the "End of self-consistent calculation" lines. The eigenvalue headers are
   l. 536 / 1274.
4. **T in the notes.** Rows 4 / 6 quote T = 0.751357 (the Fibonacci field of record). Row 34 quotes 0.751356 (the
   exact average). Both are right; the row values are not affected.
5. **New system label `AlP_zincblende`** (no precedent; test system, not a paper system).
6. **Row 19's note, "19.5 as rounded in Veithen's table":** half-up would give 20. Veithen presumably rounded the
   unrounded Dal Corso value. This is cosmetic.
7. **The builder's owner questions 2 and 3 stand.**
   - Q2: 2.835 at 3 decimals against L1120 at 2.
   - Q3: the preprint-only literature anchors, now re-read and md5-matched.

## Files (verifier)

`analysis/s2_20261203/verify_derived3/`:

- `verify_derived3.py` (a85977ed) → `verify_out.json` (8370fb5a)
- `kp_set_test.py` (e3eb0368) → `kp_set_test_out.json` (9afb240f)
- `kp_set_frames.py` (76cb4ddc) → `kp_set_frames_out.json` (f00ec18c)
- `staged.md5` (102 files, both ends OK)

All ran on piserver (`/data/work/s2_20261203/verify_derived3/`).
