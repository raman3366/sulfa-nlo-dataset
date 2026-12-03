# S2 track derived2: T^2, Zhang 2026 invariants, error-budget rows (3 Dec 2026; fixes after VERIFY.md the same day)

Candidate rows for `results/summary.csv`. They come from post-processing of archived files and existing summary.csv
rows only; there is no new DFT or other compute (owner rule: "use only numbers that are rows in results/summary.csv; no
new compute unless I ask"). Nothing here is appended or committed. The lead appends with `tools/append_rows.py` after
review, and stamps the commit with `make_rows.py --commit HASH`.

The independent verifier's report is `VERIFY.md` (READY-WITH-FIXES, one required fix F-1 and eight minor notes). What
was changed in response is in "Fixes after VERIFY.md" below. Rows #1-#36 keep their numbers and values; row #6 has a new
name. Rows #37-#39 are new and were appended at the end so that the verifier's #-numbers stay valid.

## Scope

| Item (task) | Rows | What |
|---|---|---|
| 1. T^2 and the T^2-scaled SA_NO3 powder ratio | 7 (#1-#6, #37) | T^2. The T^2-scaled IPA powder ratio vs KDP_a, labelled an estimate. Its ratio to the measured 2.5 x KDP, and the IPA ratios over the measurement vs KDP_a and vs KDP_b (these were printed in GONOGO_TABLE.md and the L187 note but were not rows). The R7 indicative gap bound (#6, the difference of the relative changes of R1, IPA over local-field) and the change of the linear analogue of T at the HSE scissor (#37, its direction). |
| 2. Zhang 2026 frame-invariant quantities (D-4) | 13 (#7-#18, #38) | Zhang's six components (L1082-L1087), Kleinman-completed for point group m. From them: <d_par^2>, d_eff,rms, the vector and septor norms and the vector/septor ratio. Ours: the vector/septor ratio. Ratios Zhang/ours of record, and against our two Kleinman-member variants. #38: our largest \|d_par\| over all directions, the completion-free bound on any frame's \|d11\|. |
| 3. Error budget (outline section 4) | 19 (#19-#36, #39) | Like-for-like scissor sensitivity (+/-0.3 eV, both crystals shifted) of max\|d\|/d36 and of the powder ratio, for SA_NO3, SA_H2PO4 and SA_ClO4 against KDP_a and KDP_b (12 rows). KDP model spread a vs b (2). Maximum \|QE ph.x - ABINIT\| without the scissor (1). SA_H2PO4 route-R k-mesh d31 change (1). SA_H2PO4 powder-ratio band steps (2 on the production EVK, #39 beyond it on the nb14 EVK). `budget_map.md` maps every budget entry to its rows. |
| 4. PDOS edge-state offsets, indicatrix axes | 0 | Not needed by the outline or the figures (see "Not made"). |

39 rows in all. `candidate_rows.csv` has a header identical to summary.csv line 1, is written by
`csv.writer(lineterminator='\r\n')`, is ASCII, and carries date 2026-12-03 and git_commit PENDING_COMMIT. Every
(system, quantity) is new: none is in summary.csv (all 1099 lines) or in another `analysis/s2_20261203/*/candidate_rows.csv`.

## Files

| File | Role |
|---|---|
| `compute_derived2.py` | numpy and scipy (Nelder-Mead for the max \|d_par\| search only). It runs on piserver in a mirror of the inputs and pins the md5 of every input and of summary.csv's first 1099 lines. It checks each optic JSON's system, point group, nband_sum, scissor, (R+AR)/2 route and optic version, and checks the input rows by L-number, quantity and value. It writes `derived2_values.json`. `--check` recomputes and compares byte for byte. |
| `derived2_values.json` | Full-precision values, one block per item (T, zhang, zhang_max_d_par, sciss, spread, band incl. band.nb14, kconv, qeab). |
| `independent_check.py` | stdlib only. It recomputes every value by a separate route: exact pairing-sum powder average, cyclic Kleinman formula, explicit point-group-m D components, a one-dimensional reduction for the max \|d_par\| search, and direct arithmetic. It compares the results with `derived2_values.json` and with the values printed in notes, RESULT files, the lf README table and GONOGO_TABLE.md. It rounds each row value on its own (Decimal half-up) and flags near-ties. It writes `independent_check.json`. |
| `independent_check.json` | 167 checks, all PASS; 0 near-ties; `expected_row_values` for the 39 rows. |
| `VERIFY.md` | The independent verifier's report (not edited here). |
| `make_rows.py` | stdlib. It formats the rows from `derived2_values.json` (one rounding) and stops unless every value string equals `independent_check.json`'s. It writes `candidate_rows.csv`, `candidate_rows_map.json` and the table below. It has `--check` and `--commit HASH`. |
| `candidate_rows.csv`, `candidate_rows_map.json` | The 36 rows. The map gives each row's derived2 fields and input L-numbers. |
| `budget_map.md` | One line per error-budget entry: what is printed, existing rows or candidates, and the caveat. |

## Sources (md5 checked by the scripts; all at HEAD 2026-12-03, commit d4536bd)

| Path | md5 | Used by |
|---|---|---|
| `results/summary.csv` (first 1099 lines) | ee8449aa72250c9643583d74a4050959 | all three scripts |
| `validation/lf_chi2_pilot/RESULT_q3_SA_NO3.json` | f8b589f6a96d459c4442a0cc85629f72 | compute + check |
| `validation/lf_chi2_pilot/RESULT_step1_KDPa_mm2.json` | fb2ee3c1f0116d9b43cf9a31767b94b9 | compute + check |
| `validation/optic1083/s18/san_powder_benchmark.json` (L187 source) | 9ae95f520d2955cc0169a3bd7a392928 | compute + check |
| `validation/optic1083/p6/kdpb_benchmarks.json` (L203 source) | e956cd44a205e2b4834f823a93d12dbd | compute + check |
| `results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json` | 81730d4eb02993f24fc9bddac0eae84f | compute + check |
| `results/stage3/SA_NO3/production_ar1083/optic_hse_minus300meV_analysis.json` | 3e10a96f4b2291659fcebb2f95b1f1b4 | compute + check |
| `results/stage3/SA_NO3/production_ar1083/optic_hse_plus300meV_analysis.json` | bc4fd850ee96b196f32cb2e2cff0a483 | compute + check |
| `results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json` | 0c13fb5e0abc66ad406da2b81caf1025 | compute + check |
| `results/stage3/SA_H2PO4/production_ar1083/optic_hse_minus300meV_analysis.json` | 887628f391610d0493c79ce24f8d6d23 | compute + check |
| `results/stage3/SA_H2PO4/production_ar1083/optic_hse_plus300meV_analysis.json` | 33eca53ada55173c29b9155399862545 | compute + check |
| `results/stage3/SA_H2PO4/production_ar1083/optic_hse_nbs506_analysis.json` | d43572db133bc6a4ae218af474031571 | compute + check |
| `results/stage3/SA_H2PO4/production_ar1083/optic_hse_nbs759_analysis.json` | 06635efdaa7d05dd4f3a3bde8d299fef | compute + check |
| `results/stage3/SA_H2PO4/nb14_ar1083/optic_hse_nbs1012_analysis.json` (L242 input; added after VERIFY.md) | 35b8129435a333efd03a5b23c23430e6 | compute + check |
| `results/stage3/SA_H2PO4/nb14_ar1083/optic_hse_nbs1288_analysis.json` (L242 input; added after VERIFY.md) | ec3120cacb955d8a399b891f1f87ae05 | compute + check |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json` | ae795c508b81b16c3b86f76f0c9f9b65 | compute + check |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_minus300meV_nbs2024_analysis.json` | c1e3fbc51e6939d9ab1044fb41bfff29 | compute + check |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_plus300meV_nbs2024_analysis.json` | e43233dea57b777ba339ca9966b85253 | compute + check |
| `results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json` | 6105ddfb9904e666df1650fbcf0dee54 | compute + check |
| `results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_minus300meV_analysis.json` | 9cec87e9be99cb683cbadaa944e32541 | compute + check |
| `results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_plus300meV_analysis.json` | b68b66c7bd7bd043e8a5cf8af356e746 | compute + check |
| `results/stage3/KDP_b_ice/production_ar1083/optic_hse_analysis.json` | eeae75c74237faaae119a87ee484a1a8 | compute + check |
| `results/stage3/KDP_b_ice/production_ar1083/optic_hse_minus300meV_analysis.json` | 55aa42b894576f8b753a95f61cc344e4 | compute + check |
| `results/stage3/KDP_b_ice/production_ar1083/optic_hse_plus300meV_analysis.json` | f65264e60613b51a1ea462a7a149ed9b | compute + check |
| `results/stage2/{SA_NO3,SA_H2PO4,SA_ClO4,KDP_a_Fdd2,KDP_b_ice}/scissor_nc.json` | 50481a59, ae4f010a, 27801a01, fd09be47, 0fc2dfa5 (full md5 in compute_derived2.py) | compute |
| `results/conv/compare_SA_H2PO4_k.json` (L67 source) | b2dfe6d770c5fff5a4fdadd29b815ef9 | compute + check |
| `analysis/s2_20261202/lf/candidate_rows_map.json` | 8d5d6ec35e7e380fbfc89b5d302e047e | compute + check |
| `analysis/s2_20261202/shg/shg_values.json` | 011712e9deac5b467f58cac53534630b | compute + check |
| `analysis/s2_20261202/literature/lit_values.json` | 4b3dd08b6289b7db9c53b5f9cb637a81 | compute |
| `scripts/optics_tools.py` | 1196a3febe8477ecc1b953755cdfc899 | compute |
| `reports/gonogo/GONOGO_TABLE.md` | 2b52a6af3e825c5c59c5da2e2f8a7967 | check (printed values) |
| `analysis/s2_20261202/lf/README.md` | ea39de689c930b7109b5a8dc020f45c9 | check (printed values) |

The rows' archived origins (VM or machine paths, archive folders) are those of the source rows: L187, L189, L190,
L195, L197, L202, L203, L330, L619, L67 and L241/L242 (nb14). Each candidate's source_file repeats them. Documents that
are append-only and still being edited are cited by path only, without md5. They are
`reports/decisions/2026-12-02_S2_start.md`, `reports/s2_20261202/S2_DEFAULTS.md`,
`reports/s2_20261202/ROW_BUILD_RULINGS.md` and `paper/manuscript/OUTLINE_optionA.md`. Their md5 at the first build were
7f8be75e, 9f7dd9db, fbfc1f23 and ae62f8ba; at the rebuild after VERIFY.md they are 77482013, 9f7dd9db, a16d4dcf and
b6b84b28. The rows cite these documents by path only, so the changes do not affect them.

## Formulas

- **T^2** = (R_LF,KP(SA_NO3) / R_LF,KP(KDP_a))^2, where R_LF,KP = (<d_par^2>_DFPT / <d_par^2>_IPA)^1/2 (rows L618, L520,
  L619). T is the d-amplitude ratio, so T^2 is the factor on the powder intensity ratio.
- **T^2-scaled estimate** = P_IPA(SA_NO3 / KDP_a, 1064 nm, the L187 source at full precision) x T^2. It assumes:
  1. the static, no-scissor LDA factor holds at 1064 nm and with the HSE scissor;
  2. one uniform factor applies to the whole tensor;
  3. the 10.0.3 LDA pilot transfers to the 10.8.3 PBE protocol;
  4. the ratio is against KDP_a only.

  The estimate is the non-phase-matched average; the measurement is phase-matchable.
  - Static-point variant (in the note only): P_IPA at the lowest omega (0.008163 eV, san_powder_benchmark.json
    points.static, 5.022) x T^2 = 2.835. Here both factors are static.
- **Over the measurement:** value / 2.5 (L188).
- **R7 indicative gap bound (#6)** = 100 [(R1_hse/R1_sciss0 - 1)(SA_NO3) - (R1_hse/R1_sciss0 - 1)(KDP_a)] per axis
  label, from RESULT_q3 R7, with R1 = (eps_IPA(w1) - 1)/(eps_DFPT - 1).
  - R1 is IPA over local-field (R1 > 1). Its negative sign is the sign of the R1 difference, not the direction of T.
  - The magnitude, about 3 %, is the indicative bound that RESULT_q3 R7 attaches to the scissor-0 T.
  - This is linear evidence, not T with a scissor.
- **Linear analogue of T (#37):** T_lin = (1/R1)_SA_NO3 / (1/R1)_KDP_a = R1_KDP_a / R1_SA_NO3 per axis label. The row
  value is 100 (T_lin(HSE) / T_lin(scissor 0) - 1) = 100 [(1 + c_KDP_a)/(1 + c_SA_NO3) - 1], with c = R1_hse/R1_sciss0 - 1.
  - R1 falls on both sides, more in SA_NO3, so T_lin rises.
  - To first order #37 = -#6.
  - Whether the chi(2) local-field factor follows the linear one is not computed.
- **Invariants (the L694-L696 definitions).**
  - D_ijk = Kleinman symmetrisation of Re d_ijk; t_i = sum_j D_ijj.
  - |D1| = sqrt(3/5) |t| (l = 1, vector part); |D3|^2 = |D|^2 - |D1|^2 (l = 3, septor part).
  - <d_par^2> = (2|D|^2 + 3|t|^2)/35 exactly. The 40,000-direction Fibonacci average agrees to better than 1e-7 relative.
  - d_eff,rms = <d_par^2>^1/2.
  - All are invariant under any rotation, any axis inversion and absolute structure, so they are independent of Zhang's
    unstated in-plane axes.
- **Zhang completion.** Point group m with the mirror normal along y, under Kleinman: d26 = d12, d35 = d13, d31 = d15,
  d32 = d24. y || b is inferred because their set {11, 12, 13, 15, 24, 33} is exactly the independent Kleinman set for
  that orientation (L1_zhang2026_san.md section 2.2).
  - Our Kleinman-member variants complete our tensor from its first members (d12, d13, d15, d24) or its second members
    (d26, d35, d31, d32), as in shg_values.json.
  - Input rounding: each Zhang component is varied by +/-0.005 pm/V on a 5^6 grid, and the ranges are recorded. The
    independent check confirms them against a first-order bound.
- **max |d_par| (#38):** max over unit vectors n of |sum_ijk n_i n_j n_k Re d_ijk| for our production SA_NO3 tensor.
  - No Kleinman assumption is needed: only the symmetric part of d enters.
  - In any rotated, inverted or absolute-structure-reversed frame, d11' = d_x'x'x' = d_par(new x), so |d11'| is at most
    this value.
  - compute_derived2.py: 400,000 Fibonacci directions, then Nelder-Mead from the 40 best; the stationarity residual
    |D:nn - lambda n| is checked.
  - independent_check.py, for point group m: n = (c p_x, s, c p_z) with p = (cos psi, 0, sin psi), so
    d_par = c^3 F(psi) + 3 c (1 - c^2) g(psi). For each psi the best c is 1 (giving |F|) or the interior point
    c^2 = g/(3g - F) (giving 2|g|c). psi is scanned on 720,000 points and refined by golden section.
- **Like-for-like scissor sensitivity:**
  - r = ratio to KDP with both crystals at their NC HSE scissor -0.3 / 0 / +0.3 eV, from the same DDK/EVK files;
  - value = 100 (r(-0.3)/r(0) - 1) / 100 (r(+0.3)/r(0) - 1), in the L189 order;
  - max|d| = the largest complex modulus |d_il|, over |Re d36_t| of KDP in its tetragonal frame (as L625);
  - the powder ratio = optics_tools.powder of the full Re d tensors (the gonogo_table.py powder_par call).
- **KDP model spread** = (ratio vs KDP_b) / (ratio vs KDP_a) - 1. This equals d36(KDP_a)/d36(KDP_b) - 1 for
  max|d|/d36, and <d_par^2>(KDP_a)/<d_par^2>(KDP_b) - 1 for the powder ratio. It is salt-independent; this was checked
  for all three salts to 1e-10.
- **QE - ABINIT:** max over six systems of |QE ph.x LF % - ABINIT DFPT sciss0 LF %| on the static Delta n, in
  percentage points. The value comes from the lf track's `qe_minus_abinit_points` and was rechecked from the 2-decimal
  rows L844-L847, L305, L311 and L804-L809.
- **k mesh (route R):** 100 (|d31|(k250) - |d31|(k63)) / |d31|(k63), using complex moduli, the compare-file verdict's
  definition.
- **Band steps:** (P(1012) - P(n)) / P(1012), relative to the larger nband_sum (as L192 and L680). They are identical
  against KDP_b.
  - #39, beyond production: (P(1288) - P(1012)) / P(1288) on the nb14 EVK, relative to the larger nband_sum as L242.
  - The nb14 1012 tensor equals the production 1012 tensor to 1e-12, checked for every component.

## Checks and comparison with printed values

- Two separate routes agree: numpy with Fibonacci averaging (and scipy Nelder-Mead for #38), and stdlib with exact sums
  (and the one-dimensional reduction for #38). All 167 checks pass (`independent_check.json`), and all 39 value strings
  agree between `make_rows.py` and `independent_check.py`, with no rounding near-ties.
- The values printed earlier are reproduced at their printed precision:
  - L619 note: T^2 0.5645; R7 -3.33/-3.67/-2.90 %; T variants 0.7514/0.7304/0.7720 and 0.7502.
  - L187 note ("computed / measured = 2.40"; "lowest omega 5.02 (x2.01"); GONOGO_TABLE.md (2.40 and 2.55 x measured; the
    KDP_a intensity factor 0.490).
  - L242 (-1.04 %, max|d| nb14 1012 -> 1288), recomputed from the nb14 JSONs that #39 uses.
  - The verifier's own values in VERIFY.md and in `analysis/s2_20261203/verify_derived2/`: T_lin +3.4686/+3.8479/+3.0144 %
    (verify_out.json f695e7aa, `R7_linear_T_analogue_pct`), max |d_par| 1.4992318 pm/V along (0.8916, 0, 0.4529)
    (frame_scan_out.json fd3dd128). The largest differences from #37 and #38 at full precision are 2.2e-14 % and
    8.9e-16 pm/V, and 8e-9 in the direction components.
  - Signs behind the #6/#37 wording, as explicit checks: R1 > 1 on both sides at both scissors; R1 falls at the HSE
    scissor for every axis label on both sides; T_lin rises for every axis label.
  - L189 note (like-for-like 6.716 / 5.999 / 5.420); L203 (7.167 / 5.755), L204 (2.376 / 2.206) and L205
    (2.065 / 2.016) like-for-like pairs.
  - The -0.3 / 0 / +0.3 eV values in the notes of L189, L190, L195, L202 and L330.
  - L67 note (d31 0.2862 -> 0.3281, +14.6 %, 17 % of max).
  - The lf README ("within 1.22 percentage points (largest: KDP_b_ice)") and the L845 note (-1.22).
  - The row values L164, L187, L196, L197, L203, L204, L205, L520, L618, L619, L625-L635 and L694-L696.
- **Differences beyond rounding: none.** One ordering difference:
  - The L192 note prints the SA_NO3 like-for-like powder change as "-9.7/+11.9 %", in the order (+0.3 eV)/(-0.3 eV).
  - The candidate row uses the L189 order (-0.3 eV)/(+0.3 eV), "+11.9/-9.7".
  - Both are the same numbers.

## Findings (plain, no claims)

- **Item 1.** T^2 = 0.5645. The T^2-scaled IPA powder ratio vs KDP_a is 3.39 x KDP (an estimate with the four assumptions
  above), which is 1.35 x the measured 2.5 x KDP. The IPA ratio itself is 2.40 x the measurement (2.55 vs KDP_b).
  - Variants:
    - T at the matched band fractions gives 3.200 (693/330) and 3.576 (462/220);
    - both PEAD numerators give 3.377;
    - with both factors static (P_IPA at the lowest omega, 5.022), 2.835.
  - The gap, on the R7 linear evidence:
    - R1 = (eps_IPA - 1)/(eps_DFPT - 1) is IPA over local-field. It falls at the HSE scissor by -3.96/-4.57/-3.68 % in
      SA_NO3 and -0.63/-0.89/-0.78 % in KDP_a. So the linear local-field reduction weakens, more in the salt.
    - The difference, -3.33/-3.67/-2.90 % (#6), is the indicative gap bound on T (about 3 % in magnitude). Its sign is
      the sign of the R1 difference, not the direction of T.
    - The linear analogue of T rises by +3.47/+3.85/+3.01 % (#37). If the chi(2) factor followed the linear one, T,
      T^2 and the estimate would be larger at the HSE scissor, not smaller. That transfer is not computed.
  - There is no KDP_b counterpart, because no KDP_b local-field chi(2) exists.
  - Whether the text may say anything about agreement with the measurement is a framing decision; see the owner
    questions.
- **Item 2. The outline's "rule out a frame-only reconciliation" is supported.**
  - Without any assumption about Zhang's unprinted components, it rests on #38 (see below).
  - With the stated Kleinman-completion assumption, the invariants also rule out a frame change plus one overall
    scale.
  - Values, Zhang over ours (input-rounding range in brackets):

    | Quantity | Zhang / ours | Rounding range |
    |---|---|---|
    | \|D1\| (vector) | 1.840 | 1.815-1.866 |
    | <d_par^2> | 1.465 | 1.449-1.482 |
    | \|D3\| (septor) | 0.995 | 0.988-1.002 |

  - Every one of these quantities is unchanged by any change of frame, so no choice of axes can make the vector and
    powder ratios 1.
  - The vector/septor ratio is 0.491 for Zhang and 0.266 for ours. That ratio is also unchanged by a uniform factor, so a
    pure scale error such as chi vs d (a factor 2) cannot reconcile the tensors either.
  - Our first-member and second-member Kleinman variants give vector ratios 2.411 / 1.644 and septor ratios
    0.973 / 1.004. These keep Zhang's completion fixed and vary only ours, so they do not test a non-Kleinman Zhang
    tensor in an unknown in-plane frame. (The first build's sentence "the conclusion does not depend on how Kleinman
    pairs are matched" overstated this; VERIFY.md minor note 1.)
  - **Without any completion assumption (#38):**
    - Our largest |d_par| over all directions is 1.4992 pm/V, along (0.8916, 0, 0.4529) in the ac mirror plane.
    - In any frame, d11 is d_par along that frame's x axis. So no rotation, axis inversion or absolute-structure change
      of our tensor gives Zhang's |d11| = 1.87 pm/V (L1082).
    - This rules out a frame-only reconciliation on its own. It does not rule out a change of frame combined with a
      uniform factor of at least 1.247 (for example chi vs d). Only the vector/septor ratio rules that out, and only
      under the completion assumption.
    - The verifier's best rotation about b, with or without one free uniform factor, misses Zhang's six printed
      components by at least 0.68 pm/V (VERIFY.md minor note 1; frame_scan_out.json). That is information, not a row.
  - Caveats:
    - Equal septor norms do not mean equal septor parts.
    - The invariants say that the two tensors differ in shape. They do not say why, so the outline's "so the protocol is
      the likely cause" is an inference beyond these rows. Zhang et al. do not report their protocol in full (L1 items
      4-9).
- **Item 3.** See `budget_map.md`.
  - The like-for-like scissor changes of the ratios are much smaller than the salt-alone or KDP-alone changes. For
    example, SA_NO3 max|d|/d36 vs KDP_a moves +3.9/-3.7 %, against salt-alone +13.8/-11.8 % (L189) and KDP-alone
    +9.6/-8.4 % (L190).
  - For SA_ClO4 the ratio moves the other way (-6.6/+5.1 %).
  - The KDP model spread is -4.27 % on max|d|/d36 and +6.35 % on the powder ratio, opposite in sign.
  - Beyond the production band count, SA_H2PO4's powder ratio moves +2.67 % from 1012 to 1288 bands on the nb14 EVK
    (#39), while max|d| moves -1.04 % (L242). The two move in opposite directions. On the SA_NO3 step 693 -> 924 the
    powder ratio also moves much more than max|d|, though in the same direction (-5.17 % against -0.06 %, L680 note).
- **Item 4.** No rows (see "Not made").

## Candidate rows

<!-- ROWS:BEGIN (written by make_rows.py; do not edit by hand) -->
| # | system | quantity | value | unit | input rows |
|---|---|---|---|---|---|
| 1 | SA_NO3 | R_LF_static_LDA_KP_ratio_T_squared_to_KDP_a | 0.5645 | - | L618, L520, L619 |
| 2 | SA_NO3 | powder_SHG_x_KDP_1064nm_LF_static_T2_scaled_estimate_production_ar1083 | 3.39 | x KDP | L187, L618, L520, L619, L620, L188 |
| 3 | SA_NO3 | powder_SHG_x_KDP_1064nm_LF_static_T2_scaled_estimate_over_measured_production_ar1083 | 1.35 | - | L187, L188, L619 |
| 4 | SA_NO3 | powder_SHG_x_KDP_1064nm_over_measured_production_ar1083 | 2.40 | - | L187, L188 |
| 5 | SA_NO3 | powder_SHG_x_KDP_b_1064nm_over_measured_production_ar1083 | 2.55 | - | L203, L188 |
| 6 | SA_NO3 | R_LF_static_LDA_KP_ratio_T_indicative_gap_bound_R1_xx_yy_zz | -3.33/-3.67/-2.90 | %/%/% | L619 |
| 7 | SA_NO3 | d_par_sq_powder_1064nm_calc_Zhang2026_Kleinman_completed | 0.54695 | (pm/V)^2 | L1082, L1083, L1084, L1085, L1086, L1087, L694 |
| 8 | SA_NO3 | d_eff_rms_par_powder_1064nm_calc_Zhang2026_Kleinman_completed | 0.7396 | pm/V | L1082, L1083, L1084, L1085, L1086, L1087, L635, L1088 |
| 9 | SA_NO3 | d_Kleinman_sym_vector_part_norm_1064nm_calc_Zhang2026_Kleinman_completed | 1.1189 | pm/V | L1082, L1083, L1084, L1085, L1086, L1087, L695 |
| 10 | SA_NO3 | d_Kleinman_sym_septor_part_norm_1064nm_calc_Zhang2026_Kleinman_completed | 2.2781 | pm/V | L1082, L1083, L1084, L1085, L1086, L1087, L696 |
| 11 | SA_NO3 | d_Kleinman_sym_vector_to_septor_norm_ratio_1064nm_calc_Zhang2026_Kleinman_completed | 0.491 | - | L1082, L1083, L1084, L1085, L1086, L1087 |
| 12 | SA_NO3 | d_Kleinman_sym_vector_to_septor_norm_ratio_1064nm_production_ar1083 | 0.266 | - | L694, L695, L696 |
| 13 | SA_NO3 | d_par_sq_powder_1064nm_ratio_Zhang2026_over_production_ar1083 | 1.465 | - | L1082, L1083, L1084, L1085, L1086, L1087, L694 |
| 14 | SA_NO3 | d_Kleinman_sym_vector_part_norm_1064nm_ratio_Zhang2026_over_production_ar1083 | 1.840 | - | L1082, L1083, L1084, L1085, L1086, L1087, L695 |
| 15 | SA_NO3 | d_Kleinman_sym_septor_part_norm_1064nm_ratio_Zhang2026_over_production_ar1083 | 0.995 | - | L1082, L1083, L1084, L1085, L1086, L1087, L696 |
| 16 | SA_NO3 | d_par_sq_powder_1064nm_ratio_Zhang2026_over_production_Kleinman_member_variants_ar1083 | 1.536/1.413 | -/- | L1082, L1083, L1084, L1085, L1086, L1087 |
| 17 | SA_NO3 | d_Kleinman_sym_vector_part_norm_1064nm_ratio_Zhang2026_over_production_Kleinman_member_variants_ar1083 | 2.411/1.644 | -/- | L1082, L1083, L1084, L1085, L1086, L1087 |
| 18 | SA_NO3 | d_Kleinman_sym_septor_part_norm_1064nm_ratio_Zhang2026_over_production_Kleinman_member_variants_ar1083 | 0.973/1.004 | -/- | L1082, L1083, L1084, L1085, L1086, L1087 |
| 19 | SA_NO3 | max_abs_d_over_KDP_a_d36_1064nm_scissor_sensitivity_like_for_like_production_ar1083 | +3.9/-3.7 | % | archived optic JSONs |
| 20 | SA_NO3 | powder_SHG_x_KDP_1064nm_scissor_sensitivity_like_for_like_production_ar1083 | +11.9/-9.7 | % | archived optic JSONs |
| 21 | SA_NO3 | max_abs_d_over_KDP_b_d36_1064nm_scissor_sensitivity_like_for_like_production_ar1083 | +3.9/-3.6 | % | archived optic JSONs |
| 22 | SA_NO3 | powder_SHG_x_KDP_b_1064nm_scissor_sensitivity_like_for_like_production_ar1083 | +12.3/-9.8 | % | archived optic JSONs |
| 23 | SA_H2PO4 | max_abs_d_over_KDP_a_d36_1064nm_scissor_sensitivity_like_for_like_production_ar1083 | +1.5/-1.1 | % | archived optic JSONs |
| 24 | SA_H2PO4 | powder_SHG_x_KDP_1064nm_scissor_sensitivity_like_for_like_production_ar1083 | +3.2/-2.5 | % | archived optic JSONs |
| 25 | SA_H2PO4 | max_abs_d_over_KDP_b_d36_1064nm_scissor_sensitivity_like_for_like_production_ar1083 | +1.4/-1.0 | % | archived optic JSONs |
| 26 | SA_H2PO4 | powder_SHG_x_KDP_b_1064nm_scissor_sensitivity_like_for_like_production_ar1083 | +3.6/-2.7 | % | archived optic JSONs |
| 27 | SA_ClO4 | max_abs_d_over_KDP_a_d36_1064nm_scissor_sensitivity_like_for_like_a8_ar1083 | -6.6/+5.1 | % | archived optic JSONs |
| 28 | SA_ClO4 | powder_SHG_x_KDP_1064nm_scissor_sensitivity_like_for_like_a8_ar1083 | -6.5/+10.1 | % | archived optic JSONs |
| 29 | SA_ClO4 | max_abs_d_over_KDP_b_d36_1064nm_scissor_sensitivity_like_for_like_a8_ar1083 | -6.7/+5.3 | % | archived optic JSONs |
| 30 | SA_ClO4 | powder_SHG_x_KDP_b_1064nm_scissor_sensitivity_like_for_like_a8_ar1083 | -6.1/+10.0 | % | archived optic JSONs |
| 31 | KDP_b_ice | salt_max_abs_d_over_d36_ratio_rel_change_KDP_b_vs_KDP_a_1064nm_production_ar1083 | -4.27 | % | L164, L197, L625, L204, L626, L205, L627, L628 |
| 32 | KDP_b_ice | salt_powder_SHG_ratio_rel_change_KDP_b_vs_KDP_a_1064nm_production_ar1083 | 6.35 | % | L633, L634, L187, L203, L629, L630, L631, L632 |
| 33 | KDP_b_ice | Delta_n_static_LF_change_QE_ph_minus_ABINIT_DFPT_sciss0_max_abs_6_systems | 1.22 | % | L844, L845, L846, L847, L305, L311, L804, L805, L806, L807, L808, L809 |
| 34 | SA_H2PO4 | conv_k_d31_rel_change_63_250 | 14.63 | % | L67 |
| 35 | SA_H2PO4 | powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_ar1083 | 3.34 | % | L196, L629, L630 |
| 36 | SA_H2PO4 | powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_759_1012_ar1083 | 3.48 | % | L196, L629 |
| 37 | SA_NO3 | R_LF_linear_PBE_ratio_T_lin_to_KDP_a_rel_change_sciss0_to_HSE_xx_yy_zz | +3.47/+3.85/+3.01 | %/%/% | L619 |
| 38 | SA_NO3 | max_abs_d_par_over_directions_1064nm_production_ar1083 | 1.4992 | pm/V | L1082, L180 |
| 39 | SA_H2PO4 | powder_SHG_x_KDP_1064nm_nband_sum_rel_change_nb14_1012_1288_ar1083 | 2.67 | % | L242, L629, L196 |
<!-- ROWS:END -->

## Deviations from S2_DEFAULTS and from the task text

- **D-6 (ratios against both KDP models everywhere).**
  - The T^2-scaled estimate and its ratio to the measurement are against KDP_a only. The local-field chi(2) exists only
    for KDP_a; T vs KDP_b would need new compute.
  - The IPA-over-measured rows are made for both models.
- **Decimals.**
  - The estimate rows keep 2 decimals, the decimals of L187/L203, which they scale. ROW_BUILD_RULINGS gives 3 decimals to
    new powder ratios, but 3 decimals would overstate an estimate.
  - Scissor sensitivities keep 1 decimal, as L189.
  - Zhang invariants keep the decimals of L694-L696 and L635, although Zhang's inputs have 2 decimals; each note gives the
    input-rounding range.
  - New rows after VERIFY.md: #37 keeps the 2 decimals of #6 (a signed change); #38 keeps the 4 decimals of the
    pm/V rows L180 and L695; #39 keeps the 2 decimals of #35/#36 and L242.
- **The "system" field of cross-system rows.** The KDP model spread and the QE - ABINIT maximum are filed under
  KDP_b_ice. The spread is "b vs a"; the QE maximum occurs at KDP_b. Each note states this. VERIFY.md minor note 4
  points to L149 (system "all") as a precedent for cross-system rows; this is left to the lead (see "Fixes after
  VERIFY.md").
- **Units.**
  - The QE - ABINIT row uses unit "%" for percentage points; the level_of_theory says "percentage points".
  - The over-measured rows use "-" (a ratio).
- **Decision documents.** They are cited by path without md5 because they are append-only and change during the
  session.
- **Item 2: invariants used.** Only the L694-L696 invariants, as the task says. L1 section 7.4 also lists finer
  invariants for rotations about b only (\|v\|, \|h\|, \|u\|, \|w\|); these were not made (see the owner questions).

## Not made, and why

- **optB88 T^2 estimate.** T was computed only on the production geometry, and L572 is a ratio that mixes geometries.
- **T^2-scaled ratio vs KDP_b.** There is no KDP_b local-field chi(2).
- **A number for "Gamma-only Delta_HSE" (budget entry 5).** No row quantifies it. A number would need a new proxy, such as
  the Gamma HSE - PBE spreads of `reports/s2_20261202/inventory/A6_pdos_inputs.md` section 7, which are diagnostics, not
  rows. The budget states it as a caveat (D-11).
- **New NC - US rows.** L848-L853 already exist (D-15).
- **PDOS edge-state offsets (item 4).**
  - The outline's section 3.2 and Fig. 2 report edge character qualitatively.
  - The ruling (ROW_BUILD_RULINGS, Fragment PDOS) says offsets become rows only if the text quantifies the caveat.
  - Quantifying it would also need the Gamma HSE spread, which is not a row.
- **Indicatrix axis directions (item 4).** Fig. 1 shows the structures, not the indicatrix, and the outline prints no
  axis angles.
- **In-plane invariants \|v\|, \|h\|, \|u\|, \|w\|.** These are outside the task's "same invariants as our SHG track".
- **The verifier's best-rotation-about-b deviation (0.68 pm/V).** It is information in VERIFY.md and frame_scan_out.json.
  #38 already carries the completion-free frame statement, and the deviation depends on Zhang's unprinted components
  being zero or Kleinman partners.
- **A T^2 version of #37.** If the text wants the factor on T^2 or on the estimate, it is pure arithmetic on #37, but it
  would print a transfer to chi(2) that is not computed. It is not made unless asked.

## Owner questions

1. **The T^2-scaled estimate (3.39 x KDP, 1.35 x the measurement; IPA 2.40 x).** Its wording is a claim. Should the text
   only print it as an estimate with its four assumptions, or may it say how much of the IPA overestimate the static
   local-field factor accounts for? The outline says no "consistent with" claim in advance.
   - Two variants matter for this choice:
     - with both factors static the estimate is 2.835 (note only);
     - the linear evidence says T would rise at the HSE scissor (#37, +3.0 to +3.8 % in the linear analogue), not
       fall.
   - Should the text state that direction (it would print #37), or only the about 3 % bound (#6)?
2. **The Zhang sentence.** Updated after VERIFY.md minor note 1. There are two statements, with different support:
   - **Frame-only reconciliation ruled out, without any assumption** about Zhang's unprinted components. It rests on
     #38 and L1082: "our largest longitudinal coefficient over all directions, 1.50 pm/V, is below their |d11| of
     1.87 pm/V, so no choice of axes reproduces it".
   - **A frame change plus one overall scale (for example chi vs d) also ruled out**, only on the assumption that
     their six numbers are the Kleinman-independent set for point group m with y || b. This rests on #11/#12
     (vector/septor ratio 0.491 vs 0.266) and #14/#15.
   - Proposed wording, with the assumption stated: "the tensors differ in shape (vector part x1.84, septor norm equal
     within rounding; assuming Kleinman symmetry in their set), which no choice of axes or overall scale removes".
   - Neither statement tests "so the protocol is the likely cause". Is this wording acceptable?
3. **Optional, pure arithmetic: the finer in-plane invariants of L1 section 7.4.** These are \|v\|, \|h\|, \|u\| and
   \|w\| for rotations about b only. They would show which in-plane parts differ. Should they be made, or are the
   L694-L696 invariants enough for the paper?

## Fixes after VERIFY.md

VERIFY.md (md5 c902f8ce) gave READY-WITH-FIXES with no value mismatch. Each item, and what was done:

- **F-1 (required): the sign of row #6.** Done.
  - Renamed to `R_LF_static_LDA_KP_ratio_T_indicative_gap_bound_R1_xx_yy_zz`; the value -3.33/-3.67/-2.90 % is
    unchanged.
  - Its level_of_theory now says that R1 is IPA over local-field and that the row is the difference of the relative
    changes of R1.
  - Its note says the negative sign is the sign of the R1 difference, not the direction of T; that the magnitude
    (about 3 %) is the indicative bound; and that the chi(2) transfer is not computed. It records the earlier name.
  - Corrected texts:
    - README Scope, Formulas ("R7 indicative change of T") and Findings item 1 ("about -3 to -4 %");
    - budget_map.md entry 6(c);
    - assumption (1) in row #2's note.
  - The direction now has its own row, #37 `R_LF_linear_PBE_ratio_T_lin_to_KDP_a_rel_change_sciss0_to_HSE_xx_yy_zz`,
    +3.47/+3.85/+3.01 %. It is pure arithmetic on the RESULT_q3 R7 fields and equals the verifier's verify_out.json.
    The verifier made this row conditional on the text stating the direction. I made it because row #2's assumption
    (1) and owner question 1 need a citable number for the direction. If the text prints only the bound, the lead can
    leave #37 out.
  - compute_derived2.py: JSON key `R7_indicative_change_of_T_pct` renamed to
    `R7_indicative_gap_bound_R1_difference_pct`, and `R7_T_lin` added. independent_check.py checks the signs explicitly
    (R1 > 1; R1 falls; T_lin rises).
- **Minor note 1 (Kleinman pairing; max |d_par|).** Done.
  - The README sentence "the conclusion does not depend on how Kleinman pairs are matched" is replaced: the member
    variants vary only our completion, not Zhang's.
  - The completion-free argument is now row #38, `max_abs_d_par_over_directions_1064nm_production_ar1083` = 1.4992
    pm/V. It is computed two ways (Fibonacci + Nelder-Mead; the one-dimensional point-group-m reduction) and equals the
    verifier's frame scan.
  - Owner question 2 now separates what rests on #38 (no assumption) from what rests on the completion.
- **Minor note 2 (static-point variant).** Done. Row #2's note gives the static-point variant: P_IPA at the lowest
  omega 5.022 x T^2 = 2.835, both factors static. The note also says that, if the linear evidence transfers, the
  estimate would rise.
- **Minor note 3 (|Re d36_t|).** Done in the level_of_theory of rows #19-#30 and in the README Formulas. The values
  are unchanged (the code always used |Re d36_t|).
- **Minor note 4 (unit "%" for points; system KDP_b_ice).** Kept, as the lead's choice.
  - The level_of_theory of #33 says "percentage points".
  - The system field is a filing choice that the lead can change to "all" (L149 precedent) at append time without
    touching values.
- **Minor note 5 (#32 note).** Done: "(the squares of the d_eff,rms rows L633, L634)".
- **Minor note 6 (#34 note, route R).** Done. The note says that the absolute route-R d carry the L149 factor (2/f),
  which cancels in the relative change between the two k meshes, the only quantity used.
- **Minor note 7 (decision documents by path).** No change; it was accepted as stated. Their md5 at the rebuild are in
  "Sources".
- **Minor note 8 (SA_H2PO4 beyond 1012 bands).** Done: row #39,
  `powder_SHG_x_KDP_1064nm_nband_sum_rel_change_nb14_1012_1288_ar1083` = +2.67 %.
  - It uses the nb14 analysis JSONs (L242's inputs, tracked since commit b2348d8).
  - The nb14 1012 tensor is checked equal to the production 1012 tensor.
  - L242 (-1.04 %) is reproduced from the same files.
  - budget_map.md entry 2 now lists #39 beside L241/L242.
- **Rebuild.**
  - compute_derived2.py and independent_check.py were re-run on piserver in a new mirror,
    `/data/work/s2_20261203/derived2/fix1/mirror` (38 files, md5 equal on both ends). The first-build mirror and
    outputs on piserver were left untouched.
  - `compute_derived2.py --check` reproduced derived2_values.json byte for byte. independent_check.py gave 167/167 PASS
    with no near-ties.
  - The outputs were pulled back with md5 equal on both ends. `make_rows.py --check` passes.
  - New md5: derived2_values.json d45fe774, independent_check.json 5ea62fe8, compute_derived2.py 90a59bd8,
    independent_check.py 97604ec6.
- **Found while fixing.** The first draft of the #39 README finding compared it with "the SA_NO3 step 693 -> 924" as
  another opposite-direction case. L680 shows both quantities falling there (-5.17 % / -0.06 %), so the sentence now
  says "in the same direction". No row text carried this.

## Reproduce

On piserver, in a mirror that holds the inputs at their repository paths
(`piserver:/data/work/s2_20261203/derived2/fix1/mirror` for this build, 38 files with md5 equal on both ends; the
first build used `.../derived2/mirror`, 37 files):

    ~/.venvs/sulfa/bin/python -I compute_derived2.py --root mirror --out derived2_values.json [--check]
    ~/.venvs/sulfa/bin/python -I independent_check.py --root mirror --values derived2_values.json --out independent_check.json

The outputs were pulled back with md5 equal on both ends. Then, in this folder on the Pi:

    python3 -I make_rows.py            # writes candidate_rows.csv, candidate_rows_map.json, the row table above
    python3 -I make_rows.py --check    # byte-for-byte regeneration
    python3 -I make_rows.py --commit H # after the lead's commit H: checks H holds every cited file, stamps git_commit

The md5 pins are on summary.csv's first 1099 lines and on the input files, not on later lines. Once more rows are
appended, `--check` still runs at HEAD. It stops if a candidate's (system, quantity) has been appended meanwhile; that is
intended, and the check is then run at the cited commit, as in ROW_BUILD_RULINGS "Reproducing the rows".
