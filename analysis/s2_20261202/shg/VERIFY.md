# VERIFY — S2 track "shg" candidate rows (independent verifier, 2 Dec 2026)

**Verdict: READY-WITH-FIXES.** All 77 values check out. One note fix is required before the append: the SA_H2PO4
tensor rows need a component-level caveat. The other items below are optional.

**Object verified:**
- `analysis/s2_20261202/shg/candidate_rows.csv`: md5 d1a750b1d88068e29b7e3fba5138aa4e, 77 rows.
- The builder's generator files, at the md5s their README lists.

Nothing in the repository, the archive, piserver or the builder's folder was changed. This file is the only new file in
the repository. `results/summary.csv` is unchanged: 624 lines, md5 15681bccc79c2852baa1471e37f967d2.

## 1. Method

**Own code.** The values were recomputed by my own script, `verify_shg.py` (md5 ce5556da0d6b7b18bce33f8ef9ac9497).
It does not import, copy or run `compute_shg.py`, `independent_check.py`, `make_rows.py` or `scripts/optics_tools.py`.

**Where it ran.** On msi, in `~/s2_20261202_verify/shg/`, with `/data/miniforge3/envs/py/bin/python -I` (Python 3.12.16,
numpy 2.5.4). It took about 1 s. Output: `verify_out.json`, md5 eaada497a8eed031b42b88390f1ea7cc. Both files stay on msi.

**Inputs.** They were staged with rsync into `repo/` and `archive/`, and md5 was checked on both ends (`STAGED.md5`,
`md5sum -c` OK):
- 19 repository files: summary.csv, the candidate file, the 13 stage3 analysis JSONs, the two phase-matched JSONs,
  kdp_models.json and GONOGO_TABLE.md;
- 21 archive files: raw `*-ChiTotRe.out` / `*-ChiTotIm.out` and the run MD5SUMS.

**Result.** 635 checks, 0 value mismatches. One check failed, and it is not a defect: I expected the phrase "largest
|Im d|" in the six KDP_a tetragonal-frame tensor rows. The builder omits it there. The signed-Re rows carry the full Im
list instead (minor note 4).

### What was recomputed

**Tensors and frames**
- **d tensors.** Built from `results[0].chi2.{at['1064'], at['1550'], static}.d_pm_V`. The check d = chi/2 against
  `chi_pm_V` held for all six systems at three points.
- **max|d|.** The complex modulus, checked against `max_abs_d_pm_V`.
- **Forbidden components.** The components forbidden in each stated frame were confirmed to be 0:
  - point group m (mirror ⊥ y);
  - point group 2 (2-fold ∥ y);
  - mm2 in the Fdd2 frame;
  - the 45° tetragonal frame;
  - point group 222.
- **KDP_a tetragonal frame.** Own rotation d_t = R R R d_o, with R from `structures/ordered/kdp_models.json`.
  - The rows of R are (1,−1,0)/√2, (1,1,0)/√2, (0,0,1), and theta_deg = −45 (axes). So v_t = R v_o with R = Rz(+45°).
  - The result equals the JSON `kdp` block, and the README relations d36_t = (d31 − d32)/2 etc. hold, to < 1e-12.
  - d36_t > 0 with the stored R (+0.4008 at 1064 nm). Rᵀ gives −0.4008. So the rows' sign statement is right and
    matches L164.

**Powder averages**
- **Two methods.** ⟨d∥²⟩ and ⟨d⊥²⟩ were computed:
  - by exact quadrature: 16-point Gauss–Legendre in cos θ × 32 points in φ, which is exact for the degree-6 polynomial
    d∥²;
  - by my own 40,000-point Fibonacci sphere, the formula `gonogo_table.py` uses.
- **Formula check.** (2|D|² + 3|t|²)/35 equals the quadrature for all 39 tensor/point pairs (< 1e-13).
- **Fibonacci vs exact.** The two agree at row precision for every ratio and every d_eff,rms. No value lies within 1e-4
  of a rounding boundary.
- **"with Im d" variants** = ⟨(Re d)∥²⟩ + ⟨(Im d)∥²⟩.

**Derived quantities**
- **Ratios and band steps.** Band step = (x_b − x_a)/x_b, with b the larger band count. This convention reproduces L192
  (1.1437 → 1.14), L322 and L613.
- **Kleinman spreads.** From the static Re chi sets.
- **KDP_c.** d36, d14 = d25, and the spread 2.27 %.
- **Phase-matched ratios.** S_PM(SA_NO3)/S_PM(KDP) recomputed from the `crystals` fields equals the `total` field. The
  PM JSON input md5s equal the current stage3 JSON md5s (81730d4e, 6105ddfb, eeae75c7).
  - Limitation: S_PM itself was not re-derived from ε and d, because that would mean rewriting the 595-line
    phase-matching code. The row value is a field read of the archived PM JSON, and the ratio is consistent with it.
- **SA_NO3 invariants.**
  - D = (d_ijk + d_jki + d_kij)/3; the explicit point-group-m formulas match D.
  - t_y = 0. D3 is traceless and orthogonal to D1. |D1| = √(3/5)|t|.
  - angle = atan2(t_z, t_x).
  - β = 107.039°, from `frame.conventional_lattice_A` (c at 107.04° from +a toward +z).
  - The two Kleinman-member variants and the optB88 invariants.

**Note numbers.** Every number quoted in the notes was recomputed and found verbatim in the note or the
level_of_theory (§3).

**Raw-file spot check, against the "d = 0.25 × ChiTot column 3" trap.**
- 8 components at 3 points, 24 checks:
  - SA_NO3 d11 and d33;
  - SA_H2PO4 d11;
  - KDP_a d31 and d32 (Fdd2);
  - KDP_b d36;
  - KDP_c d36;
  - SA_ClO4 d22 at 2024 bands.
- Method: linear interpolation of column 3 at the JSON E_eV, times 0.25 (chi_scale 0.5 for (R+AR)/2, then d = chi/2).
- Result: equals the JSON d_pm_V to < 1e-9 relative. No factor-2 error anywhere.
- The 16 raw files match their archive MD5SUMS entries.
- E_eV is hc/λ: 1.165265 eV (1064 nm), 0.799898 eV (1550 nm), 0.008163 eV (static).

## 2. Values: 77 of 77 identical

The recomputed (msi) column is my own script's output, formatted with the row's decimals.

| # | system | quantity | candidate value | recomputed (msi) | match |
|---|---|---|---|---|---|
| 1 | SA_NO3 | `max_abs_d_over_KDP_a_d36_1064nm_production_ar1083` | 2.390 | 2.390 | yes |
| 2 | SA_H2PO4 | `max_abs_d_over_KDP_a_d36_1064nm_production_ar1083` | 2.126 | 2.126 | yes |
| 3 | SA_ClO4 | `max_abs_d_over_KDP_a_d36_1064nm_a8_ar1083` | 0.558 | 0.558 | yes |
| 4 | SA_ClO4 | `max_abs_d_over_KDP_b_d36_1064nm_a8_ar1083` | 0.534 | 0.534 | yes |
| 5 | SA_H2PO4 | `powder_SHG_x_KDP_1064nm_production_ar1083` | 2.341 | 2.341 | yes |
| 6 | SA_H2PO4 | `powder_SHG_x_KDP_b_1064nm_production_ar1083` | 2.490 | 2.490 | yes |
| 7 | SA_ClO4 | `powder_SHG_x_KDP_1064nm_a8_ar1083` | 0.236 | 0.236 | yes |
| 8 | SA_ClO4 | `powder_SHG_x_KDP_b_1064nm_a8_ar1083` | 0.251 | 0.251 | yes |
| 9 | KDP_a_Fdd2 | `d_eff_rms_par_powder_1064nm_production_ar1083` | 0.2494 | 0.2494 | yes |
| 10 | KDP_b_ice | `d_eff_rms_par_powder_1064nm_production_ar1083` | 0.2419 | 0.2419 | yes |
| 11 | SA_NO3 | `d_eff_rms_par_powder_1064nm_production_ar1083` | 0.6109 | 0.6109 | yes |
| 12 | SA_H2PO4 | `d_eff_rms_par_powder_1064nm_production_ar1083` | 0.3816 | 0.3816 | yes |
| 13 | SA_ClO4 | `d_eff_rms_par_powder_1064nm_a8_ar1083` | 0.1212 | 0.1212 | yes |
| 14 | SA_NO3 | `Re_d_1064nm_d11_d12_d13_d15_d24_d26_d31_d32_d33_d35_production_ar1083` | -0.9577/0.7682/-0.4032/-0.5916/-0.4388/0.6412/-0.5692/-0.4746/0.9431/-0.5565 | -0.9577/0.7682/-0.4032/-0.5916/-0.4388/0.6412/-0.5692/-0.4746/0.9431/-0.5565 | yes |
| 15 | SA_NO3 | `abs_d_1064nm_d11_d12_d13_d15_d24_d26_d31_d32_d33_d35_production_ar1083` | 0.9578/0.7683/0.4033/0.5918/0.4390/0.6413/0.5694/0.4748/0.9432/0.5566 | 0.9578/0.7683/0.4033/0.5918/0.4390/0.6413/0.5694/0.4748/0.9432/0.5566 | yes |
| 16 | SA_NO3 | `Re_d_1550nm_d11_d12_d13_d15_d24_d26_d31_d32_d33_d35_production_ar1083` | -0.8922/0.7261/-0.3635/-0.5257/-0.3874/0.6020/-0.5081/-0.4159/0.8729/-0.5095 | -0.8922/0.7261/-0.3635/-0.5257/-0.3874/0.6020/-0.5081/-0.4159/0.8729/-0.5095 | yes |
| 17 | SA_NO3 | `abs_d_1550nm_d11_d12_d13_d15_d24_d26_d31_d32_d33_d35_production_ar1083` | 0.8923/0.7262/0.3635/0.5258/0.3875/0.6021/0.5082/0.4160/0.8729/0.5095 | 0.8923/0.7262/0.3635/0.5258/0.3875/0.6021/0.5082/0.4160/0.8729/0.5095 | yes |
| 18 | SA_NO3 | `Re_d_lowest_omega_d11_d12_d13_d15_d24_d26_d31_d32_d33_d35_production_ar1083` | -0.8407/0.6919/-0.3328/-0.4755/-0.3485/0.5704/-0.4616/-0.3718/0.8178/-0.4730 | -0.8407/0.6919/-0.3328/-0.4755/-0.3485/0.5704/-0.4616/-0.3718/0.8178/-0.4730 | yes |
| 19 | SA_NO3 | `abs_d_lowest_omega_d11_d12_d13_d15_d24_d26_d31_d32_d33_d35_production_ar1083` | 0.8408/0.6919/0.3328/0.4756/0.3485/0.5704/0.4617/0.3719/0.8178/0.4730 | 0.8408/0.6919/0.3328/0.4756/0.3485/0.5704/0.4617/0.3719/0.8178/0.4730 | yes |
| 20 | SA_H2PO4 | `Re_d_1064nm_d11_d12_d13_d15_d24_d26_d31_d32_d33_d35_production_ar1083` | -0.8521/0.3737/0.3787/0.6037/-0.0628/0.2250/0.4106/-0.1854/-0.0130/0.3114 | -0.8521/0.3737/0.3787/0.6037/-0.0628/0.2250/0.4106/-0.1854/-0.0130/0.3114 | yes |
| 21 | SA_H2PO4 | `abs_d_1064nm_d11_d12_d13_d15_d24_d26_d31_d32_d33_d35_production_ar1083` | 0.8522/0.3738/0.3787/0.6037/0.0630/0.2250/0.4106/0.1855/0.0147/0.3115 | 0.8522/0.3738/0.3787/0.6037/0.0630/0.2250/0.4106/0.1855/0.0147/0.3115 | yes |
| 22 | SA_H2PO4 | `Re_d_1550nm_d11_d12_d13_d15_d24_d26_d31_d32_d33_d35_production_ar1083` | -0.8140/0.3486/0.3574/0.5723/-0.0848/0.2118/0.3823/-0.2165/0.0201/0.2839 | -0.8140/0.3486/0.3574/0.5723/-0.0848/0.2118/0.3823/-0.2165/0.0201/0.2839 | yes |
| 23 | SA_H2PO4 | `abs_d_1550nm_d11_d12_d13_d15_d24_d26_d31_d32_d33_d35_production_ar1083` | 0.8141/0.3487/0.3575/0.5723/0.0849/0.2118/0.3823/0.2165/0.0205/0.2839 | 0.8141/0.3487/0.3575/0.5723/0.0849/0.2118/0.3823/0.2165/0.0205/0.2839 | yes |
| 24 | SA_H2PO4 | `Re_d_lowest_omega_d11_d12_d13_d15_d24_d26_d31_d32_d33_d35_production_ar1083` | -0.7821/0.3290/0.3398/0.5467/-0.0980/0.2013/0.3605/-0.2330/0.0435/0.2626 | -0.7821/0.3290/0.3398/0.5467/-0.0980/0.2013/0.3605/-0.2330/0.0435/0.2626 | yes |
| 25 | SA_H2PO4 | `abs_d_lowest_omega_d11_d12_d13_d15_d24_d26_d31_d32_d33_d35_production_ar1083` | 0.7821/0.3290/0.3398/0.5467/0.0980/0.2013/0.3606/0.2330/0.0435/0.2626 | 0.7821/0.3290/0.3398/0.5467/0.0980/0.2013/0.3606/0.2330/0.0435/0.2626 | yes |
| 26 | SA_ClO4 | `Re_d_1064nm_d14_d16_d21_d22_d23_d25_d34_d36_a8_ar1083` | -0.0651/-0.1230/-0.1232/-0.2235/0.1058/-0.0406/0.0453/-0.1073 | -0.0651/-0.1230/-0.1232/-0.2235/0.1058/-0.0406/0.0453/-0.1073 | yes |
| 27 | SA_ClO4 | `abs_d_1064nm_d14_d16_d21_d22_d23_d25_d34_d36_a8_ar1083` | 0.0651/0.1230/0.1232/0.2235/0.1060/0.0407/0.0457/0.1074 | 0.0651/0.1230/0.1232/0.2235/0.1060/0.0407/0.0457/0.1074 | yes |
| 28 | SA_ClO4 | `Re_d_1550nm_d14_d16_d21_d22_d23_d25_d34_d36_a8_ar1083` | -0.0612/-0.1194/-0.1101/-0.2279/0.0780/-0.0356/0.0159/-0.0900 | -0.0612/-0.1194/-0.1101/-0.2279/0.0780/-0.0356/0.0159/-0.0900 | yes |
| 29 | SA_ClO4 | `abs_d_1550nm_d14_d16_d21_d22_d23_d25_d34_d36_a8_ar1083` | 0.0612/0.1194/0.1102/0.2279/0.0781/0.0356/0.0163/0.0900 | 0.0612/0.1194/0.1102/0.2279/0.0781/0.0356/0.0163/0.0900 | yes |
| 30 | SA_ClO4 | `Re_d_lowest_omega_d14_d16_d21_d22_d23_d25_d34_d36_a8_ar1083` | -0.0576/-0.1163/-0.1011/-0.2299/0.0563/-0.0313/-0.0044/-0.0772 | -0.0576/-0.1163/-0.1011/-0.2299/0.0563/-0.0313/-0.0044/-0.0772 | yes |
| 31 | SA_ClO4 | `abs_d_lowest_omega_d14_d16_d21_d22_d23_d25_d34_d36_a8_ar1083` | 0.0576/0.1163/0.1011/0.2299/0.0563/0.0313/0.0046/0.0772 | 0.0576/0.1163/0.1011/0.2299/0.0563/0.0313/0.0046/0.0772 | yes |
| 32 | KDP_a_Fdd2 | `Re_d_1064nm_d15_d24_d31_d32_d33_Fdd2_frame_production_ar1083` | 0.3120/-0.4688/0.3350/-0.4665/-0.1223 | 0.3120/-0.4688/0.3350/-0.4665/-0.1223 | yes |
| 33 | KDP_a_Fdd2 | `abs_d_1064nm_d15_d24_d31_d32_d33_Fdd2_frame_production_ar1083` | 0.3120/0.4689/0.3350/0.4666/0.1223 | 0.3120/0.4689/0.3350/0.4666/0.1223 | yes |
| 34 | KDP_a_Fdd2 | `Re_d_1064nm_d14_d15_d24_d25_d31_d32_d33_d36_tetragonal_frame_production_ar1083` | 0.3904/-0.0784/-0.0784/0.3904/-0.0658/-0.0658/-0.1223/0.4008 | 0.3904/-0.0784/-0.0784/0.3904/-0.0658/-0.0658/-0.1223/0.4008 | yes |
| 35 | KDP_a_Fdd2 | `abs_d_1064nm_d14_d15_d24_d25_d31_d32_d33_d36_tetragonal_frame_production_ar1083` | 0.3904/0.0784/0.0784/0.3904/0.0658/0.0658/0.1223/0.4008 | 0.3904/0.0784/0.0784/0.3904/0.0658/0.0658/0.1223/0.4008 | yes |
| 36 | KDP_a_Fdd2 | `Re_d_1550nm_d15_d24_d31_d32_d33_Fdd2_frame_production_ar1083` | 0.3013/-0.4514/0.3239/-0.4486/-0.1159 | 0.3013/-0.4514/0.3239/-0.4486/-0.1159 | yes |
| 37 | KDP_a_Fdd2 | `abs_d_1550nm_d15_d24_d31_d32_d33_Fdd2_frame_production_ar1083` | 0.3013/0.4514/0.3239/0.4487/0.1159 | 0.3013/0.4514/0.3239/0.4487/0.1159 | yes |
| 38 | KDP_a_Fdd2 | `Re_d_1550nm_d14_d15_d24_d25_d31_d32_d33_d36_tetragonal_frame_production_ar1083` | 0.3764/-0.0751/-0.0751/0.3764/-0.0624/-0.0624/-0.1159/0.3863 | 0.3764/-0.0751/-0.0751/0.3764/-0.0624/-0.0624/-0.1159/0.3863 | yes |
| 39 | KDP_a_Fdd2 | `abs_d_1550nm_d14_d15_d24_d25_d31_d32_d33_d36_tetragonal_frame_production_ar1083` | 0.3764/0.0751/0.0751/0.3764/0.0624/0.0624/0.1159/0.3863 | 0.3764/0.0751/0.0751/0.3764/0.0624/0.0624/0.1159/0.3863 | yes |
| 40 | KDP_a_Fdd2 | `Re_d_lowest_omega_d15_d24_d31_d32_d33_Fdd2_frame_production_ar1083` | 0.2922/-0.4367/0.3145/-0.4336/-0.1106 | 0.2922/-0.4367/0.3145/-0.4336/-0.1106 | yes |
| 41 | KDP_a_Fdd2 | `abs_d_lowest_omega_d15_d24_d31_d32_d33_Fdd2_frame_production_ar1083` | 0.2922/0.4367/0.3146/0.4336/0.1106 | 0.2922/0.4367/0.3146/0.4336/0.1106 | yes |
| 42 | KDP_a_Fdd2 | `Re_d_lowest_omega_d14_d15_d24_d25_d31_d32_d33_d36_tetragonal_frame_production_ar1083` | 0.3645/-0.0722/-0.0722/0.3645/-0.0595/-0.0595/-0.1106/0.3740 | 0.3645/-0.0722/-0.0722/0.3645/-0.0595/-0.0595/-0.1106/0.3740 | yes |
| 43 | KDP_a_Fdd2 | `abs_d_lowest_omega_d14_d15_d24_d25_d31_d32_d33_d36_tetragonal_frame_production_ar1083` | 0.3645/0.0722/0.0722/0.3645/0.0595/0.0595/0.1106/0.3741 | 0.3645/0.0722/0.0722/0.3645/0.0595/0.0595/0.1106/0.3741 | yes |
| 44 | KDP_b_ice | `Re_d_1064nm_d14_d25_d36_production_ar1083` | 0.4125/0.4080/0.4186 | 0.4125/0.4080/0.4186 | yes |
| 45 | KDP_b_ice | `abs_d_1064nm_d14_d25_d36_production_ar1083` | 0.4125/0.4080/0.4187 | 0.4125/0.4080/0.4187 | yes |
| 46 | KDP_b_ice | `Re_d_1550nm_d14_d25_d36_production_ar1083` | 0.3973/0.3929/0.4031 | 0.3973/0.3929/0.4031 | yes |
| 47 | KDP_b_ice | `abs_d_1550nm_d14_d25_d36_production_ar1083` | 0.3973/0.3929/0.4031 | 0.3973/0.3929/0.4031 | yes |
| 48 | KDP_b_ice | `Re_d_lowest_omega_d14_d25_d36_production_ar1083` | 0.3844/0.3801/0.3900 | 0.3844/0.3801/0.3900 | yes |
| 49 | KDP_b_ice | `abs_d_lowest_omega_d14_d25_d36_production_ar1083` | 0.3844/0.3801/0.3900 | 0.3844/0.3801/0.3900 | yes |
| 50 | SA_ClO4 | `max_abs_d_1064nm_nbs1012_a8_ar1083` | 0.1807 | 0.1807 | yes |
| 51 | SA_ClO4 | `powder_SHG_x_KDP_1064nm_nbs1012_a8_ar1083` | 0.171 | 0.171 | yes |
| 52 | SA_ClO4 | `powder_SHG_x_KDP_b_1064nm_nbs1012_a8_ar1083` | 0.182 | 0.182 | yes |
| 53 | SA_ClO4 | `powder_SHG_x_KDP_1064nm_nbs1518_a8_ar1083` | 0.211 | 0.211 | yes |
| 54 | SA_ClO4 | `powder_SHG_x_KDP_b_1064nm_nbs1518_a8_ar1083` | 0.225 | 0.225 | yes |
| 55 | SA_ClO4 | `powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_a8_ar1083` | 27.39 | 27.39 | yes |
| 56 | SA_NO3 | `powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_693_924_ar1083` | -5.17 | -5.17 | yes |
| 57 | SA_NO3 | `powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_optB88geom_ar1083` | 0.39 | 0.39 | yes |
| 58 | SA_NO3 | `powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_693_924_optB88geom_ar1083` | -5.30 | -5.30 | yes |
| 59 | SA_NO3 | `nband_sum_scan_rel_change_max_abs_d_1064nm_693_924_optB88geom_ar1083` | 0.56 | 0.56 | yes |
| 60 | SA_NO3 | `nband_sum_scan_rel_change_max_abs_d_1550nm_693_924_optB88geom_ar1083` | 0.66 | 0.66 | yes |
| 61 | SA_NO3 | `nband_sum_scan_rel_change_max_abs_d_lowest_omega_693_924_optB88geom_ar1083` | 0.75 | 0.75 | yes |
| 62 | SA_NO3 | `max_abs_d_over_KDP_a_d36_1064nm_optB88geom_ar1083` | 2.574 | 2.574 | yes |
| 63 | SA_NO3 | `max_abs_d_over_KDP_b_d36_1064nm_optB88geom_ar1083` | 2.464 | 2.464 | yes |
| 64 | SA_NO3 | `powder_SHG_PM_x_KDP_a_1064nm_IPA_ar1083` | 0.700 | 0.700 | yes |
| 65 | SA_NO3 | `powder_SHG_PM_x_KDP_b_1064nm_IPA_ar1083` | 0.398 | 0.398 | yes |
| 66 | KDP_a_Fdd2 | `Kleinman_spread_lowest_omega_production_ar1083` | 7.1 | 7.1 | yes |
| 67 | KDP_b_ice | `Kleinman_spread_lowest_omega_production_ar1083` | 2.5 | 2.5 | yes |
| 68 | KDP_c_midH | `d36_1064nm_production_ar1083` | 0.4634 | 0.4634 | yes |
| 69 | KDP_c_midH | `d36_lowest_omega_production_ar1083` | 0.4315 | 0.4315 | yes |
| 70 | SA_NO3 | `d_par_sq_powder_1064nm_production_ar1083` | 0.37325 | 0.37325 | yes |
| 71 | SA_NO3 | `d_Kleinman_sym_vector_part_norm_1064nm_production_ar1083` | 0.6080 | 0.6080 | yes |
| 72 | SA_NO3 | `d_Kleinman_sym_septor_part_norm_1064nm_production_ar1083` | 2.2887 | 2.2887 | yes |
| 73 | SA_NO3 | `d_Kleinman_sym_vector_part_angle_from_a_1064nm_production_ar1083` | -173.3 | -173.3 | yes |
| 74 | SA_NO3 | `d_par_sq_powder_lowest_omega_production_ar1083` | 0.27041 | 0.27041 | yes |
| 75 | SA_NO3 | `d_Kleinman_sym_vector_part_norm_lowest_omega_production_ar1083` | 0.5083 | 0.5083 | yes |
| 76 | SA_NO3 | `d_Kleinman_sym_septor_part_norm_lowest_omega_production_ar1083` | 1.9565 | 1.9565 | yes |
| 77 | SA_NO3 | `d_Kleinman_sym_vector_part_angle_from_a_lowest_omega_production_ar1083` | -179.2 | -179.2 | yes |

## 3. Notes, references and claims

**Numbers in the notes.** Each was recomputed and found verbatim. They include:
- the full-precision quotients and the rounded-row quotients, e.g. 2.38997 / 2.38972 and 2.46439 / 2.46464 → 2.465;
- the 1550 nm and static companion values;
- the SA_ClO4 trend values 0.451 / 0.519 / 0.558 and 0.432 / 0.497 / 0.534;
- ⟨d∥²⟩ to 6 decimals, the "with Im d" values and the ⟨d⊥²⟩ ratios;
- the Im d lists and the largest |Im d|;
- the KDP_a polar share: 14.5 / 14.2 / 13.9 % at 1064 nm / 1550 nm / static;
- the opposite-sense d36_t: −0.4008 / −0.3863 / −0.3740;
- the steps: +27.39 % (1550 nm +28.50 %, static +28.49 %); 1012→1518 +18.82 %; 1518→2024 +10.56 %; −5.17 / −5.12 /
  −5.04 %; +0.39 / +0.18 / +0.05 %; −5.30 / −5.31 / −5.30 %;
- the optB88 max|d| pairs: 1.0260 → 1.0317, 0.9533 → 0.9597, 0.8964 → 0.9032;
- the PM sub-values: type I/II, meridian, D vectors, with Im, × Fresnel, total/2.5;
- the Kleinman Re chi sets;
- KDP_c: Im 0.0049 / 0.0028, d14 = d25 0.4527 / 0.4217, |d36|/0.39 = 1.188 / 1.106;
- the invariants: |D|, |d|, |d − D|, t, |t|, the shares 6.6 / 93.4 % and 6.3 / 93.7 %;
- the variant and optB88 invariants;
- the angles to +a, +c and +z: 173.3 / 79.7 / 96.7° and 179.2 / 73.8 / 90.8°.

**L-number references.** All 46 distinct L-numbers cited resolve to the intended (system, quantity) in summary.csv.
L118 was parsed with fields 9+ joined. None of the duplicate-key lines (L2/L3, L8/L9, L17/L18, L225/L306) is cited.
These claims about existing rows were confirmed:
- **Values quoted in earlier notes:**
  - L180 note 2.390;
  - L169 and L205 notes 2.126;
  - L205 note 2.341 and 2.490;
  - L187 note "rms 0.611 / 0.249", 14.5 % and 0.37325;
  - L203 note 0.37325, 0.700 and 0.398;
  - 0.699966 in L215, L216, L607 and L608;
  - L574 note 0.7000 and "no production row";
  - L560 note 2.574 and 2.464;
  - L166 note 7.1 %; L199 note 2.5 %;
  - L322 and L323 notes 0.1807;
  - L192 note −5.17;
  - L221 cites the KDP_c production JSON and IPA Δn 0.04783.
- **The L191 note:** −0.06 / +0.70 / +1.05 % and "d12 … 8.4 %". The max-component crossover d12 / d33 / d11 at
  462 / 693 / 924 bands is confirmed from the JSONs: max_abs_d_component of the nbs462, nbs693 and production files.
- **The "+0.56 %" text** is in the notes of exactly 22 rows in L559–L613. The same holds for +0.66 % and +0.75 %.
- **Earlier Re d lists.** The production lists in the notes of L180, L559, L561, L563, L169 and L323–L325 equal the new
  value fields at 4 decimals.
- **GONOGO_TABLE.md** (bba65830): lines 32–37 (d_eff,rms column), 34 and 123 (KDP (c) MISSING), 87–89 (proceed rule;
  ClO4 NOT met at line 88) and 130 (Q4) say what the notes cite. The section-2 trend table (lines 48–49) holds
  0.171 / 0.182 and 0.211 / 0.225.
- **Decision files:**
  - DECISION_SHG_REPORTING.md: "~19 %"; the trend at 1012 / 1518 / 2024.
  - G8 ruling: +0.56 / +0.66 / +0.75 %.
  - ERRATA.md: relax_fixedcell.out.
- **Provenance:**
  - KDP_c run_meta_optic_hse.txt: piserver, f311c739, `-n 1`, src `/data/runs/ar1083/ref/KDP_c_midH`, 16 Nov.
  - The SA_NO3 nbs693 log gives `mpi_procs: 4`.
  - The 2024 and 1012 SA_ClO4 JSONs have dir `analysis_SA_ClO4_a8`; the 1518 JSON has `a8w2`, as the README says.

**No stale statements.** Every "not tested" refers to KDP_a, KDP_b or KDP_c band convergence on the 10.8.3 route, which
is correct. "2/f" appears only in the route note that limits L149 to the superseded route-R rows. There are no INTERIM,
route-R, US-Delta or production_ar1083-1012 SA_ClO4 inputs, and no "vc-relax" anywhere. The level_of_theory copied from
L169–L171, L323–L325 and L331 now carries the ERRATA fixed-cell label.

## 4. Format and bookkeeping

- **Header and line endings.** The header equals summary.csv L1 byte for byte. Only CRLF line endings. 9 fields in
  every row.
- **Row fields.** date 2026-12-02 and git_commit PENDING_COMMIT in all 77 rows.
- **Keys.** All 77 (system, quantity) keys are unique, and none is in summary.csv.
- **SA_ClO4 notes.** All 17 start with "NOT BAND-CONVERGED", exactly once.
- **Cited md5s.**
  - Every md5 prefix cited in source_file, level_of_theory and note matches the file: 32 path/md5 pairs, plus
    kdpb_benchmarks e956cd44.
  - The 33 non-own files in `candidate_rows_map.json` are in the current HEAD 49f96b4 with the cited md5. Checked with
    `git show`; summary.csv on its first 624 lines.
  - The 5 own files match their cited md5.
- **Builder's `--check`.** `make_rows.py --check` was run on the Pi only to confirm reproducibility: "CHECK OK: 77 rows
  reproduced byte for byte". It is read-only, and the md5s of the candidate file and map were unchanged afterwards.
- **README.** Its row table equals the candidate file (77 rows: system, quantity pattern, value, unit).
  `independent_check.json` reports 1486 checks, 0 fail, 0 differences.
- **Rounding** follows the comparable rows:
  - d in pm/V: 4 decimals (L164, L180, L559);
  - max|d|/d36: 3 decimals (L204);
  - % steps: 2 decimals (L192, L322);
  - Kleinman %: 1 decimal (L175, L186);
  - PM: 3 decimals (L574).
  - Powder ratios have 3 decimals against 2 in L187/L203. This is a declared deviation, consistent with the GONOGO
    cells.
- **Units.** `(pm/V)^2` and `deg` are new as stand-alone units. Both are declared, and `deg` already occurs inside the
  composite unit `%/%/%/deg`.

## 5. S2_DEFAULTS compliance (items that apply)

| Item | Status |
|---|---|
| D-1 | Full-precision JSON sources, rounded once. Both values are given wherever the rounded-row quotient differs (row 63: 2.464 / 2.465). |
| D-4 | No Zhang number is used. The norms and ⟨d∥²⟩ are frame-independent. The angle row states that it is frame- and sense-dependent and is a D-9 check, not a Zhang comparison. |
| D-6 | Every new salt/KDP ratio exists against both KDP_a and KDP_b, or is the companion of an existing row (L204, L205, L203). The step rows state "identical against KDP_b_ice". KDP_c is labelled pipeline check / saddle-point reference, SI only, not a ratio reference. |
| D-7 | Handled correctly. The rows give both moduli (0.9578 / 0.9432) and both Re values (−0.9577 / 0.9431), and state that D-7 itself mixes \|d11\| with Re d33 (minor note 6). |
| D-8 | The SA_ClO4 flag is first in all 17 rows. The powder-ratio band change is its own row (27.39 %). The NOT-met statement is qualified "at each of the three band counts, while the ratio still rises". |
| D-9 | The angle-row note names ⟨u⟩, the N→S charge-transfer mean in the a–c plane. |
| D-14 | Each tensor has an \|d\| row and a signed-Re row. |

**Scope.** Optics only. "Proton" appears only as "proton-ordering polar part" of the KDP_a tensor, which is not
energetics. Structures are cited as X-ray cells (COD 1577091); there is no claim of own growth or diffraction.

**No unflagged contradiction with existing rows.** Each value restated from a note (2.390, 2.126, 2.341, 2.490, 0.700,
0.398, 2.574, 2.464, 7.1 %, 2.5 %, −5.17 %, 0.37325, 0.1807) equals it. The 2.465-from-rounded case is explained.

## 6. Fix required before append

1. **SA_H2PO4 tensor rows #20–#25: add the component-level band and scissor caveat.**
   - **Current wording.** The notes say only "band check MET over 506 -> 1012 (L196 +4.05 %…)". That is a max|d|
     criterion. These rows publish the individual components, including Re d33 = −0.0130 / +0.0201 / +0.0435 pm/V
     (1064 nm / 1550 nm / static).
   - **The caveats already of record:**
     - L196: "506 -> 1012 components change by up to 30.3 % of max|d| (d32, 1064 nm; d33 20.1 %…; Re d32 … not
       monotonic); Re d33 changes sign at the static point and 1550 nm".
     - L195: "Re d33 (smallest component) changes sign between −0.3 and +0.3 eV".
   - **Change.** In make_rows.py, add one clause to these six notes citing L196 and L195. Example: "components are less
     settled than max|d|: 506 -> 1012 changes up to 30.3 % of max|d| (d32), Re d33 changes sign with nband_sum (1550 nm,
     static) and with the scissor (∓0.3 eV, L195)". Then regenerate and rerun `--check`.

**Recommended, same generator change (not blocking):**
- **SA_NO3 tensor rows #14–#19.** Add "462 -> 924 components move up to 17.4 % of max|d| (d12), 8.4 % on 693 -> 924
  (L191 note)". I confirmed it from the 462 JSON: Δd12 = −17.4 % of max|d|.
- **SA_ClO4 tensor rows #26–#31.** Add "per-component 1012 -> 2024 changes up to 24.2 % of max|d| (d21; L322 note)".
  Confirmed: d21 moves by 24.2 % of max|d|, which is 43.9 % of d21 itself. That is larger than the 19.15 % quoted for
  max|d|.

## 7. Minor notes (optional)

1. **Row #66, KDP_a Kleinman spread.** Its level_of_theory ends with the L164 frame string "KDP tetragonal frame = R (45
   deg about c) x Fdd2 calculation frame". The spread is taken over the Fdd2-frame sets d15/d31 and d24/d32. The note
   states the Fdd2 frame correctly. For consistency with rows #32–#43, append "; this row: KDP_a Fdd2 calculation frame
   x||a_o, y||b_o, z||c (point group mm2)".
2. **Row #64 level_of_theory** has a doubled label: "KDP_a_Fdd2 KDP_a Fdd2 calculation frame".
3. **The KDP-reference band caveat is used unevenly.** "band convergence not tested on the 10.8.3 route (F11 …)" is in
   row #6 (vs KDP_b) and the KDP rows. It is not in the other ratio rows: #1–#5, #7, #8, #51–#54, #62–#65. The band-step rows #55–#58 do not need it, because the KDP reference cancels. Add it to all
   ratio rows, or to none.
4. **KDP_a tetragonal-frame |d| rows #35, #39, #43** carry no Im information, unlike all other abs rows. The signed-Re
   rows #34, #38, #42 have the Im list, so this is cosmetic.
5. **Row #57 (source_file).** The optB88 462-band run is cited with the archive's parent folder
   `/root/sulfa-nlo-archive/skdt/s8/item36/final/item36/SA_NO3/optb88_ar1083`. The run itself is in the subfolder
   `optic_hse_nbs462`, which exists. Append it for precision.
6. **D-7 wording (lead's file, not the builder's).** S2_DEFAULTS D-7 prints "d11 0.9578 and d33 0.9431". That pairs a
   complex modulus with a signed Re value. With D-14, quote 0.9578 / 0.9432 (moduli). Anantha approved D-7, so the
   wording change is the lead's or Anantha's call.
7. **Process order for `--commit`.** The rows cite exact md5s of S2_DEFAULTS.md (cab92b6a), GONOGO_TABLE.md (bba65830),
   2026-12-02_S2_start.md (1a436c23), ERRATA.md (9a75b375) and others. `--commit` refuses a commit in which any of them
   differs. Commit this folder and stamp before the go/no-go table is regenerated (S2-5) or S2_DEFAULTS.md is edited.
   Otherwise, regenerate the rows against the new md5s.
8. **The README says HEAD 110b628.** HEAD is now 49f96b4. The cited files are unchanged, so this needs no action.
9. **SA_ClO4 powder ratio (builder's question 1).** The ratio rises monotonically, with shrinking steps: +18.8 %, then
   +10.6 %.
   - Extrapolating those steps (my rough check, not a result and not to be quoted) leaves both references below 0.3.
     Against KDP_b it comes close to 0.3.
   - The rows' wording "NOT met … at each of the three band counts, while the ratio still rises" is therefore the right
     strength. It should not be shortened to an unqualified "NOT met" in the text.
   - The DECISION_SHG_REPORTING trigger (max|d| at 1518 outside the 1012–2024 range) is not met: the trend is monotonic.
10. **GONOGO_TABLE.md line 48** cites "(L331)" for the 1012-band trend file. L331 is the 1518-band row. Row #50 now gives
    the 1012 point its own row. Correct the reference when the table is reissued.

## 8. Reproduce

```
# msi, ~/s2_20261202_verify/shg (repo/ and archive/ hold the staged inputs; STAGED.md5 in each)
/data/miniforge3/envs/py/bin/python -I verify_shg.py repo archive verify_out.json
# expected: "checks 635 fail 1" (the one fail = the 'largest |Im d|' phrase absent from the 6 KDP_a tetragonal rows; minor note 4)
```
