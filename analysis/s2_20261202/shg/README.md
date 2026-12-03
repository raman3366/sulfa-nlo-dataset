# S2 track "shg": candidate summary.csv rows (2 Dec 2026)

This folder is session S2's post-processing of SHG outputs that are already archived. It runs no new DFT. The only
compute is Python arithmetic on archived optic analysis JSONs. The output is `candidate_rows.csv`: **77 candidate rows**.
They have not been appended to `results/summary.csv`. The `git_commit` field is set to `PENDING_COMMIT`.

The rows cover:
- the go/no-go DERIVED cells;
- the full production d tensors;
- band and protocol trends;
- KDP_c SI rows;
- frame-independent invariants of the SA_NO3 tensor.

The rows build on summary.csv as of record: lines L1–L624, md5 `15681bccc79c2852baa1471e37f967d2`. Line numbers L<n> are physical line numbers, and line 1 is the header.

**Revised 2 Dec 2026 after the independent verification** (`VERIFY.md`, verdict READY-WITH-FIXES, 77 of 77 values
identical). The required fix and the cheap minor notes are applied in the generator and the rows were regenerated. No
value, key, unit or row order changed; only note, level_of_theory and source_file text. See "Fixes after VERIFY.md" at
the end.

## Files

| file | md5 | what |
|---|---|---|
| `compute_shg.py` | 21f1177bf35b72cffccade386135ffab | numpy path; it imports `scripts/optics_tools.py` `powder()`/`tensor()` as `scripts/gonogo_table.py` does; output `shg_values.json` |
| `shg_values.json` | 011712e9deac5b467f58cac53534630b | every full-precision number the rows use |
| `independent_check.py` | f99c78bf613c3124839ee4dc18684187 | second code path, stdlib only (no numpy, no optics_tools); it compares against older derived files and against printed values |
| `independent_check.json` | 44f059ebef717bd63b2df5694348fbff | 1486 checks: 0 FAIL, 0 differ beyond rounding → PASS |
| `make_rows.py` | 66f380b03d5ea96aef5a176d3d420aa9 | rows generator, stdlib; `--check` and `--commit HASH` (revised after VERIFY.md; was 8814a016) |
| `candidate_rows.csv` | b143970efad87b0bc21d793daa0088e8 | 77 rows; header = summary.csv line 1; CRLF; `PENDING_COMMIT`; date 2026-12-02 (was d1a750b1, the file VERIFY.md checked) |
| `candidate_rows_map.json` | 0c58f971840763e300cfcdbf1a9c2cd5 | for each row, the shg_values.json fields it uses, plus the full md5 of every cited file (41 files: 36 repository files + 5 own; was 38) |
| `fix_component_check.py` | 142f29ca6a4443f405db7b969c2215f3 | check of the changes after VERIFY.md, stdlib; reads the raw analysis JSONs, not shg_values.json; `--check` |
| `fix_component_check.json` | 33327c96a38d780bed9b326ed5a1e948 | 131 checks, 0 fail → PASS; the recomputed component changes at all three points |
| `VERIFY.md` | 563fe0ed4e9658bb6f80d1a010fd49b5 | the independent verifier's verdict (not written by this track; unchanged) |

The scripts ran on piserver in `/data/work/s2_20261202/shg/`, under `~/.venvs/sulfa/bin/python -I` (Python 3.12.3, numpy 2.5.4). Inputs were staged into `mirror/` with rsync: 41 repository files, plus the three scripts. md5 matched on both ends. The outputs above were pulled back here, again with md5 matching on both ends.

The revision ran on piserver in a new folder, `/data/work/s2_20261202/shg/fix1/` (the first run's folder is untouched).
Staged there with rsync and `md5sum -c` OK on 52 files (`fix1/STAGED.md5`): the 41 repository files of the first run
plus four SA_H2PO4 scan JSONs into `fix1/mirror/`, the six scripts and own data files into `fix1/`, and the previous
candidate file (d1a750b1) into `fix1/prev/`. Outputs pulled back with md5 equal on both ends. compute_shg.py,
shg_values.json, independent_check.py and independent_check.json are unchanged and were not rerun.

## How to rerun

```
# piserver, from /data/work/s2_20261202/shg (mirror/ = the staged repo files)
python -I compute_shg.py --root mirror --out shg_values.json [--check]
python -I independent_check.py --root mirror --values shg_values.json --out independent_check.json
python -I make_rows.py --root mirror [--check]
# piserver, the revision after VERIFY.md, from /data/work/s2_20261202/shg/fix1 (prev/ = the previous candidate d1a750b1)
python -I make_rows.py --root mirror [--check]
python -I fix_component_check.py --root mirror --cand candidate_rows.csv --map candidate_rows_map.json \
    --prev prev/candidate_rows.csv --out fix_component_check.json [--check]
# Pi, from the repository (seconds)
python3 -I analysis/s2_20261202/shg/make_rows.py --root /root/workspace/R012_sulfa-nlo --check
python3 -I analysis/s2_20261202/shg/fix_component_check.py --root /root/workspace/R012_sulfa-nlo \
    --cand analysis/s2_20261202/shg/candidate_rows.csv --map analysis/s2_20261202/shg/candidate_rows_map.json \
    --prev <copy of the previous candidate, md5 d1a750b1> --out analysis/s2_20261202/shg/fix_component_check.json --check
python3 -I analysis/s2_20261202/shg/make_rows.py --root /root/workspace/R012_sulfa-nlo --commit <HASH>
```

The previous candidate file (d1a750b1) is kept at `piserver:/data/work/s2_20261202/shg/candidate_rows.csv` and
`piserver:/data/work/s2_20261202/shg/fix1/prev/candidate_rows.csv`. `fix_component_check.py --check` compares every
field except `python` (the Pi and piserver differ there).

`--check` regenerates the rows and requires byte-for-byte equality with the file on disk, except in the `git_commit` field. If summary.csv already holds an appended row with the same key, `--check` also requires that row to be identical.

`--commit HASH` does three things:
1. It runs `git cat-file` on HASH.
2. It checks the md5 of `git show HASH:path` for every cited file. For summary.csv it checks only the first 624 lines, so the stamp still works after later appends.
3. Only then does it write HASH into `git_commit`.

The refusal paths were tested (unknown hash; a commit that lacks this folder). The stamping itself waits for the commit that adds this folder.

## Sources (md5 checked before use)

| key | file | md5 | origin (machine:path; archive) |
|---|---|---|---|
| NO3 | results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json | 81730d4e… | snlo-s1:/data/runs/ar1083/SA_NO3/production_ar1083, optic c038e3cd, 4 ranks; /root/sulfa-nlo-archive/skdt/s1/ar1083/SA_NO3/production_ar1083 |
| NO3_462, NO3_693 | …/production_ar1083/optic_hse_nbs462/693_analysis.json | 19e2c66b…, 3f46432d… | same run directory (scan inputs), 4 ranks |
| H2PO4 | results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json | 0c13fb5e… | msi:/data/runs/ar1083/SA_H2PO4/production_ar1083, 1 rank; /root/sulfa-nlo-archive/msi/ar1083/SA_H2PO4/production_ar1083 |
| ClO4 (2024), ClO4_1012, ClO4_1518 | results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs{2024,1012,1518}_analysis.json | ae795c50…, c21db3b4…, f27155e5… | snlo-s4:/data/runs/conv/nb22/SA_ClO4/a8/runs, optic c038e3cd, 1 rank per job; /root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs (MD5SUMS.w1, w2 for 1518) |
| KDP_a | results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json | 6105ddfb… | piserver:/data/runs/ar1083/KDP_a_Fdd2/production_ar1083, ARM64 optic f311c739, 1 rank |
| KDP_b | results/stage3/KDP_b_ice/production_ar1083/optic_hse_analysis.json | eeae75c7… | piserver:/data/runs/ar1083/KDP_b_ice/production_ar1083, ARM64 optic f311c739, 1 rank |
| KDP_c | results/stage3/KDP_c_midH/production_ar1083/optic_hse_analysis.json | 44048ef4… | piserver ARM64 optic f311c739, 1 rank, 16 Nov (run_meta_optic_hse.txt); /root/sulfa-nlo-archive/piserver/ar1083/KDP_c_midH/production_ar1083 |
| OB (924) | results/stage3/SA_NO3/optb88_ar1083/optic_hse_analysis.json | 0a72bfa6… | snlo-s8:/data/runs/item36/SA_NO3/optb88_ar1083/optic_hse, 6 ranks |
| OB_462 | …/optb88_ar1083/optic_hse_nbs462_analysis.json | 7bbced3b… | O3, snlo-s8 …/optic_hse_nbs462, 4 ranks |
| OB_693 | …/optb88_ar1083/optic_hse_nbs693_analysis.json | 4f3720ac… | O4, piserver ARM64 optic f311c739, 1 rank; /root/sulfa-nlo-archive/piserver/item36_g8/o4_nbs693 |
| pm_a / pm_b | validation/optic1083/s18/san_phase_matched.json, validation/optic1083/p6/kdpb_san_phase_matched.json | d7853ff5…, b5274f1d… | msi (san_phase_matched.py abeb0eb3, kdpb_san_phase_matched.py f7235730) |
| H2PO4 506-band, −0.3 eV, +0.3 eV (added after VERIFY.md; read by make_rows.py for the component caveat) | results/stage3/SA_H2PO4/production_ar1083/optic_hse_nbs506_analysis.json, …/optic_hse_minus300meV_analysis.json, …/optic_hse_plus300meV_analysis.json | d43572db…, 887628f3…, 33eca53a… | msi:/data/runs/ar1083/SA_H2PO4/production_ar1083, optic c038e3cd, 1 rank (source_file of L195/L196); /root/sulfa-nlo-archive/msi/ar1083/SA_H2PO4/production_ar1083 |

Code and reference files used: scripts/optics_tools.py 1196a3fe, scripts/gonogo_table.py 98fe3535, structures/ordered/kdp_models.json 1ec1fe57.

Decision files cited in the notes: reports/decisions/2026-12-02_S2_start.md bb411a5f, reports/s2_20261202/S2_DEFAULTS.md
fbcb40a4 (both as committed in ca85475; the first build cited the earlier versions 1a436c23 / cab92b6a, see "Fixes after
VERIFY.md", minor note 7), reports/decisions/2026-12-01_G8_ruling.md 71e2dd75, results/ERRATA.md 9a75b375,
validation/optic1083/a8/DECISION_SHG_REPORTING.md 5dd8d815.

Files used for checks only:
- validation/optic1083/p6/kdpb_benchmarks.json e956cd44
- validation/optic1083/s18/san_powder_benchmark.json 9ae95f52
- reports/item36_20261129/c/g8_evidence/o4_analysis/powder_steps_462_693_924.json b61a1819
- …/scan_SA_NO3_optb88_462_693_924_steps.json aaff3274
- reports/item36_20261129/c/c1_powder/san_powder_benchmark_O1.json 23d455b0
- …/powder_kdpb.json dc1fd438
- reports/gonogo/GONOGO_TABLE.md bba65830
- reports/s2_20261202/inventory/A2_shg_rows.md 42eb11c2
- results/stage3/SA_H2PO4/production_ar1083/optic_hse_nbs253_analysis.json f6ffb123 (fix_component_check.py only: Re d32
  at 253 bands, quoted from the L196 note)

Every cited non-own file (36) is in HEAD (edb49ab) with the cited md5 (checked read-only with `git show` on 2 Dec; the
first build was checked at 110b628).

Superseded inputs were not used:
- INTERIM rows;
- the route-R 10.0.3 SHG rows (L149; e.g. KDP_c L69/L70);
- US-Delta HSE estimates;
- the SA_ClO4 production_ar1083 1012-band SHG.

The SA_ClO4 rows of record are A8 L322–L331, and the 1012/1518-band A8 files are used only as band-trend points. Where a level_of_theory is taken from a row whose label says "vc-relaxed" (L169–L171, L323–L325, L331), it is rewritten to "PBE+D3(BJ) fixed-cell geometry at the X-ray cell (results/ERRATA.md …)".

## Formulas and conventions

- **d tensor.** ABINIT 10.8.3 optic (IPA, length gauge), do_antiresonant .FALSE., SHG = (R+AR)/2 (chi_scale 0.5). Components are d_il = χ_ijk/2 in pm/V.
- **Photon energies.** "1064" = 1.16527 eV, "1550" = 0.79990 eV. "lowest_omega"/static = 0.008163 eV.
- **max|d|** is the complex modulus (`max_abs_d_pm_V`). **d36 of a KDP reference** is |Re kdp.d36_t| in the tetragonal frame.
- **Powder average.** ⟨d∥²⟩ = `optics_tools.powder(tensor(Re d))`, 40,000 Fibonacci directions. This is the call `gonogo_table.py powder_par()` makes. The ratio is ⟨d∥²⟩(salt)/⟨d∥²⟩(KDP), and d_eff,rms = √⟨d∥²⟩.
- **Independent powder average.** The exact pairing sum gives ⟨d∥²⟩ = (2|D|² + 3|t|²)/35. D_ijk = (d_ijk + d_jki + d_kij)/3, and t_i = Σ_j D_ijj. The Fibonacci and exact values agree to a relative 1e-4. Every ratio is equal at its row precision.
- **Vector and septor parts.** D1_ijk = (t_i δ_jk + t_j δ_ik + t_k δ_ij)/5, so |D1| = √(3/5)|t|. D3 = D − D1, and |D3|² = |D|² − |D1|².
- **Point group m, explicit forms:**
  - D_xxx = d11, D_zzz = d33;
  - D_xyy = (d12 + 2d26)/3, D_xzz = (d13 + 2d35)/3;
  - D_xxz = (2d15 + d31)/3, D_yyz = (2d24 + d32)/3;
  - t_y = 0.
- **Angle of the vector part** = atan2(t_z, t_x), measured from +a toward +z. Here z = x × y, the c* direction. β = 107.039° is taken from the conventional cell in the JSON.
- **KDP_a tetragonal frame.** R comes from kdp_models.json, with rows x_t = (1,−1,0)/√2, y_t = (1,1,0)/√2, z. Its theta_deg = −45 is the angle of the axes. Acting on components, v_t = R v_o, and R = Rz(+45°).
  - d_t = R R R d_o, which gives d36_t = (d31 − d32)/2, d14_t = d25_t = (d15 − d24)/2, d31_t = d32_t = (d31 + d32)/2, d15_t = d24_t = (d15 + d24)/2, d33_t = d33.
  - The opposite sense (Rᵀ) gives d36_t = −0.4008. The stored setting is therefore the one with d36_t > 0, as in L164.
- **Band step** = (x_b − x_a)/x_b × 100, with b the larger nband_sum (the convention of L192/L322/L613).
- **Component change** (component caveat of the tensor rows, added after VERIFY.md) = |Re d_c(b) − Re d_c(a)| /
  max|d|(b) × 100 at the same photon energy, with b the larger nband_sum. This is the measure of the L191, L196 and
  L322 notes; make_rows.py reproduces their printed 1064 nm values from it. A sign change means Re d_c(a) · Re d_c(b) < 0.
  For SA_ClO4 the change is also given relative to |Re d_c(b)| of the same component.
- **Kleinman spread** = (max − min)/max|·| over Re χ of a set at the lowest ω (scripts/optic_analysis.py).
- **Phase-matched (PM) ratio.** S_PM = 3/8 J_I + 1/2 J_II (san_phase_matched.py). The value is the JSON field `total`, and make_rows.py re-checks it as S_PM(SA_NO3)/S_PM(KDP).
- **Frames:**
  - SA_NO3 (Cc), SA_H2PO4 (Pc), SA_ClO4 (P2₁): x‖a, y‖b, z = x × y.
  - KDP_a: Fdd2 frame x‖a_o, y‖b_o, z‖c, and the tetragonal frame above.
  - KDP_b and KDP_c: the tetragonal frame, which is their calculation frame.

## Checks run

1. **compute_shg.py.** It checks the md5 of every input. It then asserts:
   - system, point group, nband_sum and scissor;
   - route (R+AR)/2, chi_scale 0.5 and version 10.8.3;
   - the allowed and forbidden components;
   - max|d| re-derived from d_pm_V;
   - the tetragonal d_t against the kdp block of the JSON (8e−17);
   - the exact split |D|² = |D1|² + |D3|² and orthogonality;
   - S_PM consistency.

   `--check` reproduces shg_values.json byte for byte.
2. **independent_check.py** (stdlib) runs 1486 checks, and all pass:
   - per-component values, moduli and max|d|;
   - exact versus Fibonacci powder averages;
   - the README relations for KDP_a;
   - the explicit point-group-m invariants;
   - every ratio and step recomputed;
   - kdpb_benchmarks.json, powder_steps_462_693_924.json, scan_…_steps.json, san_powder_benchmark(_O1).json and powder_kdpb.json reproduced to 1e−10…1e−14;
   - every value printed in GONOGO_TABLE.md §2 (DERIVED cells, d_eff,rms column, SA_ClO4 trend table);
   - the values in the notes the new rows replace: L164–L166, L169, L180, L187, L192, L197–L199, L203–L205, L215, L322–L325, L559–L563, L572–L574, L613;
   - the JSON-only values quoted in inventory A2.

   Every value equals the printed number at the printed decimals: **no difference beyond rounding**. A rerun reproduces independent_check.json byte for byte.
3. **make_rows.py** stops on any of the following:
   - a cited L-number whose (system, quantity[, value]) is not what it expects;
   - a (system, quantity) key already in summary.csv, or a duplicate key inside the file;
   - "vc-relax", a newline or a brace left in a text field;
   - an SA_ClO4 note that does not start with the option-A flag (exactly once);
   - a value that differs from its go/no-go cell or note value;
   - (added after VERIFY.md) a component change at 1064 nm that does not reproduce the printed text of the L191, L196,
     L195 or L322 note, a sign-change pattern other than the one L196 states (none at 1064 nm, Re d33 at 1550 nm and
     static), or an SA_H2PO4 scan file whose nband_sum, scissor, route or optic version is not the expected one.

   `--check` passed on piserver and on the Pi (first build and revision).
4. **fix_component_check.py** (stdlib; added after VERIFY.md; it reads the raw analysis JSONs and does not use
   make_rows.py or shg_values.json) runs 131 checks, and all pass (`fix_component_check.json`):
   - md5 of every cited file (own files next to the script, the others under --root) and of summary.csv L1–L624;
   - nband_sum, scissor, route (R+AR)/2 and version 10.8.3 of the ten scan files used;
   - every component-caveat number recomputed at 1064 nm, 1550 nm and the lowest omega and found in the notes of the
     18 salt tensor rows (rows 14–31), and the caveat in no other row;
   - the quoted texts of L191, L195, L196 (including Re d32 at 253 / 506 / 1012 bands, from the 253-band file), L242 and
     L322 equal the recomputed numbers;
   - the KDP-reference band clause, once and for the right model, in each of the 16 ratio rows (unit x KDP) and in no
     other row;
   - the minor-note fixes (rows 57, 64, 66 and the six KDP_a tetragonal rows);
   - against the previous candidate (d1a750b1): system, quantity, value, unit, date, git_commit and row order identical;
     level_of_theory changed only in rows 64 and 66, source_file only in row 57.

   A rerun on the Pi reproduces fix_component_check.json (all fields except the Python version).

Things noted in the comparisons. None is a value difference.
- **optB88 / KDP_b ratio from rounded inputs.** From the rounded rows, L560/L197 = 1.0317/0.4186 = 2.4646, which rounds to 2.465. The full-precision value, and the value in the L560 note, is 2.464. The row note gives both (D-1).
- **D-7 mixes two quantities.** It prints 0.9578 (|d11|, complex modulus) beside 0.9431 (Re d33). The modulus |d33| is 0.9432. The rows state both forms.
- **L323's source_file analysis directory.** It names `…/analysis_SA_ClO4_a8w2`. The `dir` field of the 2024- and 1012-band JSONs reads `…/analysis_SA_ClO4_a8`; only the 1518 JSON reads `a8w2`. Bookkeeping only. The new rows cite the run directory and the archive, not the analysis directory.

## Rows (77)

| # | system | quantity | value | unit |
|---|---|---|---|---|
| 1 | SA_NO3 | `max_abs_d_over_KDP_a_d36_1064nm_production_ar1083` | 2.390 | x KDP |
| 2 | SA_H2PO4 | `max_abs_d_over_KDP_a_d36_1064nm_production_ar1083` | 2.126 | x KDP |
| 3 | SA_ClO4 | `max_abs_d_over_KDP_a_d36_1064nm_a8_ar1083` | 0.558 | x KDP |
| 4 | SA_ClO4 | `max_abs_d_over_KDP_b_d36_1064nm_a8_ar1083` | 0.534 | x KDP |
| 5 | SA_H2PO4 | `powder_SHG_x_KDP_1064nm_production_ar1083` | 2.341 | x KDP |
| 6 | SA_H2PO4 | `powder_SHG_x_KDP_b_1064nm_production_ar1083` | 2.490 | x KDP |
| 7 | SA_ClO4 | `powder_SHG_x_KDP_1064nm_a8_ar1083` | 0.236 | x KDP |
| 8 | SA_ClO4 | `powder_SHG_x_KDP_b_1064nm_a8_ar1083` | 0.251 | x KDP |
| 9 | KDP_a_Fdd2 | `d_eff_rms_par_powder_1064nm_production_ar1083` | 0.2494 | pm/V |
| 10 | KDP_b_ice | `d_eff_rms_par_powder_1064nm_production_ar1083` | 0.2419 | pm/V |
| 11 | SA_NO3 | `d_eff_rms_par_powder_1064nm_production_ar1083` | 0.6109 | pm/V |
| 12 | SA_H2PO4 | `d_eff_rms_par_powder_1064nm_production_ar1083` | 0.3816 | pm/V |
| 13 | SA_ClO4 | `d_eff_rms_par_powder_1064nm_a8_ar1083` | 0.1212 | pm/V |
| 14 | SA_NO3 | `Re_d_1064nm_d11_d12_d13_d15_d24_d26_d31_d32_d33_d35_production_ar1083` | -0.9577/0.7682/-0.4032/-0.5916/-0.4388/0.6412/-0.5692/-0.4746/0.9431/-0.5565 | pm/V |
| 15 | SA_NO3 | `abs_d_1064nm_d11_…_d35_production_ar1083` | 0.9578/0.7683/0.4033/0.5918/0.4390/0.6413/0.5694/0.4748/0.9432/0.5566 | pm/V |
| 16 | SA_NO3 | `Re_d_1550nm_d11_…_d35_production_ar1083` | -0.8922/0.7261/-0.3635/-0.5257/-0.3874/0.6020/-0.5081/-0.4159/0.8729/-0.5095 | pm/V |
| 17 | SA_NO3 | `abs_d_1550nm_d11_…_d35_production_ar1083` | 0.8923/0.7262/0.3635/0.5258/0.3875/0.6021/0.5082/0.4160/0.8729/0.5095 | pm/V |
| 18 | SA_NO3 | `Re_d_lowest_omega_d11_…_d35_production_ar1083` | -0.8407/0.6919/-0.3328/-0.4755/-0.3485/0.5704/-0.4616/-0.3718/0.8178/-0.4730 | pm/V |
| 19 | SA_NO3 | `abs_d_lowest_omega_d11_…_d35_production_ar1083` | 0.8408/0.6919/0.3328/0.4756/0.3485/0.5704/0.4617/0.3719/0.8178/0.4730 | pm/V |
| 20 | SA_H2PO4 | `Re_d_1064nm_d11_…_d35_production_ar1083` | -0.8521/0.3737/0.3787/0.6037/-0.0628/0.2250/0.4106/-0.1854/-0.0130/0.3114 | pm/V |
| 21 | SA_H2PO4 | `abs_d_1064nm_d11_…_d35_production_ar1083` | 0.8522/0.3738/0.3787/0.6037/0.0630/0.2250/0.4106/0.1855/0.0147/0.3115 | pm/V |
| 22 | SA_H2PO4 | `Re_d_1550nm_d11_…_d35_production_ar1083` | -0.8140/0.3486/0.3574/0.5723/-0.0848/0.2118/0.3823/-0.2165/0.0201/0.2839 | pm/V |
| 23 | SA_H2PO4 | `abs_d_1550nm_d11_…_d35_production_ar1083` | 0.8141/0.3487/0.3575/0.5723/0.0849/0.2118/0.3823/0.2165/0.0205/0.2839 | pm/V |
| 24 | SA_H2PO4 | `Re_d_lowest_omega_d11_…_d35_production_ar1083` | -0.7821/0.3290/0.3398/0.5467/-0.0980/0.2013/0.3605/-0.2330/0.0435/0.2626 | pm/V |
| 25 | SA_H2PO4 | `abs_d_lowest_omega_d11_…_d35_production_ar1083` | 0.7821/0.3290/0.3398/0.5467/0.0980/0.2013/0.3606/0.2330/0.0435/0.2626 | pm/V |
| 26 | SA_ClO4 | `Re_d_1064nm_d14_d16_d21_d22_d23_d25_d34_d36_a8_ar1083` | -0.0651/-0.1230/-0.1232/-0.2235/0.1058/-0.0406/0.0453/-0.1073 | pm/V |
| 27 | SA_ClO4 | `abs_d_1064nm_d14_…_d36_a8_ar1083` | 0.0651/0.1230/0.1232/0.2235/0.1060/0.0407/0.0457/0.1074 | pm/V |
| 28 | SA_ClO4 | `Re_d_1550nm_d14_…_d36_a8_ar1083` | -0.0612/-0.1194/-0.1101/-0.2279/0.0780/-0.0356/0.0159/-0.0900 | pm/V |
| 29 | SA_ClO4 | `abs_d_1550nm_d14_…_d36_a8_ar1083` | 0.0612/0.1194/0.1102/0.2279/0.0781/0.0356/0.0163/0.0900 | pm/V |
| 30 | SA_ClO4 | `Re_d_lowest_omega_d14_…_d36_a8_ar1083` | -0.0576/-0.1163/-0.1011/-0.2299/0.0563/-0.0313/-0.0044/-0.0772 | pm/V |
| 31 | SA_ClO4 | `abs_d_lowest_omega_d14_…_d36_a8_ar1083` | 0.0576/0.1163/0.1011/0.2299/0.0563/0.0313/0.0046/0.0772 | pm/V |
| 32 | KDP_a_Fdd2 | `Re_d_1064nm_d15_d24_d31_d32_d33_Fdd2_frame_production_ar1083` | 0.3120/-0.4688/0.3350/-0.4665/-0.1223 | pm/V |
| 33 | KDP_a_Fdd2 | `abs_d_1064nm_d15_d24_d31_d32_d33_Fdd2_frame_production_ar1083` | 0.3120/0.4689/0.3350/0.4666/0.1223 | pm/V |
| 34 | KDP_a_Fdd2 | `Re_d_1064nm_d14_d15_d24_d25_d31_d32_d33_d36_tetragonal_frame_production_ar1083` | 0.3904/-0.0784/-0.0784/0.3904/-0.0658/-0.0658/-0.1223/0.4008 | pm/V |
| 35 | KDP_a_Fdd2 | `abs_d_1064nm_d14_…_d36_tetragonal_frame_production_ar1083` | 0.3904/0.0784/0.0784/0.3904/0.0658/0.0658/0.1223/0.4008 | pm/V |
| 36 | KDP_a_Fdd2 | `Re_d_1550nm_d15_…_d33_Fdd2_frame_production_ar1083` | 0.3013/-0.4514/0.3239/-0.4486/-0.1159 | pm/V |
| 37 | KDP_a_Fdd2 | `abs_d_1550nm_d15_…_d33_Fdd2_frame_production_ar1083` | 0.3013/0.4514/0.3239/0.4487/0.1159 | pm/V |
| 38 | KDP_a_Fdd2 | `Re_d_1550nm_d14_…_d36_tetragonal_frame_production_ar1083` | 0.3764/-0.0751/-0.0751/0.3764/-0.0624/-0.0624/-0.1159/0.3863 | pm/V |
| 39 | KDP_a_Fdd2 | `abs_d_1550nm_d14_…_d36_tetragonal_frame_production_ar1083` | 0.3764/0.0751/0.0751/0.3764/0.0624/0.0624/0.1159/0.3863 | pm/V |
| 40 | KDP_a_Fdd2 | `Re_d_lowest_omega_d15_…_d33_Fdd2_frame_production_ar1083` | 0.2922/-0.4367/0.3145/-0.4336/-0.1106 | pm/V |
| 41 | KDP_a_Fdd2 | `abs_d_lowest_omega_d15_…_d33_Fdd2_frame_production_ar1083` | 0.2922/0.4367/0.3146/0.4336/0.1106 | pm/V |
| 42 | KDP_a_Fdd2 | `Re_d_lowest_omega_d14_…_d36_tetragonal_frame_production_ar1083` | 0.3645/-0.0722/-0.0722/0.3645/-0.0595/-0.0595/-0.1106/0.3740 | pm/V |
| 43 | KDP_a_Fdd2 | `abs_d_lowest_omega_d14_…_d36_tetragonal_frame_production_ar1083` | 0.3645/0.0722/0.0722/0.3645/0.0595/0.0595/0.1106/0.3741 | pm/V |
| 44 | KDP_b_ice | `Re_d_1064nm_d14_d25_d36_production_ar1083` | 0.4125/0.4080/0.4186 | pm/V |
| 45 | KDP_b_ice | `abs_d_1064nm_d14_d25_d36_production_ar1083` | 0.4125/0.4080/0.4187 | pm/V |
| 46 | KDP_b_ice | `Re_d_1550nm_d14_d25_d36_production_ar1083` | 0.3973/0.3929/0.4031 | pm/V |
| 47 | KDP_b_ice | `abs_d_1550nm_d14_d25_d36_production_ar1083` | 0.3973/0.3929/0.4031 | pm/V |
| 48 | KDP_b_ice | `Re_d_lowest_omega_d14_d25_d36_production_ar1083` | 0.3844/0.3801/0.3900 | pm/V |
| 49 | KDP_b_ice | `abs_d_lowest_omega_d14_d25_d36_production_ar1083` | 0.3844/0.3801/0.3900 | pm/V |
| 50 | SA_ClO4 | `max_abs_d_1064nm_nbs1012_a8_ar1083` | 0.1807 | pm/V |
| 51 | SA_ClO4 | `powder_SHG_x_KDP_1064nm_nbs1012_a8_ar1083` | 0.171 | x KDP |
| 52 | SA_ClO4 | `powder_SHG_x_KDP_b_1064nm_nbs1012_a8_ar1083` | 0.182 | x KDP |
| 53 | SA_ClO4 | `powder_SHG_x_KDP_1064nm_nbs1518_a8_ar1083` | 0.211 | x KDP |
| 54 | SA_ClO4 | `powder_SHG_x_KDP_b_1064nm_nbs1518_a8_ar1083` | 0.225 | x KDP |
| 55 | SA_ClO4 | `powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_a8_ar1083` | 27.39 | % |
| 56 | SA_NO3 | `powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_693_924_ar1083` | -5.17 | % |
| 57 | SA_NO3 | `powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_optB88geom_ar1083` (462→924) | 0.39 | % |
| 58 | SA_NO3 | `powder_SHG_x_KDP_1064nm_nband_sum_scan_rel_change_693_924_optB88geom_ar1083` | -5.30 | % |
| 59 | SA_NO3 | `nband_sum_scan_rel_change_max_abs_d_1064nm_693_924_optB88geom_ar1083` | 0.56 | % |
| 60 | SA_NO3 | `nband_sum_scan_rel_change_max_abs_d_1550nm_693_924_optB88geom_ar1083` | 0.66 | % |
| 61 | SA_NO3 | `nband_sum_scan_rel_change_max_abs_d_lowest_omega_693_924_optB88geom_ar1083` | 0.75 | % |
| 62 | SA_NO3 | `max_abs_d_over_KDP_a_d36_1064nm_optB88geom_ar1083` | 2.574 | x KDP |
| 63 | SA_NO3 | `max_abs_d_over_KDP_b_d36_1064nm_optB88geom_ar1083` | 2.464 | x KDP |
| 64 | SA_NO3 | `powder_SHG_PM_x_KDP_a_1064nm_IPA_ar1083` | 0.700 | x KDP |
| 65 | SA_NO3 | `powder_SHG_PM_x_KDP_b_1064nm_IPA_ar1083` | 0.398 | x KDP |
| 66 | KDP_a_Fdd2 | `Kleinman_spread_lowest_omega_production_ar1083` | 7.1 | % |
| 67 | KDP_b_ice | `Kleinman_spread_lowest_omega_production_ar1083` | 2.5 | % |
| 68 | KDP_c_midH | `d36_1064nm_production_ar1083` | 0.4634 | pm/V |
| 69 | KDP_c_midH | `d36_lowest_omega_production_ar1083` | 0.4315 | pm/V |
| 70 | SA_NO3 | `d_par_sq_powder_1064nm_production_ar1083` | 0.37325 | (pm/V)^2 |
| 71 | SA_NO3 | `d_Kleinman_sym_vector_part_norm_1064nm_production_ar1083` | 0.6080 | pm/V |
| 72 | SA_NO3 | `d_Kleinman_sym_septor_part_norm_1064nm_production_ar1083` | 2.2887 | pm/V |
| 73 | SA_NO3 | `d_Kleinman_sym_vector_part_angle_from_a_1064nm_production_ar1083` | -173.3 | deg |
| 74 | SA_NO3 | `d_par_sq_powder_lowest_omega_production_ar1083` | 0.27041 | (pm/V)^2 |
| 75 | SA_NO3 | `d_Kleinman_sym_vector_part_norm_lowest_omega_production_ar1083` | 0.5083 | pm/V |
| 76 | SA_NO3 | `d_Kleinman_sym_septor_part_norm_lowest_omega_production_ar1083` | 1.9565 | pm/V |
| 77 | SA_NO3 | `d_Kleinman_sym_vector_part_angle_from_a_lowest_omega_production_ar1083` | -179.2 | deg |

The table abbreviates the long quantity names with "…". candidate_rows.csv holds every name in full.

## Deviations from S2_DEFAULTS and the track conventions (with reasons)

1. **Tensor rows come in pairs.** Each system and wavelength gets two rows, `Re_d_…` (signed Re) and `abs_d_…` (complex modulus). The track text asked for one compact row as in L559, but it also asked for both quantities. D-14 plots |d| in the main figures and puts signed Re in the SI, so each has a row of its own. KDP_a gets four rows per wavelength (Fdd2 frame and tetragonal frame).
2. **Powder ratios use 3 decimals**, as the go/no-go cells and the L205 note do. The older rows L187/L203/L572/L573 use 2.
3. **One extra row:** `SA_ClO4 max_abs_d_1064nm_nbs1012_a8_ar1083` (0.1807). It completes the band trend of max|d| (L331 holds 1518, L323 holds 2024). Until now 0.1807 appeared only in the notes of L322/L323.
4. **New unit `(pm/V)^2`** for the ⟨d∥²⟩ rows. This is the unit the L187/L203 notes already use.
5. **The angle row is frame-dependent**, as the track asked. D-4 limits the Zhang comparison to frame-independent quantities, so the note states the frame, the sense convention and the variant spread. D-9 uses this direction as its check of the polar reference.
6. **D-7 numbers.** The rows give |d11| 0.9578 and |d33| 0.9432 (moduli), and Re d11 −0.9577 and Re d33 0.9431. D-7 prints 0.9578 together with 0.9431.
7. **(After VERIFY.md) make_rows.py reads three SA_H2PO4 JSONs directly** (506 bands, −0.3 eV, +0.3 eV; md5 cited in the
   notes), outside compute_shg.py and shg_values.json. This keeps the verified shg_values.json and independent_check.json
   unchanged. The numbers are guarded against the printed L196/L195 text in make_rows.py and recomputed by
   fix_component_check.py from the raw files.

## Numbers not made into rows, and why

- **Production SA_NO3 max|d| steps 693→924** (−0.06 / +0.70 / +1.05 %, L191 note). The track asked only for the optB88 G8 steps. They are quoted in the notes of rows 56 and 59–61.
- **Production powder 462→924 at 1550 nm and static, and SA_ClO4 powder steps 1012→1518 (+18.82 %) and 1518→2024 (+10.56 %).** These stay in the notes of L192 and row 55. The track asked only for the 1064 nm 1012→2024 change.
- **KDP_c at 1550 nm, d14 = d25 and its Kleinman spread.** The track asked only for d36 at 1064 nm and static. These are in the notes.
- **d_eff,rms and PM ratios at 1550 nm and static.** They are in the notes. The go/no-go cells are at 1064 nm only.
- **Invariants of the optB88 and SA_H2PO4 tensors.** Not asked. The optB88 values are quoted in the notes of rows 70–77.
- **The L1 §7.4 in-plane (rotation-about-b) invariants |v|, |h|, |u|, |w|.** Not in this track's list. The track asked for the full-rotation vector and septor norms, which are made, and the total norm |d| is in the notes. Building the in-plane set needs the Zhang components (D-3 literature batch).
- **Anything taken from Zhang et al. 2026's numbers.** Not allowed by the track. D-3 puts them in a separate literature batch.
- **No-scissor 10.8.3 tensors of KDP_a and KDP_c (D-16).** These belong to another track.
- **(After VERIFY.md) the per-component band and scissor changes** (e.g. SA_H2PO4 d32 30.3 %, SA_ClO4 d21 43.9 % of
  itself). They are caveats on the tensor rows and stay in their notes. They are not results, and the verifier did not ask
  for rows.

## Questions for Anantha

1. **SA_ClO4 powder uncertainty.** The SA_ClO4 powder ratio changes by +27.4 % between 1012 and 2024 bands. That is larger than the ~19 % band uncertainty stated for max|d|. The ratio is still rising (+10.6 % on 1518→2024). The proceed-rule verdict for SA_ClO4 (0.236 / 0.251 < 0.3) therefore rests on a quantity that is not converged and grows with bands. Should the text give the powder uncertainty separately (27 %) and qualify "NOT met"? (VERIFY.md minor note 9: the
   ratio rises monotonically with shrinking steps; the rows' wording "NOT met … at each of the three band counts, while the
   ratio still rises" is the right strength, and the text should not shorten it to an unqualified "NOT met".)
2. **D-7 quotation.** D-7 quotes 0.9578 (|d11|) with 0.9431 (Re d33). Should the text quote both moduli (0.9578 / 0.9432), in line with D-14? (VERIFY.md minor note 6 makes the same point; S2_DEFAULTS.md is the lead's file.)
3. **Tensor and powder row format.** Are the paired Re/|d| tensor rows acceptable, instead of one compact row per wavelength? And 3 decimals for the new powder ratios, against 2 in L187/L203?
4. **The vector-part angle.** Keep it as a row, given that it depends on the frame and on the sense? It is −173.3° at 1064 nm and −179.2° static. The Kleinman-member variants give −171.6 / −173.4° and the optB88 geometry gives −161.7°. The alternative is to keep it only as a D-9 check.

## Fixes after VERIFY.md

`VERIFY.md` (md5 563fe0ed) checked candidate d1a750b1: verdict READY-WITH-FIXES, 77 of 77 values identical. The fixes
were made in the generator only; the CSV was never edited by hand. Result: `candidate_rows.csv` b143970e (77 rows),
`make_rows.py` 66f380b0, `candidate_rows_map.json` 0c58f971. `make_rows.py --check` passes on piserver and on the Pi.

`fix_component_check.py` confirms that only text changed. Against d1a750b1, system, quantity, value, unit, date,
git_commit and row order are identical. level_of_theory changed only in rows 64 and 66, and source_file only in row 57.
Every note changed, for three reasons:
- the new clauses below;
- the new make_rows.py md5 in the generator text;
- the re-cited decision-file md5s (minor note 7).

### Required fix (section 6, item 1): SA_H2PO4 tensor rows 20–25. Applied.

**What changed.** All six notes gain one clause after the band text. It starts "component caveat (the band check is on
max|d| only; single components are less settled)". At the row's own photon energy it gives:

- **506 → 1012 change.** Largest component d32: 30.3 / 29.3 / 28.6 % of max|d| at 1064 nm / 1550 nm / static. d33:
  20.1 / 19.9 / 19.7 %.
- **Sign changes.** None at 1064 nm. Re d33 goes −0.1416 → +0.0201 pm/V at 1550 nm and −0.1108 → +0.0435 pm/V at the
  lowest omega.
- **L196 note, quoted.** Up to 30.3 % at 1064 nm (d32; d33 20.1 %). Re d32(1064) is −0.2736 / −0.4437 / −0.1854 at 253 /
  506 / 1012 bands, not monotonic. Re d33 changes sign at the static point and 1550 nm.
- **Re d33 at −0.3 / 0 / +0.3 eV:**

  | point | Re d33 (pm/V) | sign change |
  |---|---|---|
  | 1064 nm | −0.0560 / −0.0130 / +0.0174 (= L195) | yes |
  | 1550 nm | −0.0100 / +0.0201 / +0.0415 | yes |
  | static | +0.0219 / +0.0435 / +0.0588 | no |

  The clause also quotes the L195 statement.
- **Beyond 1012 bands.** "every component <= 4.8 % of max|d| (d31 +0.4106 -> +0.4514)" (L242 note, 1012 → 1288 on the
  nb14 EVK).
- **Closing instruction.** "quote d32 and d33 (size, and the sign of d33) as unsettled".

**How.** make_rows.py computes the clause from the 1012-band tensor in shg_values.json and three repository JSONs (506
bands d43572db, −0.3 eV 887628f3, +0.3 eV 33eca53a), with their md5 cited in the note. It stops unless:
- each file has the expected nband_sum, scissor, (R+AR)/2 route and 10.8.3;
- the 1064 nm numbers reproduce the printed L196 and L195 text;
- the sign-change pattern is the one L196 states.

**Beyond the verifier's example.** The example clause cited L196 and L195 at 1064 nm only. Two things were added. The
row's own photon energy is used, because the 1550 nm and static rows are where the d33 sign change sits. The scissor
numbers are given per point, because the scissor sign change of Re d33 does not hold at the static point.

### Recommended (not blocking): both applied

- **SA_NO3, rows 14–19.** The clause gives |Re d(924) − Re d(n)| / max|d|(924) at the row's point:
  - n = 462: 17.4 / 17.5 / 17.7 % (d12);
  - n = 693: 8.4 / 8.3 / 8.3 % (d12);
  - no sign change at any point;
  - source: the scan JSONs 19e2c66b and 3f46432d in shg_values.json;
  - guard: the L191 text "17.4 % of max|d| (d12, 1064 nm; d13 12.3 %, d11 8.8 %), no sign change" and "d12 still moves
    8.4 % of max|d|".
- **SA_ClO4, rows 26–31** (after the NOT BAND-CONVERGED flag, which stays first and appears once). From 1012 to 2024
  bands, d21 moves:
  - 24.2 / 22.8 / 21.9 % of max|d|(2024);
  - which is 43.9 / 47.2 / 49.8 % of |Re d21| itself;
  - against a max|d| step of +19.15 / +18.01 / +17.24 %;
  - no sign change;
  - source: c21db3b4;
  - guard: make_rows.py rebuilds the full L322 list "d21 24.2, d22 19.1, d23 14.1, d36 5.4, d25 1.9, d14 1.2, d16 0.8,
    d34 0.7; no sign change" and requires it to be in the L322 note.

### Minor notes

1. **Applied.** Row 66 (KDP_a Kleinman spread): the level_of_theory ends with "; this row: KDP_a Fdd2 calculation frame
   x||a_o, y||b_o, z||c (point group mm2)".
2. **Applied.** Row 64: the doubled label "KDP_a_Fdd2 KDP_a Fdd2 calculation frame" is now "KDP_a Fdd2 calculation frame".
   Row 65 is unchanged.
3. **Applied, in all ratio rows.** The 16 rows with unit x KDP (rows 1–8, 51–54, 62–65) each carry "KDP reference
   KDP_a_Fdd2: band convergence not tested on the 10.8.3 route (…)" or the KDP_b_ice form, once. Row 6's earlier
   unprefixed copy is replaced by it. The band-step rows 55–58 do not carry it, because the reference cancels.
4. **Applied.** The six KDP_a tetragonal rows now give the largest |Im d_t|: 0.0042 / 0.0035 / 0.0024 pm/V (d36) at
   1064 nm / 1550 nm / static.
5. **Applied.** Row 57's source_file names the archived run folder
   `/root/sulfa-nlo-archive/skdt/s8/item36/final/item36/SA_NO3/optb88_ar1083/optic_hse_nbs462`.
6. **Not applied: the lead's file.** The D-7 wording is in S2_DEFAULTS.md, which Anantha approved. The rows already give
   both forms, |d11| 0.9578 / |d33| 0.9432 and Re 0.9431. Kept as Question 2.
7. **Handled by regeneration; the order rule still applies.**
   - **What changed.** Since the first build, S2_DEFAULTS.md and 2026-12-02_S2_start.md were changed in commit ca85475.
     The changes are additions only: the "Settled 2 Dec" paragraph and decisions S2-9 to S2-17. D-1 to D-17 and S2-1 are
     word for word unchanged, so no note statement changes.
   - **What the regenerated rows cite.** The committed versions, fbcb40a4 and bb411a5f.
   - **Check against HEAD.** All 36 cited non-own files match HEAD edb49ab, checked read-only with `git show`.
   - **Order for `--commit`.** Commit this folder and stamp it with `--commit` before any cited file changes again, for
     example the go/no-go table reissue after the append (S2-5/S2-9) or an edit of S2_DEFAULTS.md. If a cited file
     changes first, rerun make_rows.py, which re-cites the current md5s, and then rerun `--check` and
     fix_component_check.py.
8. **Applied.** This README now refers to HEAD edb49ab.
9. **No change needed.** The rows' NOT-met wording stays. The verifier's reading is added to Question 1.
10. **Not this track's file.** GONOGO_TABLE.md line 48 cites "(L331)" for the 1012-band point. It should cite the new row
    `max_abs_d_1064nm_nbs1012_a8_ar1083` when the lead reissues the table.

### Not done, and why

- **Other rows that use the full tensor.** The component caveat was not added to the SA_NO3 invariant rows 70–77 or the
  d_eff,rms and powder rows:
  - VERIFY.md asked only for the tensor rows.
  - The powder rows already state their own band changes (rows 55–58, L192).
  - The invariant rows give the Kleinman-member and optB88 spread.
  - The band spread of the invariants (for example the angle at 693 bands) would need new derived numbers from the
    693-band tensor. That is for the lead to decide, as a request to this track.
- **independent_check.py.** Not extended. The new clause numbers are covered by fix_component_check.py.
