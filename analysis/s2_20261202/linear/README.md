# S2 linear track: candidate summary.csv rows (2 Dec 2026)

Session S2 (post-processing and paper writing), linear-optics track. This folder holds candidate rows only: nothing here is appended to `results/summary.csv`, and nothing is committed. Post-processing of archived outputs only (no optic, DFT or phonon run).

## Files

- `candidate_rows.csv`: 94 rows; header = summary.csv line 1; CRLF (`csv.writer(lineterminator='\r\n')`); git_commit `PENDING_COMMIT`; date 2026-12-02. md5 at generation (with `PENDING_COMMIT`): f4c8b0a17e6918eb9408a85f561b65ee.
- `candidate_rows_map.json`: per row the full-precision value(s), the inputs with full md5, the principal axes; the comparisons with the notes and cells the rows replace.
- `make_linear_rows.py` (md5 4a38455cfe10e2602221b7619f1d7180): the generator. `--check` regenerates in memory and compares the three files byte for byte (git_commit excepted); `--commit HASH` runs the check, verifies that commit HASH holds every cited repo file with the cited md5 (summary.csv: its first 624 lines), then stamps git_commit.
- `lin1550_s2.py` (md5 d9ca7c111a0c24fca30e0bb17cb929b8) and `out/lin1550_s2.json` (md5 e67dc8546f6e3a9a731d9de0045a16b8), `out/lin1550_s2.log`: the 1550 nm post-processing (below).
- `check_linear_rows.py`, `out/check_report.txt`: the independent second-path check (below).

## Scope (task items)

1. Principal refractive indices n1 <= n2 <= n3 (IPA, NC HSE scissor) at 1064, 532, 546, 1550 nm and static (the lowest optic frequency 0.008163 eV, as the existing `Delta_n_static_IPA` rows), with the principal-axis directions in the calculation frame in each note; Delta n at 546 and 1550 nm where no row exists; static IPA Delta n for KDP_a / KDP_b / KDP_c; IPA eps_inf principal values. Systems: KDP_a_Fdd2, KDP_b_ice, SA_NO3, SA_H2PO4, SA_ClO4 (A8 nbs2024), SA_Cl (V4), SA_SO4 (V4); KDP_c_midH as SI-only rows (D-6).
2. KDP_c Delta n at 1064 / 532 nm (SI only).
3. Delta n(1064) and Delta n(532) + lattice term, all on the ar1083 / A8 Delta n of record (D-2), for KDP_a, KDP_b, SA_NO3, SA_H2PO4, SA_ClO4.
4. Delta n(1064) scissor -/+0.3 eV sensitivity for KDP_a, KDP_b, SA_NO3, SA_H2PO4, SA_ClO4 (format of L353 / L548).
5. Delta n band convergence: SA_Cl (ruling 2A, 1224 -> 1632), SA_SO4 (1368 -> 1824), the polar salts' last doubling (notes of L191 / L196 / L322); plus, as an addition, the polar salts' HANDOVER x1.333 step.
6. SA_NO3 production Delta n at 1550 nm (0.18514 in the note of L569).

## Sources (md5 checked by the generator before anything is computed)

| file | md5 |
|---|---|
| `results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json` | 6105ddfb9904e666df1650fbcf0dee54 |
| `results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_minus300meV_analysis.json` | 9cec87e9be99cb683cbadaa944e32541 |
| `results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_plus300meV_analysis.json` | b68b66c7bd7bd043e8a5cf8af356e746 |
| `results/stage3/KDP_b_ice/production_ar1083/optic_hse_analysis.json` | eeae75c74237faaae119a87ee484a1a8 |
| `results/stage3/KDP_b_ice/production_ar1083/optic_hse_minus300meV_analysis.json` | 55aa42b894576f8b753a95f61cc344e4 |
| `results/stage3/KDP_b_ice/production_ar1083/optic_hse_plus300meV_analysis.json` | f65264e60613b51a1ea462a7a149ed9b |
| `results/stage3/KDP_c_midH/production_ar1083/optic_hse_analysis.json` | 44048ef45aba5d90007a61d2e752ba97 |
| `results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json` | 81730d4eb02993f24fc9bddac0eae84f |
| `results/stage3/SA_NO3/production_ar1083/optic_hse_minus300meV_analysis.json` | 3e10a96f4b2291659fcebb2f95b1f1b4 |
| `results/stage3/SA_NO3/production_ar1083/optic_hse_plus300meV_analysis.json` | bc4fd850ee96b196f32cb2e2cff0a483 |
| `results/stage3/SA_NO3/production_ar1083/optic_hse_nbs462_analysis.json` | 19e2c66bfe0cb964c7987df5cb994baa |
| `results/stage3/SA_NO3/production_ar1083/optic_hse_nbs693_analysis.json` | 3f46432dbee80afab1e732d986af9c1f |
| `results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json` | 0c13fb5e0abc66ad406da2b81caf1025 |
| `results/stage3/SA_H2PO4/production_ar1083/optic_hse_minus300meV_analysis.json` | 887628f391610d0493c79ce24f8d6d23 |
| `results/stage3/SA_H2PO4/production_ar1083/optic_hse_plus300meV_analysis.json` | 33eca53ada55173c29b9155399862545 |
| `results/stage3/SA_H2PO4/production_ar1083/optic_hse_nbs506_analysis.json` | d43572db133bc6a4ae218af474031571 |
| `results/stage3/SA_H2PO4/production_ar1083/optic_hse_nbs759_analysis.json` | 06635efdaa7d05dd4f3a3bde8d299fef |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json` | ae795c508b81b16c3b86f76f0c9f9b65 |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_minus300meV_nbs2024_analysis.json` | c1e3fbc51e6939d9ab1044fb41bfff29 |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_plus300meV_nbs2024_analysis.json` | e43233dea57b777ba339ca9966b85253 |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1012_analysis.json` | c21db3b42e8aada525cfcab92027f6d9 |
| `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs1518_analysis.json` | f27155e5245f2b3fbfe78d0a989f65cc |
| `results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_analysis.json` | e85efcea4b554de375b7bb42d5302de5 |
| `results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_lin1550.json` | e63f13d214e589962cc8f4517fe3f003 |
| `results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_nbs1224_analysis.json` | 6c62de5400778ffedf2334996cf5113b |
| `results/stage3/SA_Cl/msi_reruns_ar1083/band_check_linear.json` | 9be6ec74b64c05bd056bdcfab65b893e |
| `results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_analysis.json` | c6a6cf8106af649fdc07a2a6e4be3913 |
| `results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_lin1550.json` | fdd0e08e8c4a55f6fc3220d4c8f1a7dd |
| `results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_nbs1368_analysis.json` | da5f089399fe82b7108cf36ac10e4109 |
| `results/stage3/SA_SO4/msi_reruns_ar1083/band_check_linear.json` | 66cca5a2ba7b8ad49cde93474cffe4b5 |
| `results/stage2/KDP_a_Fdd2/scissor_nc.json` | fd09be471d14c40694825f5cc6cbb575 |
| `results/stage2/KDP_b_ice/scissor_nc.json` | 0fc2dfa514e319fda4f547cd10e5a660 |
| `results/stage2/KDP_c_midH/scissor_nc.json` | e8d126893743a54c08623c52a86f1684 |
| `results/stage2/SA_NO3/scissor_nc.json` | 50481a5951658ffa7f858c3721b72183 |
| `results/stage2/SA_H2PO4/scissor_nc.json` | ae4f010a8c3393f0edb85c002a13fd66 |
| `results/stage2/SA_ClO4/scissor_nc.json` | 27801a01c0757b71f125b9cb8bd5cafd |
| `results/stage2/SA_Cl/scissor_nc.json` | 904da1899081cf62ec8bbc34b6fb1a71 |
| `results/stage2/SA_SO4/scissor_nc.json` | d768d38b395616427d1b14c0365dffc0 |
| `systems/KDP_a_Fdd2/system_info.json` | d07be4c73d4b5b18074e6d85e5c68853 |
| `systems/KDP_b_ice/system_info.json` | 8dc5ac2b8b3cc772e4b57e47178188ad |
| `systems/KDP_c_midH/system_info.json` | f5a30427a821d36f36c380bb9709837f |
| `systems/SA_NO3/system_info.json` | e9ace0c35bb7410aef84c6655916c682 |
| `systems/SA_H2PO4/system_info.json` | 5a348b1fd9541b9f0501af59117357e8 |
| `stage_a/nb22/SA_ClO4/system_info.json` | d81f4892b57b6dadd15a5bd6515d4369 |
| `stage_v4/nb6/SA_Cl/system_info.json` | 97b2a374078692560f123ec687534d3b |
| `stage_v4/nb6/SA_SO4/system_info.json` | c57af2ebf95ccf7719e2c27f9112b35b |
| `validation/ph_rescue_20261119/results/KDP_a_Fdd2/KDP_a_Fdd2_ph_gamma_analysis.json` | d6f4706aef70aea1e807ec92721f4c9b |
| `validation/ph_rescue_20261119/results/KDP_b_ice/KDP_b_ice_ph_gamma_analysis.json` | b867ad484717cdb954675f6ddbe02200 |
| `results/stage4/SA_NO3/b5_gamma/SA_NO3_ph_gamma_analysis.json` | 2bd41199279f7067553633921c9ccfd6 |
| `results/stage4/SA_H2PO4/b5_gamma/SA_H2PO4_ph_gamma_analysis.json` | 89df86eed7581e405bd65b9c36203fdd |
| `results/stage4/SA_ClO4/b5_gamma/SA_ClO4_ph_gamma_analysis.json` | c9535555cc3c8df17efc8c9157dccdb2 |
| `validation/optic1083/reruns/scan_SA_NO3_ar1083_steps.json` | 91769996483919287410e46524297de2 |
| `validation/optic1083/reruns/scan_SA_H2PO4_ar1083_steps.json` | 4c2e3d917d6d85f0ee9c17537a9aa679 |
| `validation/optic1083/a8/w1/scan_SA_ClO4_a8_steps.json` | 804373ccd5779e4fadf63162495710d6 |
| `reports/item36_20261129/c/c1_lin/lin1550.json` | 3322e25c6b754b479c1066a018fea17f |
| `reports/gonogo/GONOGO_TABLE.csv` | f5ef9b1777bda8838101298b8d4d0f1e |
| `reports/s2_20261202/inventory/A1_linear_rows.md` | 7cbbe444a24e05efe3f035785b33d021 |
| `results/ERRATA.md` | 9a75b375831552779ba4aa3bee4ea8d8 |
| `scripts/optic_analysis.py` | f0726aba799e893061f3ff2c8b2d96e2 |
| `tools/optic_nan_check.py` | e0d17c332e464418cdc17dec2a05d9d4 |
| `analysis/s2_20261202/linear/lin1550_s2.py` | d9ca7c111a0c24fca30e0bb17cb929b8 |
| `analysis/s2_20261202/linear/out/lin1550_s2.json` | e67dc8546f6e3a9a731d9de0045a16b8 |
| `results/summary.csv` (first 624 lines; append-only) | 15681bccc79c2852baa1471e37f967d2 |

Archived linopt files read by `lin1550_s2.py` (6 per system, md5 of each = the archive MD5SUMS entry, checked on the Pi before staging and again on piserver):

| system | archive | MD5SUMS |
|---|---|---|
| KDP_a_Fdd2 | `/root/sulfa-nlo-archive/piserver/ar1083/KDP_a_Fdd2/production_ar1083 (MD5SUMS)` | optic_hse_0001_0001-linopt.out 30f3dcd3, optic_hse_0001_0002-linopt.out c75c2048, optic_hse_0001_0003-linopt.out dca0ae2c, optic_hse_0002_0002-linopt.out 0e5c7921, optic_hse_0002_0003-linopt.out f7ba7b1d, optic_hse_0003_0003-linopt.out ddf8965c |
| KDP_b_ice | `/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083 (MD5SUMS)` | optic_hse_lin11_0001_0001-linopt.out 652ea8a6, optic_hse_lin12_0001_0002-linopt.out 88fda311, optic_hse_lin13_0001_0003-linopt.out c7d9a5ed, optic_hse_lin22_0002_0002-linopt.out 86e40918, optic_hse_lin23_0002_0003-linopt.out f7c64032, optic_hse_lin33_0003_0003-linopt.out 853a219f |
| KDP_c_midH | `/root/sulfa-nlo-archive/piserver/ar1083/KDP_c_midH/production_ar1083 (MD5SUMS)` | optic_hse_0001_0001-linopt.out 9fe73097, optic_hse_0001_0002-linopt.out 4b0c8b7d, optic_hse_0001_0003-linopt.out 2c31b329, optic_hse_0002_0002-linopt.out ac40527f, optic_hse_0002_0003-linopt.out ca2d7aba, optic_hse_0003_0003-linopt.out 8865cb85 |
| SA_H2PO4 | `/root/sulfa-nlo-archive/msi/ar1083/SA_H2PO4/production_ar1083 (MD5SUMS)` | optic_hse_0001_0001-linopt.out e88a76bd, optic_hse_0001_0002-linopt.out 4a5deb54, optic_hse_0001_0003-linopt.out a5bda723, optic_hse_0002_0002-linopt.out f901f816, optic_hse_0002_0003-linopt.out e8b11fb1, optic_hse_0003_0003-linopt.out f407f931 |
| SA_ClO4 | `/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024 (../MD5SUMS.w1)` | optic_hse_nbs2024_shg112_lin22_0002_0002-linopt.out b1e2eb97, optic_hse_nbs2024_shg123_lin11_0001_0001-linopt.out 8187f3ee, optic_hse_nbs2024_shg211_lin33_0003_0003-linopt.out 08c3de24, optic_hse_nbs2024_shg213_lin12_0001_0002-linopt.out 99a7c3aa, optic_hse_nbs2024_shg222_lin23_0002_0003-linopt.out 42750d78, optic_hse_nbs2024_shg233_lin13_0001_0003-linopt.out b4edbbe7 |
| SA_NO3 | `/root/sulfa-nlo-archive/skdt/s1/ar1083/SA_NO3/production_ar1083 (MD5SUMS)` | optic_hse_0001_0001-linopt.out 5c9dad76, optic_hse_0001_0002-linopt.out 82465b1f, optic_hse_0001_0003-linopt.out d5aef8df, optic_hse_0002_0002-linopt.out 36a45ffd, optic_hse_0002_0003-linopt.out 41543a0a, optic_hse_0003_0003-linopt.out 9875e0d9 |
| SA_Cl | `/root/sulfa-nlo-archive/msi/v4_reruns/SA_Cl/run/optic_hse (../../MD5SUMS)` | optic_hse_0001_0001-linopt.out 31c363a1, optic_hse_0001_0002-linopt.out 1b730f64, optic_hse_0001_0003-linopt.out d65ef843, optic_hse_0002_0002-linopt.out f5bd5254, optic_hse_0002_0003-linopt.out eac94000, optic_hse_0003_0003-linopt.out ca8e2523 |
| SA_SO4 | `/root/sulfa-nlo-archive/msi/v4_reruns/SA_SO4/run/optic_hse (../../MD5SUMS)` | optic_hse_0001_0001-linopt.out b2ff806d, optic_hse_0001_0002-linopt.out 664ccb0c, optic_hse_0001_0003-linopt.out 762b7058, optic_hse_0002_0002-linopt.out 33ddcda7, optic_hse_0002_0003-linopt.out 908472d7, optic_hse_0003_0003-linopt.out 12946fa1 |

## Method and formulas

- Principal indices: n_i = sqrt(eigenvalues of the symmetric 3x3 Re eps(omega)) from `results[0].linear.at.<point>` (`re_eps`, `principal_eps`, `n_principal`, `principal_axes_columns` = numpy `eigh` V, column k = axis of n_k). The generator recomputes `eigh` from `re_eps` and stops if principal_eps, n_principal or delta_n differ by more than 1e-12. Delta n = n3 - n1. Values are rounded once (5 decimals, as the comparable rows). The per-component 'n' of the linopt files is never used.
- Axes: orthorhombic / mm2 / 222 / mmm systems: each axis is a Cartesian axis (checked to 1e-9) and is named (KDP_a x (a_o), y (b_o), z (c); SA_Cl / SA_SO4 a, b, c). KDP_c (-42m): n_e along z, n_o degenerate in the x-y plane. Monoclinic salts (m, 2): one axis along b (y), the other two in the x-z plane, given as unit vectors with the largest component positive (the convention of L543) and as angles from +z toward +x and from c, folded into (-90, +90] deg; the angle of c in the frame comes from `system_info.json` `conventional_lattice_A`.
- 1550 nm: `lin1550_s2.py` loads `scripts/optic_analysis.py` (f0726aba) unchanged, sets its `LAMBDA_N` to (1064, 532, 546, 1550) in that process, runs the NaN gate (`tools/optic_nan_check.py` e0d17c33) on every file and then its own `read_linopt`, `point_group` (same gs.abi and symprec 1e-3 A as the JSON of record) and `linear_summary` (linear interpolation in omega at E = 1239.84198 eV nm / lambda, symmetry fill, eigh). Controls (any failure is a STOP): the staged files' md5 = the archive MD5SUMS; the 1064 / 532 / 546 / static blocks equal the JSON of record within 1e-12; the linopt header scissor and broadening equal the JSON's optic_parameters; for SA_NO3, SA_Cl and SA_SO4 the 1550 nm block equals the existing 1550 nm JSON block.
- Lattice term (item 3): KDP_a, KDP_b (diagonal tensors): n_i -> sqrt(Re eps_el,ii + eps_ion,ii) per axis, Delta n = n_max - n_min (the definition of L286 / L301). Salts: principal indices of the full tensor Re eps_el + eps_ion (incl. xz; the definition of L370 / L389 / L347). eps_el = the Re eps tensor of the Delta n row of record; eps_ion = the phonon JSON's `lattice_term[lam].eps_ion_diag` (KDP) or `lattice_term_full.eps_ion_<lam>.tensor` (salts), at the same frequency.
- Scissor sensitivity (item 4): (Delta n(-0.3 eV) - Delta n(0)) / Delta n(0) / (Delta n(+0.3 eV) - Delta n(0)) / Delta n(0) at 1064 nm in %, 1 decimal, from the -/+0.3 eV analysis JSONs (scissors checked against `results/stage2/<ID>/scissor_nc.json`; nband_sum, broadening and do_antiresonant checked equal).
- Band rows (item 5): HANDOVER rule: max over Re eps_xx, yy, zz of |eps(b) - eps(a)| / eps(a) at 1064 and 532 nm (relative to the smaller band count, the convention of band_check_linear.json; reproduced to 1e-12 for SA_Cl and SA_SO4); band uncertainty = Delta n(b) - Delta n(a) at 1064 nm. Polar salts' doubling: (Delta n(b) - Delta n(a)) / Delta n(b) in % (scan_doubling convention, as L191 / L196 / L322).

## Checks run

- Inputs: every file in the table above md5-checked; summary.csv first 624 lines md5 15681bcc; all cited rows L<n> checked for (system, quantity, value); every new (system, quantity) absent from summary.csv and unique here.
- lin1550_s2 KDP_a_Fdd2: NaN gate PASS (6 files); mm2 Fdd2; 1064/532/546/static blocks vs `results/stage3/KDP_a_Fdd2/production_ar1083/optic_hse_analysis.json` max dev 3.6e-16 (identical 1/4; differences only in ['symmetry.symmetric_fit_residual_rel'])
- lin1550_s2 KDP_b_ice: NaN gate PASS (6 files); 222 P2_12_12_1; 1064/532/546/static blocks vs `results/stage3/KDP_b_ice/production_ar1083/optic_hse_analysis.json` max dev 0.0e+00 (identical 4/4; differences only in none)
- lin1550_s2 KDP_c_midH: NaN gate PASS (6 files); -42m I-42d; 1064/532/546/static blocks vs `results/stage3/KDP_c_midH/production_ar1083/optic_hse_analysis.json` max dev 0.0e+00 (identical 4/4; differences only in none)
- lin1550_s2 SA_H2PO4: NaN gate PASS (6 files); m Pc; 1064/532/546/static blocks vs `results/stage3/SA_H2PO4/production_ar1083/optic_hse_analysis.json` max dev 4.4e-16 (identical 3/4; differences only in ['delta_n', 'n_principal[0]', 'principal_eps[0]'])
- lin1550_s2 SA_ClO4: NaN gate PASS (6 files); 2 P2_1; 1064/532/546/static blocks vs `results/stage3/SA_ClO4/a8_ar1083/optic_hse_nbs2024_analysis.json` max dev 1.8e-16 (identical 1/4; differences only in ['symmetry.symmetric_fit_residual_rel'])
- lin1550_s2 SA_NO3: NaN gate PASS (6 files); m Cc; 1064/532/546/static blocks vs `results/stage3/SA_NO3/production_ar1083/optic_hse_analysis.json` max dev 2.8e-16 (identical 1/4; differences only in ['symmetry.symmetric_fit_residual_rel']); 1550 nm block vs `reports/item36_20261129/c/c1_lin/lin1550.json`: identical True
- lin1550_s2 SA_Cl: NaN gate PASS (6 files); mmm Pccn; 1064/532/546/static blocks vs `results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_analysis.json` max dev 0.0e+00 (identical 4/4; differences only in none); 1550 nm block vs `results/stage3/SA_Cl/msi_reruns_ar1083/optic_hse_lin1550.json`: identical True
- lin1550_s2 SA_SO4: NaN gate PASS (6 files); mmm Pbcn; 1064/532/546/static blocks vs `results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_analysis.json` max dev 0.0e+00 (identical 4/4; differences only in none); 1550 nm block vs `results/stage3/SA_SO4/msi_reruns_ar1083/optic_hse_lin1550.json`: identical True
- Generator: eigh reproduction of every block used (1e-12); stored axes = eigh axes; LOT carries the JSON's scissor and nband_sum; scissor of record = scissor_nc.json; lattice rows reproduce the phonon JSON's Delta_n_with_lattice (rounded to 6 decimals there; agreement within 2e-6 required) where the JSON has an entry on the same base; band rows reproduce band_check_linear.json (SA_Cl, SA_SO4) to 1e-12; CSV round trip.
- `--check` (byte-for-byte regeneration) and the independent `check_linear_rows.py` (pure Python, no numpy: Re eps re-read and interpolated directly from the archived linopt files, closed-form eigenvalues, the lattice, scissor and band arithmetic redone from the JSONs, append_rows-style key checks): results in `out/check_report.txt`.

## Rows

| # | system | quantity | value | unit |
|---|---|---|---|---|
| 1 | KDP_a_Fdd2 | `n_principal_1064nm_production_ar1083` | 1.51720/1.55061/1.56847 | - |
| 2 | KDP_a_Fdd2 | `n_principal_532nm_production_ar1083` | 1.52553/1.55947/1.57810 | - |
| 3 | KDP_a_Fdd2 | `n_principal_546nm_production_ar1083` | 1.52496/1.55886/1.57744 | - |
| 4 | KDP_a_Fdd2 | `Delta_n_546nm_production_ar1083` | 0.05248 | - |
| 5 | KDP_a_Fdd2 | `n_principal_1550nm_production_ar1083` | 1.51578/1.54909/1.56682 | - |
| 6 | KDP_a_Fdd2 | `Delta_n_1550nm_production_ar1083` | 0.05104 | - |
| 7 | KDP_a_Fdd2 | `n_principal_static_IPA_production_ar1083` | 1.51452/1.54775/1.56536 | - |
| 8 | KDP_a_Fdd2 | `Delta_n_static_IPA_production_ar1083` | 0.05084 | - |
| 9 | KDP_a_Fdd2 | `eps_inf_IPA_principal_production_ar1083` | 2.29376/2.39553/2.45034 | - |
| 10 | KDP_b_ice | `n_principal_1064nm_production_ar1083` | 1.51434/1.55277/1.55283 | - |
| 11 | KDP_b_ice | `n_principal_532nm_production_ar1083` | 1.52289/1.56208/1.56214 | - |
| 12 | KDP_b_ice | `n_principal_546nm_production_ar1083` | 1.52230/1.56144/1.56150 | - |
| 13 | KDP_b_ice | `Delta_n_546nm_production_ar1083` | 0.03920 | - |
| 14 | KDP_b_ice | `n_principal_1550nm_production_ar1083` | 1.51287/1.55117/1.55124 | - |
| 15 | KDP_b_ice | `Delta_n_1550nm_production_ar1083` | 0.03837 | - |
| 16 | KDP_b_ice | `n_principal_static_IPA_production_ar1083` | 1.51158/1.54976/1.54983 | - |
| 17 | KDP_b_ice | `Delta_n_static_IPA_production_ar1083` | 0.03825 | - |
| 18 | KDP_b_ice | `eps_inf_IPA_principal_production_ar1083` | 2.28487/2.40177/2.40197 | - |
| 19 | KDP_c_midH | `n_principal_1064nm_production_ar1083` | 1.51149/1.55966/1.55966 | - |
| 20 | KDP_c_midH | `Delta_n_1064nm_production_ar1083` | 0.04817 | - |
| 21 | KDP_c_midH | `n_principal_532nm_production_ar1083` | 1.51988/1.56914/1.56914 | - |
| 22 | KDP_c_midH | `Delta_n_532nm_production_ar1083` | 0.04926 | - |
| 23 | KDP_c_midH | `n_principal_546nm_production_ar1083` | 1.51930/1.56848/1.56848 | - |
| 24 | KDP_c_midH | `Delta_n_546nm_production_ar1083` | 0.04918 | - |
| 25 | KDP_c_midH | `n_principal_1550nm_production_ar1083` | 1.51005/1.55804/1.55804 | - |
| 26 | KDP_c_midH | `Delta_n_1550nm_production_ar1083` | 0.04799 | - |
| 27 | KDP_c_midH | `n_principal_static_IPA_production_ar1083` | 1.50878/1.55661/1.55661 | - |
| 28 | KDP_c_midH | `Delta_n_static_IPA_production_ar1083` | 0.04783 | - |
| 29 | KDP_c_midH | `eps_inf_IPA_principal_production_ar1083` | 2.27643/2.42303/2.42303 | - |
| 30 | SA_NO3 | `n_principal_1064nm_production_ar1083` | 1.57019/1.74195/1.75802 | - |
| 31 | SA_NO3 | `n_principal_532nm_production_ar1083` | 1.58614/1.77544/1.79112 | - |
| 32 | SA_NO3 | `n_principal_546nm_production_ar1083` | 1.58500/1.77299/1.78872 | - |
| 33 | SA_NO3 | `n_principal_1550nm_production_ar1083` | 1.56756/1.73659/1.75270 | - |
| 34 | SA_NO3 | `Delta_n_1550nm_production_ar1083` | 0.18514 | - |
| 35 | SA_NO3 | `n_principal_static_IPA_production_ar1083` | 1.56526/1.73194/1.74807 | - |
| 36 | SA_NO3 | `eps_inf_IPA_principal_production_ar1083` | 2.45004/2.99960/3.05575 | - |
| 37 | SA_H2PO4 | `n_principal_1064nm_production_ar1083` | 1.60487/1.69920/1.74791 | - |
| 38 | SA_H2PO4 | `n_principal_532nm_production_ar1083` | 1.62380/1.73125/1.78004 | - |
| 39 | SA_H2PO4 | `n_principal_546nm_production_ar1083` | 1.62243/1.72889/1.77768 | - |
| 40 | SA_H2PO4 | `Delta_n_546nm_production_ar1083` | 0.15525 | - |
| 41 | SA_H2PO4 | `n_principal_1550nm_production_ar1083` | 1.60180/1.69414/1.74280 | - |
| 42 | SA_H2PO4 | `Delta_n_1550nm_production_ar1083` | 0.14100 | - |
| 43 | SA_H2PO4 | `n_principal_static_IPA_production_ar1083` | 1.59911/1.68975/1.73837 | - |
| 44 | SA_H2PO4 | `eps_inf_IPA_principal_production_ar1083` | 2.55716/2.85524/3.02192 | - |
| 45 | SA_ClO4 | `n_principal_1064nm_a8_ar1083` | 1.66723/1.69671/1.79757 | - |
| 46 | SA_ClO4 | `n_principal_532nm_a8_ar1083` | 1.68989/1.72183/1.83782 | - |
| 47 | SA_ClO4 | `n_principal_546nm_a8_ar1083` | 1.68825/1.72001/1.83484 | - |
| 48 | SA_ClO4 | `Delta_n_546nm_a8_ar1083` | 0.14659 | - |
| 49 | SA_ClO4 | `n_principal_1550nm_a8_ar1083` | 1.66356/1.69265/1.79123 | - |
| 50 | SA_ClO4 | `Delta_n_1550nm_a8_ar1083` | 0.12767 | - |
| 51 | SA_ClO4 | `n_principal_static_IPA_a8_ar1083` | 1.66036/1.68912/1.78575 | - |
| 52 | SA_ClO4 | `eps_inf_IPA_principal_a8_ar1083` | 2.75678/2.85312/3.18890 | - |
| 53 | SA_Cl | `n_principal_1064nm_v4_ar1083` | 1.57898/1.75360/1.78589 | - |
| 54 | SA_Cl | `n_principal_532nm_v4_ar1083` | 1.59570/1.79089/1.82413 | - |
| 55 | SA_Cl | `n_principal_546nm_v4_ar1083` | 1.59451/1.78814/1.82132 | - |
| 56 | SA_Cl | `Delta_n_546nm_v4_ar1083` | 0.22681 | - |
| 57 | SA_Cl | `n_principal_1550nm_v4_ar1083` | 1.57622/1.74770/1.77981 | - |
| 58 | SA_Cl | `n_principal_static_IPA_v4_ar1083` | 1.57380/1.74259/1.77454 | - |
| 59 | SA_Cl | `eps_inf_IPA_principal_v4_ar1083` | 2.47686/3.03661/3.14898 | - |
| 60 | SA_SO4 | `n_principal_1064nm_v4_ar1083` | 1.64448/1.70375/1.78316 | - |
| 61 | SA_SO4 | `n_principal_532nm_v4_ar1083` | 1.66484/1.72970/1.82197 | - |
| 62 | SA_SO4 | `n_principal_546nm_v4_ar1083` | 1.66337/1.72782/1.81911 | - |
| 63 | SA_SO4 | `Delta_n_546nm_v4_ar1083` | 0.15574 | - |
| 64 | SA_SO4 | `n_principal_1550nm_v4_ar1083` | 1.64116/1.69955/1.77702 | - |
| 65 | SA_SO4 | `n_principal_static_IPA_v4_ar1083` | 1.63826/1.69590/1.77171 | - |
| 66 | SA_SO4 | `eps_inf_IPA_principal_v4_ar1083` | 2.68388/2.87606/3.13895 | - |
| 67 | KDP_a_Fdd2 | `Delta_n_1064nm_with_lattice_term_production_ar1083` | 0.04235 | - |
| 68 | KDP_a_Fdd2 | `Delta_n_532nm_with_lattice_term_production_ar1083` | 0.05044 | - |
| 69 | KDP_b_ice | `Delta_n_1064nm_with_lattice_term_production_ar1083` | 0.02953 | - |
| 70 | KDP_b_ice | `Delta_n_532nm_with_lattice_term_production_ar1083` | 0.03710 | - |
| 71 | SA_NO3 | `Delta_n_1064nm_with_lattice_term_production_ar1083` | 0.18763 | - |
| 72 | SA_NO3 | `Delta_n_532nm_with_lattice_term_production_ar1083` | 0.20495 | - |
| 73 | SA_H2PO4 | `Delta_n_1064nm_with_lattice_term_production_ar1083` | 0.14254 | - |
| 74 | SA_H2PO4 | `Delta_n_532nm_with_lattice_term_production_ar1083` | 0.15616 | - |
| 75 | SA_ClO4 | `Delta_n_1064nm_with_lattice_term_a8_ar1083` | 0.13031 | - |
| 76 | SA_ClO4 | `Delta_n_532nm_with_lattice_term_a8_ar1083` | 0.14792 | - |
| 77 | KDP_a_Fdd2 | `Delta_n_1064nm_scissor_sensitivity_production_ar1083` | +2.1/-2.0 | % |
| 78 | KDP_b_ice | `Delta_n_1064nm_scissor_sensitivity_production_ar1083` | +1.9/-1.8 | % |
| 79 | SA_NO3 | `Delta_n_1064nm_scissor_sensitivity_production_ar1083` | +4.1/-3.7 | % |
| 80 | SA_H2PO4 | `Delta_n_1064nm_scissor_sensitivity_production_ar1083` | +4.0/-3.6 | % |
| 81 | SA_ClO4 | `Delta_n_1064nm_scissor_sensitivity_a8_ar1083` | +5.1/-4.6 | % |
| 82 | SA_Cl | `nband_sum_scan_max_rel_change_Re_eps_ii_1064nm_532nm_1224_1632_v4_ar1083` | 0.497/0.488 | % |
| 83 | SA_Cl | `nband_sum_scan_abs_change_Delta_n_1064nm_1224_1632_v4_ar1083` | -0.00160 | - |
| 84 | SA_SO4 | `nband_sum_scan_max_rel_change_Re_eps_ii_1064nm_532nm_1368_1824_v4_ar1083` | 0.427/0.418 | % |
| 85 | SA_SO4 | `nband_sum_scan_abs_change_Delta_n_1064nm_1368_1824_v4_ar1083` | -0.00027 | - |
| 86 | SA_NO3 | `nband_sum_scan_rel_change_Delta_n_1064nm_production_ar1083` | -0.45 | % |
| 87 | SA_H2PO4 | `nband_sum_scan_rel_change_Delta_n_1064nm_production_ar1083` | -0.55 | % |
| 88 | SA_ClO4 | `nband_sum_scan_rel_change_Delta_n_1064nm_a8_ar1083` | -0.03 | % |
| 89 | SA_NO3 | `nband_sum_scan_max_rel_change_Re_eps_ii_1064nm_532nm_693_924_production_ar1083` | 0.102/0.099 | % |
| 90 | SA_NO3 | `nband_sum_scan_abs_change_Delta_n_1064nm_693_924_production_ar1083` | -0.00018 | - |
| 91 | SA_H2PO4 | `nband_sum_scan_max_rel_change_Re_eps_ii_1064nm_532nm_759_1012_production_ar1083` | 0.104/0.101 | % |
| 92 | SA_H2PO4 | `nband_sum_scan_abs_change_Delta_n_1064nm_759_1012_production_ar1083` | -0.00016 | - |
| 93 | SA_ClO4 | `nband_sum_scan_max_rel_change_Re_eps_ii_1064nm_532nm_1518_2024_a8_ar1083` | 0.020/0.019 | % |
| 94 | SA_ClO4 | `nband_sum_scan_abs_change_Delta_n_1064nm_1518_2024_a8_ar1083` | -0.00001 | - |

## Comparison with the notes and cells these rows replace

| what | where | recorded | new (same format) | beyond rounding |
|---|---|---|---|---|
| KDP_a_Fdd2 principal n 1064 | L167 note | 1.51720 1.55061 1.56847 | 1.51720 1.55061 1.56847 | no |
| KDP_a_Fdd2 principal n 532 | L168 note | 1.52553 1.55947 1.57810 | 1.52553 1.55947 1.57810 | no |
| KDP_a_Fdd2 principal n lowest_omega | L214 note | 1.51452 1.54775 1.56536 | 1.51452 1.54775 1.56536 | no |
| KDP_b_ice principal n 1064 | L200 note | 1.51434 1.55277 1.55283 | 1.51434 1.55277 1.55283 | no |
| KDP_b_ice principal n 532 | L201 note | 1.52289 1.56208 1.56214 | 1.52289 1.56208 1.56214 | no |
| SA_NO3 principal n 1064 | L183 note | 1.57019 1.74195 1.75802 | 1.57019 1.74195 1.75802 | no |
| SA_NO3 principal n 532 | L184 note | 1.58614 1.77544 1.79112 | 1.58614 1.77544 1.79112 | no |
| SA_NO3 principal n lowest_omega | L185 note | 1.56526 1.73194 1.74807 | 1.56526 1.73194 1.74807 | no |
| SA_NO3 principal n 546 | L543 note | 1.58500 1.77299 1.78872 | 1.58500 1.77299 1.78872 | no |
| SA_NO3 principal n 1550 | L569 note | 1.56756 1.73659 1.75270 | 1.56756 1.73659 1.75270 | no |
| SA_H2PO4 principal n 1064 | L172 note | 1.60487 1.69920 1.74791 | 1.60487 1.69920 1.74791 | no |
| SA_H2PO4 principal n 532 | L173 note | 1.62380 1.73125 1.78004 | 1.62380 1.73125 1.78004 | no |
| SA_H2PO4 principal n lowest_omega | L174 note | 1.59911 1.68975 1.73837 | 1.59911 1.68975 1.73837 | no |
| SA_ClO4 principal n 1064 | L326 note | 1.66723 1.69671 1.79757 | 1.66723 1.69671 1.79757 | no |
| SA_ClO4 principal n 532 | L327 note | 1.68989 1.72183 1.83782 | 1.68989 1.72183 1.83782 | no |
| SA_ClO4 principal n lowest_omega | L328 note | 1.66036 1.68912 1.78575 | 1.66036 1.68912 1.78575 | no |
| SA_Cl principal n 1064 (axis letters) | L349 note | 1.57898 (b) 1.75360 (c) 1.78589 (a) | 1.57898 (b) 1.75360 (c) 1.78589 (a) | no |
| SA_Cl principal n 532 (axis letters) | L350 note | 1.59570 (b) 1.79089 (c) 1.82413 (a) | 1.59570 (b) 1.79089 (c) 1.82413 (a) | no |
| SA_Cl principal n 1550 (axis letters) | L351 note | 1.57622 (b) 1.74770 (c) 1.77981 (a) | 1.57622 (b) 1.74770 (c) 1.77981 (a) | no |
| SA_Cl principal n lowest_omega (axis letters) | L352 note | 1.57380 (b) 1.74259 (c) 1.77454 (a) | 1.57380 (b) 1.74259 (c) 1.77454 (a) | no |
| SA_SO4 principal n 1064 (axis letters) | L544 note | 1.64448 (b) 1.70375 (a) 1.78316 (c) | 1.64448 (b) 1.70375 (a) 1.78316 (c) | no |
| SA_SO4 principal n 532 (axis letters) | L545 note | 1.66484 (b) 1.72970 (a) 1.82197 (c) | 1.66484 (b) 1.72970 (a) 1.82197 (c) | no |
| SA_SO4 principal n 1550 (axis letters) | L546 note | 1.64116 (b) 1.69955 (a) 1.77702 (c) | 1.64116 (b) 1.69955 (a) 1.77702 (c) | no |
| SA_SO4 principal n lowest_omega (axis letters) | L547 note | 1.63826 (b) 1.69590 (a) 1.77171 (c) | 1.63826 (b) 1.69590 (a) 1.77171 (c) | no |
| KDP_a_Fdd2 Delta n lowest_omega | L214 note | Delta n 0.05084 | Delta n 0.05084 | no |
| KDP_b_ice Delta n lowest_omega | L224 note | Delta n 0.03825 | Delta n 0.03825 | no |
| KDP_c_midH Delta n lowest_omega | L221 note | Delta n 0.04783 | Delta n 0.04783 | no |
| SA_NO3 Delta n 546 | L184 note | at 546 nm 0.20372 | at 546 nm 0.20372 | no |
| SA_NO3 Delta n 1550 | L569 note | production 0.18514 | production 0.18514 | no |
| KDP_c_midH Delta n 1064 | reports/s2_20261202/inventory/A1_linear_rows.md (A1 inventory) | JSON 0.04817 | JSON 0.04817 | no |
| KDP_c_midH Delta n 532 | reports/s2_20261202/inventory/A1_linear_rows.md (A1 inventory) | (0.04926) | (0.04926) | no |
| KDP_c_midH Delta n 546 | reports/s2_20261202/inventory/A1_linear_rows.md (A1 inventory) | (0.04918) | (0.04918) | no |
| KDP_c_midH static n_o / n_e | L221 note | n_o 1.55661, n_e 1.50878 | n_o 1.55661, n_e 1.50878 | no |
| SA_NO3 546 nm n1 / n3 axis vectors | L543 note | (-0.7034, +0.0000, +0.7108) ... (+0.7108, +0.0000, +0.7034) | (-0.7034, +0.0000, +0.7108) ... (+0.7108, +0.0000, +0.7034) | no |
| KDP_a_Fdd2 Delta n 1064 + lattice | reports/gonogo/GONOGO_TABLE.csv KDP_a_Fdd2 dn1064_lat | 0.04235 | 0.04235 | no |
| KDP_b_ice Delta n 1064 + lattice | reports/gonogo/GONOGO_TABLE.csv KDP_b_ice dn1064_lat | 0.02952 | 0.02953 | YES |
| SA_NO3 Delta n 1064 + lattice | reports/gonogo/GONOGO_TABLE.csv SA_NO3 dn1064_lat | 0.18763 | 0.18763 | no |
| SA_H2PO4 Delta n 1064 + lattice | reports/gonogo/GONOGO_TABLE.csv SA_H2PO4 dn1064_lat | 0.14254 | 0.14254 | no |
| SA_ClO4 Delta n 1064 + lattice | reports/gonogo/GONOGO_TABLE.csv SA_ClO4 dn1064_lat | 0.13031 | 0.13031 | no |
| KDP_b_ice Delta n 1064 -> with lattice | L301 note | 0.038496 -> 0.029528 | 0.038496 -> 0.029528 | no |
| KDP_b_ice Delta n 532 -> with lattice | L302 note | 0.039247 -> 0.037097 | 0.039247 -> 0.037096 | YES |
| SA_NO3 Delta n 1064 -> with lattice | L370 note | 0.187831 -> 0.187630 | 0.187831 -> 0.187630 | no |
| SA_NO3 Delta n 532 -> with lattice | L371 note | 0.204989 -> 0.204947 | 0.204989 -> 0.204947 | no |
| SA_H2PO4 Delta n 1064 -> with lattice | L389 note | 0.143035 -> 0.142540 | 0.143035 -> 0.142540 | no |
| SA_H2PO4 Delta n 532 -> with lattice | L390 note | 0.156240 -> 0.156157 | 0.156240 -> 0.156158 | YES |
| SA_ClO4 Delta n 1064 -> with lattice | L347 note | 0.130340 -> 0.130306 | 0.130340 -> 0.130306 | no |
| SA_ClO4 Delta n 532 -> with lattice | L348 note | 0.147928 -> 0.147919 | 0.147928 -> 0.147919 | no |
| SA_NO3 Delta n(1064) scissor -/+0.3 eV | L595 note | +4.1 / -3.7 % | +4.1 / -3.7 % | no |
| SA_ClO4 Delta n(1064) at -/+0.3 eV | L326 note | 0.13705 / 0.12433 | 0.13705 / 0.12433 | no |
| SA_Cl Re eps change 1224 -> 1632 (ruling 2A) | L349 note | Re eps change 0.50 % | Re eps change 0.50 % | no |
| SA_Cl Delta n(1064) change 1224 -> 1632 | L354 note | Delta n -0.00160 (1064) | Delta n -0.00160 (1064) | no |
| SA_SO4 Re eps change 1368 -> 1824 | L549 note | 0.427 % at 1064 nm, 0.418 % at 532 nm | 0.427 % at 1064 nm, 0.418 % at 532 nm | no |
| SA_SO4 \|d Delta n(1064)\| 1368 -> 1824 | L549 note | \|dDelta n\| 0.00027 | \|dDelta n\| 0.00027 | no |
| SA_NO3 Delta n(1064) rel. change 462 -> 924 | L191 note | Delta n(1064) -0.45 % | Delta n(1064) -0.45 % | no |
| SA_H2PO4 Delta n(1064) rel. change 506 -> 1012 | L196 note | Delta n(1064) -0.55 % | Delta n(1064) -0.55 % | no |
| SA_ClO4 Delta n(1064) rel. change 1012 -> 2024 | L322 note | (-0.03 % | (-0.03 % | no |

Differences beyond rounding: 3:
- KDP_b_ice Delta n 1064 + lattice (reports/gonogo/GONOGO_TABLE.csv KDP_b_ice dn1064_lat): recorded 0.02952, new 0.02953. The go/no-go cell added the rounded lattice term -0.00898 (row L301) to 0.038496; the full-precision sum is 0.0295279, the D-2 value 0.02953 (the L301 note itself gives 0.029528).
- KDP_b_ice Delta n 532 -> with lattice (L302 note): recorded 0.039247 -> 0.037097, new 0.039247 -> 0.037096. The L302 note value comes from 6-decimal indices (phonon JSON n_shift_xyz); full precision 0.0370965; the 5-decimal row value is 0.03710 either way.
- SA_H2PO4 Delta n 532 -> with lattice (L390 note): recorded 0.156240 -> 0.156157, new 0.156240 -> 0.156158. The L390 note value is the phonon JSON's 6-decimal Delta_n_with_lattice; full precision rounds to the next 6th decimal; the 5-decimal row value is 0.15616 either way.

## Choices, and deviations from S2_DEFAULTS

- None of S2_DEFAULTS D-1 to D-17 is departed from. D-1: every value is computed from full-precision JSON values and rounded once; where a go/no-go cell or note printed a value from rounded inputs, the note gives both. D-2: all lattice rows on the ar1083 / A8 base (KDP_b 0.02953 from its ar1083-based term; the go/no-go cell 0.02952 used the rounded term -0.00898). D-6: KDP_c rows say SI ONLY in the note.
- KDP_a lattice term recomputed on the ar1083 base (task item 3): the phonon JSON (d6f4706a) has no ar1083 entry, but its eps_ion_diag at 1064 / 532 nm and the diagonal ar1083 Re eps allow the exact recomputation, so no mixed-base value is used. Rows L286 / L287 remain route-R terms; the notes give the base difference.
- Additions beyond the task list: for the polar salts (SA_NO3, SA_H2PO4, SA_ClO4) the HANDOVER x1.333 step (693 -> 924, 759 -> 1012, 1518 -> 2024) as two rows each (max |rel. change of Re eps_ii| at 1064 / 532 nm; Delta n change at 1064 nm), the same pair of quantities as for SA_Cl and SA_SO4, so that the error budget has one band rule for every salt. They are marked `addition` in candidate_rows_map.json and can be dropped without affecting any other row.
- For the monoclinic salts the HANDOVER rule is evaluated on the Cartesian diagonal Re eps_xx, yy, zz of the calculation frame (as the SA_SO4 criterion does); the xz change and the principal-eps change are given in the note.
- Two relative-change conventions, each as its precedent: HANDOVER-rule rows relative to the smaller band count (band_check_linear.json); doubling rows relative to the larger band count (scan_doubling, as L191 / L196 / L322).
- SA_NO3 Delta n(1550) (item 6) is sourced from this track's rerun on the archived production linopt files (lin1550_s2.json), which is identical to the 29 Nov item 3.6 block (reports/item36_20261129/c/c1_lin/lin1550.json, cited in the L569 note); SA_Cl / SA_SO4 1550 nm n rows keep the source of L351 / L546 (identical to the rerun).
- lin1550_s2.py control tolerance: 1e-12 absolute instead of exact identity, because the JSONs of record were written on other machines / numpy builds; the observed differences are <= 4.4e-16 and sit only in the symmetry-fit residual diagnostic and, for SA_H2PO4 532 nm, in the smallest eigenvalue (rounding in eigh).
- LOT strings are taken from the Delta n row of record of each system (L167, L200, L183, L172, L326, L349, L544) with 'vc-relaxed geometry' replaced by 'fixed-cell relaxed geometry at the X-ray cell (results/ERRATA.md, 27 Nov 2026)' (SA_H2PO4, SA_ClO4); KDP_c has no row of record, its LOT is written from its JSON and scissor_nc.json. KDP LOTs keep 'PBE+D3(BJ) geometry' as in L167 / L200.

## Numbers that did not become rows

- SA_NO3 Delta n at 546 nm as a plain row: not made, as instructed (L543 holds the 546 nm apparent principal cuts, whose largest value 0.20372 = n3 - n1, also in the L184 note); the SA_NO3 546 nm principal n row is made.
- SA_Cl and SA_SO4 Delta n at 1550 nm: rows exist (L351, L546); only their principal n at 1550 nm is new.
- KDP_c lattice term: none (KDP_c is dynamically unstable at Gamma, row L263; the go/no-go cell is MISSING by design).
- KDP_c Delta n scissor sensitivity: the -/+0.3 eV optic outputs are archived (12 linopt files in /root/sulfa-nlo-archive/piserver/ar1083/KDP_c_midH/production_ar1083) but were never analysed; not requested (D-6 asks only for SI Delta n rows), so not made.
- Lattice term at 1550 nm: the phonon JSONs hold eps_ion at 1550 nm, but no 1550 nm lattice row was requested.
- KDP_a / KDP_b Delta n band convergence on the ar1083 route: no band scan exists on this route (note of L197 for KDP_b); no row possible without new optic runs.
- Plain Delta n rows at 1064 / 532 nm and static for the salts and at 1064 / 532 nm for KDP_a / KDP_b: they exist (L167/168, L200/201, L172-174, L183-185, L326-328, L349-352, L544-547).

## Questions for the owner

- Keep the six polar-salt HANDOVER-rule rows (an addition) for the convergence table / error budget, or drop them and quote only the doubling rows?
- KDP_c (SI only): is the full set (principal n at five points, eps_inf, Delta n at 546 / 1550 / static / 1064 / 532 nm) wanted, or only Delta n at 1064 / 532 nm?
- Should the KDP_c -/+0.3 eV runs (archived, never analysed) and the 1550 nm lattice term be turned into rows in a later batch?

## Appending (owner's step)

Commit this folder, run `python3 -B analysis/s2_20261202/linear/make_linear_rows.py --commit <hash>` (checks, then stamps git_commit), commit the stamped CSV, then `python3 tools/append_rows.py analysis/s2_20261202/linear/candidate_rows.csv` (dry run) and `--yes`.
