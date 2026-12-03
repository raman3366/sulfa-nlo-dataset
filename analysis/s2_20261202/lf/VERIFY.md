# VERIFY: track lf (local-field % changes, QE ph.x LF, NC − US scissor, scissor_NC, gap type)

Independent verifier, S2 (post-processing and paper writing), 2 Dec 2026.

**Verdict: READY.** All 94 candidate rows: 0 value mismatches, 0 required fixes. Six optional notes are listed in §6.

## 1. What was verified

| file | md5 |
|---|---|
| `analysis/s2_20261202/lf/candidate_rows.csv` (94 rows + header, CRLF) | b08b81b5a3521ec73d7bb1cf0ffdfc80 |
| `analysis/s2_20261202/lf/make_lf_rows.py` (generator; not imported, not used for values) | c25c2adf… |
| `analysis/s2_20261202/lf/check_lf_rows.py` | aa2381a8… |
| `analysis/s2_20261202/lf/parse_qe_ph_eps.py` | 09f6b869… |
| `analysis/s2_20261202/lf/README.md` | ea39de68… |
| `analysis/s2_20261202/lf/candidate_rows_map.json` | 8d5d6ec3… |
| `results/summary.csv` (624 lines, untouched) | 15681bcc… |

## 2. Method

- **Where the code ran.** I wrote my own scripts and ran them on msi (`/data/miniforge3/envs/py/bin/python`). Work directory: `msi:~/s2_20261202_verify/lf/`.
  - Inputs (311 files) were copied to `in/repo` and `in/arch`, and their md5 was checked on both ends against the repo, the archive and its MD5SUMS.
  - The builder's generator was not imported or run for values.
- **Scripts and outputs.**

  | script | md5 | output |
  |---|---|---|
  | `code/verify_lf.py` | dc63c0ff | `out_verify.json` (885aacc3) |
  | `code/nc_fullprec.py` | b651ce36 | `out_ncfull.json` (faf69e64) |
  | `code/geom_check.py` | 69f6e4f3 | — |

  Copies of the scripts and outputs were also kept in a scratch folder on the controller.
- **DFPT side.** The tensor is `emacro_cart` from each stage-5 `emacro_cart.txt`. As an independent check, eps was rebuilt from the DDB elfd–elfd block:
  - eps = I − (4π/Ω)·(Rᵀ d2red R)/(2π)², where R = rprimd (Bohr).
  - It matches emacro to ≤ 1.5e-12 for every case. KDP_c gives 4e-8, which comes from the raw symmetry-forbidden off-diagonals.
- **IPA side.** Re eps at the lowest optic frequency, 0.008163416 eV, taken from the archived ABINIT 10.8.3 `*-linopt.out` files. Each file's md5 was matched to the MD5SUMS of its own run folder.
  - The scissor and nband_sum in the linopt headers and in `optic_*.in` equal the LOT. SA_Cl and SA_SO4 sciss0 use the 1e-10 Ha guard.
  - No NaN lines.
  - The same Re eps were read again at double precision from the archived `*_OPTIC.nc` files (ncdump -p 17).
- **Formulas.** Δn = n_max − n_min from the eigenvalues of the symmetrised tensor; mean eps = trace/3. Principal axes are paired by eigenvector overlap, and sorted-order pairing gives the same result.
- **QE ph.x.** I parsed the three headings of the archived ph.x outputs myself:
  - full: `Dielectric constant in cartesian axis`
  - lrpa: `RPA ... (DV_xc=0)`
  - lnoloc: `... (DV_Hxc=0)`
  - The LF change is full vs lnoloc, the xc kernel is full vs lrpa, and Hartree is lrpa vs lnoloc. The KDP_a full tensor comes from the a1 rescue run, which is identical to `ph_gamma.out`.
- **Scissors.**
  - scissor_NC comes from `results/stage2/<s>/scissor_nc.json`.
  - US comes from `scissor.json` (optic_scissor).
  - scissor_Ha = round(eV / 27.211386245988, 7).
  - NC − US = scissor_NC − scissor_US.
  - The D-15 decomposition terms were checked against rows L150, L24 and L25.
- **Gap rows.** These were recomputed from the raw QE outputs in `results/stage2/<s>/`: scf, nscf_dos, bands and nscf_kopt.
  - nocc = nelec/2. VBM and CBM are the union over all files.
  - The direct gap is the minimum of CB − VB over every (file, k).
  - The type is direct iff the VBM and CBM k-points coincide.
  - The results reproduce `band_edges.json` and rows L34–L40, L58 and L73.
- **Geometry.** I checked that the LOT's "PBE+D3(BJ) fixed-cell relaxed" label is true. The final geometry of `results/stage1/<s>/relax_fixedcell.out` equals:
  - every stage-2 QE run (≤ 3e-6 Å);
  - every stage-5 DFPT DDB (≤ 1.4e-7 Å);
  - every ph.x run (cell ≤ 3.4e-4 Å and positions 7e-5 Å, both at print rounding).

## 3. Results by row group (my recomputation vs candidate string)

| group | rows | result |
|---|---|---|
| Delta_n_static_DFPT_{hse,sciss0}_LF_change (incl. SA_H2PO4 hse_nc) | 16 | 16/16 equal |
| eps_inf_mean_DFPT_{hse,sciss0}_LF_change | 16 | 16/16 equal |
| eps_inf_principal_DFPT_{hse,sciss0}_LF_change (3 values each) | 16 | 16/16 equal; axis labels confirmed (KDP_a/b z/x/y; KDP_c e/o/o; monoclinic ac-low/b/ac-high, min overlap 0.9989; SA_Cl y/z/x; SA_SO4 y/x/z) |
| Delta_n_static_QE_ph_LF_change | 4 | 4/4 equal; also reproduce the controls L305 (−4.25) and L311 (−26.22) |
| scissor_NC_minus_US_error_budget | 6 | 6/6 equal |
| scissor_NC / scissor_NC_Ha | 6 + 6 | 12/12 equal |
| gap type / direct gap / direct − fundamental | 8 + 8 + 8 | 24/24 equal |
| **total** | **94** | **94/94; 324 automated checks, 0 failures** |

Full precision (OPTIC.nc doubles) changes none of the 2-decimal row values. The largest |print − double| difference in any LF % is 5.6e-4 percentage points.

## 4. Other checks (all pass)

- **md5 of every cited source.**
  - 70 archive path+md5 pairs.
  - Every `relax_fixedcell.out` citation, each against its own system.
  - The `validation/hse_nc_crosscheck` sources, `nscf_ibzo_EIG`, and the stage-5 `anaddb_*.nc` files.
  - The ph.x files against their run-folder MD5SUMS (for example d3506435 KDP_c, 8db758d9 SA_H2PO4).
  - Every cited repo file outside the generator's INPUTS is tracked and equal to HEAD.
  - The 12 D-16 files in `out/` pass `md5sum -c out/MD5SUMS`.
- **Format.**
  - The header is identical to line 1 of summary.csv, and every line ends in CRLF.
  - Every row has git_commit = `PENDING_COMMIT` and date 2026-12-02.
  - Every (system, quantity) pair is unique and absent from summary.csv.
  - No "vc-relax" wording (ERRATA).
- **Rounding** matches the comparable rows:
  - LF % to 2 decimals, as L305 and L311;
  - scissor eV to 4 decimals, as the stage-2 rows;
  - Ha to 7 significant decimals, as L74 and the optic inputs;
  - gaps to 4 decimals, as L34–L40.
  - Text values with unit "-" have precedent (L81, L265, L312).
- **Cross-checks against existing rows.**
  - The DFPT Δn in the notes equal rows L146, L177, L179, L207, L209, L211, L212, L214, L219, L221, L222, L224, L551, L553, L617 and L624.
  - QE Δn_full equal rows L228, L232, L236, L240, L275 and L308.
  - No unflagged contradiction of an existing row. The rows that supersede older note figures say so explicitly ("replaces the … in the L224 / L553 / L179 note").
- **Frames and directions.** Every frame statement matches the existing DFPT rows' LOTs and the calculation cells.
  - KDP_b: orthorhombic P2_12_12_1 frame.
  - SA_Cl: the CIF's Pbnb setting.
  - SA_SO4: Pbcn.
  - Monoclinic salts: z = x × y.
  - QE off-diagonals: 2.5e-6 (KDP_a) and 1.3e-6 (KDP_c).
  - ph.x k counts 36/8/36/12 match the LOT.
- **Notes are accurate.**
  - Formulas, L-numbers and stage-5 comparison values:
    - SA_ClO4 −4.0409 / +2.1035;
    - the 1012-band IPA 0.125427 (md5 5a7d2991) and the 10.0.3 IPA 0.153082 (md5 2d81eae0);
    - principal −15.23/−15.35/−13.93.
  - xc / Hartree splits; QE − ABINIT +0.97 / −1.22 / −0.83 / +0.87 / −0.23 / +0.29 points (max 1.22, within D-5's "~1.3").
  - The KDP_a/KDP_c 10.8.3 no-scissor Re eps equal the 10.0.3 references.
  - SA_NO3 (0.9 meV) and SA_Cl (2.8 meV) gap-type notes carry the "formally indirect, k sampling" caveat.
- **S2_DEFAULTS.**
  - D-1: values from full-precision sources, and the SA_ClO4 note gives both +2.13 and the rounded-row +2.14.
  - D-2: SA_ClO4 re-based on the A8 L328 IPA.
  - D-5: headline at the HSE scissor, and the sign change is stated as a scissor effect.
  - D-6: KDP_c described as the reference / saddle-point model.
  - D-15: NC − US ≤ 0.045 eV, bounded by the ±0.3 eV row.
  - D-16: the archived 10.8.3 no-scissor runs analysed for KDP_a and KDP_c.
- **Scope.** Optics only. No proton-transfer or salt-vs-cocrystal energetics, no new DFT.
- **Builder tools run read-only.**
  - `make_lf_rows.py --check` → `check OK`.
  - `check_lf_rows.py` → `610 checks passed, 0 failed`.
  - The md5 of candidate_rows.csv, README.md and candidate_rows_map.json is unchanged before and after.

## 5. Full-precision cross-check of the notes' 4-decimal figures

The notes quote "full precision" LF % to 4 decimals, computed from the 7-digit linopt prints. In 11 cases the OPTIC.nc doubles differ in the 4th decimal (no row value changes):

| system / case | note | OPTIC.nc |
|---|---|---|
| KDP_a hse Δn | −10.9754 | −10.9752 |
| KDP_b hse Δn | +2.7727 | +2.7732 |
| SA_ClO4 hse Δn | +2.1319 | +2.1318 |
| SA_SO4 hse Δn | −7.0423 | −7.0421 |
| KDP_a sciss0 Δn | −12.1420 | −12.1421 |
| KDP_b sciss0 Δn | +2.8666 | +2.8670 |
| KDP_c sciss0 Δn | +0.9094 | +0.9092 |
| SA_ClO4 sciss0 Δn | −4.0150 | −4.0149 |
| SA_Cl sciss0 Δn | −32.6250 | −32.6251 |
| SA_SO4 sciss0 Δn | −14.4250 | −14.4251 |
| SA_NO3 sciss0 mean | −17.6355 | −17.6354 |

## 6. Optional notes for the owner (none blocks the append)

1. **"Full precision" wording.** The 4-decimal figures in §5 come from the linopt print. Either call them "from the linopt print (7 digits)" or quote 3 decimals. SA_ClO4 sciss0 "−4.0150" read next to the row value −4.01 looks like it would round to −4.02; the double is −4.01493.
2. **scissor_NC_Ha decimals.** Rows #91 KDP_c (0.065344) and #93 SA_H2PO4 (0.044926) show 6 decimals because the 7th is a trailing zero. The optic inputs have 0.0653440 / 0.0449260. "0.0653440" / "0.0449260" would match the other four rows' format. The L221 note already uses 0.065344, so this is cosmetic.
3. **KDP_c NC − US note.** It bounds the term with L74, the old-route ±0.3 eV sensitivity row. The note says so ("no ar1083 KDP_c sensitivity row exists"), which is acceptable.
4. **SA_ClO4 QE − ABINIT difference** is −0.23 points at full precision and −0.24 from the rounded rows. L305's own note says −0.20 against the stage-5 (older-IPA) value. Any manuscript sentence should cite one stated base.
5. **Quantity name.** The name `scissor_NC_minus_US_error_budget` embeds the use ("error_budget") in the quantity. It is unique and descriptive, but `scissor_NC_minus_US` alone would be the plainer form.
6. **README owner questions are still open for Anantha:** +2.13 vs D-2's +2.14; whether a QE − ABINIT row is wanted; an L212 ERRATA line. These are decisions, not defects.

## 7. Files written by the verifier

- This file.
- `msi:~/s2_20261202_verify/lf/` (new folder: `in/`, `code/`, `out_verify.json`, `out_ncfull.json`).
- Scratch copies in `<scratch>/`.

No existing file was modified. Nothing was appended to summary.csv, and there was no git add or commit.
