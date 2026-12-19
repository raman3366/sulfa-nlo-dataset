# paper/figures: manuscript and SI figures (S2 figures track, 3 Dec 2026)

> **Note added in dataset version 1.1.0.** This is the authors' working note on the figures (3 and 4 December
> 2026). Its figure numbers are those of version 1.0.0 of this dataset; the article now numbers the figures
> differently, and `README.md` at the top of the dataset maps each figure file to its number ("Figure and table
> numbers of the article"). The note also uses the working name "pilot" for the calculation that the article calls
> the static same-footing test. Two places that named a publication venue are worded generically here (line 3 of
> version 1.0.0 named the journal the figures were first laid out for, line 292 a publisher in a column-width
> remark); nothing else in this file changed.

Figures for the sulfa-nlo paper (the article's version of 4 December 2026, framing A), made under decision S2-3 and defaults
D-12, D-13, D-14 (`reports/s2_20261202/S2_DEFAULTS.md`). The owner's rule applies: use only numbers that are rows
in `results/summary.csv`; no new compute. Everything here comes from parsing, arithmetic, diagonalization and
plotting of archived outputs. Every source file is md5-checked before use. Every plotted headline value is
reproduced from the plotted data against its row.

After the independent check (`VERIFY.md`, verdict READY-WITH-FIXES) every required fix was applied and every
minor note handled; see **Fixes after VERIFY.md** below. One fix (k-point labels, fix 2) needed an SI table whose
numbers had to be rows, so this track wrote **7 candidate rows** (`candidate_rows.csv`), one per drawn system; the lead
has since appended them as summary.csv **L1324-L1330** (commit 99a86f3, stamped 270aecd).

**Round 2 (3 Dec 2026):** the figure items of the manuscript reviews (`paper/manuscript/review/FIXES.md`,
`FINAL_CHECK.md` section 5 item 11) are applied; see **Round-2 fixes** below, which also lists the caption text in
`paper/manuscript/tex` that must follow. No new number, no new row, no compute. After the independent check of
round 2 (`VERIFY_round2.md`, verdict READY-WITH-FIXES) both required fixes and the minor notes that call for a
cheap change are applied; see **Fixes after VERIFY_round2.md**.

## Outputs
PDF files are vector, with TrueType Arial embedded (pdf.fonttype 42). Fig. 5 also embeds a STIXGeneral-Regular
subset for the parallel sign of the (c) axis label, which Arial lacks; every other figure embeds Arial only
(pdffonts). PNG files are 600 dpi. Fonts are sans-serif,
**at least 7 pt** everywhere: `figcommon.check_fonts` draws each figure before saving and stops if any visible text
is smaller than 7 pt; the smallest size and the number of text artists per figure are written to the check JSONs
(`fonts`) and the TRACE files. Every figure's smallest text is 7.0 pt.

| figure | files | size (mm) | trace |
|---|---|---|---|
| Fig. 1 crystal packing | `fig1_packing.pdf/png` | 190 x 84 | `TRACE_fig1.md` |
| Fig. 2 PBE bands + fragment PDOS, five salts | `fig2_bands_pdos.pdf/png` | 190 x 142 | `TRACE_fig2.md` |
| Fig. 3 principal n(lambda), Delta n(lambda) | `fig3_linear_dispersion.pdf/png` | 190 x 110 | `TRACE_fig3.md` |
| Fig. 4 \|d_il\|(lambda) | `fig4_shg_dispersion.pdf/png` | 190 x 66 | `TRACE_fig4.md` |
| Fig. 5 local fields | `fig5_local_fields.pdf/png` | 190 x 74 | `TRACE_fig5.md` |
| Fig. S1 signed Re d(lambda) | `figS1_signed_re_d.pdf/png` | 190 x 66 | `TRACE_figS1.md` |
| Fig. S2 (SA)ClO4 band trend | `figS2_clo4_band_trend.pdf/png` | 140 x 64 | `TRACE_figS2.md` |
| Fig. S3 KDP-a, KDP-b bands + PDOS | `figS3_kdp_bands_pdos.pdf/png` | 140 x 72 | `TRACE_figS3.md` |
| SI Table S-k: k-point labels in the crystal frame | `TableS_kpath_labels.md` (draft table) | - | rows L1324-L1330 (from `candidate_rows.csv`) |

Since the QA round (3 Dec 2026) the SI figure files, their TRACE files and the script output names carry the printed
numbers (QA langsi-32, FIG-14; R1 n5): the former `figS2_signed_re_d` is `figS1_signed_re_d`, `figS3_clo4_band_trend`
is `figS2_clo4_band_trend` and `figS1_kdp_bands_pdos` is `figS3_kdp_bands_pdos`. The sections Round-2 fixes and Fixes
after VERIFY_round2.md below keep the file names of that time.

md5 of the outputs (4 Dec 2026, after the re-sweep round 2 below, which changed Fig. S2 only; before it, two full
runs of the pipeline in the QA round gave the same bytes for all 34 outputs: figures, TRACE files, check JSONs,
candidate rows and table):

```
7d2e2d59e121b1a89be4ae788f2a0fb0  fig1_packing.pdf
e44673a636b625f42fa2364874283bc4  fig1_packing.png
ca2cb723a029ac17cd48068b7b8aa0ac  fig2_bands_pdos.pdf
522e300736c5cf3447a7ba8cc5cb4c4c  fig2_bands_pdos.png
9e5a604126b5dffbb19606af804616e7  fig3_linear_dispersion.pdf
47ec42f101249828ea189334dcc64d31  fig3_linear_dispersion.png
4a62c000e8228930c7fb49e8a474cf43  fig4_shg_dispersion.pdf
3b5b2f1c73170c3df188117e85671f41  fig4_shg_dispersion.png
ffa2d1d7b1f01a640a8768d2446bda6e  fig5_local_fields.pdf
c0ee027743be02f95563d4648f853bcd  fig5_local_fields.png
01fcfe371ae52be4bdfd5d8bbd4ebc2b  figS1_signed_re_d.pdf
b58e085a7999729688c6fb7ecb407775  figS1_signed_re_d.png
2f9d1f40e10bc48653baf575193701c6  figS2_clo4_band_trend.pdf
6eaa2506027d402b23da8a2a6df850ac  figS2_clo4_band_trend.png
35d6818e006e5bf48371ec10422a9b13  figS3_kdp_bands_pdos.pdf
b35596662525678ebae379f8cc25098d  figS3_kdp_bands_pdos.png
d55a7f9150d2b4a9014b169e97df1c90  TRACE_fig1.md
4aa4c6c2cfc9cd37b1c0340eee77a46a  TRACE_fig2.md
79abfa7b5c2ade2bced62054c3004536  TRACE_fig3.md
8c14dea0dea58421ef60abe7a977c78e  TRACE_fig4.md
a42ab31eec5bf5d7e6b5c93bb3cc0785  TRACE_fig5.md
9dbd6b65b1917dadcee3cef7d2d808fa  TRACE_figS1.md
8dc97a4e005b9dcdbdc4d166543bda6d  TRACE_figS2.md
f5b061db3b959378d756e21bc3690a69  TRACE_figS3.md
18d561c5eab9e477b5c130ccb07d06c5  candidate_rows.csv        (git_commit = 270aecd; appended as L1324-L1330)
5e8b39c96bfad7d28c4f3156c1c512c7  TableS_kpath_labels.md
157f7d1bf72c1c457841556971607d74  scripts/out/fig1_check.json
ecd7a91d03f6c07bf1d17206ebb599a4  scripts/out/fig1_geometry.json
a808ab683d2de79474f8586ab4c028a9  scripts/out/fig2_check.json
aa369658b50796d9ab897ddb6cd26a25  scripts/out/fig3_check.json
d8b08117676fa53b65aea9680946775c  scripts/out/fig4_check.json
e11ab70dc98a724c2d036e7c9bfc2141  scripts/out/fig5_check.json
110ff4706baf9efe2d9a686c93fc6775  scripts/out/figS_check.json
9f45295435f2e4c4b74622a05f79ecc8  scripts/out/rows_used.json
```

Round 2 as checked by VERIFY_round2 (before its fixes): fig2 0a369ef9/1e9c36eb, fig5 3fe97945/52e763ea, figS1
5c541427/974e9df0 (pdf/png); TRACE files, fig2_check.json and fig5_check.json as listed in VERIFY_round2 check 2;
scripts fig2_bands_pdos.py a4129d28, fig5_localfields.py f2f28636, make_traces.py 70fead44.
Before round 2 (after the VERIFY fixes) the figure md5s were: fig1 97342b42/a3a89308, fig2 0d4d165c/47ac0765,
fig4 8bddaccf/6bfe97d6, fig5 255bc33a/54bf0537, figS1 c0eccdeb/f8cebdd9, figS2 833cbb6d/8980bc8a, figS3
d920f5c1/bbdc1c0a (pdf/png). The earlier README line for `candidate_rows.csv` (d42aebf4, PENDING_COMMIT) was the
unstamped file; the stamped file is 18d561c5.

Each `TRACE_*.md` lists the following:
- every source file with its path, the md5 checked on disk before plotting, the md5 as recorded and the archived list entry;
- the columns, transforms and frames;
- every printed number other than axis ticks, with its row;
- the smallest font size;
- a draft caption with an L-number after every result (software versions such as ABINIT 10.0.3 go into `\sw{}`,
  method names into `\meth{}` in the TeX, as `paper/tools/check_numbers.py` expects);
- the row-reproduction checks.

## Reproduce
Run from the repository root:

```
# Fig. 1 step 1 on piserver (ASE). Inputs: results/stage1/<ID>/relax_fixedcell.out and systems/<ID>/system_info.json
# for the five salts, staged into /data/work/s2_20261203/figures/stage/ (md5 checked on both ends).
ssh piserver 'cd /data/work/s2_20261203/figures && ~/.venvs/sulfa/bin/python -I fig1_geometry.py --root stage --out out/fig1_geometry.json'
#   then copy out/fig1_geometry.json to paper/figures/scripts/out/ (md5 ecd7a91d03f6c07bf1d17206ebb599a4)
# Everything else on the Pi (python3, matplotlib 3.6.3, numpy 1.26.4):
export PYTHONDONTWRITEBYTECODE=1
for s in fig1_packing fig2_bands_pdos fig3_linear fig4_shg fig5_localfields figS_si make_traces; do
  python3 paper/figures/scripts/$s.py; done
python3 paper/figures/scripts/make_kpath_rows.py --check    # byte compare (git_commit excepted); read-only
# Since the rows are appended (L1324-L1330, stamped 270aecd), do not run make_kpath_rows.py without --check: a plain
# run rewrites candidate_rows.csv with git_commit PENDING_COMMIT. (History: plain run = write, --commit H = stamp.)
```

Each script stops if a source md5, a row identity (system, quantity, unit), a row-reproduction check or the font
check fails. `make_kpath_rows.py` follows the pattern of `analysis/s2_20261202/linear/make_linear_rows.py`: it pins
summary.csv (first 1099 lines, md5 ee8449aa72250c9643583d74a4050959), refuses a (system, quantity) already in it,
writes with `csv.writer(lineterminator='\r\n')`, and `--commit H` checks that commit H holds every cited repo file
(and the generator) with its md5 and the pinned summary.csv lines before it stamps column 8.

| script | md5 | role |
|---|---|---|
| `scripts/figcommon.py` | 8dbf0e08d80aecd57be9cdc4b81b3aac | paths, md5 checks, summary.csv pin and row access, style (palette, fonts, sizes), font check before saving |
| `scripts/optic_sources.py` | 16bb75b8fae7d5e36b08e1a28a4131c8 | the A5 Appendix A file table (A5 md5 7b445972114bc7d1603e492c0d074300), archived MD5SUMS lists, readers for linopt and ChiTot files |
| `scripts/fig1_geometry.py` | 109fc36c6db792df5a0b633588b14217 | piserver/ASE: geometry of record to whole molecules in the conventional cell (JSON) |
| `scripts/fig1_packing.py` | ab866da5d7639cf41a62eb0ec50cea2e | Fig. 1 drawing, plus a separate check of the geometry with its own parser (no ASE) |
| `scripts/fig2_bands_pdos.py` | 91e0895c5b01c563f5685593704793e4 | Fig. 2, Fig. S3; k-label layout with leader lines (`place_klabels`) and its rendered check |
| `scripts/fig3_linear.py` | 753186d5d6103314bd0e37947b36b8fb | Fig. 3 |
| `scripts/fig4_shg.py` | 02a42e78968a6fab5e6168322bc50f9f | Fig. 4 |
| `scripts/fig5_localfields.py` | 1eccafe04aa21ee9023e95126bff48a0 | Fig. 5 |
| `scripts/figS_si.py` | 96e5b10c1e678b2ac4f26c90eb8c0ad6 | Fig. S1, Fig. S2 |
| `scripts/make_traces.py` | 1d3db7972528dcd93f4b0afb976d527e | writes TRACE_*.md (captions built from the rows) and `scripts/out/rows_used.json`; asserts L1324-L1330 against a pin of the first 1333 lines |
| `scripts/make_kpath_rows.py` | 2a27d20543e2f7d48b70420c7c2ce5ad | the 7 candidate rows (k labels in the crystal frame) and SI Table S-k; `--check`, `--commit` |

Check files are in `scripts/out/`:
- `fig1_check.json`, `fig2_check.json`, `fig3_check.json`, `fig4_check.json`, `fig5_check.json`, `figS_check.json`
  (each with `fonts`);
- `fig1_geometry.json`;
- `rows_used.json` (106 rows).

## Sources and md5
- **summary.csv.** `results/summary.csv`: the first 1099 physical lines are pinned, md5 ee8449aa72250c9643583d74a4050959. It is parsed line by line with the csv module, because the line endings are mixed and L118 has 10 fields. L<n> = physical line n. In round 2 the file has 1333 lines (md5 42d4c4f7ad7fda5b49ed326c8b38190a, lines L1100-L1333 appended by the lead); the first 1099 lines are unchanged (same md5), and `make_traces.py` pins the first 1333 lines separately to cite the k-label rows L1324-L1330. Nothing was appended by this track.
- **Spectra (Figs. 3 and 4, S1, S2).** These are the files of record listed in A5 Appendix A, each checked twice: against the A5 md5 and against the archived run list.
  - ar1083 production: `MD5SUMS` of each run.
  - (SA)ClO4 A8: `skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/MD5SUMS.w1`.
  - (SA)Cl and (SA)2SO4 V4 msi reruns: `msi/v4_reruns/<ID>/MD5SUMS`.
  - The band-trend runs nband_sum 1518 (`MD5SUMS.w2`) and 1012 (`MD5SUMS.w1`) have the archived list as their only record. Their `INPUTS_DIFF.txt` shows that the three A8 runs differ only in nband_sum (same scissor 0.0440294 Ha, same DDK and WFK files), which the S3 caption now says in words.
- **Bands (Fig. 2, S3).** A5 section 7.1 md5 for these files:
  - `bands.dat.gnu` (a tar member of `pdos_projwfc.tar.gz` or a repository file), with the archived run copy as a second record;
  - `bands_pp.out`, which has only the A5 record for KDP-a, (SA)NO3, (SA)H2PO4 and (SA)ClO4;
  - `bands.out` and `band_edges.json`.

  The fragment PDOS curves are `analysis/s2_20261202/pdos/out/curves/<ID>_fragment_pdos.dat` (md5 as recorded by the pdos track). The k-path labels come from `systems/<ID>/system_info.json` (md5 in `fig2_check.json`, and pinned again in `make_kpath_rows.py`: SA_NO3 e9ace0c3, SA_H2PO4 5a348b1f, SA_ClO4 86900978, SA_Cl 19188036, SA_SO4 a91d1a5d, KDP_a_Fdd2 d07be4c7, KDP_b_ice 8dc5ac2b).
- **Structures (Fig. 1).** These are `results/stage1/<ID>/relax_fixedcell.out`, with md5 equal to the descriptor-track record:
  - SA_NO3 2ce0cff276a153c9cc63716217b55c57;
  - SA_H2PO4 1e45efc90714212d590ca2f01a9a420b;
  - SA_ClO4 d88d65da6f8533f81f751f27c0f37274;
  - SA_Cl ba8fe6ad0b46280a4be52fb716b7e845;
  - SA_SO4 9533fb95ba8398690195044e3db3a035.

  Together with `system_info.json`, they were staged to piserver and checked by md5 on both ends.

## Formulas
- lambda (nm) = 1239.84198 / (hbar omega in eV). Values at 532 or 1064 nm use linear interpolation in omega, as the rows do.
- Linear optics: Re eps_ij is block 2 of the linopt file. Principal n = sqrt(eigenvalues of the symmetric 3x3 Re eps), in ascending order. Delta n = n_max - n_min (trap I-5). Far above the UV edge Re eps has negative eigenvalues (numpy prints an "invalid value in sqrt" warning there); fig3_linear.py now asserts that every plotted point inside the window is finite.
- SHG: d = 0.25 x column 3 of ChiTotRe/ChiTotIm (I-1), and |d| = |Re d + i Im d| (I-3, D-14). Voigt notation: 11->1, 22->2, 33->3, 23->4, 13->5, 12->6.
- KDP-a d36 is taken in the tetragonal frame: d'_lmn = R_li R_mj R_nk d_ijk, with R from `systems/KDP_a_Fdd2/system_info.json`. It is asserted equal to (d311 - d322)/2 (I-4). KDP-b d36 = d312 in its own frame.
- Bands: E - E_VBM, where E_VBM is the union VBM of `band_edges.json`. The path coordinate is the cumulative |dk| from the bands.out k list, with zero length across path jumps.
- PDOS: E_plot = E_minus_VBM(DOS set) + (VBM_dos - VBM_union).
- k labels in the crystal frame (candidate rows): k_conventional = P_inverse . k_crystal (frame of `system_info.json`), written in units of the conventional a*, b*, c*; exact integers and halves symbolic (a*, b*/2), otherwise 4 decimals.

## Checks (all PASS)
- **Fig. 3:** n_principal and Delta n at 1064 and 532 nm for 7 systems, against 28 rows (L702/L703, L711/L712, L731/L732, L738/L739, L746/L747, L754/L755, L761/L762; L167/L168, L200/L201, L183/L184, L172/L173, L326/L327, L349/L350, L544/L545). They agree to the 5 printed decimals. Every plotted n is finite.
- **Fig. 4:** |d| at 1064 nm for the 9 plotted components (L639, L645, L651), KDP-a |d36| and |d14| (L659), KDP-b |d36| (L669) and the (SA)ClO4 |d22| at three quarters of the band count (L331). That is 13 values, which agree to 4 decimals.
- **Fig. S1:** Re d at 1064 nm for 11 values (L638, L644, L650, L658, L668). They agree to 4 decimals.
- **Fig. S2:**
  - max|d| at 1064 nm over all eight components equals L674, L331 and L323, with d22 the largest component in each run;
  - (L323 - L674)/L323 = 19.15 % = L322;
  - the arrays of the run of record are identical to those of Fig. 4.
- **Fig. 2 / S3:**
  - the union gap of band_edges.json equals the gap row for all 7 systems (L34, L35, L37, L38, L40, L58, L73);
  - the path VB maximum lies at the union VBM, and the path CB minimum equals the gap. KDP-b differs by 1e-4 eV from rounding in the 4-decimal gnu file;
  - the eigenvalues of bands.out equal those of the gnu file at every k point;
  - the high-symmetry x values equal bands_pp.out to 5e-5, except (SA)NO3 (see deviation 4);
  - captions: the scissor rows Delta_HSE_NC (L151, L152, L153, L156, L159, L161, L162) and the recipe gaps (L525, L527, L531-L539) are fetched with their quantity asserted.
- **k labels (candidate rows, `make_kpath_rows.py`):** for every labeled point of the 7 paths, the formatted `P_inverse . k_crystal` equals the stored `label_crystal_frame` string (point list and `special_points`), `k_conventional = P_inverse . k_crystal` to 1e-9, and `k_crystal . (b1, b2, b3)` of bands.out equals the bands.out k list at the labeled path index (max |dk| 1e-7 to 7.6e-7 in 2 pi/alat, at the 7-decimal print); a label that occurs twice has one position.
- **Fig. 5:**
  - all 34 plotted values are the row values, with system, quantity and unit asserted;
  - L618/L520 = 0.751393, which rounds to L619 = 0.7514;
  - the rows of (a) are L796-L827 minus exactly the four KDP-c rows (L798, L806, L814, L822, asserted system KDP_c_midH).
- **Fig. 1:**
  - every drawn atom coincides with an atom of the same element from a separate parse of the relax output without ASE (max 7.1e-5 A), with the right multiplicity;
  - the bond counts equal 20 per cation plus the bonds of the anion, so no ion is split and no bond is drawn between ions;
  - the cell deviates by at most 5e-6 A from `calc_lattice_A`.
- **k-label layout (round 2, Fig. 2 / S3):** on the rendered figure no two labels overlap, every leader line is vertical at its point, reaches its own label and passes clear of the others (`fig2_check.json`, `klabel_layout.checks`, all 7 systems).
- **k-label rows (round 2):** `make_traces.py` checks that L1324-L1330 hold system and quantity `input_qe_bands_kpoint_labels_crystal_frame` of the 7 systems, with the first 1333 lines md5-pinned.
- **Fonts:** smallest visible text 7.0 pt in all 8 figures (check JSONs, `fonts`).
- **Reproducibility:** two full runs gave byte-identical outputs (34 files); `make_kpath_rows.py --check` OK.

## Rows used (106)
L34, L35, L37, L38, L40, L58, L73, L151, L152, L153, L156, L159, L161, L162, L167, L168, L172, L173, L183, L184,
L200, L201, L322, L323, L326, L327, L331, L349, L350, L519, L520, L521, L525, L526, L527, L531, L533, L535, L537,
L538, L539, L544, L545, L618, L619, L620, L638, L639, L644, L645, L650, L651, L658, L659, L668, L669, L674, L702,
L703, L711, L712, L731, L732, L738, L739, L746, L747, L754, L755, L761, L762, L796, L797, L799-L805, L807-L813,
L815-L821, L823-L827, L1324-L1330.

Round 2 added L1324-L1330 (the k-label rows, cited in the Fig. 2 / S1 draft captions for SI Table S-k); no row was
dropped.

The 7 rows added since VERIFY.md are the Delta_HSE_NC scissor rows of fix 1. For (SA)Cl and (SA)2SO4 the L156/L159
notes say the scissor "still needs delta_NC from the ABINIT GS (V4)"; the later scissor_NC rows L193/L194 close this
with delta_NC -> 0 and the same values (1.3951/1.3950 eV), so L156/L159 are the applied rigid shift. The KDP-c rows
L798, L806, L814, L822 are named in the Fig. 5 caption only to say they are not shown; they are not in
`rows_used.json`.

No superseded row is used:
- no INTERIM row (e.g. L49);
- no route-R 10.0.3 SHG row;
- no US-Delta HSE estimate (the `optic_hseUS_nbs1012` files are not read);
- no SA_ClO4 1012-band production SHG row (e.g. L131).

L674 (A8 nband_sum 1012) appears only as the band-trend point. This follows DECISION_SHG_REPORTING.md and the notes of L323, L331, L650 and L651. The word "superseded" in the notes of L650/L651 refers only to the route-R rows.

Printed numbers on the figures other than axis ticks: only "T = 0.7514" (Fig. 5c, L619). The S3 legend names the
runs in words as the SI caption does (half / three-quarter / full band count (production); round 2) and its x axis
has plain ticks; no band count is printed. Captions contain no window limits and no band counts (fix 7); 532 nm and 1064 nm are whitelisted condition
labels; figure numbers and panel letters are references. "ABINIT 10.0.3" (Fig. 5 caption) is a software identifier
for `\sw{}`.

## Candidate rows (7) and SI Table S-k
Appended by the lead as summary.csv L1324-L1330 (commit 99a86f3; stamped git_commit 270aecd in both files).
`candidate_rows.csv`: header identical to summary.csv line 1, CRLF, ASCII, date 2026-12-03, git_commit
270aecd (PENDING_COMMIT before the stamp). One row per drawn system, quantity `input_qe_bands_kpoint_labels_crystal_frame`, unit `-`:

| system | value (labels other than Gamma, path order) |
|---|---|
| SA_NO3 | Y = a* - c*; F = 0.2405a* - 1.1831c*; L = a* - c*/2; I = a* - 0.4041b* - c*/2; I1 = -0.5959b* + c*/2; Z = c*/2; F1 = 1.7595a* + 0.1831c*; X1 = a* - 0.0063b* - c*; X = -0.9937b*; N = a*/2 - b*/2 - c*/2; M = a*/2 - b*/2 |
| SA_H2PO4 | Y = c*/2; H = -0.4730a* + 0.6963c*; ...; X = -a*/2; ...; Z = b*/2 |
| SA_ClO4 | Y = c*/2; H = -0.4858a* + 0.5629c*; ...; X = -a*/2; ...; Z = b*/2 |
| SA_Cl, SA_SO4, KDP_b_ice | X = a*/2; S = a*/2 + b*/2; Y = b*/2; Z = c*/2; U = a*/2 + c*/2; R = a*/2 + b*/2 + c*/2; T = b*/2 + c*/2 |
| KDP_a_Fdd2 | Y = -b*; T = -a* - b*; Z = -a*; X = -0.9331c*; A1 = -b* - 0.4963c*; X1 = -a* - b* - 0.0669c*; A = -a* - 0.5037c*; L = -a*/2 - b*/2 - c*/2 |

(full values in the CSV and in `TableS_kpath_labels.md`). The rows are input definitions (the k path of the QE bands
run), not results; they exist so that the SI table prints only row values. source_file cites
`systems/<ID>/system_info.json` (repo, `qe.electronic.band_path`) and `results/stage2/<ID>/bands.out` (repo copy of
the archived run, A5 section 7.1; k list check), each with its md5 prefix. The note gives the path, the labels_note
mismatch text, the formatting rule, the bands.out check with its max |dk|, the generator and the frame.
`TableS_kpath_labels.md` is generated, one line per system (figure, system, space group, path, row value); each value
cell becomes `\rv{key}` once the rows are appended.

## Style
- **Color per system, the same in every figure.** These are Okabe-Ito/Tol hues, checked with the dataviz palette validator (all-pairs color-blind separation passes for the five salts):

  | system | color |
  |---|---|
  | (SA)NO3 | #D55E00 |
  | (SA)H2PO4 | #0072B2 |
  | (SA)ClO4 | #009E73 |
  | (SA)Cl | #882255 |
  | (SA)2SO4 | #E69F00 |
  | KDP-a | black, solid |
  | KDP-b | gray #7F7F7F, dashed |

  Components within a salt are told apart by line style (solid, dashed, dotted).
- Fig. 1 uses element colors (Jmol-like) with a legend.
- Labels follow `paper/manuscript/tex/macros.tex`. Space-group symbols are italic. (SA)Cl is labeled Pbnb, the CIF setting.
- Panel letters are (a), (b), ... Every axis is labeled with its unit (PDOS in arbitrary units). There are no titles inside panels and no grid.
- Legends sit outside the data where they would cover curves: Fig. 3 has one color-key row under the figure, Fig. 5 has its marker and frame keys under panels (a) and (b), Fig. S3 has one key in the empty gap region of the KDP-a band panel.

## Deviations from S2_DEFAULTS and the figure brief
1. **Fig. 3 window is 250-2000 nm**, not 200-2000 nm. All HSE06 edges lie below 240 nm (L526-L540). Below 250 nm the curves run into the broadened edge: max |Im eps| at 250 nm is 0.09-0.20 for the salts. The limits are shown by the axes only; the caption does not print them.
2. **Fig. 4 window is 600-2000 nm** (fundamental), which keeps 2 hbar omega below 4.13 eV, under every HSE06 gap; again shown by the axes only.
   - The KDP-a/KDP-b |d36| references are drawn in every panel. For (SA)ClO4 (D-8), the intermediate-band-sum run (nband_sum 1518) is a thin dash-dot curve, and panel (c) carries the note "not band-converged".
3. **Fig. 5 has three panels instead of two:** (a) the % changes, (b) per-component R_LF, (c) the powder factor R_LF,|| (labeled R_LF,KP before round 2) with T printed from L619.
   - The KDP-a tetragonal-frame bars (L519) are hatched.
   - The legend writes "mean eps_inf" as an Arial epsilon with a subscript infinity sign (QA FIG-04; before: the Unicode
     infinity sign on the baseline).
   - The KDP-a sign flips (d33 in the Fdd2 frame; d31, d15, d33 in the tetragonal frame) are named as text in panel (b) and in the caption but not drawn as bars: L521 and L519 give R_LF values only for d15, d31, d24, d32 and d36, d14; the flipped components appear in the notes only as DFPT/IPA pairs, so a bar for them would plot a ratio that is not a row value.
4. **Fig. 2 / S3 path coordinate is rebuilt from the bands.out k list.** For (SA)NO3, bands.x's x stops advancing after the Y|X1 jump, which collapses the last three segments. k labels hang on leader lines, with stacked labels for points too close to label separately (round 2; before: crowded labels moved to lower lines).
5. **Fig. 2 / S3 k labels keep the source convention** (Setyawan-Curtarolo names of each lattice's standard cell, as generated by ASE), not `label_crystal_frame` strings on the axes; the caption states the convention and the axis of each X/Y/Z label, and SI Table S-k gives all labels in the crystal frame (fix 2, second option).
6. **Fig. 2 / S3 PDOS zero:** the curves, which are relative to the DOS-set VBM (D-12), are moved to the union VBM so that bands and PDOS share one zero. The shift is at most 0.0116 eV, for (SA)ClO4.
7. **Fig. 1 geometry** is the relaxed structure of record: positions relaxed with PBE+D3(BJ) in the X-ray cell, not the X-ray CIF.
   - (SA)NO3 is drawn in the conventional C-centered cell.
   - Views: (SA)NO3 and (SA)H2PO4 along b; (SA)ClO4 along a with b vertical; (SA)Cl and (SA)2SO4 along a with c horizontal.
   - No <u> arrow is drawn.
   - The scale is 2.672 mm per A for all panels and is stated only in the TRACE file (not on the figure, not in the caption).
8. The SI figures S2 and S3 are 140 mm wide (1.5-column width).
9. **Fonts are 7-8 pt, at the low end of the 7-9 pt brief:** tick labels, legends, k labels and annotations are 7 pt, axis labels 7.5 pt, panel letters 8 pt; 7 pt is the floor checked by the scripts.
10. **New candidate rows** (7, k labels) were needed for the SI table of fix 2; the earlier figures track wrote none. They are now L1324-L1330.

## Fixes after VERIFY.md
Required fixes (VERIFY.md section 2):
1. **Fig. 2 / S1 optics protocol (done).** The captions now say "The optical spectra of Figs. 3 and 4 are ABINIT norm-conserving IPA calculations ... with the rigid HSE06 scissor Delta_HSE^NC" and cite L153, L151, L152, L156, L159 (Fig. 2) and L162, L161 (Fig. S1); L531-L539 and L525/L527 are called "the corresponding HSE06 band gaps by the NC recipe (band-edge PBE gap, QE-ABINIT gap difference at the same k, and Delta_HSE^NC)". Fig. 5 is no longer named as having spectra.
2. **k labels (done, second option).** The captions state the convention (Setyawan-Curtarolo names of each lattice's standard cell, as generated by ASE; they need not follow the crystal axes) and give the axis of each mismatched X/Y/Z label in words: (SA)H2PO4/(SA)ClO4 X, Z, Y on a*, b* (unique, polar axis), c*; (SA)NO3 X on b*, Y at a* - c*; KDP-a X, Y, Z on c*, b*, a*; (SA)Cl, (SA)2SO4, KDP-b on a*, b*, c*. SI Table S-k (`TableS_kpath_labels.md`) gives every label's position; its cells are the 7 candidate rows. I kept the letters on the axes rather than printing `label_crystal_frame` strings: those strings carry 4-decimal numbers that would have to be rows on the figure, and 10 to 12 such strings per panel would not fit at 7 pt.
3. **Fig. 5 caption (done).** (i) exact rows: filled Delta n L796, L797, L799-L803, eps_inf L812, L813, L815-L819; open Delta n L804, L805, L807-L811, eps_inf L820, L821, L823-L827; "KDP-c (SI only; L798, L806, L814, L822) is not shown" (the script asserts these four are exactly the KDP-c rows). (ii) "(b, c) Static nonlinear DFPT pilot (ABINIT 10.0.3, LDA on both sides, no scissor): a diagnostic at the LDA gap, not a production number." (iii) The sign flips are stated beside R_LF (rulings R3, 29 Nov, and G11-A, 1 Dec): (SA)NO3 d11 (L620); KDP-a d33 in the Fdd2 frame (L521 note) and the tetragonal polar part d31, d15, d33 (L519 note). Panel (b) also carries the text "sign flips (not drawn): d33 (Fdd2 frame); d31, d15, d33 (tetragonal)" beside the KDP-a bars.
4. **Fig. S2 caveat (done).** Caption: "(SA)ClO4 is not band-converged: its max|d| at 1064 nm changes by 19.15 % (L322) from the smallest to the largest band sum (Fig. S3)"; panel (c) carries the italic note "not band-converged", as Fig. 4(c).
5. **Trace text (done).** TRACE_fig2/S1 name `analysis/s2_20261202/pdos/out/curves/<ID>_fragment_pdos.dat`. TRACE_fig1 now says the 2.6719 mm/A scale is stated in the TRACE file only (not on the figure, not in the caption), as this README does.
6. **Fonts (done).** Everything is at least 7 pt (rcParams font.size 7, ticks 7, legends 7, axis labels 7.5; Fig. 2/S1 k labels 7 pt, Fig. 3 key, Fig. 5 texts, Fig. 1 "view along" and legend, PDOS label 7 pt). `figcommon.check_fonts` enforces the floor before every save. To make room, the figures grew: Fig. 2 128 -> 142 mm, S1 64 -> 72 mm, Fig. 3 98 -> 110 mm, Fig. 4 62 -> 66 mm, Fig. 5 66 -> 74 mm, S2 62 -> 66 mm, S3 62 -> 64 mm (all still within a page). The README line "6-8 pt" is corrected.
7. **Unlisted caption numbers (done, first option).** The window limits (250, 600, 2000 nm) are gone from the Fig. 3/4 captions (the axes show them). The band counts 1012/1518/2024 are gone from the Fig. 4 and S3 captions, the Fig. 4 legend ("intermediate band sum"; round 2: "three-quarter band count") and the S3 legend (runs named by rank; round 2: by fraction of the band count, in words); the S3 x axis has plain ticks 1000/1500/2000 with the points at their nband_sum. The "A8" run tag was also dropped from the captions. If the owner wants the counts printed, they can return via a whitelist entry or `\rv` of the inputs track's nband_sum candidate row (owner question 2).

Minor notes (VERIFY.md section 3):
- **Fig. 4 wording (done):** "Modulus |d_il| of the complex SHG coefficient d_il (Voigt notation; one half of chi(2)_ijk)"; the factor is written in words so no bare digit is printed.
- **Fig. 3(g) (done):** caption remark that KDP-b n_beta and n_gamma almost coincide, 1.55277 and 1.55283 (L711), so the dotted n_gamma curve lies under the dashed n_beta curve.
- **Cosmetic layout (done for two, kept for one):** the Fig. 3(h) legend is replaced by one color-key row under the figure, so no dotted line crosses it; the Fig. 5(a) marker key moved under the panel. The Fig. 2(d)/(e) label stack at the path end (T|U, Z|Y, X|S, R) is kept: the segments there are short in the true k metric, the labels stay legible at 7 pt with line spacing 1.2, and spreading them would distort the path coordinate. (Superseded in round 2: leader lines tie each label to its point; the path coordinate is still unchanged.)
- **PDOS units (done):** x label "PDOS (arb. units)" and legend title "PDOS (PBE, Löwdin; arb. units)".
- **Shared y range (no change):** kept, as the verifier found it acceptable; it shows the relative magnitudes, and the (SA)ClO4 values are in the captions.
- **Fig. 5, (SA)ClO4 Delta n sign (done):** caption: "The (SA)ClO4 change of Delta n has opposite signs with and without the scissor, +2.13 % (L801) and -4.01 % (L809): a scissor effect" (D-5).
- **KDP-b d36 modulus vs Re (done):** Fig. 4 quotes the modulus 0.4187 (L669); the S2 caption quotes Re 0.4186 (L668) and says it differs from the Fig. 4 modulus. The manuscript must keep the distinction.
- **SA_SO4 sulfate centroid at fractional 0:** correct as drawn, no change.
- **Owner questions and not-made items:** still open / unchanged (below).

## Round-2 fixes (3 Dec 2026)
Source: the items that `paper/manuscript/review/FIXES.md` passes to the figure owner, collected in `FINAL_CHECK.md`
section 5 item 11. Rule kept: only summary.csv rows are printed; no new number, no new row (n_rows = 0, so no
`candidate_rows_round2.csv`), no compute. Every curve source and md5 check is unchanged.

Applied:

| # | item (review id) | figure (file) | change |
|---|---|---|---|
| 1 | legend spelling (R1 n1, R4 S7) | Fig. 2 | "anion (colour of the salt)" -> "anion (color of the salt)"; the TRACE_fig2/S1 draft captions say "gray", "colored", as 03b does |
| 2 | k-label overlap (R1 n1) | Fig. 2, Fig. S1 (`figS1_kdp_bands_pdos`, printed as Fig. S3) | tick labels replaced by labels hanging from thin vertical leader lines (gray, 0.4 pt) under the axis; points closer than 2.5 pt on paper share one stacked label with one leader per point: F1\|Y over X1\|X in (a) (0.1 pt apart), H over C and E over M1 in (c), Y\|T over X1\|X for KDP-a. Layout solved exactly per cluster (`place_klabels`; deepest line, then labels not centered, then sum of lines) and checked on the rendered figure; record in `fig2_check.json` (`klabel_layout`) and a table in TRACE_fig2/S1. Path positions unchanged |
| 3 | Fig. 5 labels (R1 M4, R4 F1) | Fig. 5 | (c) axis R_LF,KP -> $R_{\mathrm{LF},\parallel}$ (powder), the text's `\RLFp`; (b) axis $d_{\mathrm{DFPT}}/d_{\mathrm{IPA}}$ -> $d^{\mathrm{DFPT}}/d^{\mathrm{IPA}}$ as in the Methods and caption. TRACE_fig5 caption and notes use the same notation. The rows keep their names (`..._KP_powder`) |
| 4 | N_b -> N_sum (R4 SH3, F1) | Fig. S3 (`figS3_clo4_band_trend`, printed as Fig. S2) | x axis "Bands in the sum, $N_{\mathrm{sum}}$"; legend "half band count / three-quarter band count / full band count (production)" (was smallest / intermediate / largest band sum (of record)), the SI caption's wording |
| 5 | unit style (R4 T10, F1) | Figs. 4, S2, S3 | "pm V$^{-1}$" -> "pm/V" on every axis; the TRACE draft captions print pm/V |
| 6 | "band count" wording (R4 SH3) | Fig. 4 | legend "$\|d_{22}\|$, intermediate band sum" -> "$\|d_{22}\|$, three-quarter band count", as the 03d caption |
| 7 | polar axis (R1 n4, first part) | Fig. 1(c) | the b arrow of (SA)ClO4 (P2_1, point group 2) carries "(polar)" (7 pt, gray). Only P2_1 has a symmetry-fixed polar axis: Cc and Pc (point group m) have a polar plane, whose reference direction (mean cation axis) is a descriptor without a row (3 Dec ruling); Pbnb and Pbcn are centrosymmetric. `fig1_check.json`: `polar_axis_marked` |
| 8 | draft captions (TRACE files) | all | "(unique, polar axis)" -> "(the unique axis)" for b* in Fig. 2(b), (c) (b of Pc is not polar; 03b already reads so); SI Table S-k cited as rows L1324-L1330, not "candidate rows, PENDING"; "band sum" -> "band count" (Fig. 4, S2, S3); "color key" (Fig. 3); American spelling |

Kept as it was: Fig. 3 (pdf and png byte-identical to before round 2); the Fig. 5(a) legend "mean ε∞" (a mathtext
ε with subscript ∞ was tried and read poorly at 7 pt).

Caption text in `paper/manuscript/tex` that must follow (not edited here):
1. `sections/03b_electronic.tex`, Fig. 2 caption (l.73), after "A$|$B marks a break in the path": add "; each label
   hangs from its point on a thin leader line, and points too close to label separately share one stacked label".
   Needed: the stacked labels in (a) and (c) would otherwise read as one point.
2. `si/si.tex`, KDP band figure `fig:S-kdpbands` (l.205): the same sentence (KDP-a has the stack Y|T over X1|X).
3. `sections/03a_structures.tex`, Fig. 1 caption (l.58): "with the polar $b$ axis vertical" -> "with the polar $b$
   axis vertical (marked)", since the figure now carries the word.
4. Optional, `si/si.tex` `fig:S-clo4` (l.156-157): "against the number of bands in the sum, $N_{\mathrm{sum}}$," to
   name the axis symbol (si_methods uses $N_{\mathrm{sum}}$).
5. No change needed: 03c (Fig. 3 unchanged), 03d (legend and units match "three quarters of the band count" and
   pm/V), 03e (`\RLFp` and $d^{\mathrm{DFPT}}/d^{\mathrm{IPA}}$ match), si.tex `fig:S-signed` (pm/V matches),
   `fig:S-clo4` wording (half / three quarters / all) matches the new legend.
6. Only if the SI files are renamed (not done, below): the three `\includegraphics` lines of si.tex (l.136, 151, 198).

Not made (reason):
- **Error bars on T in Fig. 5(c)** (R1 M2): the T variants (matched band fractions, PEAD) exist only in the L619
  note, not as rows (FINAL_CHECK section 7 item 2). Once they are rows, the bars are a small change to
  `fig5_localfields.py`.
- **KDP-a sign flips drawn as bars in Fig. 5(b)** (R1 m11, optional): the flipped components appear in the L519/L521
  notes only as DFPT/IPA pairs; a bar would plot a ratio that is not a row value. They stay named as text.
- **Local-field marker in Fig. 3(h)** (R1 n2, optional): Fig. 5(a) already shows the static local-field change; a
  static point on the IPA dispersion curves would mix two methods in one panel and need a new caption sentence.
- **Hydrogen bonds in Fig. 1** (R1 n4, second part): drawing them needs a D...A criterion; its tolerance row is still
  pending (R1 M7), so no cut-off can be cited.
- **Polar reference of the Cc/Pc salts in Fig. 1**: a descriptor direction without a row (3 Dec ruling).
- **Renaming the SI figure files** (R1 n5): deferred in round 2; done in the QA round (section QA round below). si.tex includes the present names (l.136, 151, 198) and is not
  edited by this track, so a rename now would break the SI build. Mapping for the lead before deposit:
  `figS2_signed_re_d` -> printed Fig. S1, `figS3_clo4_band_trend` -> S2, `figS1_kdp_bands_pdos` -> S3 (with their
  TRACE files and the script output names).

Verification (round 2):
- Two full runs of the pipeline: byte-identical, 34 files (md5 table above); `make_kpath_rows.py --check` OK.
- Headline values against rows, as before: Fig. 3 14 row checks, Fig. 4 13, Fig. S2/S3 14 plus L322 = 19.15 %, Fig. 5
  34 rows with T = L618/L520 = 0.7514 = L619, Fig. 2/S1 gap and band checks, Fig. 1 geometry checks: all PASS.
  `rows_used.json` is the earlier 99 rows plus L1324-L1330.
- summary.csv untouched: 1333 lines, md5 42d4c4f7ad7fda5b49ed326c8b38190a; first 1099 lines ee8449aa72250c9643583d74a4050959.
- Smallest text 7.0 pt in every figure. Every changed PNG (Figs. 1, 2, 4, 5, S1, S2, S3) was viewed at full size and
  in crops: no overlapping text; the Fig. 1(c) "(polar)" label sits outside the cell outline, clear of the atoms.

## Fixes after VERIFY_round2.md (3 Dec 2026)
Source: `VERIFY_round2.md` (verdict READY-WITH-FIXES; not edited here). No number, curve, row, md5 check or .tex file
changed; n_rows stays 0.

Required fixes (VERIFY_round2 section 1):
1. **Fig. 5(c) comma space (done).** `scripts/fig5_localfields.py` now sets the label as
   `r'$R_{\mathrm{LF}{,}\parallel}$ (powder)'`: with the comma in braces, mathtext adds no space after it, as TeX sets
   `\RLFp` (`$R_{\mathrm{LF},\parallel}$`, macros.tex l.26) in script style. The symbol is 0.87 pt narrower at 7.5 pt
   (18.38 -> 17.51 pt, measured on the renderer). The small gap still visible between the comma and the parallel sign is
   the side bearing of the glyph itself (mathtext adds no relation space in the subscript: `R_{\parallel}` and
   `R_{{\parallel}}` have the same width), as with TeX's own `\parallel`; it is not tightened with `\!`, which would
   depart from `\RLFp`. The TRACE_fig5 notes say so. Viewed at 600 dpi.
2. **README font statement (done).** "Outputs" now says that Fig. 5 also embeds a STIXGeneral-Regular subset for the
   parallel sign, which Arial lacks, and that every other figure embeds Arial only (pdffonts: Arial, Arial-Bold,
   Arial-Italic in all eight; STIXGeneral-Regular in Fig. 5 only). The same sentence is in the TRACE_fig5 notes and a
   comment in `fig5_localfields.py`.

Minor notes (VERIFY_round2 section 4), handled where a change was cheap and adds no number:
- **TRACE numbering (done).** The SI TRACE titles carry the printed number with the file number, e.g. "Fig. S2
  (printed; file figS3), (SA)ClO4 band trend"; TRACE_fig4, TRACE_figS1, S2 and S3 carry one line with the mapping
  (figS2 -> printed S1, figS3 -> S2, figS1 -> S3); the cross-references to the (SA)ClO4 band trend in the draft
  captions of Fig. 4 and of the signed Re d figure now read "Fig. S2", as printed. The Outputs table keeps the file
  numbers, with the mapping under it. Until the files are renamed (R1 n5, owner question 8) the file names stay as they are.
- **Draft captions behind the .tex (done).** TRACE_fig2 adds "In (a), nitrate states contribute at both band edges."
  (03b l.75); TRACE_fig3 adds "Panels (f) and (g) use a different vertical scale from (a)-(e)." (03c l.85;
  `fig3_linear.py` sets 1.50-1.62 for the KDP panels and 1.54-2.02 for the salts). Neither adds a number. The .tex
  stays authoritative.
- **PDOS legend gap (done, pre-existing).** The ion charges are written `$^{+}$` / `$^{-}$` (in braces), so mathtext no
  longer adds a binary-operator space after the sign: Fig. 2 "cation (SA+)" (1.6 pt narrower, no gap before ")"),
  Fig. S1 "cation K+" and "anion H2PO4- (shaded)". Comment in `fig2_bands_pdos.py`. Viewed at 600 dpi.
- **README spelling (done).** The README prose is now American (color, gray, centered, labeled, diagonalization),
  except the quote of the old Fig. 2 legend in Round-2 item 1. The TRACE header says "diagonalization".
- **k-label line pitch (kept).** 10.6 pt in (a)-(c) and KDP-a, 8.5 pt in (d), (e) and KDP-b, set by the label
  height (subscripts). A uniform 10.6 pt pitch would move the three-line stacks of (d) and (e) about 6.3 pt lower,
  beyond the 34 pt bottom margin of Fig. 2, and would need a taller figure and a new layout check; the verifier found
  the present layout readable.
- **Caption follow-ups.** The list in Round-2 fixes ("Caption text ... that must follow") stands as verified.

Checks after these fixes:
- Two full runs of the pipeline (fig1_packing ... make_traces, then `make_kpath_rows.py --check`): byte-identical,
  34 files (md5 table in Outputs). Against the state VERIFY_round2 checked, only these changed: fig2, fig5, figS1
  (pdf and png), the eight TRACE files, `fig2_check.json` and `fig5_check.json` (in both JSONs only the `outputs` md5s;
  the k-label layout record is identical). Fig. 1, 3, 4, S2, S3, `candidate_rows.csv` (18d561c5),
  `TableS_kpath_labels.md`, the other check JSONs and `rows_used.json` (106 rows) are byte-identical.
- Pixel difference against the verified PNGs lies only in the changed labels: Fig. 2 legend (x 158-160 mm,
  y 104-107 mm from the top left), Fig. S1 legend, Fig. 5(c) y label. Page sizes unchanged; `pdftotext` text unchanged.
- Row checks pass as before: Fig. 3 14, Fig. 4 13, S2/S3 14 plus L322 = 19.15 %, Fig. 5 34 rows with
  T = L618/L520 = 0.7514 = L619, Fig. 2/S1 gaps, Fig. 1 geometry; `make_kpath_rows.py --check` OK.
- Smallest text 7.0 pt in every figure (Fig. 2 109 text artists, S1 49, Fig. 5 53; unchanged).
- summary.csv untouched: 1333 lines, md5 42d4c4f7ad7fda5b49ed326c8b38190a; first 1099 lines ee8449aa72250c9643583d74a4050959.
- Viewed: Fig. 2, Fig. S1 and Fig. 5 whole, plus 600 dpi crops of the Fig. 2 and S1 legends and the Fig. 5(c) label. No
  overlap, nothing cut off.

## QA round (3 Dec 2026)
Source: `paper/manuscript/review/QA_TRIAGE.md`, GEN figure items, applied by the GEN fixer (log:
`paper/manuscript/review/QA_FIXES_gen.md`). No number, curve, row, source file or md5 check changed.

| item (review id) | figure (file) | change |
|---|---|---|
| LM-95, NOT-05, FIG-03 | all | `figcommon.py`: `mathtext.default` 'regular' -> 'it', so the quantity symbols print italic as in the text (n_alpha, Delta n, d_il, R_LF, T, E - E_VBM, N_sum); digits, Greek capitals, word subscripts (`\mathrm{}`: VBM, LF, DFPT, IPA, sum) and formulas stay upright. All math strings checked; none needed a change. Every figure now embeds Arial-Italic (Fig. 5 also STIXGeneral-Regular). |
| FIG-02 | Fig. 4(c), Fig. S1(c) | white box (pad 0.15, zorder 3) behind "not band-converged", so the 1064-nm line no longer runs through it |
| FIG-04 | Fig. 5(a) | legend "mean ε$_{\infty}$" (subscript infinity) for the Unicode "ε∞" |
| FIG-06 | Fig. 4(c) | the (SA)ClO4 key gets a white, borderless, opaque frame, so the 1064-nm line does not cross it |
| FIG-07 | Fig. S1(a) | KDP key `bbox_to_anchor=(1.0, -0.03)`: clears the (SA)NO3 Re d11 curve |
| FIG-12 | Fig. 3 | the key under the panels is built from solid lines of the curve width, one per system (KDP-b no longer dashed); the caption change is in the MAIN group |
| langsi-31, FIG-05 | Fig. S3 | KDP anion fill and outline in '0.45', the gray of the legend swatch (was the system color, black for KDP-a); legend "cation (K$^{+}$)", "anion (H$_2$PO$_4^{-}$, shaded)" |
| langsi-32, NUM-10, CONS-14, FIG-14 | Figs. S1-S3 | files, TRACE files, script stems, check tags (`figS_check.json` 'S1'/'S2', `fig2_check.json` 'figS3') and docstrings use the printed numbers (renamed with `mv` through a temporary name); the numbering note of `make_traces.py` is dropped; `verify/verify_figs.py` reads the new dump names, and its color check expects '#737373' for the KDP anion of Fig. S3 |
| FIG-15 | all PDFs | metadata Creator, Producer and CreationDate removed (`pdfinfo` shows none) |

Checks:
- Two full runs of the pipeline in the repository: byte-identical, 34 files (md5 table in Outputs);
  `make_kpath_rows.py --check` OK (`candidate_rows.csv` 18d561c5 and `TableS_kpath_labels.md` unchanged).
- Row checks pass as before (the scripts stop otherwise); smallest text 7.0 pt in every figure.
- `verify/capture_run.py` on the six drawing scripts in a mirror tree (outputs byte-identical to the repository), then
  `verify/verify_figs.py`: 191 source md5s, 0 failed; drawn SHG curves max difference 0.0; bands, gaps and PDOS shifts
  as before; Fig. 5 values = rows; 27 color checks, 0 bad. Its one failure, "summary.csv changed", is its pin of the
  whole file at 1099 lines; summary.csv has since grown by appended rows (1441 lines, md5 d9f1326e), and its first 1099
  lines still have md5 ee8449aa72250c9643583d74a4050959. `verify/verify_fig1.py`: no failures.
- `make_kpath_rows.py` still says "Fig. S1" for the KDP k labels: it is pinned by `--check` to the appended rows
  L1324-L1330, so it is not edited.
- Viewed: Figs. 2-5 and S1-S3 whole at 150 dpi.

## Re-sweep round 2 (4 Dec 2026)
Source: finding FORM2-11 of the submission re-sweep (log: `paper/manuscript/review/QA_FIXES_round2.md`). One quantity,
one symbol: the y label of Fig. S2(b) reads "max $|d|$ at 1064 nm (pm/V)" (was "max $|d_{il}|$ ..."), as in Table 4,
the SI tables and the text; the draft caption in `TRACE_figS2.md` (`make_traces.py`) says "max|d|" likewise. No number,
curve, row, source file or md5 check changed.

Checks: `figS_si.py` and `make_traces.py` run twice in the repository, byte-identical; against the QA-round outputs only
`figS2_clo4_band_trend.pdf/png`, `TRACE_figS2.md` and `scripts/out/figS_check.json` changed (md5 table above); 14 row
checks and the L322 check passed; smallest text 7.0 pt; PDF metadata without Creator, Producer or CreationDate. Fig. S2
viewed whole.

## Not made
- **SI Gamma-phonon figure:** the phonon rows are only scalar summaries (lowest real optical / maximum frequency and imaginary modes: L276/L277, L288/L289, L332/L333, L355/L356, L372/L373). There are no rows for spectra, so a table in the SI fits better than a figure.
- **KDP-c:** SI-only, and not drawn in any figure (no k-label row either).
- **k labels as crystal-frame strings on the axes** (first option of fix 2): not made, see fix 2.

## Owner questions
1. **Fig. 1:** is the relaxed geometry of record (positions relaxed in the X-ray cell) the right choice, or should the figure show the X-ray CIF? Round 2 marks only the symmetry-fixed polar b axis of (SA)ClO4 "(polar)"; is that enough, or should hydrogen bonds be drawn once a D...A criterion row exists?
2. **Band counts and windows:** the captions and the S3 legend no longer print nband_sum (1012/1518/2024) or the window limits (250/600/2000 nm). Should they be printed (whitelist entry with reason, or `\rv` of a nband_sum row), or stay as axes and words only?
3. **k labels:** is the caption convention plus SI Table S-k (rows L1324-L1330, appended) acceptable, or should the axes carry crystal-frame names instead? Round 2: is the leader-line layout with stacked labels for near-coincident points acceptable?
4. **Fig. 2:** is moving the PDOS zero to the union VBM (at most 0.0116 eV) acceptable instead of the DOS-set VBM of D-12? Should the SI methods mention that the (SA)NO3 path coordinate was rebuilt from bands.out?
5. **Fig. 5:** is the three-panel layout, with T printed in (c) and the KDP-a sign flips named as text in (b), acceptable?
6. **Fig. 3:** is a 250 nm start acceptable, rather than 200 nm?
7. **Gamma phonons:** should the SI carry a table of the scalar rows instead of a figure?
8. **SI file names (round 2):** done in the QA round (3 Dec 2026); the si.tex `\includegraphics` lines are the SI
   group's part of the same item.
9. **Fig. 5(c) error bars (round 2):** should the T variants (band fractions, PEAD) become rows so that (c) can carry
   error bars?
