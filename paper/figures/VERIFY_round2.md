# VERIFY_round2: independent check of track figfix (round-2 figure fixes), 3 Dec 2026

**Verdict: READY-WITH-FIXES.** Two small fixes remain: one cosmetic label and one README sentence. Neither changes a
number, a curve, a row or a .tex file. Every claim in the builder's report checks out:
- the outputs reproduce byte for byte;
- all 53 value checks pass;
- the k-label layout passes a PDF/PNG check that uses none of the builder's code;
- all seven changed PNGs were viewed.

The verifier's code and logs are in `analysis/s2_20261203/verify_figfix/`:
- `verify_values.py` (md5 68e2b680), with log `verify_values_out.txt`;
- `check_klabels_pdf.py` (md5 3489d05a), with log `check_klabels_out.txt`;
- `reproduce_in_mirror.sh` (md5 f02fad80), with logs `reproduce_out.txt` and `repo_outputs_md5.txt`.

None of them imports a figure script. Nothing in the repository was written outside that folder and this file.
summary.csv is untouched: 1333 lines, md5 42d4c4f7ad7fda5b49ed326c8b38190a.

## 1. Fixes required (cosmetic and documentation; no number affected)

1. **The Fig. 5(c) axis label still has a space after the comma.**
   - The figure prints "R_LF, ∥ (powder)". Matplotlib mathtext adds a space after a comma.
   - `\RLFp` (`macros.tex` l.26, `$R_{\mathrm{LF},\parallel}$`) typesets without one, because TeX adds no space after
     punctuation in script style.
   - R4 §8 flagged this nit for the old label "R_LF, KP". It is still open under the new symbol.
   - Fix: in `scripts/fig5_localfields.py` l.172, use `r'$R_{\mathrm{LF}{,}\parallel}$ (powder)'`. In mathtext the
     braces around the comma suppress the space; tested with matplotlib 3.6.3, the label is about 1 pt narrower.
   - Then rerun `fig5_localfields.py` and `make_traces.py`, and update the md5 rows of fig5 (pdf/png),
     `fig5_check.json` and `TRACE_fig5.md` in the README. Check the panel once more by eye.
2. **The README "Outputs" font statement is now inaccurate.**
   - It says "PDF files are vector, with TrueType Arial embedded (pdf.fonttype 42)".
   - `fig5_local_fields.pdf` now also embeds a **STIXGeneral-Regular** subset (pdffonts). It comes from the `\parallel`
     glyph of the new (c) label, which Arial lacks. The HEAD version embedded only Arial.
   - Add one sentence, for example: "Fig. 5 also embeds a STIXGeneral subset for the ∥ glyph".

## 2. What was checked (all PASS unless stated)

| # | check | how (independent) | result |
|---|---|---|---|
| 1 | Reproducibility | `reproduce_in_mirror.sh`: the whole pipeline (fig1 … figS_si, make_traces, `make_kpath_rows.py --check`) runs twice in a mirror tree under a scratch folder, so nothing in the repo is written | run 1 = run 2 (34 files); mirror = repository for all 34 outputs (fig1/fig2 check JSONs compared after replacing the mirror root in their logged paths) |
| 2 | README md5 tables | own md5sum of the 34 outputs and 11 scripts | all equal to the README tables |
| 3 | Fig. 3 unchanged | md5 against `git show HEAD:` | pdf 26f0246c and png 5fe63e9b identical to HEAD |
| 4 | Nothing else broke | `pdftotext -layout` diff HEAD vs new for the 7 changed PDFs; page sizes (pdfinfo); HEAD/new PNG side by side; `git diff` of the 6 scripts | only the intended text changed: legend spellings, units, N_sum, R_LF,∥, d^DFPT/d^IPA, "(polar)", k labels. Page sizes unchanged (190x84.2, 190x142, 190x66, 190x74, 140x72, 190x66, 140x64 mm), PNGs 600 dpi. No data, source or md5-check code changed. In the check JSONs only the outputs, font counts, `klabel_layout` and `polar_axis_marked` changed |
| 5 | summary.csv | own csv parse of the physical lines | 1333 lines, md5 42d4c4f7; first 1099 lines ee8449aa |
| 6 | rows_used | own parse of the README list vs `rows_used.json` | 106 rows, identical; L1324-L1330 = `input_qe_bands_kpoint_labels_crystal_frame` of the 7 systems |
| 7 | Curve sources | 78 ChiTot files listed in TRACE_fig4/figS3: own md5 vs the recorded md5 vs own parse of the archived MD5SUMS list | 78/78 agree |
| 8 | Fig. 4 | own reader: d = 0.25 x col 3 (Re + i Im), linear interpolation in ħω at 1239.84198/1064 eV, KDP-a d36 = (d311-d322)/2, d14 = (d113-d223)/2 | 13/13 equal to L639/L645/L651/L659/L669/L331 at 4 dp (|d| interpolated and |interp Re + i interp Im| both) |
| 9 | Fig. S2 | the same reader, Re d | 11/11 equal to L638/L644/L650/L658/L668 (signs included) |
| 10 | Fig. S3 | max over the 8 ClO4 components for nband_sum 1012/1518/2024 | d22 is the largest in each run; 0.180724/0.208081/0.223522 = L674/L331/L323; (max2024-max1012)/max2024 = 19.1471 % (19.1499 % from the rows) = L322 19.15; production d22 arrays = Fig. 4(c) |
| 11 | Fig. 5 | the 34 plotted entries of `fig5_check.json` against summary.csv (system, quantity, unit, value) | 34/34. T = 0.5259/0.6999 = 0.751393 -> 0.7514 = L619. The (c) bars are L618 (SA_NO3) and L520 (KDP_a_Fdd2), `R_LF_static_LDA_KP_powder`. The KDP-c rows L798/806/814/822 are not plotted |
| 12 | Fig. 2 / S1 gaps | own read of band_edges.json `union` | 7/7 equal to L34, L35, L37, L38, L40, L58, L73 |
| 13 | k-label layout | `check_klabels_pdf.py`: leaders (0.55 G strokes) and gridlines read from the PDF content stream, word boxes from `pdftotext -bbox`, text pixels from the 600 dpi PNG | 7/7 panels pass (details below the table) |
| 14 | k-label order | path strings of system_info.json against the labels in the crops | Γ Y F L I\|I1 Z [F1\|Y / X1\|X] Γ N\|M Γ (a); Γ Y H C E M1 A X H1\|M D Z\|Y D (b, c; (c) stacks H/C and E/M1); Γ X S Y Γ Z U R T Z\|Y T\|U X\|S R (d, e, KDP-b); Γ Y T Z Γ X A1 [Y\|T / X1\|X] A Z\|L Γ (KDP-a). The stack in (a) is justified by L1324: Y = a* − c*, X1 = a* − 0.0063b* − c* |
| 15 | PNGs viewed | full figures plus 600 dpi crops of every label row, the Fig. 2 legend, Fig. 1(c), the Fig. 5(b)/(c) labels and Fig. S3 | no overlap and nothing cut off. "(polar)" sits outside the cell outline and clear of the atoms. X\|S ends before the PDOS label. Legends are clear of the curves |
| 16 | Fonts | check JSONs, plus `check_fonts` read (it covers annotations) | smallest text 7.0 pt in all 8 figures; the k labels are 7 pt annotations |
| 17 | Notation vs text | macros.tex, 02_methods l.202-204, 03e caption, si_methods l.116/121/146 | (c) = `\RLFp` (apart from fix 1); (b) = d^DFPT/d^IPA as in the Methods; N_sum as in the SI tables; pm/V on every axis, and the .tex has no "pm V^-1" |
| 18 | Physics of "(polar)" | space groups | P2_1 (point group 2) is polar along b, so marking it is correct. Cc and Pc (point group m) have a polar plane, not an axis. Pbnb and Pbcn are centrosymmetric. "(the unique axis)" for b* in Fig. 2(b, c) is correct for Pc as well, and matches 03b l.72 |
| 19 | Line numbers cited in README "Round-2 fixes" | grep | 03b l.73, si.tex l.205, 03a l.58-59, si.tex l.156-157, includegraphics l.136/151/198: all correct |
| 20 | Hard rules | git status | no change under results/ or paper/manuscript/. The builder changed only paper/figures (scripts, outputs, TRACE, README). `__pycache__` is git-ignored. No `candidate_rows_round2.csv` (n_rows = 0, justified: no new printed number). candidate_rows.csv is unchanged (18d561c5) |

Details of check 13, the k-label layout:
- every leader is vertical and starts at the axis bottom;
- every leader sits on its gridline, or on the axis edge at the path ends;
- the number of leaders equals the number of path positions (11/12/12/13/13 and 12/13);
- in the PNG, no text pixel lies on a leader above its end, and every leader ends within 1.5 pt of text;
- no two word boxes overlap.

The measured spacings agree with the builder's description:
- F1\|Y and X1\|X are 0.09 pt apart;
- H/C and E/M1 in (c) are 1.32 pt apart;
- Y\|T and X1\|X of KDP-a are 1.07 pt apart;
- H and C in (b) are 3.96 pt apart, so they are not merged.

## 3. Completeness against the task
- Fig. 2 legend spelling: done ("anion (color of the salt)").
- k-label overlaps in Fig. 2 and S1: done (leaders and stacks; checked in check 13).
- Fig. 5(c) label and TRACE_fig5: done, apart from the comma space (fix 1).
- Fig. 5(b) label: done.
- Fig. S3 axis: done ("Bands in the sum, N_sum").
- Unit style: done (pm/V on Figs. 4, S2 and S3, and in the TRACE captions).
- Extra items done, all correct and cheap:
  - the Fig. 4 and S3 legends use the "band count" wording (half = 1012/2024 and three quarters = 1518/2024 are exact);
  - "(polar)" on the P2_1 b axis;
  - the TRACE captions use American spelling, "(the unique axis)" and L1324-L1330.
- Pipeline: two runs, byte-identical (reproduced here).
- Rows: checked.
- PNGs: viewed.
- README: has the section "Round-2 fixes" and the list of captions that must follow (verified).

The items not made are justified:
- **KDP-a flips as bars (R1 m11):** L521 holds R_LF only for d15/d31/d24/d32, and L519 only for d36/d14. The flipped
  components are not row values.
- **T error bars (R1 M2):** the variants are only in the L619 note (FINAL_CHECK §7 item 2).
- **Hydrogen bonds:** no D···A tolerance row (R1 M7).
- **Polar reference for Cc/Pc:** a descriptor without a row.
- **Fig. 3(h) LF marker:** optional.
- **SI file rename:** it needs the si.tex `\includegraphics` lines, which this track must not edit. The mapping given
  is correct: figS2 → S1, figS3 → S2, figS1 → S3.

## 4. Minor notes (no change required)
- **TRACE titles and cross-references use the file numbering.** For example, TRACE_fig4/S2 send the reader to
  "Fig. S3" for the ClO4 trend, which is printed as Fig. S2, and TRACE_figS1 is printed as Fig. S3. The .tex uses
  `\ref`, so the paper is right, and the README gives the mapping. The TRACE text will be wrong until the files are
  renamed.
- **The draft captions lag the .tex in two places**, and the .tex is authoritative:
  - TRACE_fig2 does not have the .tex sentence "In (a), nitrate states contribute at both band edges";
  - TRACE_fig3 does not have the remark on the y scale of (f)/(g).
- **The k-label line pitch differs between figure rows**: 10.6 pt in (a)-(c) and KDP-a, 8.5 pt in (d), (e) and
  KDP-b. The label height sets it (subscripts). This is cosmetic and readable.
- **Pre-existing, cosmetic:** the PDOS legend prints "cation (SA⁺ )" with a gap before ")", from the mathtext spacing
  around "+". It is not a round-2 item.
- **The README prose still uses British spellings** (colour, grey, centred: 12 occurrences). It is an internal
  document. All text inside the figures is American.
- **The caption follow-ups listed in the README are reasonable.** The Fig. 2 and S-kdpbands sentence is needed:
  without it, a stacked label could read as a single point. The 03a "(marked)" and si.tex N_sum additions are
  optional.
