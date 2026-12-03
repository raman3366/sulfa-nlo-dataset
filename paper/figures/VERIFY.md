# VERIFY: figures track (S2, 3 Dec 2026)

Independent verifier of `paper/figures/`. I wrote my own code, with my own parsers, in `paper/figures/verify/`. It
imports nothing from `paper/figures/scripts/`. No existing file was changed. summary.csv is unchanged (1099 lines, md5
ee8449aa72250c9643583d74a4050959). There were no candidate rows to check, because the builder wrote none. The only
compute was parsing, arithmetic, diagonalisation and plotting, on the Pi. On piserver I ran one read-only `md5sum`.

**Verdict: READY-WITH-FIXES.**
- Every plotted curve and every plotted value is correct. Each was recomputed from the md5-checked primary files and
  agrees with what the builder's scripts drew to machine precision. Every headline value agrees with its row.
- The figures reproduce byte for byte.
- Seven items must still change before the figures and captions go into the manuscript (section 2). They are caption
  wording, k-point labels, font sizes, trace text, and caption numbers that need the owner's decision. No data or
  curve has to change.

## 1. What was checked and how

### Files in `paper/figures/verify/`

| file | md5 | role |
|---|---|---|
| `capture_run.py` | 7da29109 | Runs a builder script unchanged in a sandbox mirror of the repo, so nothing in `paper/figures` is overwritten. Before saving, it dumps every drawn artist to JSON: line x/y, polygons, bars, discs, texts, colours. |
| `verify_figs.py` | 50b973cc | Parses A5 Appendix A and §7.1 itself. md5-checks every source file and recomputes everything from it, then compares with the rows and the drawn data. |
| `verify_fig1.py` | 776483fe | Fig. 1: own parse of `relax_fixedcell.out`, own bond graph and own projection, compared with `fig1_geometry.json` and the drawn discs. |
| `verify_captions.py` | 5b1d1a2d | Checks every number in the draft captions against its cited row, and lists numbers that cite no row. Output: `verify_captions_out.txt`. |
| `rowlook.py` | 9931b75c | Row lookup helper. |
| `verify_results.json` | 63c761c1 | Full results and md5 log of the main check. |
| `verify_fig1.json` | 97a5e01e | Results of the Fig. 1 check. |

### Reproducibility (the generator check)

The 7 builder scripts ran unchanged in a mirror tree (a scratch folder), in README order.
- All 16 PDF/PNG outputs and all 8 `TRACE_*.md` are **byte-identical** to the delivered files.
- 5 of the 7 check JSONs are identical.
- `fig1_check.json` and `fig2_check.json` differ only in the absolute paths of the mirror; after path substitution they
  are identical.
- A second run with the capture hook also gave identical figure bytes.
- The script md5s equal the README table.

### Sources

- **191 primary files md5-checked.** This covers:
  - linopt, ChiTotRe and ChiTotIm files;
  - bands.out and band_edges.json;
  - the PDOS curve files.

  Each was checked against my own parse of A5 Appendix A and §7.1. For archive files it was also checked against
  **every** archived `MD5SUMS*` entry that resolves to the same path; I searched up to 5 parent folders, not a prefix
  table. Result: 0 failures.
- **Further md5 checks:**
  - The 209 md5 values printed in the TRACE tables were recomputed: 0 differ.
  - The bands.dat.gnu files match A5 7.1, including the tar members for KDP-a, (SA)NO3, (SA)H2PO4 and (SA)ClO4, the
    KDP-b pdos-inputs copy and its v1_runs original, and the SA_Cl and SA_SO4 repo files.
  - The 11 piserver staged files and `out/fig1_geometry.json` (ecd7a91d) match.
- **Headers and inputs:**
  - The linopt and ChiTot header components agree with the file names and the A5 component keys: 0 mismatches.
  - Every header scissor equals the scissor of record. The scissor × 27.211386 equals the Δ_HSE^NC rows L153, L151,
    L152, L156, L159, L162 and L161 to 4 decimals.
  - ChiTot column 3 / column 2 = 4π/0.3.
  - Every SHG run's optic log has "Will not use the antiresonant approximation", so it is R+AR (trap I-1).
  - The (SA)ClO4 band-trend inputs read nband_sum 1012, 1518 and 2024, all with the NC scissor 0.0440294 Ha. The 1012
    run is `optic_hse_nbs1012`, not the superseded `optic_hseUS_nbs1012`.
- **Superseded sources:** I audited the 173 paths in the builder's md5 logs. None is in `results/stage3`, none is
  `hseUS`, none is the (SA)ClO4 production_ar1083 run, none is a KDP-c file, and none is a ChiDec file (traps I-2 and
  I-7).
- **Rows used:** of the 92 rows, the word "superseded" appears in notes only where it refers to other rows (route R, the
  US scissor).

### Values (own recomputation compared with rows, and with the drawn data)

- **Fig. 3:**
  - Principal n come from eigvalsh of the symmetric 3×3 Re ε built from block 2 (trap I-5). Values at 1064 and 532 nm
    use linear interpolation in ω.
  - All 14 n_principal rows (L702/703, L711/712, L731/732, L738/739, L746/747, L754/755, L761/762) and all 14 Δn rows
    (L167/168, L200/201, L183/184, L172/173, L326/327, L349/350, L544/545) reproduce at 5 decimals.
  - The 21 drawn n curves and 7 drawn Δn curves equal my arrays to 0.0 (max |diff|) on the ω grid. There are no NaN in
    250–2000 nm.
- **Fig. 4 and S2:**
  - d = 0.25 × column 3 (trap I-1), with |d| the complex modulus (I-3).
  - KDP-a d36 and d14 come from my own rotation with R of `system_info.json`. d36 equals (d311 − d322)/2 (trap I-4).
  - Every row component reproduces at 4 decimals, both |d| and Re: 10+10 (SA_NO3, L639/L638), 10+10 (SA_H2PO4,
    L645/L644), 8+8 (SA_ClO4, L651/L650), and KDP-a d36/d14 and KDP-b d36 (L659/L658, L669/L668).
  - The plotted components are the three largest |d| at 1064 nm in each salt: (SA)NO3 d11, d33, d12; (SA)H2PO4 d11, d15,
    d31; (SA)ClO4 d22, d21, d16.
  - All 34 drawn SHG curves equal my arrays to 0.0. That is 9 |d|, 9 Re d, 12 KDP reference lines, and the 1518-band
    curve.
- **Fig. S3:**
  - max|d| at 1064 nm over all 8 components is d22 in each run: 0.1807, 0.2081 and 0.2235, equal to L674, L331 and L323.
  - (L323 − L674)/L323 at full precision is 19.147 %, which prints as 19.15 % = L322.
  - The 3 drawn curves and the 3 points of panel (b) equal the recomputed values and the rows.
- **Fig. 2 and S1:**
  - My own parse of bands.out (k list in cart. 2π/alat, eigenvalues) and my own path coordinate: the segments come from
    the commas of `band_path.path` and the indices from n_to_next. They equal the drawn x (relative) to 0.0, and the drawn
    E − E_VBM equals the bands.out eigenvalues minus the union VBM to 0.0, with no rigid shift (D-13).
  - All bands in the window are drawn: 38, 46, 46, 132, 136, 23 and 46.
  - The union gap reproduces L38, L37, L40, L58, L73, L34 and L35.
  - The path VB maximum is at the union VBM. The (SA)NO3 Y–X1 segment really is 0.0063 b* long, so the near-coincident
    F1|Y and X1|X ticks are correct.
  - PDOS: the curve files match `pdos/out/curves/MD5SUMS`. Each curve header's DOS-set VBM equals band_edges.json
    per_file. The drawn cation and anion curves equal the file columns, moved by VBM_dos − VBM_union. The largest move is
    0.0116 eV, for (SA)ClO4.
- **Fig. 5:**
  - All 28 markers of (a) sit at the row values (L796, L797, L799–L805, L807–L813, L815–L821, L823–L827), in the
    right system row. Filled means HSE and open means no scissor; circles are Δn and squares are ε∞.
  - The 14 bars of (b) are L620, L521 and L519 in order, with hatching on L519 only.
  - (c) shows L618 and L520. L618/L520 = 0.751393, which prints as "T = 0.7514" = L619.
- **Fig. 1 (no ASE):**
  - Every drawn atom is an atom of my own parse of the final frame plus a lattice vector (max 7.1e-5 Å), with uniform
    multiplicity (2 for the C-centred (SA)NO3, 1 for the others).
  - My covalent-radius bond graph gives the same bond counts as the JSON: 92, 52, 48, 160 and 176. It finds exactly 4/4,
    2/2, 2/2, 8/8 and 8 cations / 4 anions as whole ions, with centroids in [0, 1).
  - The drawn cells equal the X-ray cells of `expected_cells.csv` (SA_Cl in the Pbnb setting, a 7.4608, b 7.7278,
    c 31.694 Å).
  - The drawn discs equal my own orthographic projection for the stated views to 0.0. These are along b with a to the
    right, and along a with c to the right. The screen is right-handed, so the viewer looks along +v.
  - Each element has one colour and one radius in every panel.
- **Colours:** 27 checks across Figs. 2–5 and S1–S2. They use one colour per system: NO3 #D55E00, H2PO4 #0072B2, ClO4
  #009E73, Cl #882255, SO4 #E69F00, KDP-a black, KDP-b grey dashed. My own CVD simulation (Machado matrices) gives a
  minimum CIELAB ΔE76 among the five salts of 18 (deutan), 25 (protan) and 17 (tritan).
- **Captions:** all 51 numbers that carry an L-number equal their row value (`verify_captions_out.txt`).
- **PDFs:** Arial TrueType, embedded and subset, in all 8 files. Sizes are 190, 140 and 190 mm wide; the PNGs are
  600 dpi.

### Traps I-1 to I-18

| traps | status |
|---|---|
| I-1, I-3, I-4, I-5, I-6, I-7, I-15, I-17, I-18 | Verified in code (above). For I-6, the split runs are merged by component: the KDP-b lin/shg roots and the (SA)ClO4 A8 roots each give the component of their file name and header. |
| I-2 | ChiDec is not read. |
| I-8 | The caveat is in Fig. 4 and S3, but missing in the S2 caption (fix 4). |
| I-9, I-10 | Inputs only; not relevant to the figures. |
| I-11 | The KDP-b band and PDOS files are used via copies with an md5 record (pdos inputs MD5SUMS) that equals A5. |
| I-12 | SA_Cl bands come from r3 and the DOS from v1, as A5 records. |
| I-13 | Pbnb is used everywhere. |
| I-14 | Stated in the Fig. 2 caption, but its wording needs fix 1. |
| I-16 | All dispersion is IPA; Fig. 5 is static rows only. |

### PNGs viewed

I viewed all 8 PNGs, and enlarged crops of the Fig. 2 k labels, the Fig. 3(h) legend and the Fig. 5(a) legend. I found
no clipped text and no label overlapping data. The cosmetic notes are in section 3.

## 2. Fixes required (nothing to recompute; captions, labels, text)

1. **Fig. 2 and S1 captions misstate the optics protocol.** The draft says "The optical spectra of Figs. 3-5 are
   norm-conserving ABINIT calculations with a scissor to the HSE06 gaps, in the same order 5.2875 eV (L531) …". This is
   wrong in two ways.
   - Fig. 5 has no spectra. It shows static DFPT rows, and its (b) and (c) panels are the LDA pilot without any scissor
     (the L618, L620, L519 and L521 level_of_theory).
   - The optics use the rigid shift Δ_HSE^NC (L153, L151, L152, L156, L159; KDP L162, L161). The recipe gaps L531–L539
     and L525/L527 also fold in the QE−ABINIT same-k term (their level_of_theory, A5 §7.2 note). So the scissored optic
     gap is not by construction equal to those values.

   Suggested wording: "The optical spectra of Figs. 3 and 4 are ABINIT norm-conserving IPA calculations with the rigid
   HSE06 scissor Δ_HSE^NC (Lxxx); the corresponding HSE06 band gaps (NC recipe) are …". Fig. S1 needs the same change.
2. **The k-point labels in Fig. 2 and S1 do not follow the crystal axes.**
   - The labels are ASE standard-cell names. `systems/<ID>/system_info.json` `band_path.labels_note` (and A5 §7) says
     "a name need not match the crystal axes … Label figures with label_crystal_frame".
   - For (SA)H2PO4 and (SA)ClO4, "Y" = c*/2 and "Z" = b*/2. In P2₁ and Pc, b is the polar or unique axis.
   - For (SA)NO3, "X" = −0.9937 b* and "Y" = a* − c*. For KDP-a, "X" = −0.9331 c*, "Y" = −b* and "Z" = −a*.
   - The caption's "standard labels of each cell" misleads readers.
   - Fix: relabel with label_crystal_frame, or state the convention in the caption and give the label → crystal-frame
     table in the SI. (SA)Cl, (SA)2SO4 and KDP-b already match.
3. **The Fig. 5 caption needs three changes.**
   - (i) The ranges "L796-L803, L812-L819" and "L804-L811, L820-L827" include the KDP-c rows L798, L806, L814 and L822,
     which are not plotted. Cite the exact rows, or say that KDP-c (SI only) is excluded.
   - (ii) Panels (b) and (c) need the pilot's caveats from the row notes: ABINIT 10.0.3 static LDA, no scissor, a
     diagnostic at the LDA gap ("INFORMATION … not a go/no-go or production number").
   - (iii) Ruling R3 (29 Nov) and G11-A (`reports/decisions/2026-12-01_G11_Q3_ruling.md`) require the sign flips to be
     stated beside R_LF. The outline also asks that the KDP-a flips be given beside the (SA)NO3 d11 flip. So the caption
     must also state the KDP-a flips: the small d33 in the Fdd2 frame (L521 note) and the tetragonal polar part d31_t,
     d15_t, d33 (L519 note). Panel (b) shows KDP-a bars without them.
4. **The Fig. S2 caption lacks the (SA)ClO4 caveat.** Panel (c) shows (SA)ClO4 Re d with no "not band-converged" note.
   Add the D-8 caveat (19.15 %, L322) to the caption.
5. **Trace text errors** (`make_traces.py`).
   - TRACE_fig2 and TRACE_figS1 name the PDOS source `<ID>_pdos_curves.dat`. The file actually read is
     `analysis/s2_20261202/pdos/out/curves/<ID>_fragment_pdos.dat`.
   - TRACE_fig1 says the 2.6719 mm/Å scale is "stated in the caption only". The caption does not state it, and the
     README says "TRACE file only". Make the two consistent.
6. **Font sizes are below the brief.**
   - The brief asked for 7–9 pt. The figures use 5.3 pt (Fig. 2 and S1 k labels), 5.5 pt (Fig. 3(h) legend), 5.8 pt
     (Fig. 5) and 6–6.5 pt in many places (ticks, legends, Fig. 1 "view along", the PDOS label).
   - README says "Fonts are sans-serif, 6-8 pt", which is not true.
   - Fix: raise the text below 6 pt (preferably everything to at least 7 pt), or record the deviation, and correct the
     README.
7. **Caption numbers that are neither rows nor whitelisted.**
   - These are the window limits 250, 600 and 2000 nm (Fig. 3 and Fig. 4 captions), and the band counts 1012, 1518 and
     2024 (Fig. 4 and S3 captions, and the S3 legend and tick labels).
   - `paper/tools/number_whitelist.csv` lists only the 1064, 532, 546 and 1550 nm condition labels, so
     `check_numbers.py` would flag them.
   - Either drop them from the caption text (the axes show the window), or get the owner's answer to builder questions
     2 and 5 and whitelist them with that reason.

## 3. Minor notes (no change required)

- **Fig. 4 caption wording.** "Modulus |d_il| of the complex second-order susceptibility" would be more exact as "of the
  complex SHG coefficient d_il = χ(2)/2".
- **Fig. 3(g).** KDP-b n_β and n_γ almost coincide (L711: 1.55277 / 1.55283), so the dotted n_γ curve hides under the
  dashed one. A caption remark would help.
- **Cosmetic layout.**
  - The 532/1064 nm dotted lines run through the Fig. 3(h) legend.
  - The Fig. 5(a) legend sits inside the KDP rows. It overlaps no marker, but the area is crowded.
  - The four-line label stack at the end of the Fig. 2(d) path is cramped but legible.
- **PDOS panels** have no scale or units. "PDOS (arb. units)" would help.
- **Shared y range.** With one y range per figure, the (SA)ClO4 curves in Fig. 4(c) and S2(c) are small. This is
  acceptable, because it shows the relative magnitudes.
- **Fig. 5 caption, SA_ClO4.** The caption could say, per D-5, that the (SA)ClO4 Δn sign change with and without the
  scissor is a scissor effect.
- **KDP-b d36, modulus and Re.** The 1064 nm value is 0.4187 pm/V as the modulus (L669, Fig. 4) and 0.4186 pm/V as Re
  (L668, Fig. S2). The manuscript should keep the modulus/Re distinction when it quotes either one.
- **SA_SO4 sulfate centroid.** One sulfate centroid lies at fractional 0 (a special position), so it is drawn on the
  cell face. This is correct.
- **Builder's owner questions still open.**
  - Geometry of record vs the CIF.
  - An N→S arrow.
  - The PDOS zero.
  - The 3-panel Fig. 5.
  - The 250 nm start.
  - A Γ-phonon table instead of a figure. Deviations 1–7 are reasonable and documented.
- **Not made: the Γ-phonon figure.** Only scalar phonon rows exist, so this is justified. KDP-c is SI-only and correctly
  not drawn.

## 4. Counts

About 805 discrete checks:

| checks | count |
|---|---|
| source md5 (own) | 191 |
| TRACE md5 values | 209 |
| piserver md5 | 12 |
| gnu/tar md5 | 8 |
| byte-reproducibility of outputs and check files | 31 |
| linear rows | 28 |
| SHG values | 62 |
| band trend | 4 |
| gap rows | 7 |
| drawn spectral curves | 62 |
| band systems | 7 |
| PDOS curves | 21 |
| Fig. 5 values | 45 |
| Fig. 1 checks | 40 |
| caption numbers | 51 |
| colour checks | 27 |

Value mismatches: 0.
