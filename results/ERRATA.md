
## 27 Nov 2026: geometry label of the optics rows; two format faults (summary.csv is append-only, so recorded here)
- **Geometry label.** The rows at results/summary.csv lines 131–142, 169–175, 195–196 and 323–331 (30 rows) describe the
  optics geometry as "vc-relaxed". The optics inputs (gs.abi of SA_Cl V4 1a455a19, SA_ClO4 stage_a/nb22, SA_H2PO4) match
  `relax_fixedcell.out` (fixed-cell relaxation at the X-ray cell: cell within 7e-5 Å, positions 0 Å), not `vc_relax.out`
  (0.585 / 0.057 / 0.134 Å off; volume ratio 0.967 / 0.992 / 0.985). The correct label for those rows is "fixed-cell
  relaxed at the X-ray cell". Found by the independent verifier of workflow wf_ed34e741-945 (track B), 27 Nov.
- **Line endings.** Lines 1–120 of summary.csv end in LF, later lines in CRLF (the CRLF rule came later). Readers must accept both.
- **Line 118** (SA_H2PO4 `conv_bands_kleinman_spread_1288`) parses as 10 fields because of a stray quote; read it with that in mind.

## 2 Dec 2026: two stale or mistyped notes, found by the S2 local-field track (summary.csv is append-only)
- **Line 212** (KDP_a_Fdd2, no-scissor DFPT Δn): the note says no ABINIT 10.8.3 PBE (no-scissor) optic run exists for
  KDP_a. It exists (piserver ar1083 archive, `optic_pbe*`) and was analysed in S2 (D-16): its Δn equals the 10.0.3
  reference to every printed digit, so the local-field change stays −12.14 % (row L796–L889 block,
  `analysis/s2_20261202/lf/README.md`).
- **Line 224** (KDP_b_ice, HSE-scissor DFPT Δn): the note prints the third principal-ε∞ change as −7.4 %; the stage-5 JSON
  gives −7.3459 %, i.e. −7.35 % (−7.3 to one decimal). The row value is unaffected.
- **S2_DEFAULTS D-2** (not summary.csv): the SA_ClO4 HSE-scissor local-field change on Δn is +2.13 % at full precision
  (against L328), not +2.14 % (that figure comes from the row-rounded L179/L328 values). The S2 row uses +2.13 %.

## 3 Dec 2026: Muthuselvi 2017 read in full; L1093/L1094 caveats updated (summary.csv is append-only)
- **Line 1093** (SA_H2PO4 `optical_gap_measured_Muthuselvi2017`, 5.57 eV): the note says "abstract only ... full text
  not read" and "it may be a conversion of the cut-off rather than a Tauc fit". The full text (owner-supplied PDF, md5
  a1f6215f, read 3 Dec 2026) settles it: Section 3.7 "Optical Analysis" (PDF pp. 10-11) obtains the "band gap" from
  E_g = 1.243 x 10^3 / lambda (their ref. 39) at the 223 nm cut-off of line 1094: 1243/223 = 5.574 eV, printed
  5.57 eV. Line 1093 is therefore the cut-off of line 1094 expressed in eV, one observation, not a band gap and not a
  Tauc gap; quote it as "a 223 nm absorption cut-off (5.57 eV)". The paper reports no SHG, refractive index or
  hyperpolarisability. Its level_of_theory should read "experiment: lower absorption cut-off of the grown crystal
  (223 nm, line 1094) converted with E = 1243/lambda (Section 3.7, their ref. 39); not a Tauc fit; sample thickness
  and form not stated". Value unchanged. Found by track lit2 (`analysis/s2_20261203/literature2/README.md`).
- **Line 1094** (SA_H2PO4 `UV_cutoff_measured_Muthuselvi2017`, 223 nm): the level_of_theory says the spectrum type
  (transmission or absorbance), sample form and thickness are not stated, and the note says "abstract only". The full
  text gives an absorption spectrum of the grown crystal (Section 3.7 and Fig. 8 "Absorption spectrum"; Shimadzu
  UV-1800 double beam, 200-1100 nm, 1 nm steps), so a solution is excluded. Its level_of_theory should read
  "experiment: lower cut-off wavelength of the UV-vis absorption spectrum of the grown crystal (Shimadzu UV-1800,
  200-1100 nm; Section 3.7, Fig. 8); sample thickness and whether a plate or a powdered crystal was measured not
  stated". Value unchanged. Found by track lit2.
