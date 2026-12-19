# First-principles linear and nonlinear optics of 4-sulfamoylanilinium salts and KDP: structures, inputs, scripts and results

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25410892.svg)](https://doi.org/10.5281/zenodo.25410892)

**Article:** *Local-field effects need not cancel in first-principles second-harmonic ratios to KDP: a same-footing
test on organic–inorganic salts*, by A. R. Lakshmipathi, D. Saravanakkumar and C. Muthuselvi. Submitted for
publication.

This dataset holds what the article's data statement promises:
- the relaxed structures;
- the input files of the calculations;
- the analysis and figure scripts;
- the summary table from which every number in the article is taken.

It also holds the text outputs needed to re-derive those numbers, and the validation records behind the methods.

- Dataset version: 1.1.0 (19 December 2026). It changes the documentation only; the data, the summary table and the
  scripts are those of version 1.0.0 (4 December 2026). `CHANGES.md` lists every changed file.
- DOIs: this version: [10.5281/zenodo.25410892](https://doi.org/10.5281/zenodo.25410892); all versions:
  [10.5281/zenodo.24815265](https://doi.org/10.5281/zenodo.24815265); version 1.0.0:
  [10.5281/zenodo.24815266](https://doi.org/10.5281/zenodo.24815266).
- Author of the dataset: Anantha Raman Lakshmipathi (ORCID [0000-0003-3465-286X](https://orcid.org/0000-0003-3465-286X)),
  Centre of Excellence in Computational Discovery, Department of Mechanical Engineering, Rajalakshmi Institute of
  Technology, Chennai, Tamil Nadu, India - 600124. Contact: raman3366@gmail.com.
- Licences: data and documentation under CC BY 4.0 (`LICENSE`); code under MIT (`LICENSE-CODE`). See
  [Licences](#licences).

## Contents

1. [The article's results in this dataset](#the-articles-results-in-this-dataset)
2. [Quick start](#quick-start)
3. [The summary table](#the-summary-table)
4. [Directory guide](#directory-guide)
5. [Systems and structure references](#systems-and-structure-references)
6. [Methods and software](#methods-and-software)
7. [Reproducing numbers, tables and figures](#reproducing-numbers-tables-and-figures)
   - [Figure and table numbers of the article](#figure-and-table-numbers-of-the-article)
8. [What is not included, and why](#what-is-not-included-and-why)
9. [Machine and folder labels](#machine-and-folder-labels)
10. [Licences](#licences)
11. [How to cite](#how-to-cite)

## The article's results in this dataset

The article's central calculation is the static same-footing test of local fields in the second-order
susceptibility χ(2): nonlinear DFPT, which includes local fields, against the independent-particle approximation
(IPA), which does not, with the same functional (LDA), potentials and geometry and without a scissor, for SA_NO3 and
the Fdd2-ordered KDP model KDP_a_Fdd2 ((SA)NO3 and KDP-a in the article; see
[Systems and structure references](#systems-and-structure-references)). Its records are in
`validation/lf_chi2_pilot/` (a working folder name, kept because rows of `results/summary.csv` and the scripts cite
the path): `RESULT_step1.md` for KDP_a_Fdd2 and `RESULT_q3.md` for SA_NO3. Its numbers are these lines of
`results/summary.csv` (header = line 1):

| quantity in the article | value | line |
|---|---|---|
| powder local-field factor R_LF,∥ of SA_NO3 | 0.5259 | 618 |
| R_LF,∥ of KDP_a_Fdd2 | 0.6999 | 520 |
| T = R_LF,∥(SA_NO3) / R_LF,∥(KDP_a_Fdd2) | 0.7514 | 619 |
| \|T − 1\| | 0.2486 | 1339 |
| the limit of \|T − 1\| fixed in advance | 20 % | 1427 |
| T², the factor on the powder intensity ratio | 0.5645 | 1119 |
| R_LF = d(DFPT)/d(IPA) per component: SA_NO3; KDP_a_Fdd2 (Fdd2 frame); d36 and d14 of KDP_a_Fdd2 (tetragonal frame) | – | 620; 521; 519 |
| the static d of the two sides: SA_NO3 (DFPT; IPA); KDP_a_Fdd2 (DFPT; IPA) | – | 621, 622; 522, 523 |
| IPA powder ratio of SA_NO3 to KDP_a_Fdd2 at 1064 nm scaled by T² (an estimate), and its ratio to the measured powder value of 2.5 × KDP (line 188) | 3.39; 1.35 | 1120; 1121 |

Fig. 1 of the article is the figure file `fig5_local_fields` (script `paper/figures/scripts/fig5_localfields.py`;
`paper/figures/TRACE_fig5.md` lists its 34 rows). Its panels (b) and (c) show the test; panel (a), the local-field
change of Δn and of the mean ε∞ in linear DFPT against the IPA at the same scissor (with the HSE06 scissor and
without a scissor), uses lines 796–827 (from `results/stage5/`; the KDP_c_midH lines are not drawn). The figure
files keep the numbers they had in version 1.0.0; the section
[Figure and table numbers of the article](#figure-and-table-numbers-of-the-article) maps them. For every other
printed number, `results/printed_values_index.csv` gives its line and the places where the article prints it. The
notes of these rows use working terms of the project; "Row notes and internal records" in
[The summary table](#the-summary-table) explains them.

## Quick start

```sh
md5sum -c --quiet MD5SUMS      # check every file as shipped
sh tools/restore.sh            # decompress the *.xz files in place and check their original md5 values
```

To trace a number printed in the article:
1. Find the number in `results/printed_values_index.csv`, which gives its line in `results/summary.csv` and the
   places where the article prints it.
2. Read that line of `results/summary.csv`. Its `source_file` column names the output files it comes from, with their
   md5 values. Its `note` keeps the working terms of the project; "Row notes and internal records" in
   [The summary table](#the-summary-table) explains them.
3. Open those files in this dataset. The paths follow the rule in the next section.

## The summary table

`results/summary.csv` is the summary table of record: 1441 lines, one header line and 1440 rows. Every number
printed in the article is a value in this table. `results/printed_values_index.csv` records, for each printed
number, the row, the component and the rounding.

- **One row per number.** The columns are `system, quantity, value, unit, level_of_theory, source_file, date,
  git_commit, note`; `results/COLUMNS.md` explains each one.
  - Rows with several values (for example tensor components) separate them with `/`, in the order the quantity name
    gives.
  - Literature and experimental values are rows too. Their `level_of_theory` and `note` say so and give the citation.
- **Provenance.** `source_file` gives the file each value was read from, usually with its md5 and the place where the
  run was done (a machine label and its run folder). Paths resolve inside this dataset by these rules:
  - a path relative to the repository (for example `results/stage3/SA_NO3/...`) is at the same path here;
  - `/root/sulfa-nlo-archive/<x>` (the authors' result archive) is at `archive/<x>`;
  - the files listed in `XZ_ORIGINAL_MD5SUMS` are shipped as `<path>.xz`. Run `tools/restore.sh` first, then the md5
    values in the table match;
  - `<archive>.tar.gz::<member>` names a member of a tar archive, for example
    `results/stage2/SA_NO3/pdos_projwfc.tar.gz::projwfc.out`;
  - `{a,b}` and `*` are shell brace and glob notation for several files, for example
    `results/stage2/KDP_c_midH/{hse_gap,scf}.out`;
  - the archived `projwfc.out` files of the PDOS runs (`archive/{r1_final,v1_final}/runs/<ID>/02_qe_electronic/projwfc.out`
    and `archive/v1_runs/<ID>/02_qe_electronic/projwfc.out`, 2–33 MB each) are shipped once: as the member
    `projwfc.out` of `results/stage2/<ID>/pdos_projwfc.tar.gz`, and for KDP_b_ice and KDP_c_midH as
    `analysis/s2_20261202/pdos/inputs/<ID>/projwfc.out`. Their md5 values equal the cited ones.
- **What the provenance does not resolve.** Some rows cite files that are not part of this dataset:
  - internal planning and decision notes (`reports/...`, `PLAN.md`, `HANDOVER.md`, `PROGRESS.md`, `reference/...`,
    and the design and run-book notes `validation/lf_chi2_pilot/DESIGN*.md` and `validation/optic1083/a8/w2/A9_RUNBOOK.md`).
    Some included notes and scripts also refer to them;
  - publishers' PDFs (`papers_u_asked/...`);
  - literature extraction notes (`lit_values*.json`);
  - wavefunctions and other large binary files (see [What is not included](#what-is-not-included-and-why)).

  The row itself carries the value, the citation or the method. Remote paths such as `snlo-s1:/data/runs/...` name
  where a run was done. They are labels, not paths in this dataset; see [Machine and folder labels](#machine-and-folder-labels).
- **Row notes and internal records.** Many row notes refer to internal project records: the authors' rulings (for
  example "ruling 1A", "approved by ..."), decision notes (`reports/decisions/*.md`), planning notes and run books.
  These records are not part of this dataset. The notes are kept as written because they are part of the record of
  each row. They also keep the working terms of the project. In the rows of the static same-footing test (the lines
  listed in [The article's results in this dataset](#the-articles-results-in-this-dataset): the quantities that begin
  `R_LF_static_LDA`, `d_static_DFPT_LDA` or `d_static_IPA_LDA`, the two estimate rows of lines 1120 and 1121, and
  the limit `protocol_lf_pilot_T_minus_1_limit` of line 1427):
  - "LF pilot", "local-field pilot", "the pilot" and "PLAN 6.5" are working names of the test (section 6.5 of the
    authors' plan, which is not included). The article calls it the static same-footing test.
  - The marker `INFORMATION` and the words "diagnostic at the LDA gap, not a go/no-go or production number" say that
    the test was not part of the go/no-go table of the authors' plan, which held numbers of the production protocol
    (HSE06 gaps, and IPA optics with the HSE06 scissor), and that its numbers are not production-protocol numbers:
    the test is static, in the LDA and without a scissor. As the article states (Sec. II D), the test examines
    whether the powder ratio to KDP cancels local fields and is not used to correct the production ratios. The
    values are those the article reports.
  - `validation/lf_chi2_pilot/RESULT_step1.md` and `RESULT_q3.md` give the verdict of each analysis script as
    written, `FAIL: G4_dfpt_tensor` (KDP_a_Fdd2) and `FAIL: G11_sign` (SA_NO3), and the verdict under the authors'
    rulings, PASS. G4 failed on a small symmetry-forbidden part of the full DFPT tensor of KDP_a_Fdd2 (5.8e-4 of its
    largest component), and the tensor projected onto point group mm2 is used, as the rows state. G11 failed because
    d11 of SA_NO3 has opposite signs in the IPA and in DFPT, which the article reports (Sec. III A and Fig. 1).
- **Files changed for publication.** A few files differ from the authors' working copies in notes only (local folder
  names, cloud host names, and notes on machines not used for the published calculations). `results/summary.csv` is
  one of them: the note of line 65 lost one clause, and no value or row number changed. `CHANGES.md` lists each
  changed file with its original and its public md5. The table cites the original md5 values.
- **Append-only.** Rows were only ever appended. `results/ERRATA.md` corrects the notes of a few rows and documents
  two format faults:
  - lines 1–120 end in LF and later lines in CRLF;
  - line 118 has a stray quote.

  Read the table with a CSV reader that accepts both line endings.
- **`git_commit`** refers to the authors' private working repository at the time the row was written. It is a
  timestamp of the record, not a commit in this dataset.
- **`results/printed_values_index.csv`** lists the numbers printed in the article and its supplementary material,
  each with its line of the table and the places where it is printed. It has 1955 entries from 920 lines, one for
  each value that the article's sources take from the table. A number that the sources take more than once (for
  example for the text, a table and a caption) has one entry each time, and each of these entries lists all the
  places where the number is printed. 1869 entries, from 915 lines, are printed; the other 86 entries
  are values that the sources define but the article does not print (`where` = `not printed`). Its columns:
  - `summary_line`;
  - `system`, `quantity`, `row_value` (from the table);
  - `part`: the 0-based position in a `/`-separated value;
  - `transform`: the rounding or absolute value applied before printing;
  - `printed`, `unit`;
  - `where`: the places where the number is printed, as a reader finds them (for example `Table II`, `Sec. III C`,
    `Fig. 1 caption`, `abstract`, `SI Table S14`, `SI Sec. S5.1`; `SI ` = the article's supplementary material), or
    `not printed`; `results/COLUMNS.md` lists the forms.

## Directory guide

| path | what it holds |
|---|---|
| `results/summary.csv`, `results/ERRATA.md`, `results/COLUMNS.md`, `results/printed_values_index.csv` | the summary table, its errata, column guide and index of printed values |
| `results/stage1/` | Quantum ESPRESSO relaxations (fixed-cell PBE-D3(BJ), optB88-vdW, variable-cell) and geometry checks |
| `results/stage2/` | band edges, gaps, HSE06 corrections, scissor values, band structures; projected DOS as `pdos_projwfc.tar.gz` |
| `results/stage3/` | linear and second-harmonic optics: optic inputs and analysis JSON of the production, band-scan and edge runs |
| `results/stage4/` | Γ phonons and ph.x dielectric constants |
| `results/stage5/` | DFPT ε∞ with local fields, and its comparison with the IPA ε∞ (without local fields) at the same scissor (DDB, anaddb inputs and outputs; anaddb netCDF as `.xz`) |
| `results/conv/`, `results/conv_ar1083/`, `results/calibration/` | convergence tests and calibration runs |
| `structures/expected_cells.csv` | experimental cells, COD ids and the original structure papers |
| `structures/ordered/` | the KDP models built from the experimental KDP structures: the two proton-ordered models KDP_a_Fdd2 and KDP_b_ice, and the mid-H model KDP_c_midH |
| `structures/relaxed/` | the relaxed structures: CIF, pw.x and ABINIT coordinate blocks; see its `README.md` |
| `structures/raw/md5sums.txt`, `structures/check_cifs.json` | md5 values and checks of the experimental CIFs (the CIFs themselves are not included; `tools/fetch_cod_cifs.py` downloads them) |
| `systems/<ID>/01_qe_relax … 05_abinit_dfpt_eps/` | the inputs of each system, generated by `scripts/make_inputs.py`; for the five salts also `00_structure/<ID>_Hnorm_cell.xyz`, the starting coordinates (see [Systems and structure references](#systems-and-structure-references)) |
| `stage_v4/nb6/`, `stage_a/nb22/`, `stage_d2/`, `stage2_nc/`, `conv/` | inputs of the production, route-check, NC cross-check and convergence runs; `stage_d2/abinit1083/ref_msi/` is the build record of ABINIT 10.8.3 (three generated source files are left out, see [What is not included](#what-is-not-included-and-why)) |
| `archive/<label>/...` | inputs and text outputs of the archived runs behind the rows, by machine label |
| `analysis/` | analysis tracks: descriptors, local fields, linear and SHG optics, PDOS, derived rows, protocol rows, PySCF hyperpolarisabilities, quality checks; each with scripts, candidate rows and verification notes |
| `reports/item36_20261129/c/` | analysis data and scripts of the optB88 SA_NO3 optics check. The folder keeps its working name so that the paths in summary.csv resolve; it holds data, not reports |
| `paper/figures/` | figure scripts (`scripts/`), their numeric outputs (`scripts/out/`), trace and verification records, named by the figure numbers of version 1.0.0 (see [Figure and table numbers of the article](#figure-and-table-numbers-of-the-article)); the rendered figures are not included |
| `validation/` | method, route and build checks behind rows and behind the methods text, and the static same-footing test of local fields in χ(2) (`validation/lf_chi2_pilot/`) |
| `scripts/`, `tools/` | input generators, analysis and row-builder scripts, the append-only row tool, and the dataset tools |
| `envs/` | software environment locks (conda; `figures_lock.txt` for the figure stack), build scripts and the pseudopotential download script |
| `MD5SUMS`, `XZ_ORIGINAL_MD5SUMS`, `CHANGES.md`, `THIRD_PARTY.md` | checksums, the record of how the dataset was assembled, third-party material |
| `third_party/LICENSE-APACHE-2.0.txt` | the Apache License 2.0 text, for the basis set file derived from PySCF (see `THIRD_PARTY.md`) |

## Systems and structure references

The experimental crystal structures are not ours. Each calculation starts from the published structure cited below,
and the authors relaxed the atomic positions (`structures/relaxed/`). The experimental CIFs are not redistributed:
`tools/fetch_cod_cifs.py` downloads the COD entries from the Crystallography Open Database (COD) and checks them
against the authors' copies (`structures/raw/md5sums_body.txt`, `structures/raw/md5sums.txt`).

The starting coordinates are the published structures (the structure papers below, through their COD entries; for
SA_H2PO4 the CCDC deposition 1016950, through COD 2239894), in the calculation cell, with the X–H bonds set to
neutron-normalised lengths (C–H 1.083 Å, N–H 1.009 Å, O–H 0.983 Å) by `scripts/make_inputs.py`. They are shipped for
the five salts as `systems/<ID>/00_structure/<ID>_Hnorm_cell.xyz` (extended XYZ), which several rows of `summary.csv`
cite, and they appear in the relaxation inputs `systems/<ID>/01_qe_relax/*.in`,
as every pw.x input must give them. The H-normalised CIF copies are not included; `scripts/make_inputs.py`
regenerates them from the downloaded CIFs.

The IDs below are those of the dataset; the article writes the systems (SA)Cl, (SA)2SO4, (SA)NO3, (SA)H2PO4,
(SA)ClO4, KDP-a, KDP-b and KDP-c, in the order of the table.

| ID | compound | role | space group | COD | original structure paper |
|---|---|---|---|---|---|
| SA_Cl | 4-sulfamoylanilinium chloride | studied salt | Pbnb (centrosymmetric) | 2226098 | Zaouali Zgolli, Boughzala & Driss, Acta Cryst. E66 (2010) o1488, [doi:10.1107/S1600536810019471](https://doi.org/10.1107/S1600536810019471) |
| SA_SO4 | bis(4-sulfamoylanilinium) sulfate | studied salt | Pbcn (centrosymmetric) | 2237608 | Ravikumar, Pandiarajan & Athimoolam, Acta Cryst. E69 (2013) o596, [doi:10.1107/S1600536813007216](https://doi.org/10.1107/S1600536813007216); same salt also reported by Essghaier et al., Microbiol. Res. 169 (2014) 504–510, [doi:10.1016/j.micres.2013.11.005](https://doi.org/10.1016/j.micres.2013.11.005) |
| SA_NO3 | 4-sulfamoylanilinium nitrate | studied salt; benchmark (measured powder SHG and a published IPA tensor) | Cc | 1577091 | Zhang, Zhao, Wu, Yin, Zhang, Chen, Guo & Zhou, Regulating KBBF-like structures via a charge-assisted hydrogen-bonded framework to enable easily grown ultraviolet nonlinear optical crystals, Chem. Sci. 17 (2026) 9930–9937, [doi:10.1039/d5sc09306f](https://doi.org/10.1039/d5sc09306f); first structure Pandiarajan et al., Acta Cryst. E67 (2011) o2788, [doi:10.1107/S1600536811038827](https://doi.org/10.1107/S1600536811038827) |
| SA_H2PO4 | 4-sulfamoylanilinium dihydrogen phosphate | studied salt | Pc | 2239894 | Muthuselvi, Mala, Srinivasan, Pandiarajan & Krishnakumar, Acta Cryst. E70 (2014) o997, [doi:10.1107/S1600536814017462](https://doi.org/10.1107/S1600536814017462) (CCDC 1016950) |
| SA_ClO4 | 4-sulfamoylanilinium perchlorate | studied salt | P2₁ | 2238404 | Anitha, Athimoolam, Gunasekaran & Sridhar, Acta Cryst. E69 (2013) o1236, [doi:10.1107/S1600536813017972](https://doi.org/10.1107/S1600536813017972) |
| KDP_a_Fdd2 | KH2PO4, proton-ordered model (a), ferroelectric Fdd2 structure | reference (SHG ratios) | Fdd2 | 1008193 | Levy, Peterson & Simonsen, Phys. Rev. 93 (1954) 1120–1121, [doi:10.1103/PhysRev.93.1120](https://doi.org/10.1103/PhysRev.93.1120) |
| KDP_b_ice | KH2PO4, proton-ordered model (b), nonpolar ice-rule arrangement | reference (SHG ratios) | P2₁2₁2₁ | 9010000 | Nelmes, Meyer & Tibballs, J. Phys. C 15 (1982) 59–75, [doi:10.1088/0022-3719/15/1/005](https://doi.org/10.1088/0022-3719/15/1/005) |
| KDP_c_midH | KH2PO4, mid-H model (c), protons at the bond midpoints | check of the optics chain (numbers in the supplementary material only) | I-42d | 9010000 | Nelmes, Meyer & Tibballs (as above) |

H is disordered in tetragonal KDP. The article uses two proton-ordered models that obey the ice rules as the reference
of the SHG ratios: KDP_a_Fdd2 (the ferroelectric Fdd2 structure) and KDP_b_ice (a nonpolar P2₁2₁2₁ arrangement built
on the room-temperature I-42d structure). The mid-H model KDP_c_midH, with the protons at the bond midpoints, serves
only as a check of the optics chain (its numbers are in the supplementary material). The three models were built by
`scripts/build_kdp_models.py`, as described in `structures/ordered/README.md`. `structures/expected_cells.csv` has one KDP row, the I-42d cell of models (b) and
(c); the Fdd2 cell of model (a) (64 atoms, from COD 1008193) is given in `structures/ordered/README.md`. The space groups above are those of the published structures, and for KDP those
of the models. `structures/relaxed/README.md` gives the space group of each relaxed structure.

The cell of each calculation is the setting the calculation used: primitive cells for the centred lattices of SA_NO3,
KDP_a and KDP_c. Tensor components are given in the Cartesian frame of that cell, which each row states and
`systems/<ID>/system_info.json` defines.

## Methods and software

The article and the `level_of_theory` column give the full settings of every number. In outline:
- **Geometries.** Atomic positions were relaxed with PBE-D3(BJ) in the fixed experimental cell, using Quantum
  ESPRESSO pw.x with the SSSP 1.3 PBE efficiency pseudopotentials. optB88-vdW and variable-cell relaxations are
  cross-checks.
- **Band gaps.** PBE band edges from pw.x, with an HSE06 correction. A norm-conserving HSE06 cross-check is in
  `stage2_nc/` and `validation/hse_nc_crosscheck/`.
- **Linear and second-harmonic optics.** ABINIT ground state, non-self-consistent and DDK runs with PseudoDojo
  norm-conserving PBE pseudopotentials, then ABINIT `optic`: independent-particle approximation, length gauge, scissor
  from the HSE06 gap. The production optic runs used ABINIT 10.8.3: the folders `production_ar1083` (SA_NO3,
  SA_H2PO4 and the KDP models), `archive/msi/v4_reruns/<ID>/` (`msi_reruns_ar1083`; SA_Cl and SA_SO4) and
  `a8_ar1083` (SA_ClO4, under `archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/`). The DFPT runs and the earlier optic runs
  used ABINIT 10.0.3. Each row's `level_of_theory` names the version. SHG values are quoted as
  ratios to KDP computed with the same protocol.
- **Local fields.**
  - ε∞ with local fields from ABINIT DFPT with anaddb (`results/stage5/`), against the IPA ε∞ of `optic` at the same
    scissor (with the HSE06 scissor and without a scissor); without a scissor also from Quantum ESPRESSO ph.x
    (`results/stage4/`), as a cross-check.
  - The static same-footing test of local fields in the second-order susceptibility: the static χ(2) from nonlinear
    DFPT, which includes local fields, against the static independent-particle χ(2) from `optic`, which does not,
    with the same functional, potentials and geometry, for SA_NO3 and KDP_a_Fdd2, in the LDA with PseudoDojo LDA
    pseudopotentials, without a scissor. Its folder, `validation/lf_chi2_pilot/`, keeps its working name, because
    rows of `summary.csv` and the scripts cite that path.
- **Molecular hyperpolarisabilities.** PySCF cluster calculations with embedding charges (`analysis/pyscf_prod_20261126/`).

| software | version | record |
|---|---|---|
| Quantum ESPRESSO (pw.x, ph.x, dynmat.x, bands.x, projwfc.x) | 7.5 (conda-forge build h19104ac_2) | `envs/locks/qe.lock.txt`; each output header |
| ABINIT and optic | 10.0.3 (conda-forge build h56c00c8_2) and 10.8.3 (built from source) | `envs/locks/abinit.lock.txt`; `stage_d2/abinit1083/ref_msi/`; each output header |
| PySCF | 2.14.0 | `envs/locks/py.lock.txt`, `analysis/pyscf_prod_20261126/` |
| input generator `scripts/make_inputs.py` | Python 3.12.3, ASE 3.29.0, spglib 2.8.0, numpy 2.5.4 | `systems/<ID>/system_info.json` |
| analysis | the versions printed in each track's README; the Python environment of the analysis machine | `envs/analysis/requirements-pi.txt` |
| figures | Ubuntu 24.04 aarch64 packages: Python 3.12.3, matplotlib 3.6.3, numpy 1.26.4, FreeType 2.13.2, Arial (msttcorefonts) | `envs/figures_lock.txt` (the lock), `envs/figures/` |

ARM64 (aarch64) environment locks are in `envs/locks/linux-aarch64/`. The build validations of the machines are in
`validation/vm_snlo-r1_20261028/`, `validation/msi_20261114/`, `validation/piserver_20261114/`,
`validation/rit-hpc_20261125/` and, for ABINIT 10.8.3, `validation/optic1083/`.

## Reproducing numbers, tables and figures

- **Re-running a calculation.**
  1. Fetch the pseudopotentials with `sh tools/get_pseudos.sh <folder>`. It downloads the two production sets from
     their publishers into that folder and checks the md5 value of every file used. `THIRD_PARTY.md` lists every set
     used, with md5 values. (`envs/get_pseudos.sh` is the script the authors ran; it writes to `/data/pseudo`.)
  2. Take the input files of the run you want: `systems/<ID>/...`, `stage_*/...` or the run folders under
     `archive/...`. The main inputs of every run folder cited by a printed number are in that folder. Most restart
     variants written after a pre-emption are left out; those inside the cited run and validation folders (for
     example the `*_restart.abi` inputs of DFPT and NSCF runs and the `*.restart.in` inputs of QE HSE06 runs) ship
     with the outputs of those folders.
  3. Run them with the matching program and version: `pw.x -in`, `ph.x -in`, `abinit <file>.abi`, `optic <file>.in`,
     `anaddb <file>.abi`.

  Each output kept here starts with a header that records the version and parallel layout of the run. ABINIT
  pseudopotential paths are set through `pp_dirpath "$ABI_PSPDIR"`, and pw.x reads `$ESPRESSO_PSEUDO`.
- **Re-deriving rows.** The scripts that turned outputs into rows are next to their results:
  - `scripts/*_rows.py`, `scripts/optic_analysis.py` and `scripts/dfpt_eps_lf.py`;
  - the `make_*rows*.py` scripts in `analysis/`, `validation/` and `reports/item36_20261129/c/`;
  - `results/stage4/*/b5_gamma/make_rows_*.py`.

  Each track writes `candidate_rows.csv` files, and the authors appended those to `summary.csv` with
  `tools/append_rows.py`. The candidate files and the verification notes next to them record what each builder
  produced. What can be re-run from this dataset is described in [Re-running the scripts](#re-running-the-scripts).
- **Figures.**
  - `paper/figures/scripts/` holds the figure scripts (`fig1_packing.py`, `fig1_geometry.py`, `fig2_bands_pdos.py`,
    `fig3_linear.py`, `fig4_shg.py`, `fig5_localfields.py`, `figS_si.py`), the shared modules `figcommon.py` and
    `optic_sources.py`, `make_traces.py` and `make_kpath_rows.py`. The independent checks are in
    `paper/figures/verify/`.
  - The scripts read the archived spectra and `results/summary.csv`, and check the md5 of every input.
  - `paper/figures/scripts/out/*.json` holds the plotted numbers. `TRACE_*.md` maps each plotted value to its row.
  - The files are named by the figure numbers of version 1.0.0; the next section gives the numbers in the article.
- **Structures.** `python3 tools/export_structures.py` rewrites `structures/relaxed/` from the relaxation outputs
  (`--out <folder>` writes elsewhere).

### Figure and table numbers of the article

The figure scripts, their outputs and their records are named by the numbers the figures had in version 1.0.0 of
this dataset (4 December 2026). The names are kept, because rows of `summary.csv`, the scripts and the check records
refer to them. In the article the figures are now numbered as follows (figure = file stem of the rendered figure,
which the script writes; the rendered files are not included):

| figure | script (`paper/figures/scripts/`) | records (`paper/figures/`, `scripts/out/`) | in the article | in the records and in version 1.0.0 |
|---|---|---|---|---|
| `fig5_local_fields` | `fig5_localfields.py` | `TRACE_fig5.md`, `fig5_check.json` | Fig. 1 | Fig. 5 |
| `fig3_linear_dispersion` | `fig3_linear.py` | `TRACE_fig3.md`, `fig3_check.json` | Fig. 2 | Fig. 3 |
| `fig4_shg_dispersion` | `fig4_shg.py` | `TRACE_fig4.md`, `fig4_check.json` | Fig. 3 | Fig. 4 |
| `fig1_packing` | `fig1_geometry.py` (step 1), `fig1_packing.py` | `TRACE_fig1.md`, `fig1_geometry.json`, `fig1_check.json` | Fig. 4 | Fig. 1 |
| `figS1_signed_re_d` | `figS_si.py` | `TRACE_figS1.md`, `figS_check.json` | SI Fig. S1 | SI Fig. S1 |
| `figS2_clo4_band_trend` | `figS_si.py` | `TRACE_figS2.md`, `figS_check.json` | SI Fig. S2 | SI Fig. S2 |
| `fig2_bands_pdos` | `fig2_bands_pdos.py` | `TRACE_fig2.md`, `fig2_check.json` | SI Fig. S3 | Fig. 2 |
| `figS3_kdp_bands_pdos` | `fig2_bands_pdos.py` | `TRACE_figS3.md`, `fig2_check.json` | SI Fig. S4 | SI Fig. S3 |

The tables of the article are not part of the dataset; their numbers come from `summary.csv` rows, and
`results/printed_values_index.csv` names the table each number is printed in. The records call the five tables of
the article of that time Tables 1 to 5 or by their identifiers, as the column `where` of version 1.0.0 of the index
did: `table1_structures` (Table 1) and `table2_gaps` (Table 2) are now SI Tables S1 and S2, and `table3_linear`,
`table4_shg` and `table5_budget` (Tables 3 to 5) are Tables I, II and III. Other figure and table numbers in row
notes and records refer to the document they were written about: the article at that time, or a cited paper.

### Re-running the scripts

The scripts are kept as they were run, so that their md5 values and the provenance in `summary.csv` stay valid.
`CHANGES.md` lists the few comment and text edits made for publication, and the scripts whose md5 pins now give the
public copies of changed files (see "Pinned md5 values" below). The scripts use the authors' absolute paths:
- `/root/workspace/R012_sulfa-nlo` is the root of this dataset;
- `/root/sulfa-nlo-archive` is this dataset's `archive/` folder.

Some scripts also name run folders on the compute machines (`/data/runs/...`, `~/...`). Those paths are only
recorded, not read.

To run the scripts unchanged:
1. Work in a copy of the dataset. Several scripts write their outputs next to themselves (check JSON files, trace
   files, candidate rows), so a re-run changes shipped files and `md5sum -c MD5SUMS` then reports them. Compare the
   re-run outputs with the shipped ones instead.
2. Run `sh tools/restore.sh` in the copy.
3. Make the two paths point at the copy. This needs root, either with symbolic links:
   ```sh
   mkdir -p /root/workspace
   ln -s "$PWD" /root/workspace/R012_sulfa-nlo
   ln -s "$PWD/archive" /root/sulfa-nlo-archive
   ```
   or, without root on the host, in a container that mounts the copy at both paths, for example:
   ```sh
   docker run --rm -it -v "$PWD":/root/workspace/R012_sulfa-nlo -v "$PWD/archive":/root/sulfa-nlo-archive \
       -w /root/workspace/R012_sulfa-nlo ubuntu:24.04 bash
   ```
   and install the figure or analysis environment in it (`envs/figures_lock.txt`, `envs/analysis/`).
4. Some row builders call `git` (`git rev-parse`, `git show`) to stamp or check their rows. They need a git clone of
   this dataset; a downloaded archive (for example from Zenodo) has no `.git` folder.

**Pinned md5 values.** The scripts check the md5 of every input they read and stop on a mismatch. For the files
changed for publication (`CHANGES.md`), the pins in the scripts were updated to the public copies: the md5 of the
first N lines of `results/summary.csv` (`SUMMARY_PIN` in `paper/figures/scripts/figcommon.py`, `SUMMARY_MD5` in the
`analysis/` builders; N = 624, 1099 or 1333) and the md5 of the `system_info.json` files. One script keeps its pins:
`paper/figures/scripts/fig1_geometry.py`, because `fig1_packing.py` checks its md5. The check records that the
scripts wrote (JSON, Markdown and candidate-row files) keep the original values, so a check that compares with such
a record still fails. Two more cases make a check fail for reasons outside the data:
- an internal note that is not included, or that changed after the track ran, is pinned;
- rows already appended: `--check` refuses a row that `summary.csv` already holds. The tracks of
  `analysis/s2_20261203/` ran on the table cut to its first N lines (`head -n N`): N = 1118 for `derived2`, 1333 for
  `derived3` and `protocol`, 1157 for `inputs`.

**What runs from this dataset alone.** Tested on 4 December 2026 on a copy of release 1.0.0 (release 1.1.0 has the
same data, summary table and scripts), after
`sh tools/restore.sh`, with the two paths mapped to the copy, in Python 3.12 with the packages of
`envs/analysis/requirements-pi.txt`:
- `md5sum -c MD5SUMS` and `tools/restore.sh` (1225 files restored, each with its original md5);
  `tools/export_structures.py --out <folder>` (43 files, byte-identical to `structures/relaxed/`).
- **Figures.** `paper/figures/scripts/fig1_packing.py`, `fig2_bands_pdos.py`, `fig3_linear.py`, `fig4_shg.py`,
  `fig5_localfields.py`, `figS_si.py` and `make_traces.py` run to the end with all their row checks. Every plotted and
  checked number in `scripts/out/*_check.json` equals the shipped value. What differs:
  - with another figure stack, the md5 of the rendered PDF and PNG files and the k-label line pitch
    (`line_pitch_pt` in `fig2_check.json`, and the line-pitch column of `TRACE_fig2.md` and `TRACE_figS3.md`);
    `envs/figures_lock.txt` gives the authors' stack, with which the bytes reproduce;
  - the md5 of the public `system_info.json` files recorded in `fig2_check.json`, `fig4_check.json` and the
    `TRACE_*.md` files;
  - the md5 pin of the first 1099 lines of `summary.csv` in the header of every `TRACE_*.md` file (and in the
    source list of `TRACE_fig5.md`): the shipped files give the authors' value (`ee8449aa72250c9643583d74a4050959`),
    a re-run gives the public one (`e9da6ff2addd8b5ff142fc9621ddac94`).
- `paper/figures/scripts/make_kpath_rows.py` (without `--check`), run after `fig2_bands_pdos.py` in the same copy,
  writes the same 7 k-label rows and table; they differ from the shipped ones only in the recorded md5 of the public
  `system_info.json` files and the commit stamp, which is also why its `--check` stops. It compares the
  `system_info.json` files with `scripts/out/fig2_check.json`, so in a fresh copy, before `fig2_bands_pdos.py` has
  rewritten that file, both modes stop at that comparison.
- `scripts/optic_analysis.py` (the SA_NO3 production run) and `scripts/dfpt_eps_lf.py --only SA_ClO4`: the same
  values; differences of at most 1e-15 in fit residuals and eigenvector components, and in provenance fields.
- **Row builders** that reproduce the rows of `summary.csv` (every field except `date` and `git_commit` identical,
  unless stated):
  - `results/stage4/SA_ClO4/b5_gamma/make_rows_SA_ClO4.py <out.csv>`: lines 332–348;
  - `validation/ph_rescue_20261119/results/KDP_a_Fdd2/make_rows.py`: lines 276–287 (it rewrites its
    `proposed_rows.csv` and `KDP_a_Fdd2_verify_ready.json` byte for byte);
  - `validation/v4/SA_Cl/msi_reruns_20261126/analysis/make_rows_candidate.py`: lines 349–354;
  - `validation/lf_chi2_pilot/make_step1_rows_candidate.py`: lines 519–523 (needs a git clone, see step 4);
  - `scripts/expedge_rows.py <commit> --out <out.csv>`: the values and units of lines 121–130 (its
    `level_of_theory` text is longer than the one appended);
  - the two `validation/s7_ph_lane/*/make_rows_*.py` builders: their shipped proposed rows, except the commit stamp
    given on the command line;
  - `scripts/stage1_summary_rows.py --dry-run`: "0 row(s) would be added".

**What does not run from this dataset alone** (same test):
- `paper/figures/scripts/fig1_geometry.py` (step 1 of `fig1_packing`, Fig. 4 of the article) stops at the md5 of the
  public `system_info.json` files. Its output, `scripts/out/fig1_geometry.json`, is shipped, and `fig1_packing.py`
  draws the figure from it.
- The `--check` modes of the tracks in `analysis/s2_20261202/` (`lf`, `descriptors`, `shg`, `linear`, `pdos`) and
  `analysis/s2_20261203/` (`derived2`, `derived3`, `inputs`, `protocol`): they compare with their recorded check
  files, which hold the original md5 values of the table and of the scripts, and most of them also read files that
  are not included: internal notes (`descriptors`, `shg`, `linear`, `pdos`, `protocol`) or the GSR netCDF files of
  the runs (`inputs`). `descriptors` stops first at an operations script (`stage_and_run.sh`, not included), and it
  also reads the experimental CIFs (`structures/raw/<COD id>.cif`, fetched by `tools/fetch_cod_cifs.py`) and their
  H-normalised CIF copies (regenerated by `scripts/make_inputs.py`). Their candidate rows and verification notes
  record what each track produced.
- The builders of the `validation/q2_*` folders read job-queue records, which are not included;
  `validation/lf_chi2_pilot/make_q3_rows_candidate.py` stops first because `analyse_q3.py` changed for publication
  (its md5 pins, listed in `CHANGES.md`) and so no longer has the md5 recorded in `RESULT_q3_SA_NO3.json`, and it
  also reads a review script (`g4_review.py`) that is not included; `reports/item36_20261129/c/make_candidate_rows.py`
  and `scripts/make_nc_gap_rows.py` read internal notes; `results/stage4/{SA_NO3,SA_H2PO4}/b5_gamma/make_rows_b5_salt.py`
  and `validation/v4/SA_SO4/msi_reruns_20261129/analysis/make_rows_candidate.py` stop because their rows are already
  in `summary.csv`.
- `paper/figures/verify/` was not re-run: its checks work on a capture of an unchanged run.

For the builders that do not run, the dataset holds the run data they read and the rows they wrote.

## What is not included, and why

- **Wavefunctions, densities, potentials and other large binaries** (`*_WFK`, `*_1WF*`, `*_DEN`, `*_POT`, `*_EVK.nc`,
  `*_GSR.nc`, `*_OPTIC.nc`, QE `.save` folders): about 100 GB. They can be regenerated from the inputs here. This
  includes the nine GSR netCDF files (about 96 MB) that a few row builders read; the text outputs of the same runs
  are included.
- **Large text outputs with no new information:**
  - the optic decomposition tables (`ChiRe/ChiIm/ChiAbs/ChiReDec/ChiImDec`);
  - the spectrum tables of runs that are behind no printed number (their analysis JSON files are kept);
  - most restart segments and their restart inputs (those inside the cited run and validation folders ship with
    the outputs of those folders), logs over 1 MB, and byte-identical duplicates (except where a script reads a file
    at a second path).
- **Third-party material** (see `THIRD_PARTY.md`):
  - the experimental CIFs. Download them with `tools/fetch_cod_cifs.py`. Of the H-normalised starting structures
    derived from them, the coordinates of the five salts are included (`systems/<ID>/00_structure/<ID>_Hnorm_cell.xyz`);
    the CIF copies and the other formats are regenerated by `scripts/make_inputs.py`.
  - three source files generated by the ABINIT 10.8.3 build system, which carry ABINIT's GPL-3.0 notice
    (`stage_d2/abinit1083/ref_msi/m_build_info.F90`, md5 `0148a7785d233dfc538346ae2a22ad33`; `m_cppopts_dumper.F90`,
    `0392085b4debfa6b0438e7050a6bd7d7`; `m_optim_dumper.F90`, `0d1691e7377e73640130323057351853`; also listed in
    that folder's `REF_MD5.txt`). The rest of the build record is included.
  - the pseudopotentials. Their names, md5 values and sources are listed, and `tools/get_pseudos.sh` downloads them.
  - the ABINIT and Quantum ESPRESSO source excerpts and test files used in validations;
  - publishers' PDFs and literature notes. The literature rows of `summary.csv` carry their citations.
- **Internal working records:**
  - planning and decision notes, which some rows cite;
  - the job queues of the production runs (queue state and job files) and the tooling that ran the cloud machines.
    Some validation folders keep the job files they generated (`jobs*/`), and a few run folders keep the runner and
    transfer logs and md5 inventories that the row builders check, as a record of the runs;
  - the manuscript sources and the rendered figures. The scripts regenerate the figures from the data here.

## Machine and folder labels

Rows and run records name the machine each run was done on. These are the authors' labels: the dataset gives no network
addresses, cloud project identifiers or credentials. Recorded paths keep the folder layout of each machine
(`/data/runs/...`, user folders written as `~` or `/home/<user>` in the documentation; some recorded logs and
JSON files keep the machine's own user and host names). The labels are:

| label | machine |
|---|---|
| `snlo-<slot>` (for example `snlo-s1`, `snlo-r2`, `snlo-v1`) | Google Cloud virtual machines (x86-64) run by the authors for this project |
| `gcp-skdt-1`, `gcp-skdt-2`, `gcp-skdt-3` | the authors' labels for three of the Google Cloud accounts used for the `snlo-*` machines |
| `msi` | the authors' laptop (Intel Core i3, x86-64) |
| `piserver` | the authors' Raspberry Pi 5 (ARM64) |
| `rit-hpc` | the PARAM SHAVAK HPC workstation of Rajalakshmi Institute of Technology (2 × Intel Xeon Gold 6240R) |
| `arya` | the authors' control computer (orchestration, copies and checks) |
| `archive/skdt/`, `archive/skdt2/`, `archive/skdt3/`, `archive/r*_final/`, `archive/rit-final-*/`, `archive/v1_*/`, `archive/r5_runs/` | archived results of the Google Cloud machines (`s<n>`, `r<n>`, `v1` = machine slot) |
| `archive/msi/`, `archive/piserver/`, `archive/rit-hpc/`, `archive/lf_step1_KDPa_20261124/` | archived results of the own machines |
| `archive/logs/` | logs of the transfers of large intermediate files between the machines, written on the control computer (`arya`); the SA_SO4 DFPT row builders in `validation/q2_SA_SO4_rithpc_20261129/` read them |

## Licences

- **Data and documentation: CC BY 4.0** (`LICENSE`). This covers the summary table, structures, inputs, outputs,
  analysis results, README and record files.
- **Code: MIT** (`LICENSE-CODE`), Copyright (c) 2026 Anantha Raman Lakshmipathi. This covers every `*.py` and `*.sh`
  file.
- **Third-party material:**
  - the H-normalised starting coordinates `systems/<ID>/00_structure/<ID>_Hnorm_cell.xyz` derive from the published
    structures (COD entries, cited above);
  - the basis set files: `d-aug-cc-pvdz.nw` was built from the PySCF basis library (Apache-2.0; the licence text is
    `third_party/LICENSE-APACHE-2.0.txt`, and PySCF's attribution notice is reproduced in `THIRD_PARTY.md`), and
    `bse_ref/` holds reference copies from the Basis Set Exchange (BSD-3-Clause; its notice is reproduced in
    `THIRD_PARTY.md`);
  - `validation/lf_chi2_pilot/source/nlodb_KDP_entries.json` holds entries of a published database (CC BY 4.0);
  - excluded items are only referenced.

  See `THIRD_PARTY.md`.

## How to cite

Please cite both the dataset and the article.

- **Dataset:** A. R. Lakshmipathi, *First-principles linear and nonlinear optics of 4-sulfamoylanilinium salts and
  KDP: structures, inputs, scripts and results*, version 1.1.0, Zenodo (2026).
  [doi:10.5281/zenodo.25410892](https://doi.org/10.5281/zenodo.25410892); all versions: the concept DOI
  [10.5281/zenodo.24815265](https://doi.org/10.5281/zenodo.24815265).
- **Article:** A. R. Lakshmipathi, D. Saravanakkumar, C. Muthuselvi, *Local-field effects need not cancel in
  first-principles second-harmonic ratios to KDP: a same-footing test on organic–inorganic salts*, submitted for
  publication (2026).

`CITATION.cff` gives the same information in machine-readable form.
