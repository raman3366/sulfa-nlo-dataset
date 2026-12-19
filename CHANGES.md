# Changes

## After 1.1.0 (GitHub only; not a new release)

- 19 December 2026: `README.md` and `CITATION.cff` give the Zenodo DOI of version 1.1.0 (10.5281/zenodo.25410892);
  `MD5SUMS` gives the md5 of the three edited files. The Zenodo archive of version 1.1.0 is unchanged; its copies
  of these files give the concept DOI 10.5281/zenodo.24815265 for the version DOI that was not yet assigned.

## 1.1.0 (19 December 2026)

Documentation only. The data, the summary table and the scripts are those of version 1.0.0: every file not listed in
"Files changed in 1.1.0" below is byte-identical to its copy in version 1.0.0, and `MD5SUMS` gives the md5 of every
file as shipped.

- **Title.** The dataset is now called "First-principles linear and nonlinear optics of 4-sulfamoylanilinium salts
  and KDP: structures, inputs, scripts and results". The title of version 1.0.0 was the words "Dataset for"
  followed by the article's title of 4 December 2026; the new title describes the dataset and does not depend on
  the article's title.
- **Article.** `README.md`, `CITATION.cff` and `.zenodo.json` name the article by its current title, *Local-field
  effects need not cancel in first-principles second-harmonic ratios to KDP: a same-footing test on
  organic–inorganic salts* (A. R. Lakshmipathi, D. Saravanakkumar, C. Muthuselvi), submitted for publication. As
  in the article, the documentation calls the local-field χ(2) calculation the static same-footing test. Its folder
  keeps its working name, `validation/lf_chi2_pilot/`, because rows of `results/summary.csv` and the scripts cite that
  path.
- **The article's results.** A new section of `README.md`, "The article's results in this dataset", gives the records
  and the lines of `results/summary.csv` of the static same-footing test, and the figure file of Fig. 1. The bullet
  "Row notes and internal records" of `README.md` explains the working terms in the notes of those rows ("LF pilot",
  `INFORMATION`, "not a go/no-go or production number") and the verdicts of their result notes. `README.md` and the
  description in `.zenodo.json` describe the local-field calculations more exactly: nonlinear DFPT, which includes
  local fields, against the independent-particle approximation, which does not.
- **Figure and table numbers.** The article's figures were renumbered; the figure files keep their names. A new
  section of `README.md`, "Figure and table numbers of the article", maps each figure file to its number in the
  article and in the records, and the table identifiers of version 1.0.0 to the table numbers now. `README.md`,
  `envs/figures/README.md` and `envs/figures_lock.txt` name the figures by file and current number.
- **Places of the printed numbers.** In `results/printed_values_index.csv` only the column `where` changed. It now
  gives the places where each number is printed, as a reader finds them (`abstract`, `Sec. III C`, `Table II`,
  `Fig. 1 caption`, `SI Sec. S5.1`, `SI Table S14`, `SI Fig. S3 caption`, ...), read from the article's sources of
  19 December 2026; the 1.0.0 column gave a table identifier or a part of the text. Columns 1 to 8 and the order of the
  1955 rows are unchanged. A number that the sources take more than once has one entry each time, and each of these
  entries lists all the places where the number is printed. 1869 entries are printed; 86 entries are values
  that the sources define but the article does not print, and their `where` is `not printed` (the 1.0.0 column gave
  them the part of the text of their value list). `results/COLUMNS.md` describes the new column. The table
  identifiers of 1.0.0 are now printed as:
  `table3_linear` Table I; `table4_shg` Table II; `table5_budget` Table III; `table1_structures` SI Table S1;
  `table2_gaps` SI Table S2; `tableS_settings` S3; `tableS_convergence` S4; `tableS_alp` S5; `tableS_kdpc` S9;
  `tableS_tensors` S10; `tableS_tensors_ClO4` S11; `tableS_tensors_KDP` S12; `tableS_powder` S13; `tableS_zhang` S14;
  `tableS_T2` S15; `tableS_lf` S16; `tableS_lf_tensors` S17; `tableS_lf_chi2` S18; `tableS_phonons` S19;
  `tableS_kpath` S20; `tableS_pdos` S21; `tableS_pdos_cation` S22; `tableS_hbonds` S23; `tableS_descriptors` S24;
  `tableS_geometry` S26; `tableS_scissor` S27 (SI Tables S6 to S8 and S25 had no identifier).
- **Figure note.** `paper/figures/README.md`, a copy of the authors' working note on the figures, begins with a note
  on the figure numbers. Two places of it that named a publication venue are worded generically, because GitHub shows
  this note as the page of the folder `paper/figures/`, where it reads as documentation of the dataset: line 3 of
  version 1.0.0 named the journal the figures were first laid out for (now "the article's version of 4 December
  2026"), and line 292 named a publisher in a column-width remark (now "1.5-column width"). Nothing else in it
  changed. It is listed below with its md5 in version 1.0.0 and its public md5.
- **Basis-set papers.** `THIRD_PARTY.md` cites the five original papers of the basis sets by authors, year and DOI
  (doi:10.1063/1.456153, 10.1063/1.462569, 10.1063/1.464303, 10.1063/1.1367373, 10.1063/1.466439).
- **Author affiliation** in the form the author now uses, as in the article: "Centre of Excellence in Computational
  Discovery, Department of Mechanical Engineering, Rajalakshmi Institute of Technology, Chennai, Tamil Nadu, India -
  600124" (`README.md`, `CITATION.cff`, `.zenodo.json`).
- **DOIs.** The concept DOI 10.5281/zenodo.24815265 cites all versions and resolves to the latest; version 1.0.0
  keeps 10.5281/zenodo.24815266. Zenodo assigns the DOI of version 1.1.0 at its release, so the files of this release
  give the concept DOI; the version DOI is added to `README.md` and `CITATION.cff` on GitHub after the release, as for
  version 1.0.0.
- **GitHub changes after 1.0.0.** Version 1.1.0 includes and supersedes the two GitHub-only edits listed under
  "After 1.0.0" below, and its `MD5SUMS` gives the md5 of every file (the edit of 10 December 2026 had left `MD5SUMS`
  unchanged). The Zenodo archive of version 1.0.0 is unchanged.
- **Copied working files keep their wording.** The copies of the authors' working files (notes, check records,
  scripts, run outputs and `results/summary.csv`) are unchanged in 1.1.0, apart from `paper/figures/README.md`. Some
  of them say "pilot" for the static same-footing test, number figures and tables as the article did when they were
  written, or carry the authors' comments on the figure layout. They are kept as they were because rows of
  `summary.csv`, scripts and check records cite their paths or md5 values. The outputs of ABINIT and Quantum ESPRESSO
  print the programs' own literature references.

### Files changed in 1.1.0 (11)

| file | md5 in 1.0.0 | md5 in 1.1.0 | change |
|---|---|---|---|
| `.zenodo.json` | 480d0b70f99edbc10ee1228fc8b5af42 | 0c3d5f0a59603d0b54811c20f4bab0e0 | record title; the article (current title, submitted for publication); version 1.1.0; affiliation; description (the static same-footing test, the local-field calculations, version 1.1.0); notes |
| `CHANGES.md` | ecda75b7ae0204ca7d6100407285bc58 | this file | the 1.1.0 entry; a line for 10 December 2026 under "After 1.0.0"; the 1.0.0 entry reworded (date and contents unchanged) (this file: md5 in `MD5SUMS`) |
| `CITATION.cff` | 4af252efde5aa2d808088ab1f54eb60e | fbc132531aca50c789ca5a2bcdacd064 | title; version 1.1.0; release date; concept DOI and the DOI of 1.0.0; affiliation; abstract; the article |
| `MD5SUMS` | 5d5a775deb82614eb859e3a44cefb71f | - | the md5 of the changed files (this file is not listed in itself) |
| `README.md` | 15bd833682aebe6f4c888b3736c9dee1 | 67a7c78e56d318733df77c3cf7a201ca | title; DOI badge and DOIs; the article and its status; affiliation; new section "The article's results in this dataset" and the Contents; the working terms of the row notes; the printed-values index; the directory-guide rows of `results/stage5/`, `paper/figures/` and `validation/`; the role of SA_NO3; the local-field calculations; new section "Figure and table numbers of the article"; figure names in the re-run notes; citation |
| `THIRD_PARTY.md` | d9ab7e169e2ca0676b339a331568711d | 9bc08e1c5ecba68995be7719970781fe | one table cell: the static same-footing test (folder `validation/lf_chi2_pilot/`); the five basis-set papers cited by DOI |
| `envs/figures/README.md` | f652b6b74bd099d1592bde567ffd6286 | ba3d392fa8650751dd6633fdf59da5ac | figures named by file and current number |
| `envs/figures_lock.txt` | 447464ced25cd6fe12a88282da82ec2a | ee1eb39ac2e97a33ae4383676bd0b57e | comment lines: figures named by file and current number |
| `paper/figures/README.md` | ecc8c9539f4a9a0c1d2995c8477d90de | 3709ce4dceae3300390ddf99eac8300a | copy of a working note: a note on the figure numbers added; two places that named a publication venue worded generically (line 3 of 1.0.0, the journal the figures were first laid out for; line 292, a publisher in a column-width remark) |
| `results/COLUMNS.md` | 4e03ac766aa0c2c4669833bb831589ad | 3e1c0167a3a8b4e55399e52f59a0cc70 | the description of the index and of the column `where` |
| `results/printed_values_index.csv` | 16b832ad3c310545e309286d36b7005f | bababe83e27d1d5343851ef16e828703 | column `where` only (the places of each printed number in the article); columns 1 to 8 and the row order unchanged |

## After 1.0.0 (GitHub only; not a new release)

- 4 December 2026: `README.md` and `CITATION.cff` give the Zenodo DOI of version 1.0.0 (10.5281/zenodo.24815266) and the concept DOI
  of all versions (10.5281/zenodo.24815265); `MD5SUMS` gives the md5 of the three edited files. The Zenodo archive of version
  1.0.0 is unchanged; its copies of these files still say that the DOI was to be assigned.
- 10 December 2026: `README.md`, `CITATION.cff` and `.zenodo.json` give the article's status, submitted for
  publication, and its title of that day. `MD5SUMS` was not updated, so `md5sum -c MD5SUMS` reported these three
  files until version 1.1.0.

## 1.0.0 (4 December 2026)

First release, made for the article as submitted for publication on 4 December 2026.

### How the files were assembled

- **Copies.** Every file is a byte-identical copy of the authors' working file, apart from the exceptions listed
  below. The relative path is unchanged. Files from the authors' result archive (`/root/sulfa-nlo-archive/<x>` in
  `results/summary.csv`) are under `archive/<x>`. `MD5SUMS` gives the md5 of every file as shipped.
- **Compression.** The optic spectrum tables (`*-linopt.out`, `*-ChiTotRe.out`, `*-ChiTotIm.out`) and the anaddb
  netCDF files of the runs behind printed numbers ship xz-compressed (`<name>.xz`), which keeps the dataset small.
  `XZ_ORIGINAL_MD5SUMS` gives the md5 of each original file. `tools/restore.sh` decompresses them in place and checks
  those md5 values. After that, the paths and md5 values given in `results/summary.csv` match.
- **Generated files** (new in this dataset, not copies):
  - `structures/relaxed/*`, written by `tools/export_structures.py` from the relaxation outputs in
    `results/stage1/` and the ABINIT inputs in `systems/`;
  - `results/printed_values_index.csv`, which maps each number printed in the article to its line of
    `results/summary.csv`. It holds no manuscript text.
- **New documentation and tools:** `README.md`, `results/COLUMNS.md`, `THIRD_PARTY.md`, `CHANGES.md`, `LICENSE`,
  `LICENSE-CODE`, `CITATION.cff`, `.zenodo.json`, `.gitattributes`, `envs/figures_lock.txt`, `envs/figures/`,
  `tools/restore.sh`, `tools/fetch_cod_cifs.py`,
  `tools/get_pseudos.sh`, `tools/export_structures.py` and `structures/raw/md5sums_body.txt` (md5 of the COD CIFs the
  authors used, without the server-specific `#$` lines).
- **Third-party licence text:** `third_party/LICENSE-APACHE-2.0.txt`, the official Apache License 2.0 text, for the
  basis set file derived from the PySCF basis library (`d-aug-cc-pvdz.nw`; see `THIRD_PARTY.md`).
- **Duplicates kept at a second path.** A few files are shipped twice where a script reads them at both paths (for
  example `archive/r3_final/runs/SA_Cl/02_qe_electronic/bands_pp.out` and `results/stage2/SA_Cl/bands_pp.out`), and
  the main inputs of the cited run folders are in those folders even when a copy is also under `systems/`.
- **Files left out for licence reasons.** Three files generated by the ABINIT 10.8.3 build system carry ABINIT's
  GPL-3.0 notice and are not included. Their md5 values (also in `stage_d2/abinit1083/ref_msi/REF_MD5.txt`):
  - `stage_d2/abinit1083/ref_msi/m_build_info.F90`: `0148a7785d233dfc538346ae2a22ad33`;
  - `stage_d2/abinit1083/ref_msi/m_cppopts_dumper.F90`: `0392085b4debfa6b0438e7050a6bd7d7`;
  - `stage_d2/abinit1083/ref_msi/m_optim_dumper.F90`: `0d1691e7377e73640130323057351853`.
- **Scripts are not adapted.** The analysis, row-builder and figure scripts are the versions that produced the
  numbers. They keep their absolute paths and md5 pins. The only changes are the comment and text edits listed below,
  and the md5 pins of the files changed for publication: where a script pins the md5 of such a file, or of the first
  N lines of `results/summary.csv` (`SUMMARY_PIN`, `SUMMARY_MD5`; N = 624, 1099 or 1333), the pin now gives the public
  copy (kind "md5 pins updated to the public copies of changed files" below; for example the 1099-line pin
  `ee8449aa72250c9643583d74a4050959` became `e9da6ff2addd8b5ff142fc9621ddac94`). The check records written by the
  scripts (JSON and Markdown files) keep the original values. To run the scripts, see "Re-running the scripts" in
  `README.md`.
- **Files changed for publication.** Some notes and scripts referred to local scratch folders, internal notes, the
  authors' machine, user and network details, cloud cost estimates, or the way the working notes were produced. These
  passages were removed or replaced with neutral words, and a few Markdown formulas were escaped so that they do not
  render as links. The same applies to a few data files, in their notes only: cloud host names were shortened to the
  machine label, local scratch paths were replaced by `<scratch>`, and notes on machines not used for the published
  calculations were removed. This includes `results/summary.csv` (the note of line 65 only; original md5
  `d9f1326e9853fa295db738edc1b3f379`, public md5 `abfeb35d0500d9e3b774c942dfef7096`; no row number changes) and the
  `system_info.json` files (their environment notes). No number, setting or result was changed. Each changed file is
  listed below with its original and its public md5. A summary.csv row or a folder's own `MD5SUMS` list that refers to
  a changed file still gives the original md5.
- **Two formulas left unescaped.** Two formula lines still show as links on GitHub, because rows of
  `results/summary.csv` or a check script pin the md5 of their files: `[E_g^ABINIT − E_g^QE-US](k_opt)` in
  `validation/hse_nc_crosscheck/SA_NO3/RESULT.md` and `[E_g^QE-NC − E_g^QE-US](Γ)` in
  `validation/hse_nc_crosscheck/SA_SO4/RESULT.md`. They are formulas, not links, and the files are unchanged.

### Files changed for publication (115)

| file | original md5 | public md5 | change |
|---|---|---|---|
| `analysis/pyscf_cpks_validation_20261120/README.md` | 8da7310ca3430a5d4c2aa5f1edca8737 | 1300422f46738af9110613f6065dd778 | working-process wording x1 |
| `analysis/pyscf_prod_20261126/tests/results/pi_test_numpy_parts.txt` | ddf84edfea129b6c5c824eb7232882da | a85c004de582b13c9ca5c751dee7ec08 | local scratch path x13 |
| `analysis/pyscf_prod_20261126/tests/results/pi_test_numpy_parts_verifier_20261126.txt` | 2487c43883d53c7012ba4a22923fc1fe | 8827ee84155bf0ab9460353067fbd093 | local scratch path x13 |
| `analysis/s2_20261202/descriptors/VERIFY.md` | 6e5ee4b6e693b54bcfffed81c94f1c6e | c3be0d9f9df6cbfe17ba733b278371d1 | working-process wording x1 |
| `analysis/s2_20261202/descriptors/make_descriptor_rows.py` | 846efda47f6c9e80d3122d9d67513723 | 3cd06597e6ef037cc968819a26b5d4bc | md5 pins updated to the public copies of changed files x1 |
| `analysis/s2_20261202/lf/VERIFY.md` | 2ebc275e8768ccbc573d8097da0e8f06 | ea32ca57fdcad4891fa3d31dc11839ef | local scratch path x1; notes on machines not used for the published calculations removed x1; working-process wording x1 |
| `analysis/s2_20261202/lf/check_lf_rows.py` | aa2381a89d6ed7fb488ce3a9b39688dc | 52a921c1381192794b97aa39c0a59e51 | md5 pins updated to the public copies of changed files x1 |
| `analysis/s2_20261202/lf/make_lf_rows.py` | c25c2adf61d5aef139be67223d0b7311 | c964b3ee557897f7113f5d47a87bbe22 | md5 pins updated to the public copies of changed files x8 |
| `analysis/s2_20261202/linear/VERIFY.md` | 5ec0e0d2828df8b9d8100aeaa9113a22 | 4db612e4a1afd5cf9a8743bc0e2e06e3 | working-process wording x1 |
| `analysis/s2_20261202/linear/make_linear_rows.py` | 4a38455cfe10e2602221b7619f1d7180 | 59fca3c1692a4f1d48c9dd3796dfc963 | md5 pins updated to the public copies of changed files x6 |
| `analysis/s2_20261202/pdos/VERIFY.md` | 573af9be6a3cb87c7df249b7c804b06f | 71840e69e35ae8b73cd58232e71d8f0c | local scratch path x1; working-process wording x1 |
| `analysis/s2_20261202/pdos/make_pdos_rows.py` | 5bb800b8a35a69d7ef2b41bebc4ba7cc | 821b93858e113ddef9fb985e380ca731 | md5 pins updated to the public copies of changed files x1 |
| `analysis/s2_20261202/shg/fix_component_check.py` | 142f29ca6a4443f405db7b969c2215f3 | 5a5cd96cd50df398f732100e6b1cabbd | md5 pins updated to the public copies of changed files x1 |
| `analysis/s2_20261202/shg/make_rows.py` | 66f380b03d5ea96aef5a176d3d420aa9 | c1c91334960a1d13b75610f2607c482b | md5 pins updated to the public copies of changed files x1 |
| `analysis/s2_20261203/derived2/compute_derived2.py` | 90a59bd8fe86f31d9eb23bf8e6e09de3 | 8141793230baf527d288a64a2574714e | md5 pins updated to the public copies of changed files x1 |
| `analysis/s2_20261203/derived2/independent_check.py` | 97604ec636a04beb9abb46c5f4a24fb9 | 88129e482c949bd59e7c8e1e5f99c12a | md5 pins updated to the public copies of changed files x1 |
| `analysis/s2_20261203/derived2/make_rows.py` | 0895c9c0ee48b31d29a63450d2b12188 | aec88fc123ea46045128464cc74ec8f2 | md5 pins updated to the public copies of changed files x1 |
| `analysis/s2_20261203/derived3/compute_derived3.py` | 73b32b2ed020392ec6206df028865e9f | 09cfe87c857a6547162e48e5b69e0643 | md5 pins updated to the public copies of changed files x1 |
| `analysis/s2_20261203/derived3/independent_check.py` | dad97ed804debb15ce0f005172959219 | 2755b0ef6266e08bd9459227012d9568 | md5 pins updated to the public copies of changed files x1 |
| `analysis/s2_20261203/derived3/make_rows.py` | ecd6cb842cdd69bbaf9bbbb9b364788e | 813cd3c5998f86a07d71e72a3767e7b1 | md5 pins updated to the public copies of changed files x1 |
| `analysis/s2_20261203/inputs/check_input_rows.py` | 59c66262d8b5611f0598763ff6f89d15 | 93ff0ccd0ee2b178908077791fcc4c4c | md5 pins updated to the public copies of changed files x1 |
| `analysis/s2_20261203/inputs/make_input_rows.py` | 226764b3a7516631b27e2bd20ba0d581 | 6c4533180c69b8f5ea7c849c02acad82 | md5 pins updated to the public copies of changed files x2 |
| `analysis/s2_20261203/protocol/check_protocol_rows.py` | 06b35f8f330fa7bc2031f0e16c9c958e | c89a1134429e6422e0f1084169bfa270 | md5 pins updated to the public copies of changed files x1 |
| `analysis/s2_20261203/protocol/make_protocol_rows.py` | fe19a2a64c8f5c45fb7c203c61132a73 | 7af7df566e79eab012a23dfbf188329b | md5 pins updated to the public copies of changed files x1 |
| `analysis/s2_20261203/verify_derived2/frame_scan_check.py` | 6ef608791f3b5820ecdc00016f6fc31a | b4f26fe7a313c70aa3ba8dffcf2192fa | md5 pins updated to the public copies of changed files x1 |
| `analysis/s2_20261203/verify_derived2/verify_derived2.py` | f2273f3e974f3324666adbd6b5c237c5 | e660d462379a37939f754110bb797da8 | md5 pins updated to the public copies of changed files x1 |
| `analysis/s2_20261203/verify_derived3/verify_derived3.py` | a85977ed9ded6f08090fd24c0f83fbaf | 3bc54c3cc26634ae7527939c3843e95c | md5 pins updated to the public copies of changed files x1 |
| `analysis/s2_20261203/verify_figfix/verify_values.py` | 68e2b6803123001603eaee641cb73a8f | 2d403f8d57e56937acb412116b556733 | md5 pins updated to the public copies of changed files x2 |
| `analysis/s2_20261203/verify_inputs/verify_inputs.py` | 84eb79680e9ddb54485e1dffb66c88ae | 3e2c6cc419addc5f140b91c0602dfbe6 | md5 pins updated to the public copies of changed files x1 |
| `archive/skdt/s4/runs/conv/nb22/SA_ClO4/03_abinit_optics_D2/03_abinit_optics/run_meta_a2.txt` | af3eeecdbe760b4497c7eba6829483b9 | 2a87d6c66311fbbf076438a2df0758f0 | cloud host name x1 |
| `archive/skdt3/s10/predelete_20261201/boot_side/runner_journal.txt` | 7b236b272c678f7a3e6f2a0d8a2f569f | a0bf00a25cb6dc3f22320a4bba8f9bf9 | cloud host name x115 |
| `conv/README.md` | ab2f75af2183b44247d8c98d4b027898 | b6712c1721b161cbc729217f1e6e2837 | internal rules reference x2 |
| `conv/broad/KDP_c_midH/system_info.json` | 8b587c93e3d04a91a891ece86d1af38d | 56af26a5a548131f5412891e793611b9 | notes on machines not used for the published calculations removed x3 |
| `conv/ecut48/KDP_c_midH/system_info.json` | c693c84e7cd4eccc8506c01905111018 | 26ccc5005050963753e31a6e4a92ebe1 | notes on machines not used for the published calculations removed x3 |
| `conv/ecut48/SA_H2PO4/system_info.json` | 4d742cb1a407f513c3bdf76f3f66690c | e8b8d3a4c20be0ee56e463d0769e5065 | notes on machines not used for the published calculations removed x3 |
| `conv/ecut52/KDP_c_midH/system_info.json` | 99a6b6f3ad21ea38bb1979b7c8be1f4d | 383e2ba2e8b08a82a88c9d216048fa6d | notes on machines not used for the published calculations removed x3 |
| `conv/ecut52/SA_H2PO4/system_info.json` | 8177ed06a49d7ee8246905e75bd5a417 | c0bd5077ca9a2deec9914a97b2bb028a | notes on machines not used for the published calculations removed x3 |
| `conv/k45/KDP_c_midH/system_info.json` | 6dd35ebfe26497e8fc91ffcb75ad5d6d | e4500432fc8b22e1f6590d23acadb972 | notes on machines not used for the published calculations removed x3 |
| `conv/k45/SA_H2PO4/system_info.json` | 5e985aa27bf4bb366c4c39a313fc4290 | 2fd2434324a8002452083065dfbbb888 | notes on machines not used for the published calculations removed x3 |
| `conv/k60/KDP_c_midH/system_info.json` | 7e689030bb31f54c844ae9ab9e7e99b9 | 93122f6357a91376ad3037e855ec0347 | notes on machines not used for the published calculations removed x3 |
| `conv/nb11/KDP_c_midH/system_info.json` | bc151032344608eda86d7ed4e6e12c46 | e8d081fdadca8ee543f4b351fafc2b39 | notes on machines not used for the published calculations removed x3 |
| `conv/nb14/SA_H2PO4/system_info.json` | 1478430a10c8617216d8669272ab8d2b | d282f9c008db0a18ec86cc8a7dd8533e | notes on machines not used for the published calculations removed x3 |
| `conv/nb16/KDP_c_midH/system_info.json` | bd671bdc31cfd27a6fca065201052516 | d5fa3987a2823702a61363692b40f98f | notes on machines not used for the published calculations removed x3 |
| `conv/nscfstep3/KDP_a_Fdd2/system_info.json` | d87bb2b3bfd8e188f8afa346ce3dad21 | e2012d396239706c6d15103c22981ecc | notes on machines not used for the published calculations removed x3 |
| `envs/get_pseudos.sh` | bd648cc8148efb7b8f3643a811870e42 | fd87f348f04d34926ced34726a62614d | internal reference x1 |
| `envs/locks/versions.txt` | 6e1080d68bbd72c27e09a2cb43e84900 | 740e6942b147bfbd552ded8ca99c7d65 | cloud host name x1 |
| `paper/figures/VERIFY.md` | 5710b82ade1d421712777d743ebb008d | 3b82ccac3fbc517d455c3430a018e176 | working-process wording x1 |
| `paper/figures/VERIFY_round2.md` | e5c6af8807c23a378c209f73ab706939 | 5036c6a182973a8879c12e23404f3613 | working-process wording x1 |
| `paper/figures/scripts/figcommon.py` | 8dbf0e08d80aecd57be9cdc4b81b3aac | aaaeccd00dbf9d411b7ff1b8a0c6a2b1 | md5 pins updated to the public copies of changed files x1 |
| `paper/figures/scripts/make_kpath_rows.py` | 2a27d20543e2f7d48b70420c7c2ce5ad | 5a321d0394e9b3bd887f17119184bf34 | md5 pins updated to the public copies of changed files x7 |
| `paper/figures/scripts/make_traces.py` | 1d3db7972528dcd93f4b0afb976d527e | bb14a43e2d71cee679b945bc96778160 | md5 pins updated to the public copies of changed files x7 |
| `paper/figures/verify/rowlook.py` | 9931b75cdb94371514c36a3942236a07 | 22d1ab0fcd04281328e1bf48aad6042c | md5 pins updated to the public copies of changed files x1 |
| `paper/figures/verify/verify_figs.py` | b021786b60ff19abcbc36c82ff63577e | 7427dbe45fcb849ee22e8691c355fe27 | md5 pins updated to the public copies of changed files x1 |
| `reports/item36_20261129/c/c1_g7/evk_gsr_md5_check.txt` | 5253aed59bbab170eff87fb71bf3ce39 | 068645d0bfc59a10bf5984e99adf0959 | cloud host name x3 |
| `results/conv/nb11/system_info.json` | 458185f9340181e7891f399d9217e1f3 | 16eb45911ab0bd2607b539908e039310 | notes on machines not used for the published calculations removed x3 |
| `results/stage3/KDP_a_Fdd2/system_info.json` | aac572b66e938d8665a993a06f94f12c | a762d64a18def3ad7885c95b49c3e216 | notes on machines not used for the published calculations removed x3 |
| `results/stage3/KDP_b_ice/system_info.json` | fce60ef6a8c31ce5eebc28c8d7345976 | c701e19813c6a37fcb3f1406c6184967 | notes on machines not used for the published calculations removed x3 |
| `results/stage3/KDP_c_midH/system_info.json` | 58ba7845ec22f80bd9eb39a46bf932e2 | 63f367a8dcf6ea4fe7b7b26bb1c95b37 | notes on machines not used for the published calculations removed x3 |
| `results/stage3/SA_H2PO4/system_info.json` | 1f5cec286390a9ca10d0622eb9998368 | acfe9dabaf2fae4265fe1bcd3dfbc1ac | notes on machines not used for the published calculations removed x3 |
| `results/stage4/SA_H2PO4/b5_gamma/SA_H2PO4_partials_check.json` | dfb99f94e04e8681a4805cdb739e47d0 | b8d827be79e06667b0c5b3f969c711ea | cloud host name x15 |
| `results/stage5/SA_Cl/q2_parity_sciss0.json` | 800c8fd96726cf43f06ebb58d5d72ee5 | 5e524e49adedd54d5832c8b34d84b59f | local scratch path x3 |
| `results/stage5/SA_SO4/q2_parity_hse.json` | 9fe88c3f90f285975f673392d64b5946 | 0d4a75d54f0c5399ca28d3f12a8ad908 | local scratch path x8 |
| `results/stage5/SA_SO4/q2_parity_sciss0.json` | d72e33837fd47ac26b4f6200bd411b1d | 0ac46b047f8c6fe8048ac2a02f549a81 | local scratch path x8 |
| `results/summary.csv` | d9f1326e9853fa295db738edc1b3f379 | abfeb35d0500d9e3b774c942dfef7096 | notes on machines not used for the published calculations removed x1 |
| `scripts/gonogo_table.py` | d6168819e5f4e1fda08d78a51663c945 | 7378b3c023db69e0721c7d8c31f1ba62 | internal rules reference x5 |
| `systems/KDP_a_Fdd2/system_info.json` | d07be4c73d4b5b18074e6d85e5c68853 | 6a781aaa43daf9916e8f69f4b0380b85 | notes on machines not used for the published calculations removed x3 |
| `systems/KDP_b_ice/system_info.json` | 8dc5ac2b8b3cc772e4b57e47178188ad | 1b1b930633befca7d97003354899b746 | notes on machines not used for the published calculations removed x3 |
| `systems/KDP_c_midH/system_info.json` | f5a30427a821d36f36c380bb9709837f | fc38080b4d956d56d0679b7f5755b339 | notes on machines not used for the published calculations removed x3 |
| `systems/SA_Cl/system_info.json` | 191880362eb4a3fca685d6937015e7bf | 9fc712cc586955e76ba03db2928c08d0 | notes on machines not used for the published calculations removed x3 |
| `systems/SA_ClO4/system_info.json` | 8690097805b38bc0a8de85b864503f26 | e92069d0796999328947c5707c460150 | notes on machines not used for the published calculations removed x3 |
| `systems/SA_H2PO4/system_info.json` | 5a348b1fd9541b9f0501af59117357e8 | 872218ebd214a1652c82653ed9866bac | notes on machines not used for the published calculations removed x3 |
| `systems/SA_NO3/system_info.json` | e9ace0c35bb7410aef84c6655916c682 | 63a10d7933937f20395289163618626c | notes on machines not used for the published calculations removed x3 |
| `validation/b5_own_hw_20261124/README.md` | b2be7dd0461a6668d4431617796fe004 | 4e806591e51066e431ff1a80d1991319 | working-process wording x2; cloud cost note x2; user and host name x2 |
| `validation/b5_own_hw_20261124/rithpc_rebalance_20261126/README.md` | 439bdebb387d060197806f73cd0ec126 | 9598f624fef99df571a599e66a7d9a66 | working-process wording x3; cloud cost note x2; user and host name x1 |
| `validation/hse_nc_crosscheck/KDP_c_midH/RESULT.md` | a56c95f2a52aa0cdb5d89386e63226db | 457f96e20bd767438fb412b440cdf29e | internal rules reference x1 |
| `validation/hse_nc_crosscheck/SA_H2PO4/RESULT.md` | 8e3dd2be8e6797ca5a13f40900f655b5 | 9096188fcfa12de6fdf06dc58c1d6762 | working-process wording x1 |
| `validation/hse_nc_crosscheck/abinit_upf_vs_psp8/run_abinit_piserver.sh` | cf2e510d8a9d44b8c41ce2e03326e48f | 7bb79a50dae8bcb5db2c3db84f5056ed | working-process wording x1 |
| `validation/hse_nc_crosscheck/run_piserver.sh` | fe24059dcf42c879fb5e07d2b5bdddfe | d72bbbe3b640875c78608523b7d3c0d6 | working-process wording x1 |
| `validation/kdpb_expedge_s5/README.md` | a9521d44ebfcc3f721dc32318cef7805 | 70f54dfca99a5214319fe980e0b22a8c | cloud cost note x2 |
| `validation/lf_chi2_pilot/README.md` | bbe02eb684d1da24b49aeb1b305b7659 | cb43b379a1eca2f7d3627cb54ce6a205 | cloud cost note x3 |
| `validation/lf_chi2_pilot/RESULT_step1.md` | 843ebe6d8f048e1ac07c5b6e4bf7cd98 | 98cb0c2bbbbdb05942543f383ec3eb41 | cloud cost note x2 |
| `validation/lf_chi2_pilot/analyse_q3.py` | 4332acf51291c95c20460864b65f8969 | 9cf25b9ebb8dd0c796bd37b3d829cb88 | md5 pins updated to the public copies of changed files x2 |
| `validation/lf_chi2_pilot/apply_g4_mm2_step1.py` | 75fe04b2fdbe343f16c33162bf982247 | f38a68e2939f73c6b10b17105c29e6f8 | md5 pins updated to the public copies of changed files x1 |
| `validation/lf_chi2_pilot/ipa_piserver_20261124/README.md` | 376724e5bf6a02ba5840850b5a48315d | efa599d654d91c08386d27f693e70075 | internal rules reference x1; working-process wording x2; cloud cost note x1 |
| `validation/lf_chi2_pilot/ipa_piserver_20261124/RUN.md` | cdfe75c60484678a75bdaf5c8e55d3a9 | 47d336e1da9a53fa7702ec96bd959b16 | user and host name x1 |
| `validation/lf_chi2_pilot/ipa_piserver_20261124/tools/cmp_t1_arm.py` | e5645b977a15a01ab72e21a6675036ad | e2c3cfaef6142ae9dfa5f8421d56058d | user and host name x1 |
| `validation/msi_ph_lane/README.md` | b6d4fb91673f562a0169867edb842f6f | f71e5909f2915cd0de97c52fd15a1ccc | internal rules reference x1; Markdown rendering x1; user and host name x1 |
| `validation/optic1083/kdpb_expedge/VERIFY.md` | 01d9d20fb609164a45017dffbf8637cc | 4c4afc9f829da5cccca15078eae4296d | working-process wording x5 |
| `validation/optic1083/kdpb_expedge/checks/copy_check_s5/run_all.log` | 208ad42406c6342e3b05e92274b4132d | 64a9f25faaaba64bc90d9f7e59b81983 | cloud host name x1 |
| `validation/optic1083/s2_t2d/seg0/run_all.log` | 3bafacc3e6ed2e9b55d0aca31a080d72 | 8115901e985ae52f941f1a14908269be | cloud host name x1 |
| `validation/optic1083/s8_c2d/seg0/run_all.log` | 4957ec1e4dc0503f453e00c360bd6ccc | 40bfa9a49ad494d8e03eb402ddd5e685 | cloud host name x1 |
| `validation/optic_antiresonant/RESULT.md` | 86799d6fa2c2b71d4a95720d06c1d2a1 | bf3a3c85ffa530df1fdd0814e98d4ce5 | working-process wording x3 |
| `validation/optic_wfk_route/RESULT.md` | b826793a501d43ad267458238e33bb58 | b8a90da6f0c1875c0e446975f6fb5864 | cloud cost note x2 |
| `validation/optic_wfk_route/T1_KDP_a/make_inputs_out/system_info.json` | 74a8f6e42dc5da7671492c57f1001232 | 8ddd2417a2966a0966ff228a47a8d1bb | local scratch path x2 |
| `validation/ph_rescue_20261119/proof/T2_inputs/ns_inputs/inputs.json` | c9d542a7e646401d79d83fca4a625b68 | 91907528e34b7ee1ae8d60807af5e0ab | local scratch path x1 |
| `validation/ph_rescue_20261119/proof/T2_inputs/sym_inputs/inputs.json` | e165743bcd33b7dd20bd168e5136d297 | b453b5168d95877070dc0db023baea39 | local scratch path x1 |
| `validation/piserver_20261114/ANALYSIS_ENV.md` | 446f4e6690b18c08917fccec119f29d4 | 3e4668f855bdcccdabe9d6c43f3e06f8 | working-process wording x2; user and host name x2 |
| `validation/piserver_20261114/RESULT.md` | 7ab6e1feb996e765607f5eee1a832440 | 942306c2cc8d5bd94078f783d357ea0b | network address x1; working-process wording x2; user and host name x2 |
| `validation/q2_SA_Cl_rithpc_20261126/analysis_hse/add_emacro_hse.sh` | ef7c0830e66e9f16a6c324d3093e039d | 19dabe5cd80423f0ebe22e1a2a03d58e | user and host name x1 |
| `validation/q2_SA_Cl_rithpc_20261126/analysis_hse/run_lf_msi.sh` | bf45157dcea5fd9fe539ca3caced9dba | 6e3f6fa8296f50a99422585aecc06d42 | user and host name x2 |
| `validation/q2_SA_Cl_rithpc_20261126/analysis_sciss0/README.md` | f2e41fb2e9345f120b789c6a193538c1 | a1ae070931e1fe3c00d6b88e0e82dcb4 | working-process wording x1 |
| `validation/q2_SA_Cl_rithpc_20261126/make_q2_rithpc.py` | c6dde6fb4fe719a2cd401ee8dd9500c6 | 81093a741508a85fd7621c83c290e6a5 | user and host name x1 |
| `validation/q2_SA_SO4_rithpc_20261129/analysis_hse/README.md` | 986570ef106be927a196861605621559 | 376c1374745027bf710d2ea36af20473 | local scratch path x2; working-process wording x1 |
| `validation/q2_SA_SO4_rithpc_20261129/analysis_hse/add_emacro_hse.sh` | 5a15b813e6f6c04d0339f415d5f6ebe5 | 03cbada98ce271712aceac625211bc82 | user and host name x1 |
| `validation/q2_SA_SO4_rithpc_20261129/analysis_hse/run_lf_msi.sh` | 46444d06e04551f245815a2fbb908b6e | f3adc531ab320e2426a90d869c7983d1 | user and host name x2 |
| `validation/q2_SA_SO4_rithpc_20261129/analysis_sciss0/README.md` | b151e5c8d67053b41cbb2774d10429dc | 2f6c199a16dc78d27aa66f27e8311580 | local scratch path x2 |
| `validation/q2_SA_SO4_rithpc_20261129/analysis_sciss0/add_emacro_sciss0.sh` | f8d9cff552d1f6a31d46623584b61afc | 1ad6ae8a2e142adb83c0cd1638e660fc | user and host name x1 |
| `validation/q2_SA_SO4_rithpc_20261129/analysis_sciss0/run_lf_msi.sh` | b85b0ca5b32072cff5c1911e3a8f7d53 | c488fe6c043c9b83d79caee18b9b14ae | user and host name x2 |
| `validation/q2_SA_SO4_rithpc_20261129/make_q2_rithpc.py` | c8e124185ca9427f4815c23007073ccd | 46db14a9a51846986bc187afd3a1e399 | user and host name x1 |
| `validation/rit-hpc_20261125/RESULT.md` | 4c456f8a664606ac81b83d877b1468ea | 6c46c9685a3177ba1de9a4fff08f73cc | user and host name x2 |
| `validation/rit-hpc_20261125/setup_and_validate.sh` | 1d8de230d097704f63eb51d408ab65fa | 157eadeca9b1cc5005bc9c89743262fd | user and host name x2 |
| `validation/s7_ph_lane/b5_gamma/README.md` | aa122c5138b40bbc957e8fee4f809adc | 4f724a191b62b3552220ad60b72fb107 | cloud cost note x4 |
| `validation/v4/SA_SO4/balanced_k/README.md` | b69f840ccf41cb395cb3afa1335881a2 | 4dc1bc1b1c3aaaae21cbecb391b545b1 | cloud cost note x3 |
| `validation/v4/SA_SO4/msi_reruns_20261129/RESULT.md` | 491de8fa85e24d72a5e1f41d6b82271a | 0d35b25ef1830168a303771d1c6a6abf | working-process wording x1 |
| `validation/v4/V4_0a_kpt_distrb/restart_20261124/inputs/system_info.json` | 52f45303432c3923d3fade1095b02925 | 62b64a5ce4f9e0377c76b45c37c199e2 | local scratch path x3 |

### Files shipped xz-compressed (1225)

Listed with the md5 of the original bytes in `XZ_ORIGINAL_MD5SUMS`; `tools/restore.sh` restores them.
