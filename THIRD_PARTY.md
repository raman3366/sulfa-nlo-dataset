# Third-party material

The authors did not make the material listed here. It is cited, and some of it is not redistributed. Everything else
in this dataset is the authors' own work, under the licences given in `README.md`.

## Experimental crystal structures (not redistributed)

The calculations start from published crystal structures. `structures/expected_cells.csv` gives each reference, and
so does the table in `README.md`. The CIFs come from the Crystallography Open Database (COD,
https://www.crystallography.net). They are not included here. `tools/fetch_cod_cifs.py` downloads them by COD id
(from COD or a mirror) and compares them with the authors' copies: without the server-specific lines that start with
`#$` (`structures/raw/md5sums_body.txt`), and as whole files (`structures/raw/md5sums.txt`).

| COD id | system | note |
|---|---|---|
| 2226098 | SA_Cl | |
| 2237608 | SA_SO4 | |
| 1577091 | SA_NO3 | this COD entry is the structure deposited with the CCDC by Zhang et al. (2026) |
| 2239894 | SA_H2PO4 | CCDC 1016950 |
| 2238404 | SA_ClO4 | |
| 9010000 | KDP (proton-ordered model b, mid-H model c) | |
| 1008193 | KDP (proton-ordered model a) | |

The H-normalised starting coordinates of the five salts are included as `systems/<ID>/00_structure/<ID>_Hnorm_cell.xyz`.
They are the published atomic positions of the structure papers above, taken from the COD entries (for SA_H2PO4 the
CCDC deposition 1016950, through COD 2239894), in the calculation cell, with the X–H bonds set to neutron-normalised
lengths by `scripts/make_inputs.py`. The same coordinates are the starting geometry in the relaxation inputs
`systems/<ID>/01_qe_relax/*.in` and their archived copies. The raw CIFs and the H-normalised CIF copies are not
redistributed: `tools/fetch_cod_cifs.py` fetches the COD entries, and `scripts/make_inputs.py` regenerates the copies
from them. COD distributes its entries as public-domain data, and the structure papers are cited above. The relaxed
structures in `structures/relaxed/` and the KDP models in `structures/ordered/` are the authors' work. Each file names
its starting structure.

## Pseudopotentials (not redistributed)

| set | used for | source | files and md5 |
|---|---|---|---|
| SSSP 1.3 PBE efficiency | Quantum ESPRESSO (relaxations, bands, HSE06, phonons) | Materials Cloud Archive, record `rcyfm-68h65` (doi:10.24435/materialscloud:rz-77); each file keeps the licence of its original library | C.pbe-n-kjpaw_psl.1.0.0.UPF `5d2aebdfa2cae82b50a7e79e9516da0f`; H.pbe-rrkjus_psl.1.0.0.UPF `f52b6d4d1c606e5624b1dc7b2218f220`; K.pbe-spn-kjpaw_psl.1.0.0.UPF `7d58810084cac21f60fbe77ea2b688fd`; N.pbe-n-radius_5.UPF `16739722b17309cd8fe442a2ace49922`; O.pbe-n-kjpaw_psl.0.1.UPF `0234752ac141de4415c5fc33072bef88`; P.pbe-n-rrkjus_psl.1.0.0.UPF `8b930f418f0a4573dca56cd030ffe088`; cl_pbe_v1.4.uspp.F.UPF `fc6f6913ecf08c9257cb748ef0700058`; s_pbe_v1.4.uspp.F.UPF `88d86576ff6df21479756cfb9bdac1df` |
| PseudoDojo ONCVPSP-PBE-PDv0.4, standard (psp8) | ABINIT (optics, DFPT) | github.com/PseudoDojo/ONCVPSP-PBE-PDv0.4, commit 134d757178552b8228a43a848b0e53f232cdda84 | H `20698c48a21fe3532638b4d685fd1c8b`; C `8af239e6261c16367070328997070877`; N `01bdf84d59ae6bc236a02b05a98ec0f5`; O `abbcf0645b4a6d69360cd16bcad3e730`; P `35592df3bc13b6b759c1537803003316`; S `bfa270bf1631b0df1a1d98e9ab044d60`; Cl `a99ff832005f996c014846e25d8c3f0d`; K-sp `9b4846a554d2721f6419834272679039` |
| PseudoDojo ONCVPSP-PBE-PDv0.4, standard (UPF) | Quantum ESPRESSO norm-conserving HSE06 cross-check (`stage2_nc/`) | the same PseudoDojo release, UPF format | listed in `validation/hse_nc_crosscheck/pseudos/MD5SUMS_upf` (and `MD5SUMS_upf_gz`) |
| PseudoDojo ONCVPSP-LDA-PDv0.4, standard | ABINIT (static same-footing test of local fields in χ(2), folder `validation/lf_chi2_pilot/`, and LDA local-field rows) | github.com/PseudoDojo/ONCVPSP-LDA-PDv0.4, commit ed48f671d7866d3dddaf8ed1893e1b6c36dee54c | listed in `validation/lf_chi2_pilot/psp/*/MD5SUMS.txt` and `validation/lf_chi2_pilot/psp/*/SOURCE.txt` |
| PseudoDojo NC-SR v0.4 PW standard (ABINIT test copies) | AlP normalisation check | ABINIT test suite | `validation/optic_antiresonant/normalisation/psp/MD5SUMS.txt` |

`tools/get_pseudos.sh <folder>` downloads the two production sets (SSSP and PseudoDojo PBE) into a folder of your
choice and checks the md5 values above, file by file. `envs/get_pseudos.sh` is the script the authors ran; it writes
to `/data/pseudo` and checks the SSSP archive as a whole and the PseudoDojo files one by one.

## Basis sets

- `analysis/pyscf_prod_20261126/basis/d-aug-cc-pvdz.nw` (md5 `daeb3eae9687dd5f1e565b1ea566f95d`; the same file under
  `archive/msi/runs/pyscf_prod_20261126/`) is aug-cc-pVDZ (Dunning 1989, doi:10.1063/1.456153; Kendall, Dunning &
  Harrison 1992, doi:10.1063/1.462569; Woon & Dunning 1993, doi:10.1063/1.464303 for P, S and Cl). It was taken
  from the basis library of PySCF 2.14.0 (`pyscf/gto/basis/aug-cc-pvdz.dat`, md5 `f71ea5310cd1fb49342ec715ba1f8db8`,
  which gives the EMSL Basis Set Exchange as its source), with one even-tempered diffuse function added per angular
  momentum. Its header and `d-aug-cc-pvdz.nw.json` describe the construction, that is, the change made to the PySCF
  file. PySCF is distributed under the Apache License 2.0, which allows redistribution of derived files with a copy of
  the licence and the attribution notices of the work. The licence text is in `third_party/LICENSE-APACHE-2.0.txt`,
  and PySCF's attribution notice is reproduced at the end of this file
  ([PySCF: licence and attribution notice](#pyscf-licence-and-attribution-notice)).
- `analysis/pyscf_prod_20261126/basis/bse_ref/` (14 basis files, their metadata extract and `SOURCES.tsv`; the same set
  under `archive/msi/runs/pyscf_prod_20261126/basis/bse_ref/`) are reference copies downloaded from the Basis Set
  Exchange on 26 Nov 2026 (aug-cc-pVDZ, aug-cc-pV(D+d)Z and d-aug-cc-pVDZ, NWChem format), used to check the file
  above. `SOURCES.tsv` gives the URL and md5 of each. The Basis Set Exchange project, its data included, is released
  under the BSD 3-Clause licence (github.com/MolSSI-BSE/basis_set_exchange, `LICENSE` and `README.md`, checked on
  4 December 2026), which allows redistribution with the notice below. Please cite it as asked there: Pritchard, Altarawy,
  Didier, Gibson & Windus, J. Chem. Inf. Model. 59 (2019) 4814; Feller, J. Comput. Chem. 17 (1996) 1571; Schuchardt
  et al., J. Chem. Inf. Model. 47 (2007) 1045; and the original papers of each basis set (above; aug-cc-pV(D+d)Z:
  Dunning, Peterson & Wilson 2001, doi:10.1063/1.1367373; d-aug-cc-pVDZ: Woon & Dunning 1994,
  doi:10.1063/1.466439).

  Notice of the Basis Set Exchange (BSD 3-Clause), for the files in `bse_ref/`:

  ```text
  Copyright (c) 2020 The Molecular Sciences Software Institute, Virginia Tech

  Redistribution and use in source and binary forms, with or without
  modification, are permitted provided that the following conditions
  are met:

  1. Redistributions of source code must retain the above copyright
  notice, this list of conditions and the following disclaimer.

  2. Redistributions in binary form must reproduce the above copyright
  notice, this list of conditions and the following disclaimer in the
  documentation and/or other materials provided with the distribution.

  3. Neither the name of the copyright holder nor the names of its
  contributors may be used to endorse or promote products derived
  from this software without specific prior written permission.

  THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
  "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
  LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
  FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
  COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
  INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
  BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
  LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
  CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
  LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
  ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
  POSSIBILITY OF SUCH DAMAGE.
  ```

## Database entries

`validation/lf_chi2_pilot/source/nlodb_KDP_entries.json` holds the KDP entries of the database of second-harmonic
generation tensors from high-throughput density-functional perturbation theory (Trinquet, Naccarato, Brunin,
Petretto, Wirtz, Hautier & Rignanese, Sci. Data 11 (2024) 757, doi:10.1038/s41597-024-03590-9; Materials Cloud
Archive record 2024.87, doi:10.24435/materialscloud:w5-d6), copied unchanged from its `nlodb.json`. That record is
distributed under CC BY 4.0 (record page checked on 4 December 2026), which allows redistribution with attribution;
the entries keep that licence and the attribution given here.

`analysis/s2_20261203/derived3/lit_anchor.json` holds short quotations (two table captions, one table row and one
equation) from cited articles, read in their open preprints, as anchors of literature rows. Each quotation gives its
source.

## Software

- **Quantum ESPRESSO 7.5** (GPL-2.0), **ABINIT 10.0.3 and 10.8.3** (GPL-3.0) and **PySCF 2.14.0** (Apache-2.0) were
  used and are not included. Their outputs are included.
- `stage_d2/abinit1083/ref_msi/` holds the record of the ABINIT 10.8.3 build: `CMakeCache.txt`, link lines, the
  source record and md5 lists. Three source files generated by that build system carry ABINIT's GPL-3.0 notice and are
  not included: `m_build_info.F90` (md5 `0148a7785d233dfc538346ae2a22ad33`), `m_cppopts_dumper.F90`
  (`0392085b4debfa6b0438e7050a6bd7d7`) and `m_optim_dumper.F90` (`0d1691e7377e73640130323057351853`); the folder's
  `REF_MD5.txt` lists the same values. They are regenerated by building ABINIT 10.8.3 with the recorded settings.
- The validations used some Quantum ESPRESSO source excerpts and ABINIT test inputs and reference outputs (GPL). They
  are not included. The records here name the version, file and test instead.

## Literature

Some rows of `results/summary.csv` hold values reported by others: experimental data and other calculations. Each
row gives its citation. The publishers' texts and the authors' extraction notes are not included.

## PySCF: licence and attribution notice

For `analysis/pyscf_prod_20261126/basis/d-aug-cc-pvdz.nw` and its copy under
`archive/msi/runs/pyscf_prod_20261126/basis/` (see [Basis sets](#basis-sets)):
- **Licence:** Apache License 2.0, shipped as `third_party/LICENSE-APACHE-2.0.txt`. This is the official text from
  https://www.apache.org/licenses/LICENSE-2.0.txt (md5 `3b83ef96387f14655fc854ddc3c6bd57`, retrieved on 4 December
  2026). PySCF 2.14.0's `LICENSE` file (md5 `86d3f3a95c324c9479bd8986968f4327`) is the same text without its first,
  blank line.
- **Attribution notice:** the `NOTICE` file of PySCF 2.14.0 without its closing remarks on contact details,
  reproduced below.

Attribution notice (PySCF 2.14.0, `NOTICE`):

```text
Copyright 2014-2024 The PySCF Developers.
PySCF (www.pyscf.org) was developed by:

Qiming Sun
Sandeep Sharma (University of Colorado Boulder)
Alexander Sokolov (The Ohio State University)
George H. Booth (King's College London)
Wirawan Purwanto (William & Mary)
Sheng Guo (Caltech)
Sebastian Wouters (Ghent University)
Zhendong Li (Beijing Normal University)
Jun Yang (Hong Kong University)
Carlos Jimenez-Hoyos (Wesleyan University)
Junzi Liu (John Hopkins; University of Science and Technology Beijing)
Garnet Chan (Princeton University; Caltech)
Timothy Berkelbach (Princeton University; University of Chicago; CCQ)
James D. McClain (Princeton University; Caltech)
Nick Blunt (LBNL)
Elvira Sayfutyarova (Princeton University; Yale University)
Jan Hermann (MPI)
Peter Koval (Donostia International Physics Center)
Marc Barbry (CFM Materials Physics Center; Simbeyond)
Susi Lehtola (LBNL; University of Helsinki; MolSSI)
Paul J. Robinson (UCLA)
Narbe Mardirossian (Caltech)
Lucas Wagner (University of Illinois)
Mark J. Williamson (Cambridge University)
Boxiao Zheng (Princeton University)
Bastien Mussard (University of Colorado Boulder)
Kevin Koh (University of Notre dame)
Janus Juul Eriksen (Johannes Gutenberg University Mainz)
Li Chen (University of Illinois)
Junhao Li (Cornell University)
Vijay Gopal Chilkuri (LPCQ)
Zhihao Cui (Caltech)
Nikolay A. Bogdanov (MPI FKF Stuttgart)
Artem Pulkin (Caltech)
James E. T. Smith (CCQ, Flatiron Institute)
Chong Sun (Caltech)
Jason Yu (Caltech)
Shining Sun (Caltech)
Alec White (Caltech)
Bryan Lau (Columbia University)
Matthew R. Hermes (University of Chicago)
Yang Gao (Caltech)
Xiao Wang (CCQ)
Henry Schurkus (Caltech)
Jia Chen (University of Florida)
Henrik Larsson (Caltech)
Shiv Upadhyay (University of Pittsburgh)
Samragni Banerjee (The Ohio State University)
Matthew Treinish (IBM)
Xing Zhang (Caltech)
Tianyu Zhu (Caltech)
Lee-Ping Wang (UC Davis)
Kevin Gasperich (University of Pittsburgh)
Jesse Gorzinski (IBM)
Zhi Wang (University of Chicago)
Maximilian Scheurer (Ruprecht-Karls University)
Peng Bao (Chinese Academy of Sciences)
Peter Pinski (HQS Quantum Simulations)
Oliver Backhouse (King's College London)
Matthew Chan (Tencent America LLC)
Verena A. Neufeld (Columbia University)
Max Nusspickel (King's College London)
Abdelrahman Ahmed (The Ohio State University)
Terrence Stahl (The Ohio State University)
Hung Q. Pham (Columbia University)
Eric Hermes
Hongzhou Ye
Huanchen Zhai
Kevin Focke
Matthias Degroote
Muhammad Firmansyah Kasim
Simon Ewing
Yixiao Chen
Zhenyu Zhu
Shirong Wang
Xubo Wang
Kyle Bystrom
Minye Zhang
Yusuke Kimura
Unathi Koketso Skosana
Matthew R Hennefarth (University of Chicago)
Will Wheeler
Basil Ibrahim
Junjie Yang
Pablo del Mazo Sevillano
Allan Chain
Xin Xing
Seunghoon Lee
Chia-Nan Yeh
Chun-Yu Chow
odidev (from puresoftware)
Nike Dattani
Egor Trushin
Wanja Schulze
Till Hanke
Kevin J. Sung
Jonathan Edward Moussa
Xiaojie Wu
Pavel Pokhilko
Frédéric Chapoton
Daniel King
Jiachen Li
Felipe S. S. Schneider
Aniruddha Seal
Peter Reinholdt
Christopher Hillenbrand
scohenjanes5
Michal Krompiec
Victor Yu
James Serna (The Ohio State University)
Brian Zhao
Juan Jose Aucar
Ivan Chernyshov
kvkarandashev
Jonas Greiner
Steffen Thomas
Ethan Vo
Raehyun Kim
Sebastian Ehlert
Thijs Vogels
Andrew Jenkins
Al Nejati
Oskar Weser
Yuanheng Wang (ByteDance Seed)
Weitang Li
Sander Cohen-Janes
Yu Jin
Dayou Zhang
Kori Smyser
Nathan Gillispie
Ning-Yuan Chen
Chaoqun Zhang
Anton Rikus
Jonathon Vandezande
Jakub Lang
Erwan Privat
Emerson Hsieh
```
