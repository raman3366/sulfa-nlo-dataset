# Relaxed structures

Written by `tools/export_structures.py` from the Quantum ESPRESSO relaxation outputs in `results/stage1/` (last ionic step of each converged relaxation) and from the ABINIT inputs in `systems/<ID>/03_abinit_optics/gs.abi`.

- **Geometries of record:** `<ID>_relax_fixedcell.*` (PBE-D3(BJ), atomic positions relaxed in the fixed experimental cell). Every optics calculation of the article uses these geometries.
- `<ID>_relax_optb88.*`: optB88-vdW fixed-cell relaxations (functional cross-check, SA_Cl, SA_NO3, SA_ClO4).
- `<ID>_vc_relax.*`: PBE-D3(BJ) variable-cell relaxations (cross-check). The SA_Cl and SA_SO4 variable-cell runs did not converge and are not exported; their outputs stay in `results/stage1/`.
- `.cif`: P1 listing of the calculation cell. `.pw.in-coords`: pw.x `CELL_PARAMETERS` and `ATOMIC_POSITIONS` blocks. `.abinit-geometry.txt`: the ABINIT geometry block.
- Starting structures come from the original structure papers listed in each file header and in `structures/expected_cells.csv`. The experimental structures are not ours; the relaxed positions are.
- Space groups from spglib 2.8.0 (symprec 1e-3 A and 1e-2 A), cells in A and degrees, volume in A^3.

| ID | run | atoms | space group (1e-3) | space group (1e-2) | a | b | c | alpha | beta | gamma | volume | source | source md5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SA_Cl | relax_fixedcell | 168 | Pccn (56) | Pccn (56) | 7.4608 | 7.7278 | 31.6940 | 90.000 | 90.000 | 90.000 | 1827.336 | `results/stage1/SA_Cl/relax_fixedcell.out` | ba8fe6ad0b46280a4be52fb716b7e845 |
| SA_Cl | relax_optb88 | 168 | Pccn (56) | Pccn (56) | 7.4608 | 7.7278 | 31.6940 | 90.000 | 90.000 | 90.000 | 1827.336 | `results/stage1/SA_Cl/relax_optb88.out` | d3acad9ec2bccd75a6036a0429c4afac |
| SA_SO4 | relax_fixedcell | 180 | Pbcn (60) | Pbcn (60) | 9.6543 | 9.7591 | 18.5790 | 90.000 | 90.000 | 90.000 | 1750.462 | `results/stage1/SA_SO4/relax_fixedcell.out` | 9533fb95ba8398690195044e3db3a035 |
| SA_NO3 | relax_fixedcell | 48 | Cc (9) | Cc (9) | 8.1763 | 8.1763 | 8.6986 | 104.691 | 104.691 | 60.131 | 482.132 | `results/stage1/SA_NO3/relax_fixedcell.out` | 2ce0cff276a153c9cc63716217b55c57 |
| SA_NO3 | relax_optb88 | 48 | Cc (9) | Cc (9) | 8.1763 | 8.1763 | 8.6986 | 104.691 | 104.691 | 60.131 | 482.132 | `results/stage1/SA_NO3/relax_optb88.out` | 9eefe38ace0856710cbbb287b2002221 |
| SA_NO3 | vc_relax | 48 | Cc (9) | Cc (9) | 8.3010 | 8.3010 | 8.4508 | 103.292 | 103.292 | 58.297 | 477.949 | `results/stage1/SA_NO3/vc_relax.out` | 5de48823d1aa5f86c4ffa8a315338b48 |
| SA_H2PO4 | relax_fixedcell | 54 | Pc (7) | Pc (7) | 4.8041 | 10.8564 | 10.3862 | 90.000 | 101.067 | 90.000 | 531.621 | `results/stage1/SA_H2PO4/relax_fixedcell.out` | 1e45efc90714212d590ca2f01a9a420b |
| SA_H2PO4 | vc_relax | 54 | Pc (7) | Pc (7) | 4.7683 | 10.8500 | 10.3740 | 90.000 | 102.676 | 90.000 | 523.627 | `results/stage1/SA_H2PO4/vc_relax.out` | c96f6d799030525d220a26a5a38f3ab9 |
| SA_ClO4 | relax_fixedcell | 50 | P2_1 (4) | P2_1 (4) | 4.9158 | 10.5140 | 9.8140 | 90.000 | 93.716 | 90.000 | 506.167 | `results/stage1/SA_ClO4/relax_fixedcell.out` | d88d65da6f8533f81f751f27c0f37274 |
| SA_ClO4 | relax_optb88 | 50 | P2_1 (4) | P2_1 (4) | 4.9158 | 10.5140 | 9.8140 | 90.000 | 93.716 | 90.000 | 506.167 | `results/stage1/SA_ClO4/relax_optb88.out` | bcad4039cc75a4e4e725d44eeccc75ea |
| SA_ClO4 | vc_relax | 50 | P2_1 (4) | P2_1 (4) | 4.9105 | 10.4585 | 9.8061 | 90.000 | 94.385 | 90.000 | 502.136 | `results/stage1/SA_ClO4/vc_relax.out` | 43bd7e6d74e0e195b86769108f71435f |
| KDP_a_Fdd2 | relax_fixedcell | 16 | Fdd2 (43) | Fdd2 (43) | 6.2571 | 6.2947 | 7.4141 | 53.561 | 54.029 | 72.410 | 189.635 | `results/stage1/KDP_a_Fdd2/relax_fixedcell.out` | a1355eefa587be52e2cca4e0c3722f5c |
| KDP_a_Fdd2 | vc_relax | 16 | Fdd2 (43) | Fdd2 (43) | 6.3362 | 6.3038 | 7.4575 | 54.045 | 53.643 | 72.312 | 193.734 | `results/stage1/KDP_a_Fdd2/vc_relax.out` | 640ec292a21ac4cfcb9049ec3a248648 |
| KDP_b_ice | relax_fixedcell | 32 | P2_12_12_1 (19) | P2_12_12_1 (19) | 7.4521 | 7.4521 | 6.9740 | 90.000 | 90.000 | 90.000 | 387.293 | `results/stage1/KDP_b_ice/relax_fixedcell.out` | 5d299f952fbc83108a816f635a6d2ecf |
| KDP_b_ice | vc_relax | 32 | P2_12_12_1 (19) | P2_12_12_1 (19) | 7.4530 | 7.4588 | 6.9575 | 90.000 | 90.000 | 90.000 | 386.770 | `results/stage1/KDP_b_ice/vc_relax.out` | b7f6df851f9682ccf0e05341fcedb30e |
| KDP_c_midH | relax_fixedcell | 16 | I-42d (122) | I-42d (122) | 6.3187 | 6.3187 | 6.3187 | 107.731 | 107.731 | 113.011 | 193.646 | `results/stage1/KDP_c_midH/relax_fixedcell.out` | d6f86e1f67689cd3f0bba1b8e941e4bf |
| KDP_c_midH | vc_relax | 16 | I-42d (122) | I-42d (122) | 6.2899 | 6.2899 | 6.2899 | 107.823 | 107.823 | 112.821 | 191.072 | `results/stage1/KDP_c_midH/vc_relax.out` | 76b0f6056bd15472dd7441f146523cd7 |
