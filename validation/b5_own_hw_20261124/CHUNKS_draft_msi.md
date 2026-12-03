# B5 chunk table, msi (DRAFT: s7 patterns assumed) (est.; make_b5_ownhw.py)

Wall on msi (2 ranks) = s7 sizing (b5_gamma/sizing.json; SA_NO3 measured from its own s7 ph_eps_full) x time factor lo 1.93 / hi 2.23 / bound 2.6 (measured, KDP_b scf_ph.in (md5 a48c0fe6) pw.x msi 2 ranks (probe 18 Nov) vs s7 4 ranks: electrons per SCF iteration 20.88/10.84 s = 1.93, h_psi per call 0.3073/0.1378 s = 2.23; max = 2.23 x 1.165 (sustained-load margin for the laptop, not measured)). Low / high: low / high KDP mean irrep ratio; bound: the largest KDP irrep ratio for every irrep. Chunk target 24 h at the high estimate.

| Job | Irreps | Modes | eps | Est. wall (h) | Bound (h) | timeout_h |
|---|---|---|---|---|---|---|
| SA_NO3-b5_c01 | 1-16 + 0 | 16 | yes | 18.3-23.32 | 37.39 | 57 |
| SA_NO3-b5_c02 | 17-37 | 21 |  | 17.45-23.02 | 40.24 | 61 |
| SA_NO3-b5_c03 | 38-59 | 22 |  | 18.26-24.08 | 42.11 | 64 |
| SA_NO3-b5_c04 | 60-80 | 21 |  | 17.45-23.02 | 40.24 | 61 |
| SA_NO3-b5_c05 | 81-101 | 21 |  | 17.45-23.02 | 40.24 | 61 |
| SA_NO3-b5_c06 | 102-123 | 22 |  | 18.26-24.08 | 42.11 | 64 |
| SA_NO3-b5_c07 | 124-144 | 21 |  | 17.45-23.02 | 40.24 | 61 |
| **SA_NO3 chunks** | 1-144 | 144 | | **124.6-163.6** | **282.6** | |
| SA_ClO4-b5_c01 | 1-7 + 0 | 7 | yes | 18.94-23.44 | 34.64 | 52 |
| SA_ClO4-b5_c02 | 8-20 | 13 |  | 18.0-23.69 | 41.21 | 62 |
| SA_ClO4-b5_c03 | 21-33 | 13 |  | 18.0-23.69 | 41.21 | 62 |
| SA_ClO4-b5_c04 | 34-46 | 13 |  | 18.0-23.69 | 41.21 | 62 |
| SA_ClO4-b5_c05 | 47-58 | 13 |  | 18.0-23.69 | 41.21 | 62 |
| SA_ClO4-b5_c06 | 59-71 | 13 |  | 18.0-23.69 | 41.21 | 62 |
| SA_ClO4-b5_c07 | 72-84 | 13 |  | 18.0-23.69 | 41.21 | 62 |
| SA_ClO4-b5_c08 | 85-97 | 13 |  | 18.0-23.69 | 41.21 | 62 |
| SA_ClO4-b5_c09 | 98-110 | 13 |  | 18.0-23.69 | 41.21 | 62 |
| SA_ClO4-b5_c10 | 111-123 | 13 |  | 18.0-23.69 | 41.21 | 62 |
| SA_ClO4-b5_c11 | 124-136 | 13 |  | 18.0-23.69 | 41.21 | 62 |
| SA_ClO4-b5_c12 | 137-149 | 13 |  | 18.0-23.69 | 41.21 | 62 |
| **SA_ClO4 chunks** | 1-149 | 150 | | **216.9-284.0** | **487.9** | |
| **all on msi** | | | | **341.5-447.6** | **770.5** | |

Plus per system: phase A (scf + d3hess + setcheck, est. 1-1.5 h), the eps check (seconds), collect + dynmat (minutes).
