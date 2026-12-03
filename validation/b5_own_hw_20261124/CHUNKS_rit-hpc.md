# B5 chunk table, rit-hpc (est.; make_b5_ownhw.py)

Wall on rit-hpc (8 ranks) = s7 sizing (b5_gamma/sizing.json; SA_NO3 measured from its own s7 ph_eps_full) x time factor lo 0.45 / hi 0.53 / bound 0.8 (override --speed 0.45,0.53,0.80). Low / high: low / high KDP mean irrep ratio; bound: the largest KDP irrep ratio for every irrep. Chunk target 5.5 h at the high estimate.

| Job | Irreps | Modes | eps | Est. wall (h) | Bound (h) | timeout_h |
|---|---|---|---|---|---|---|
| SA_ClO4-b5_c01 | 1-6 + 0 | 6 | yes | 4.11-5.16 | 9.71 | 15 |
| SA_ClO4-b5_c02 | 7-18 | 12 |  | 3.89-5.22 | 11.73 | 18 |
| SA_ClO4-b5_c03 | 19-30 | 12 |  | 3.89-5.22 | 11.73 | 18 |
| SA_ClO4-b5_c04 | 31-42 | 12 |  | 3.89-5.22 | 11.73 | 18 |
| SA_ClO4-b5_c05 | 43-54 | 12 |  | 3.89-5.22 | 11.73 | 18 |
| SA_ClO4-b5_c06 | 55-65 | 12 |  | 3.89-5.22 | 11.73 | 18 |
| SA_ClO4-b5_c07 | 66-77 | 12 |  | 3.89-5.22 | 11.73 | 18 |
| SA_ClO4-b5_c08 | 78-89 | 12 |  | 3.89-5.22 | 11.73 | 18 |
| SA_ClO4-b5_c09 | 90-101 | 12 |  | 3.89-5.22 | 11.73 | 18 |
| SA_ClO4-b5_c10 | 102-113 | 12 |  | 3.89-5.22 | 11.73 | 18 |
| SA_ClO4-b5_c11 | 114-125 | 12 |  | 3.89-5.22 | 11.73 | 18 |
| SA_ClO4-b5_c12 | 126-137 | 12 |  | 3.89-5.22 | 11.73 | 18 |
| SA_ClO4-b5_c13 | 138-149 | 12 |  | 3.89-5.22 | 11.73 | 18 |
| **SA_ClO4 chunks** | 1-149 | 150 | | **50.8-67.8** | **150.5** | |
| **all on rit-hpc** | | | | **50.8-67.8** | **150.5** | |

Plus per system: phase A (scf + d3hess + setcheck, est. 1-1.5 h), the eps check (seconds), collect + dynmat (minutes).
