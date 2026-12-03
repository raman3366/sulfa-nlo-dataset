# B5 chunk table (est.; made by make_b5_jobs.py from sizing.json)

Wall estimates on s7 (4 ranks): low / high use the low / high KDP mean irrep ratio, the bound uses the largest KDP irrep ratio for every irrep (SA_NO3 x 1.2 more while it is scaled, not measured).

| Job | Irreps | Modes | eps | Est. wall (h) | Bound (h) | timeout_h |
|---|---|---|---|---|---|---|
| SA_H2PO4-b5_c01 | 1-6 + 0 | 6 | yes | 7.4-7.86 | 9.68 | 15 |
| SA_H2PO4-b5_c02 | 7-18 | 12 |  | 6.72-7.62 | 11.26 | 17 |
| SA_H2PO4-b5_c03 | 19-30 | 12 |  | 6.72-7.62 | 11.26 | 17 |
| SA_H2PO4-b5_c04 | 31-42 | 12 |  | 6.72-7.62 | 11.26 | 17 |
| SA_H2PO4-b5_c05 | 43-54 | 12 |  | 6.72-7.62 | 11.26 | 17 |
| SA_H2PO4-b5_c06 | 55-66 | 12 |  | 6.72-7.62 | 11.26 | 17 |
| SA_H2PO4-b5_c07 | 67-78 | 12 |  | 6.72-7.62 | 11.26 | 17 |
| SA_H2PO4-b5_c08 | 79-90 | 12 |  | 6.72-7.62 | 11.26 | 17 |
| SA_H2PO4-b5_c09 | 91-102 | 12 |  | 6.72-7.62 | 11.26 | 17 |
| SA_H2PO4-b5_c10 | 103-114 | 12 |  | 6.72-7.62 | 11.26 | 17 |
| SA_H2PO4-b5_c11 | 115-126 | 12 |  | 6.72-7.62 | 11.26 | 17 |
| SA_H2PO4-b5_c12 | 127-137 | 12 |  | 6.72-7.62 | 11.26 | 17 |
| SA_H2PO4-b5_c13 | 138-149 | 12 |  | 6.72-7.62 | 11.26 | 17 |
| SA_H2PO4-b5_c14 | 150-161 | 12 |  | 6.72-7.62 | 11.26 | 17 |
| **SA_H2PO4 chunks** | 1-161 | 162 | | **94.8-106.9** | **156.1** | |
| **all** | | | | **94.8-106.9** | **156.1** | |

collect + dynmat per system: minutes (KDP_c collect 4.8 s, 0.53 GB).
