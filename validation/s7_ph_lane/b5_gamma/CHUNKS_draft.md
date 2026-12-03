# B5 chunk table (DRAFT) (est.; made by make_b5_jobs.py from sizing.json)

Wall estimates on s7 (4 ranks): low / high use the low / high KDP mean irrep ratio, the bound uses the largest KDP irrep ratio for every irrep (SA_NO3 x 1.2 more while it is scaled, not measured).

| Job | Irreps | Modes | eps | Est. wall (h) | Bound (h) | timeout_h |
|---|---|---|---|---|---|---|
| SA_NO3-b5_c01 | 1-13 + 0 | 13 | yes | 7.36-8.03 | 12.3 | 19 |
| SA_NO3-b5_c02 | 14-31 | 18 |  | 6.68-7.61 | 13.52 | 21 |
| SA_NO3-b5_c03 | 32-50 | 19 |  | 7.03-8.01 | 14.25 | 22 |
| SA_NO3-b5_c04 | 51-69 | 19 |  | 7.03-8.01 | 14.25 | 22 |
| SA_NO3-b5_c05 | 70-88 | 19 |  | 7.03-8.01 | 14.25 | 22 |
| SA_NO3-b5_c06 | 89-106 | 18 |  | 6.68-7.61 | 13.52 | 21 |
| SA_NO3-b5_c07 | 107-125 | 19 |  | 7.03-8.01 | 14.25 | 22 |
| SA_NO3-b5_c08 | 126-144 | 19 |  | 7.03-8.01 | 14.25 | 22 |
| **SA_NO3 chunks** | 1-144 | 144 | | **55.9-63.3** | **110.6** | |
| **all** | | | | **55.9-63.3** | **110.6** | |

collect + dynmat per system: minutes (KDP_c collect 4.8 s, 0.53 GB).
