# B5 chunk table, piserver (DRAFT: s7 patterns assumed) (est.; make_b5_ownhw.py)

Wall on piserver (4 ranks) = s7 sizing (b5_gamma/sizing.json; SA_NO3 measured from its own s7 ph_eps_full) x time factor lo 2.5 / hi 3.5 / bound 4.5 (ESTIMATE (no same-input QE run on piserver): ABINIT optic per rank 2.0 x msi (optic1083/RESULT_piserver_arm64.md), msi core ~ s7 core (pw.x above), DGEMM 20.1 GFLOP/s on 4 cores (27 W stress test) for the ~35 % BLAS3 share of the s7 ph.x clock (calbec+s_psi+add_vuspsi); graphite ph.x 0.5 x msi is a small-cell upper bound). Low / high: low / high KDP mean irrep ratio; bound: the largest KDP irrep ratio for every irrep. Chunk target 24 h at the high estimate.

| Job | Irreps | Modes | eps | Est. wall (h) | Bound (h) | timeout_h |
|---|---|---|---|---|---|---|
| SA_H2PO4-b5_c01 | 1-4 + 0 | 4 | yes | 15.94-23.37 | 35.51 | 54 |
| SA_H2PO4-b5_c02 | 5-15 | 11 |  | 15.51-24.61 | 46.66 | 70 |
| SA_H2PO4-b5_c03 | 16-25 | 10 |  | 14.22-22.55 | 42.64 | 64 |
| SA_H2PO4-b5_c04 | 26-36 | 11 |  | 15.51-24.61 | 46.66 | 70 |
| SA_H2PO4-b5_c05 | 37-46 | 10 |  | 14.22-22.55 | 42.64 | 64 |
| SA_H2PO4-b5_c06 | 47-57 | 11 |  | 15.51-24.61 | 46.66 | 70 |
| SA_H2PO4-b5_c07 | 58-67 | 10 |  | 14.22-22.55 | 42.64 | 64 |
| SA_H2PO4-b5_c08 | 68-78 | 11 |  | 15.51-24.61 | 46.66 | 70 |
| SA_H2PO4-b5_c09 | 79-88 | 10 |  | 14.22-22.55 | 42.64 | 64 |
| SA_H2PO4-b5_c10 | 89-99 | 11 |  | 15.51-24.61 | 46.66 | 70 |
| SA_H2PO4-b5_c11 | 100-109 | 10 |  | 14.22-22.55 | 42.64 | 64 |
| SA_H2PO4-b5_c12 | 110-120 | 11 |  | 15.51-24.61 | 46.66 | 70 |
| SA_H2PO4-b5_c13 | 121-130 | 10 |  | 14.22-22.55 | 42.64 | 64 |
| SA_H2PO4-b5_c14 | 131-140 | 11 |  | 15.51-24.61 | 46.66 | 70 |
| SA_H2PO4-b5_c15 | 141-150 | 10 |  | 14.22-22.55 | 42.64 | 64 |
| SA_H2PO4-b5_c16 | 151-161 | 11 |  | 15.51-24.61 | 46.66 | 70 |
| **SA_H2PO4 chunks** | 1-161 | 162 | | **239.6-378.1** | **707.3** | |
| **all on piserver** | | | | **239.6-378.1** | **707.3** | |

Plus per system: phase A (scf + d3hess + setcheck, est. 1-1.5 h), the eps check (seconds), collect + dynmat (minutes).
