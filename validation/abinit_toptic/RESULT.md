# ABINIT 10.0.3 optic validation (28 Oct 2026, snlo-r1, AMD EPYC 7B13, env lock envs/locks/abinit.lock.txt)

toptic_1 (GaAs; GS, NSCF IBZ, NSCF full BZ, 3 DDK with nstep 1 / nline 0 / prtwf 3) + toptic_2 (optic) from the
ABINIT test suite at tag 10.0.3, compared with tests/tutorespfn/Refs within the TEST_INFO tolerances:

| Output | Rows (ours vs ref) | Max abs diff | Points beyond tolerance |
|---|---|---|---|
| etotal (toptic_1) | — | 0 (-1.09889406E+01 Ha both) | — |
| linopt.out | 6993 vs 6993 | 0 | 0 |
| ChiTotRe.out | 999 vs 999 | 1e-6 | 0 (tol abs 7e-4, rel 7e-4) |
| ChiTotIm.out | 999 vs 999 | 1e-5 | 0 (tol abs 4e-4, rel 2e-4) |

Result: PASS. This also validates the DDK shortcut (nstep 1, nline 0, prtwf 3) used for production optic runs (PLAN.md 6.1).
Scripts: toptic_test.sh (run), toptic_cmp.py (comparison).
