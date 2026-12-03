# SA_Cl V4-C verdict: PASS (guarded run, accepted by Anantha 26 Nov 2026)

- Verdict files: `/root/sulfa-nlo-archive/skdt2/s3/runs/v4/SA_Cl_sc1e-10/cmp/V4C_VERDICT.json` (md5 13788a1462ca3d48167dc9c18de0c190) and `V4C_VERDICT.txt` (b4902b7d7726225e5abd0f98144995db); original machine path s3:/data/runs/v4/SA_Cl_sc1e-10/cmp/.
- Run: the five optic legs with `scissor = 1.0E-10` Ha (below tol8: no pmat renormalization), everything else as the original V4 run (`diag_sc1e-10/make_diag.sh`). The unguarded run gave NaN in three legs from a bitwise band tie (`diag_sc1e-10/NAN_GUARD.md`).
- Guard effect on the two legs that were finite without it: ≤ 1.26e-8 relative per component (limit 1e-6).
- Acceptance (RUNBOOK §5, fixed 14/17 Nov, unchanged):
  1. eigenvalues C1 vs production 6.58e-14 Ha; R vs C1 5.43e-14 (direct) / 4.96e-14 (via symmetry); A1_ref vs C1 0 (limit 1e-10)
  2. R star spread 5.04e-14 Ha (limit 1e-10)
  3. FFT-mesh warning: none
  4. EVK block norms A3_ref vs R 2.13e-8 (limit 1e-6)
  5. linear optic A3ref / A1ref / A3prod_gsr vs R: worst 7.76e-7 (limit 1e-6; 6-digit print rounding); forbidden ε_23/13/12 ≤ 7.5e-27 of the largest
  6. A3_prod with the GSR = with the WFK: identical
- Decision: Anantha, 26 Nov 2026 ~06:55 IST, "Use 1e-10 guard. Yes." Consequence: the A3 production EVK is used for SA_Cl's optics; the msi 10.8.3 reruns follow (RUNBOOK §5 item 6, with the guard where the scissor is 0).
