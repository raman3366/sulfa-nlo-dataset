# SA_Cl V4-C: NaN in three optic legs, and a 1e-10 Ha scissor guard (26 Nov 2026)

## What happened
- `V4-SA_Cl-cmp` on s3 failed at 18:42 UTC 25 Nov, 20 s in. `cmp_routes.cmp_optic` raised `ValueError: operands could not be broadcast together with shapes (0,) (3,)`, so no verdict was written.
- Cause of the crash: three of the five optic legs printed NaN at every frequency:
  - `optic_R`, `optic_A3prod_gsr` and `optic_A3prod_wfk` each have 15,984 of 15,996 `linopt_epsilon` values NaN in OPTIC.nc, and 47,952 NaN lines in the text files;
  - `optic_A3ref` and `optic_A1ref` are clean.
- The inputs are clean. No NaN is in any EVK (a3o, a3refo, a1refo, r_ddk), GSR (c1o, rnscfo, nscf_ibzo), eigenvalue, occupation or k-weight.

## Cause
ABINIT 10.0.3 `linopt` (`src/67_common/m_optic_tools.F90`, lines 400–432) has no guard here. Releases 10.4.7 and 10.8.3 have the same code.

```
e12 = e1-e2 -/+ sc ;  b12 = b11*renorm_factor*(1/(e12**2))
chi = chi + wtk*(occ(ist1)-occ(ist2)) * b12/(-e12_ep-w)
```

- If two bands are **bitwise equal** (e1 == e2) and sc = 0, then b12 = Inf, and (occ1−occ2) = 0 times Inf gives NaN. The NaN lands in every frequency.
- Ties in bands 1–408 (`degen_probe.py`, `pair_probe.py`):

  | file | k-point | bands | e (Ha) | occ |
  |---|---|---|---|---|
  | nscf_ibzo (production) | k9 (0.4, 0.5, 0) | 55 / 56 | −0.503539093922236 | 2 / 2 |
  | rnscfo (route R) | k9 (0, 0.5, 0) | 357 / 358 | 0.2995211647168913 | 0 / 0 |
  | c1o | none | | | |

- Both ties sit in the symmetry-enforced doublets on the zone boundary: at each of those k-points, 204 pairs agree to within 1e-10 Ha.
- Such pairs normally differ in the last bits. Their contribution is then exactly 0, because the two occupations are equal.
- The same thing caused the NaN linopt files of KDP_c_midH nb16 (`v1_final`, skipped on 31 Oct, 8028dc6). Only that run's SHG d36 is in summary.csv, and its ChiTot files are NaN-free.
- A scan of every `*-linopt.out` and `*ChiTot*.out` archived on the Pi found NaN nowhere else.

## Guard test (diagnostic tree `/data/runs/v4/SA_Cl_sc1e-10` on s3; original run/ and inputs/ untouched)
Set-up:
- The five optic inputs are identical except `scissor = 1.0E-10` Ha (`make_diag.sh`).
- 1e-10 is below tol8, so `pmat_renorm` returns at once. The only change is that e12 shifts by 1e-10 Ha.
- A tie therefore gives e12 = −sc ≠ 0, and its term is 0 × finite = 0.

Results:
- **NaN:** 0 in all five legs.
- **Effect on the legs that were already NaN-free (`guard_effect.py`):** A3ref and A1ref change by at most 9.38e-8 in ε, which is 1.23e-8 of max|ε| and at most 1.26e-8 per component. That is 80× below the V4-C linear limit of 1e-6.
- **V4-C with the same scripts and limits fixed on 14/17 Nov: PASS**
  1. Eigenvalues: C1 vs production 6.6e-14 Ha; R vs C1 5.4e-14 Ha.
  2. R star spread: 5.0e-14 Ha.
  3. FFT warning: none.
  4. EVK block norms, A3_ref vs R: 2.1e-8 (limit 1e-6).
  5. Optic, A3ref / A1ref / A3prod_gsr vs R: PASS (worst linear text 7.76e-7 against 1e-6; this is the 6-digit print rounding). Forbidden ε_23/13/12 ≤ 7.5e-27.
  6. A3_prod GSR = WFK: identical.

## Decision needed (Anantha)
The V4-C acceptance (RUNBOOK §5) was written for scissor-0 legs. Taken literally, the unguarded run is a FAIL, because NaN cannot be compared.

Recommendation:
1. Accept the guarded run as SA_Cl's V4-C verdict (PASS).
2. Use `scissor = 1.0E-10` Ha in every optic run that would otherwise have scissor 0 (SA_Cl's V4 legs, its band scan, and the msi 10.8.3 rerun check). Runs at the NC/HSE scissor already have sc > 0 and are unchanged.
3. Add a NaN check to the optic analysis, so that a tie stops the run at once instead of being skipped.

Records:
- Unguarded outputs: `/root/sulfa-nlo-archive/skdt2/s3/runs/v4/SA_Cl/`.
- Guarded outputs: `/root/sulfa-nlo-archive/skdt2/s3/runs/v4/SA_Cl_sc1e-10/`.

## Decision (Anantha, 26 Nov 2026 ~06:55 IST): "Use 1e-10 guard. Yes."
All three recommendations are adopted:
1. SA_Cl's V4-C verdict is the guarded run: **PASS** (`/root/sulfa-nlo-archive/skdt2/s3/runs/v4/SA_Cl_sc1e-10/cmp/V4C_VERDICT.{json,txt}`, md5 13788a14 / b4902b7d). The A3 production EVK may be used (RUNBOOK §5 item 5). The record is `validation/v4/SA_Cl/V4C_VERDICT.md`.
2. `scissor = 1.0E-10` Ha in every optic run that would otherwise have scissor 0, from now on: SA_Cl's msi 10.8.3 A3_prod rerun check (compared with the guarded VM leg `optic_A3prod_wfk`), any scissor-0 band-scan or variant leg, and SA_SO4's V4 legs. Runs at the NC/HSE scissor are unchanged.
3. Every optic analysis checks for NaN and stops on it.

Scissor-0 runs already finished, checked the same day: SA_ClO4 A8 `optic_hseUS_nbs1012` (wave 1) and `optic_pbe_nbs2024` (wave 2): 0 NaN lines in all 6 linopt and all ChiTot files of each set on s4 (26 Nov ~06:55 IST), so no rerun is needed. All other archived optic outputs on the Pi were scanned on 26 Nov (above).
