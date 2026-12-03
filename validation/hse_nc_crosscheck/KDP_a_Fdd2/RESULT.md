# KDP_a_Fdd2, HSE06 with norm-conserving potentials on the production HSE k-set (D1 option b, plan P3, run on s1), 16 Nov 2026

**Result:** NC Δ_HSE = 7.5723 − 5.7614 = **1.8109 eV**, δ_NC −7e-5 eV (rounds to 0), **scissor_NC 1.8109 eV = 0.0665493 Ha**.
±300 meV variants: 0.0775741 / 0.0555246 Ha (`results/stage2/KDP_a_Fdd2/scissor_nc.json`, md5 fd09be47…).

## Run
- **Input:** `hse_nc_e90.in` (md5 82369876…, from piserver; `*.make.json`). It has the production HSE k-set (4×4×4, 36 k), nbnd 56 and
  NC-SR v0.4.1 at 90 Ry. The plan put P3 on piserver, but it was moved to s1 (PROGRESS 10:50 IST).
- **Job:** `KDP_a_Fdd2-nc_hse90` on snlo-s1, 4 ranks with `-nk 1`, 10:43–11:30 UTC (46 min 58 s wall). QE's RAM estimate was 2.57 GB per rank.
- **Gaps:** PBE 2.2385 / 7.9999 eV, gap 5.7614 (first SCF, band edges over the 36 k). HSE06 0.9625 / 8.5348 eV, gap 7.5723.
  The last dexx was 2.0e-10 Ry, with "EXX self-consistency reached" and JOB DONE.
- **Files:** all outputs are in this folder (`MD5SUMS`), identical to `/root/sulfa-nlo-archive/skdt/s1/runs/stage2_nc/KDP_a_Fdd2`.

## δ_NC
The ABINIT side is psp8, `results/stage2/KDP_a_Fdd2/nscf_ibzo_EIG`.
- **At Γ:** QE 5.7867 eV, ABINIT 5.786773 eV, δ −7.3e-5 eV. This is the value written to `scissor_nc.json`.
- **2×2×2 sub-grid** (the plan's check for KDP_a): `scissor.py --delta-kset sub2` stops on a count mismatch. QE lists 8
  representatives, keeping the four points of the (½,0,0)-type star separately; ABINIT lists 5 stars.
  - Compared by hand over the same 5 stars, the direct gaps are QE 5.7867 / 7.5621 / 7.7533 / 7.9444 / 8.2089 eV against
    ABINIT 5.78677 / 7.56232 / 7.75334 / 7.94436 / 8.20886 eV.
  - The band-edge gap is QE 5.76140 eV against ABINIT 5.76147 eV, δ −7e-5 eV, which also rounds to 0.
  - Both k-sets therefore give δ_NC = 0.

## Compared with US
The US scissor was 1.8524 eV, so NC − US is −0.0415 eV. This unblocks M6 (KDP_a hse and ±300 at the NC scissor).
