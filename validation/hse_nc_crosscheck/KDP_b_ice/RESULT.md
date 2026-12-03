# KDP_b_ice, HSE06 with norm-conserving potentials on the production HSE k-set (D1 option b, plan S1-4), s1, 16 Nov 2026

**Result:** NC Δ_HSE = 7.4257 − 5.6768 = **1.7489 eV**, δ_NC +5.7e-5 eV (rounds to 0), **scissor_NC 1.7489 eV = 0.0642709 Ha**.
±300 meV variants: 0.0752957 / 0.0532461 Ha (`results/stage2/KDP_b_ice/scissor_nc.json`, md5 0fc2dfa5…).

## Run
- **Input:** `hse_nc_e90.in` (md5 b091f0d0…). It has the production HSE k-set (3×3×3, 8 k), nbnd 96 and NC-SR v0.4.1 at 90 Ry, with nqx 1 1 1.
- **Job:** `KDP_b_ice-nc_hse90_nk2` on snlo-s1, 4 ranks with `-nk 2`, 10:04–10:43 UTC (38 min 55 s wall).
  QE's RAM estimate was 4.04 GB per rank. The run used `-nk 2` because one pool per rank at `-nk 4` was estimated at
  60–80 GB, against 62 GB on s1 (PROGRESS 10:50 IST).
- **Gaps:** PBE 2.0751 / 7.7519 eV, gap 5.6768 (first SCF). HSE06 0.8251 / 8.2508 eV, gap 7.4257. The last dexx was
  9.0e-10 Ry, with "EXX self-consistency reached" and JOB DONE.
- **δ_NC at Γ** (plan §1): QE NC PBE 5.6954 eV against ABINIT psp8 5.695343 eV (`results/stage2/KDP_b_ice/nscf_ibzo_EIG`).
- **Files:** all outputs are in this folder (`MD5SUMS`), identical to `/root/sulfa-nlo-archive/skdt/s1/runs/stage2_nc/KDP_b_ice`.

## Compared with US
The US scissor was 1.7936 eV (Δ_HSE 1.8179, QE − ABINIT −0.0243). NC − US is −0.0447 eV, in line with KDP_c (−0.043 eV) and
KDP_a (−0.0415 eV). This unblocks P6/P7 (KDP_b hse and ±300 at the NC scissor).
