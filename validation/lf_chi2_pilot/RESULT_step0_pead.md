# PLAN.md §6.5 LF χ(2) pilot, step 0: the PEAD chain (KDP mp-696752 reproduction), 18 Nov 2026

**Verdict so far: PASS for every DESIGN.md §5 item the PEAD chain can test.** The full-DFPT items wait for s5's
`LFC2-KDP0-fulldry` → `LFC2-KDP0-full` (queued behind the KDP_b DFPT ε∞ chain), so step 0 is not closed yet.
The acceptance is the one fixed in DESIGN.md §5 before any run, unchanged here.

## What ran

- `LFC2-KDP0-peaddry` on msi, 1 rank: the PEAD chain at 2³ and 3³ (× 2 shifts) plus the memory gate. It ended
  04:25:40 UTC 18 Nov. The gate predicted a 2.44 GB peak at 64 k; 1.15 × 2.44 is under the 4.5 GB limit, so it passed.
- `LFC2-KDP0-pead` on msi, 1 rank: the reproduction run at 4³ × 2 shifts (64 half-BZ k). It ran 04:25:50–09:56:28 UTC
  and the abinit wall time was 5:30:03 (DS1 SCF 10:02 min, DS2 NSCF 2:12 min, DS3 DDK 2:08:18, DS4 E-field 3:04:32,
  DS5 PEAD 4:56 min). Peak RSS was 2.39 GB, against 2.44 GB predicted by the gate. The design estimated 4–12 core-h and
  3–5 GB; it took 5.5 core-h.
- Code: ABINIT 10.0.3 (env `abinit`), `optdriver 5`, `usepead 1` (the default). LDA (`ixc` −1012), PseudoDojo NC-SR
  LDA v0.3 (md5 = the nlodb entry), ecut 44 Ha, nband 40 = nocc, no scissor.
- Convergence:
  - DS1: vres2 1.0e-19 < 1e-18 (19 steps).
  - DS3 DDK x/y/z: residual ≤ 1.0e-22.
  - DS4 E-field x/y/z: vres2 8.6e-14 / 8.6e-14 / 1.5e-13 < 1e-12.
  - Warnings were routine: the localisation-tensor note, m_vtorho k-point 1 and the m_hdr nband read.
- Analysis: `analyse_step0.py` (unchanged, md5 4621ed10) on the msi py env. `report_step0_pead.py` (new, md5 64e6d7aa)
  imports it unchanged and adds the k-series, the timings and the anaddb item. Output: `RESULT_step0_pead.json`
  (md5 fda93c6c).

## Numbers vs Trinquet et al. (nlodb.json mp-696752) and the §5 acceptance

Frame: x ∥ a_conv, y ∥ b_conv, z ∥ c_conv (DESIGN.md §3). The sign of d14/d36 depends on which of the two a axes is
x, so |d36| is compared. Here d14 = d36 = −0.5579 pm/V; the entry gives +0.5579 in its own frame.

| Item (§5) | This run (msi PEAD, 4³ × 2) | Reference | Deviation | Window | Verdict |
|---|---|---|---|---|---|
| \|d36\| (PEAD, DS5) | 0.557926408 pm/V | 0.5579263995 | +1.5e-8 rel. | ±3 % | PASS |
| ε∞ xx (= yy) | 2.4662520033 | 2.466252004 | −3.1e-10 rel. | ±1 % | PASS |
| ε∞ zz | 2.3357423254 | 2.335742329 | −1.7e-9 rel. | ±1 % | PASS |
| d14 = d36, d_ijk permutation-symmetric | spread 0.0 | — | — | ≤ 1e-4 rel. | PASS |
| forbidden d_ijk | 0.0 of the largest | ≤ 2e-11 in the entry | — | < 1e-4 | PASS |
| anaddb Voigt d14 / d36 vs abinit Cartesian d_ijk | −0.557926 / −0.557926 | — | 4.1e-7 (anaddb prints 6 decimals) | equal | PASS |

The reproduction is exact to the printed digits: d36 agrees to 1.5e-8 relative and ε∞ to ≤ 2e-9. That match is
consistent with Trinquet's database having used PEAD (ABINIT's default `usepead 1`), which the paper does not state
(DESIGN.md §2). This is my inference from the agreement, not a statement of theirs.

## Reported without a window (§5)

PEAD k-series on the same structure and settings (2³ and 3³ from `LFC2-KDP0-peaddry`):

| Mesh (× 2 shifts) | Half-BZ k | d36 (pm/V) | vs reference | ε∞ xx | ε∞ zz | abinit wall, peak RSS |
|---|---|---|---|---|---|---|
| 2³ | 8 | −0.534239 | −4.25 % | 2.464619 | 2.334474 | 0:41:41, 0.48 GB |
| 3³ | 27 | −0.551496 | −1.15 % | 2.466201 | 2.335697 | 2:20:36, 1.15 GB |
| 4³ | 64 | −0.557926 | +1.5e-8 rel. | 2.466252 | 2.335742 | 5:30:03, 2.39 GB |

- d36 changes by +3.23 % from 8 to 27 k and by +1.17 % from 27 to 64 k. ε∞ changes by only 2e-5 from 27 to 64 k.
- So the PEAD d36 is not k-converged to 1 % at the reference mesh. The reproduction is still like for like, because
  Trinquet's value is at the same mesh.
- The full-DFPT route (`usepead 0`) is expected to converge faster in k. Its series and the full − PEAD difference
  come from s5.

Still to come from s5 (`LFC2-KDP0-fulldry` → `LFC2-KDP0-full`, 4 ranks):
- full-DFPT d36 and full − PEAD on the same 4³ mesh;
- the full-DFPT 2³/3³/4³ series;
- s5 DS8 (PEAD) against this msi PEAD run (expected equal to ~1e-6).

## Files

- Archive: `/root/sulfa-nlo-archive/msi/validation/lf_chi2_pilot/pead`. It holds 40 files: dfpt/ and ddb/ without
  WFK, 1WF, DEN or POT, plus `_queue/LFC2-KDP0-pead`. MD5SUMS md5 a571779b, equal to the msi-side MD5SUMS.vm.
- Archive: `.../lf_chi2_pilot/peaddry`, 81 files (the k-series and gate runs). MD5SUMS md5 44b7f78b, equal to MD5SUMS.vm.
- The msi run folders (`/data/runs/validation/lf_chi2_pilot/{pead,peaddry}`) still hold the wavefunctions: 5.2 GB in
  pead/dfpt. Nothing was deleted.
