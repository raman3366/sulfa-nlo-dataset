# psp8 vs UPF in the same code (ABINIT 10.0.3, piserver), 15 Nov 2026

**Verdict: the UPF files give the same band structure as the psp8 files.** Same input, same code, only the
pseudopotential file format changed (psp8 → UPF, `../PSEUDOS.md`):
- Γ gap of SA_H2PO4: 4.233421 → 4.233423 eV (Δ 1.6e-6 eV);
- KDP_c gap (2×2×2 grid): 5.784014 → 5.784006 eV (Δ −7.4e-6 eV);
- every occupied and low empty eigenvalue agrees to ≤ 1.5e-5 eV.

The total energy shifts by a constant (−5.7e-5 Ha in KDP_c, −5.2e-4 Ha in SA_H2PO4). ABINIT reads the UPF's longer
radial grid and its local-potential tail, the psp8's analytic tail (an inference; not checked in the source). The shift
is common to all states and does not move gaps.

## Inputs and runs

- Inputs made by script from the production ABINIT ground-state inputs; no coordinate was touched (`diff` against
  the source shows only these lines):
  - `kdpc_{psp8,upf}.abi` from `systems/KDP_c_midH/03_abinit_optics/gs.abi`: ngkpt 6×6×6 → 2×2×2;
  - `sah2po4_gamma_{psp8,upf}.abi` from `systems/SA_H2PO4/03_abinit_optics/gs.abi`: ngkpt 7×3×3 → 1×1×1;
  - both: outdata_prefix, prtden 0, prtwf 0, and pp_dirpath/pseudos
    (`/data/pseudo/dojo_nc_pbe_standard` psp8 vs `/data/pseudo/dojo_nc_pbe_standard_upf` UPF).
- Kept: ecut 42 Ha, ixc 11, tolvrs 1e-18, nband (48 / 100), structure.
- ABINIT warns "Pseudopotential file pspxc: -101130, not equal to input ixc: 11" for the UPF runs. −101130 is libxc
  PBE, the same functional as ixc 11, and the input ixc 11 is used in both runs.
- The SA_H2PO4 geometry is identical to the QE Γ-HSE input: cell and crystal coordinates differ by 0.0 (checked by
  script against `../../hse_gamma_tricks/SA_H2PO4/hse_gap_gamma.in`).
- piserver, 2 MPICH ranks on cores 2–3 (`run_abinit_piserver.sh`, tmux `d1-chain1`), 15 Nov 05:11–05:56 UTC. Wall
  times: KDP_c 3 m 48 s / 3 m 34 s; SA_H2PO4 19 m 22 s / 18 m 14 s. Peak RSS per rank 0.21 / 0.40 GB.
  `get_throttled` 0x0 and no voltage events after every run.
- Eigenvalues: full double precision from the GSR files (`ncdump -p 9,17`), compared by `cmp_gsr_eig.py`:

| System | etotal psp8 / UPF (Ha) | max abs Δε, bands 1–nocc / to nocc+4 (eV) | Gap psp8 → UPF (eV) |
|---|---|---|---|
| KDP_c, 2×2×2 (4 k), nocc 40 | −209.0306530660 / −209.0307097964 | 9.9e-6 / 9.9e-6 | 5.784014 → 5.784006 |
| SA_H2PO4, Γ, nocc 92 | −361.2519460502 / −361.2524620009 | 1.4e-5 / 1.4e-5 | 4.233421 → 4.233423 |

Only the topmost band of KDP_c (band 48 of 48, not converged by tolvrs) differs more, by up to 0.03 eV
(`kdpc_out/*_EIG`).

## QE vs ABINIT with the same potentials (bonus for the scissor)

The SA_H2PO4 PBE Γ gap is 4.2334 eV in ABINIT (psp8, 42 Ha) and 4.2334 eV in QE (UPF, 90 Ry; `../SA_H2PO4/pbe_nc_e90.out`,
HOMO 0.9076, LUMO 5.1410). With one potential set, the QE–ABINIT PBE term of the scissor is 0.0000 eV at Γ. With SSSP
in QE it was a separate correction (e.g. KDP_c −0.0288 eV, results/summary.csv).

Files: inputs, `.abo`, `.log`, `.err`, per-rank `.time.r0/r1`, `power_*`, `runner.log`; `kdpc_out/` and
`sah2po4_out/` (EIG text and GSR eigenvalue dumps). The GSR/OUT netCDF files stay on piserver
(`/data/runs/validation/hse_nc_crosscheck/abinit_upf_vs_psp8/`).
