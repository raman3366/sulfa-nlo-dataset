# SA_Cl NC Γ-HSE06 on piserver (16 GB, 2 ranks): estimate only, not run (15 Nov 2026)

**Verdict: it does not fit.** The peak memory is ≈ 25 GB at 90 Ry (≈ 23 GB at 80 Ry). piserver has 16 GB
(14.8 GB free). The 16 GB swap would hold the per-build temporaries, which are touched for every band pair, so it
would page through every 6 h build. If it fitted, the run would take ≈ 41–44 h (90 Ry) or ≈ 39–41 h (80 Ry) on 2
ranks. SA_SO4 (~1.1× SA_Cl, efficiencies.md) does not fit either. Neither 1 rank nor 2 ranks fits: the large arrays
are split over the ranks, so the total stays about the same.

Source: `estimate_nc_hse.py` → `estimate_SA_Cl.json`. It scales the measured SA_H2PO4 NC run
(`SA_H2PO4/RESULT.md`: 792 s per ACE build, 704 s of SCF, peak 1,418 MiB per rank on 2 ranks) to the SA_Cl input
`systems/SA_Cl/02_qe_electronic/hse_gap.in`: 168 atoms, Γ, nbnd 288, 544 valence electrons with these UPFs (the same
as with SSSP, so nbnd stays at 288). The NC input would come from
`make_nc_input.py --ref systems/SA_Cl/02_qe_electronic/hse_gap.in`. It would keep that input's `max_seconds 1800`, so
a checkpoint is written after every build.

| | SA_H2PO4 (measured, 90 Ry) | SA_Cl 80 Ry (est.) | SA_Cl 90 Ry (est.) |
|---|---|---|---|
| EXX/FFT grid (4 × ecutwfc) | 60×125×120 = 0.90 M | 90×90×360 = 2.92 M | 90×90×384 = 3.11 M |
| Pairs per build (nbnd × nocc) | 108 × 92 = 9,936 | 288 × 272 = 78,336 (×7.88) | same |
| One ACE build, 2 piserver ranks | 792 s | 6.1 h | 6.5 h |
| 6 builds + SCF parts | 1 h 31 m | 37 h + 2–5 h | 39 h + 2–5 h |
| Peak memory, total over ranks | 2.9 GB (model 1,431 MiB/rank; measured 1,418) | 23 GB | 25 GB |
| of which: vexx temporaries / EXX buffer / rest | 1.6 / 0.8 / 0.6 GB | 13.4 / 6.9 / 2.8 GB | 14.3 / 7.4 / 3.3 GB |

How the numbers are made:
- Build time = measured × (pairs ratio) × (N log N ratio of the EXX grid). 76 % of the SA_H2PO4 build is FFTs, and
  the rest scales the same way (pair densities).
- SCF parts = measured × 9.8 (h_psi ~ nbnd × npw log) up to × 24.5 (subspace and ACE application ~ nbnd² × npw).
- Grids: QE's rule, including the symmetry factor from fractional translations (SA_Cl: 6 of 8 operations have one,
  so every axis is even). The rule reproduces all 9 printed grids of SA_H2PO4, KDP_c and SA_Cl at 280–560 Ry
  (`check_grids`).
- Memory per rank = 100 MB baseline + persistent arrays + EXX buffer (~nbnd/2 grid arrays) + vexx temporaries (one
  complex local-grid array per band; in SA_H2PO4 this is exactly the 742 MiB jump at the first build). The persistent
  arrays come from QE's own "Dynamical RAM" lines of the SA_H2PO4 run, scaled by npw × nbnd, by npw × number of
  projectors (1,368 vs 466) and by grid.

What would make SA_Cl/SA_SO4 NC-HSE run (for the lead and Anantha; nothing here is tested):
- **A machine with ≥ 32 GB**, e.g. the skdt c2d-highmem-8 (64 GB). On x86 the FFTs are much faster. The same EXX grid
  and call count took 8.8 ms per FFT on 2 msi ranks against 61 ms on 2 piserver ranks (`SA_H2PO4/RESULT.md` §3). So
  the piserver build time should shrink several-fold on c2d cores. This agrees in order of magnitude with the plan's
  "~1–2 h per step on 8 cores" (not measured here).
- `ecutfock` < 4 × ecutwfc. QE accepts it for NC, unlike US/PAW. It cuts the two large terms in proportion to the
  grid size, e.g. ecutfock 180 Ry ≈ ×0.35 → ~11 GB in total. It is **not** quality-neutral: it needs a Δ_HSE test on
  SA_H2PO4 (~1.5 h per run on piserver) and Anantha's approval.
- A smaller nbnd or `n_proj` cuts the temporaries by ≤ 5 % (efficiencies.md N3). Not enough.
- At 90 Ry the cutoff is validated here. 80 Ry would save ~7 % time and memory. It is converged for the PBE gap
  (−0.0001 eV), but Δ_HSE at 80 Ry is not tested.
