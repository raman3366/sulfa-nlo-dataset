# ABINIT `optic` rerun from archived EVK/GSR files — KDP_a_Fdd2, 14 Nov 2026 (msi)

**Verdict: PASS.** `optic` run from the archived DDK `*_EVK.nc` files and the full-zone NSCF `*_GSR.nc` (no
wavefunction files) reproduces the production `optic_hse` run. Any further `optic` variant (a different scissor,
broadening or energy grid at the same `nband_sum`) can be computed from the archive without redoing the DFT and DDK
steps. This was the "one cheap test" that restart-plan item D5 set before the KDP experimental-edge variant.

## Inputs
- Reference: production `optic_hse` of KDP_a (snlo-v1, 1 Nov 2026, 16 MPI ranks, ABINIT 10.0.3), archived at
  `/root/sulfa-nlo-archive/v1_final/runs/KDP_a_Fdd2/03_abinit_optics/` (`optic_hse.in`, `optic_hse.log`,
  `optic_hse_*.out`, `optic_hse_OPTIC.nc`); the analysis is `results/stage3/KDP_a_Fdd2/production/`.
- Test: `optic_hse_evk.in` (md5 d9b52a64dbbe030a8fb0b242c9e86a03). It is the production `optic_hse.in` with only the
  four file names changed: `ddkfile_1..3 = 'ddk_{x,y,z}o_EVK.nc'` (instead of `ddk_?o_1WF49..51`) and
  `wfkfile = 'nscf_fullbzo_GSR.nc'` (instead of `nscf_fullbzo_WFK`). Same scissor 0.0680757 Ha, nband_sum 440,
  broadening 0.002 Ha, domega 0.0003 Ha, maxomega 0.40 Ha, 6 linear and 18 SHG components.
- Files from the same archive folder, md5 checked after the copy: `ddk_xo_EVK.nc` 1db17455…, `ddk_yo_EVK.nc`
  be86e50e…, `ddk_zo_EVK.nc` 07399e1a…, `nscf_fullbzo_GSR.nc` 15c0bbc2….
- Run: msi (own hardware, Intel i3-1115G4), `mpirun -n 2 optic optic_hse_evk.in`, ABINIT 10.0.3 from
  `envs/locks/abinit.lock.txt` (msi env identical to the lock, 56/56 packages). Log: `optic_hse_evk.log`.

## Results

| Check | Result |
|---|---|
| Text outputs (`*-linopt.out` ×6; `*-Chi{Abs,Im,ImDec,Re,ReDec,TotIm,TotRe}.out` ×18 components) | 132/132 byte-identical (`../cmp_optic.py`) |
| `optic_hse_OPTIC.nc`: all header, structure, k-point, eigenvalue, occupation and setting variables | identical (`ncdump`, variable by variable) |
| `OPTIC.nc` spectra (`linopt_epsilon`, `shg_inter2w/inter1w/intra2w/intra1w/intra1wS/chi2tot`) at full precision | max abs difference / max magnitude of the array: 1.3e-13, 5.1e-14, 8.4e-14, 5.3e-14, 6.7e-14, 6.2e-14, 1.7e-13 (`../cmp_nc.py` on `ncdump -p 17,17`) |
| Wall time | 4,161 s on 2 ranks (msi) vs 685 s on 16 ranks (v1) |

The spectra differ only at the 1e-13 level of the stored doubles: the k-point sums are reduced over 2 ranks
instead of 16, so the floating-point summation order changes. The printed outputs, from which every reported
d_ij, n and Δn is read, are byte-identical.

## Use
- KDP experimental-edge variants (`results/stage3/KDP_{a_Fdd2,c_midH}/expedge/`), run on msi from the archived
  files.
- The same route applies to any system whose `*_EVK.nc` and `nscf_fullbzo_GSR.nc` are archived. Memory: `optic`
  needed about 5 GB for KDP_a (3 × 0.82 GB EVK); KDP_b (3 × 1.9 GB) does not fit in msi's 7 GiB.
