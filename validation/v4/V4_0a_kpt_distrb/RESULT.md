# V4-0a result: ABINIT 10.0.3 honours `kpt_distrb` and the results do not change — PASS

**Test** (reports/V4_PLAN_DRAFT_2026-11-17.md §4; `run_v4_0a.sh` here). We reran T1 KDP_a's `nscf_ibz` on msi with
2 ranks, ABINIT 10.0.3 (conda env `abinit`):
- inputs: T1's own `gso_DEN`/`gso_WFK` (symlinks) and a permuted, uneven map `1 0 1 1 0 1 1 0`, which gives rank 0 k 2, 5, 8 and rank 1 the other 5 k. The default block map would be `0 0 0 0 1 1 1 1`.
- run: 03:13:48 → 03:21:55 UTC, 19 Nov 2026, `end rc=0`. Work dir: `msi:/data/runs/validation/v4_0a_kpt_distrb`.
- reference: T1 (`msi:/data/runs/validation/optic_wfk_route/T1_KDP_a/run`, 15 Nov).

**Acceptance** (fixed before the run): the eigenvalues must equal T1's archived `nscf_ibzo_EIG.nc` to ≤ 1e-12 Ha, with the
same k list, a completed run and no ERROR/BUG line. There must also be evidence that the mapped distribution was used.
WFK byte equality is informational only.

**Comparison script.** `cmp_v4_0a.py` could not run on msi: its `py` env has no netCDF4 (`ModuleNotFoundError: No
module named 'netCDF4'`; no other msi env has it). The EIG.nc files are netCDF-4 (HDF5), so we used
`../SA_SO4/balanced_k/cmp_v4_0a_h5py.py`. It makes the same checks and has the same keys, reads the files with h5py and
adds the map evidence. Its full output is `../SA_SO4/balanced_k/v4_0a_cmp_h5py_20261119.json`.

| Check | V4-0a vs T1 | Pass? |
|---|---|---|
| max \|Δ eigenvalue\| (8 k × 108 bands) | **0.0 Ha**. Both `nscf_ibzo_EIG.nc` have md5 `929acb94cb43c91427d79d0a909378b4` | yes (≤ 1e-12) |
| max \|Δ kpt\| | 0.0 | yes |
| run completed | "Calculation completed."; last residm 9.998E-21, the same as T1 | yes |
| ERROR/BUG lines (log + abo) | 0. The 7 `--- !WARNING` blocks (m_hdr.F90 band-count notices) are the same as T1's | yes |
| map used: rank 0's k-points | log `initwf: disk file gives npw= … for kpt number=` and `wfconv: … for ikpt=`: **k 2, 5, 8** = the map's rank-0 set. T1 (default blocks): k 1, 2, 3, 4 | yes |
| map used: k per rank 0 | `.abo` header **mkmem 3** (T1: 4) | yes |
| WFK bytes (informational) | both 217,065,792 B. They differ in **1 byte**, at offset 33: the low byte of the header's date integer (20261115 mod 256 = 251 vs 20261119 mod 256 = 255). Apart from that, identical | — |
| wall / max RSS (informational) | 8:06.20 / 336,052 kB vs T1's 7:16.25 / 321,936 kB. The test map is deliberately uneven (5 k on rank 1) | — |

Two keys of the original script do not show the mapping:
- `rank0_log_kpts` is `[]`, because a 10.0.3 log has no `k pt #` lines;
- `log_mentions_kpt_distrb` is false, because ABINIT never names the file when it reads it.

The initwf/wfconv lines and mkmem show the mapping instead.

**Production build = source.** `../SA_SO4/balanced_k/dryrun_msi_20261119.txt` holds four 2-rank 10.0.3 dry runs of
SA_SO4's own `nscf_ibz.abi` (19 Nov). They show:
- the build reads the file for nkpt 18: rank 0 holding k 2 gives mkmem 1 and 5,541.880 MiB;
- a 14-rank map on 2 ranks stops with the `distrb2` ERROR "The number of processors mentioned in the kpt_distrb file must be lower or equal to the actual number of processors" (m_mpinfo.F90:2407);
- a 17-entry file ends in `Fortran runtime error: End of file` at m_mpinfo.F90:2373.

Both messages and the list-directed read are the same as the 10.8.3 `distrb2` source on msi.

**Verdict: PASS.** A `kpt_distrb` file changes which rank handles which k and nothing else: the eigenvalues are
bit-identical, and the WFK differs only in its date field. So the balanced layout for SA_SO4's IBZ NSCF
(`../SA_SO4/balanced_k/`) can be used. Not covered here: a restart chunk (`nscf_ibz_restart.abi` reading
`nscf_ibz_prev_WFK`) under a map. It runs the same `inwffil` read that this test passed through (`initwf` lines for
the mapped k), and an NSCF converges to tolwfr from any start. The first SA_SO4 restart chunk will show it in its log
(`initwf … kpt number=` for rank 0's k).
