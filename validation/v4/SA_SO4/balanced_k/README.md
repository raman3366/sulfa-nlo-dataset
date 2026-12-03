# Balanced k layout for the SA_SO4 IBZ NSCF (V4, 19 Nov 2026): ready, V4-0a PASS

**Why.** ABINIT 10.0.3 `distrb2` gives each rank a contiguous block of ceil(18/R) k. For any R from 9 to 16 that leaves
9 busy ranks, and the slowest carries two complex k (2.0 units). A `kpt_distrb` file in the run directory (one 0-based
rank per k) overrides the blocks. V4-0a (`../../V4_0a_kpt_distrb/RESULT.md`) passed: eigenvalues are bit-identical, the
WFK differs only in its date byte, and rank 0's log shows the mapped k. So the map changes speed only.

**The map** (`make_kpt_distrb.py`; inputs `stage_v4/nb6/SA_SO4/03_abinit_optics/nscf_ibz.abi`, md5 a18b555b, and the
msi dry runs `/root/sulfa-nlo-archive/msi/v4_dryrun/s6_dryrun_SA_SO4_20261118`; output `kpt_map_SA_SO4.md` and `.json`).
- npw per k comes from ABINIT's kpgsph sphere test. It equals ABINIT's own numbers: mpw 153,614; the s6 GS log, k 1–3 = 76,772 / 153,495 / 76,809; the wtk-averaged full-set npw 153,579.594; and 14/14 KDP_a lines of T1/V4-0a.
- The 10 complex k have 153,495–153,614 plane waves; the 8 k with istwfk > 1 store 76,764–76,822. Total 13.997 units, where a unit is the stored npw / mpw.
- Exact min-max partition: 2.0 units at 9 ranks, 1.5 at 10–13, **1.0 at 14–16**. A complex k cannot be split, so 1.0 is the floor. **14 ranks** reach it with the fewest ranks (less memory, 2 cores free).
- `kpt_distrb` = `10 0 10 1 2 3 11 4 11 12 5 12 6 7 8 13 9 13` (md5 e7957ec2). Ranks 0–9 each hold one complex k (rank 0, the master, holds k 2); ranks 10–13 hold the pairs (1,3), (7,9), (10,12), (16,18).
- Slowest rank 1.0000 vs 1.9998 for the default 9-rank layout: **NSCF wall × 0.500**. The RUNBOOK §4 item 2 hours 130 / 189 / 275 become **65 / 95 / 138 h** (k load only; the contention of 14 vs 9 busy cores shows in chunk 1).

**Memory** (per rank in `kpt_map_SA_SO4.md`).
- ABINIT's estimate is E(mkmem) = 833.442 + 4,708.437 × mkmem MiB. Today's 2-rank dry runs (`dryrun_msi_20261119.txt`) give 5,541.880 for one complex k and 10,250.316 for two istwfk > 1 k (mpw is counted per k).
- 14 ranks: **94.2 GiB** by ABINIT (default 9 ranks: 90.1), **127.1 GiB** at the RUNBOOK's ×1.35.
- Scaled by SA_Cl's NSCF on s3 now (`evidence_s3_SA_Cl_nscf_rss_20261119.txt`: steady RSS 1.018× estimate on complex-k ranks, 0.562× on istwfk > 1 ranks; VmHWM 1.406× on the master, 1.018× on the others): **steady 77.1, peak 97.9 GiB**.
- Against c2d-standard-32 (~126 GiB) plus the 64 GiB swapfile (RUNBOOK §4 item 3), it fits in RAM except at the uniform ×1.35 bound, where the swap is the backstop. The master's WFK-write peak is not measured yet: re-read s3's VmHWM after SA_Cl chunk 1 (~18:00 UTC 19 Nov, est.) and rerun the script. The map stays the same.

**Mechanism** (`make_nscf_job.py patch`; no shared generator changed). ABINIT tests `kpt_distrb` once per process, in
its cwd, and list-reads nkpt integers. A wrong length or rank count stops it (dry runs D3/D4). The patch edits the
`submit_system.py --dry-run` job in both `commands` and `restart_command`:
1. first line `trap 'rm -f kpt_distrb kpt_distrb.tmp' EXIT`;
2. before `$MPIRUN abinit`: NP must be 14 (exit 93), then the map is written as tmp + mv (exit 94 on failure);
3. right after it: `rm -f kpt_distrb`.

So the file exists only while an NSCF segment runs, and "NSCF job done" implies "no file". After a SIGKILL or power loss,
the next segment rewrites the file (or removes it, on DONE). `test_job_command.sh` runs the real command text with mocks:
4/4 PASS (START, DONE with a stale file, NP=9 → 93, SIGTERM to the group → file gone).

No later job runs ABINIT in `03_abinit_optics`. All 14 V4 jobs (`v4_sa_so4.py`) work in `/data/runs/v4/SA_SO4/run`
through symlinks and wait for the NSCF job; Q2 uses `05_abinit_dfpt_eps`; optic never reads the file. So they need no
guard. For any job ever started there, `make_nscf_job.py guard IN OUT` prepends a refusal (exit 95), and `check`
verifies the directory is clean before the submit.

**Commands** (after RUNBOOK §4 items 1–3: GS DONE, resize to c2d-standard-32, start, swapfile, run_all.sh). Pi:
`tools/vm_rsync.sh s6 push`. Then on s6, `cd ~/sulfa-nlo`:
1. `python3 vm/submit_system.py SA_SO4 --tag nb6 --systems-root stage_v4/nb6 --stage 3 --steps ab_nscf_ibz --assume-done ab_gs --after SA_SO4@nb6-ab_gs --cores 16 --ranks 14 --threads 1 --abinit-segment-h 0 --timeout-h 400 --dry-run > /data/runs/v4/SA_SO4/nscf_k14_dryrun.txt` (stderr: "would copy 0 new and replace 0"; `--after` = the current GS job id).
2. `python3 validation/v4/SA_SO4/balanced_k/make_nscf_job.py patch /data/runs/v4/SA_SO4/nscf_k14_dryrun.txt /data/runs/conv/nb6/SA_SO4/_jobs/SA_SO4@nb6-ab_nscf_ibz.json`. All lines must be `ok`; `cmp` with `jobs/SA_SO4@nb6-ab_nscf_ibz.json` here (md5 3961afce) should show no difference.
3. `bash validation/v4/SA_SO4/balanced_k/test_job_command.sh /data/runs/conv/nb6/SA_SO4/_jobs/SA_SO4@nb6-ab_nscf_ibz.json` → ALL PASS.
4. `python3 validation/v4/SA_SO4/balanced_k/make_nscf_job.py check /data/runs/conv/nb6/SA_SO4/_jobs/SA_SO4@nb6-ab_nscf_ibz.json` → CHECK_OK. It is read-only and includes `sulfa-queue validate`, GS DONE, the input md5s, swap and /data.
5. `sulfa-queue submit /data/runs/conv/nb6/SA_SO4/_jobs/SA_SO4@nb6-ab_nscf_ibz.json`

First checks: the file equals the map; the .abo shows mkmem 1; the seg0 log shows `initwf … kpt number= 2` only; 14 ranks
at about 5.5 GiB each; no `kpt_distrb` after each exit 75. Windows follow RUNBOOK §4 item 5 with the halved chunk; the
A3/V4-C submit (RUNBOOK §5) is unchanged.

**Plan B** (gcp-skdt-3 still at 12 vCPU on ~22 Nov). The map stays the same on any VM (14 ranks).
- **Prefer s4** (gcp-skdt-1, us-west1-a, on-demand) after SA_ClO4's option A (est. 20–24 Nov, gcp_vm.py note): 32 T2D cores, 125 GiB, a 63 GiB swapfile and 828 GB free (19 Nov).
- s3 (gcp-skdt-2, us-central1-a) is second: SA_Cl's V4 runs on its N2 cores (1.45–1.62× slower than C2D; T2D 1.06–1.7×), its swapfile is 47 GiB, and it has 381 GB free before SA_Cl's ~165 GB, while SA_SO4 needs ~310 GB.
- To move: the whole work copy `/data/runs/conv/nb6/SA_SO4` from s6 (us-central1-b, another cloud account): gso_WFK + gso_DEN 10.7 GB, gs.abo and the 81 inputs. Send it as one tar with mtimes kept, via R2 (the RUNBOOK §3 archive step), md5 both ends. Then run the commands without `--after` and with `--plan-b-no-gs-job` on patch and check.
- Resources (19 Nov ~03:35 UTC): the ~95 C2D-hours of the balanced NSCF, on slower T2D cores, alone exceed what gcp-skdt-1 had free then.
- **Recommendation:** keep SA_SO4 on gcp-skdt-3 and do not pre-stage a move. On 20 Nov, with the quota retry, request 36 vCPUs for gcp-skdt-3. Use s4 only if its resources allow it then.
