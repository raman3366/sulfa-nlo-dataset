# PLAN.md §6.5 LF χ(2) pilot: files and run book

Step 0 (KDP mp-696752 reproduction, PASS 19 Nov) is described in `DESIGN.md` and `RESULT_step0_full.json`. This file
covers **step 1, KDP_a part** (`DESIGN_step1.md`): R_LF(KDP_a) = d_DFPT / d_IPA,static, LDA on both sides, no scissor.
Prepared 20 Nov 2026 (~05:00 IST). Nothing here was run on a VM, submitted or committed, and no VM state was changed.

## Step 1 files (md5 in `MD5SUMS_step1`)

| File | What |
|---|---|
| `fetch_lda04.sh`, `check_lda04.py` | Fetch of PseudoDojo LDA v0.4 H, O, K-sp + standard.djson at ed48f67 (P.psp8 copied from the Pi), checks A–D, all fatal. Ran once, 20 Nov: `FETCH_LDA04 OK` |
| `psp/ONCVPSP-LDA-PDv0.4_ed48f67/` | H/O/P/K-sp.psp8, standard.djson, `MD5SUMS.txt`, `SOURCE.txt`; report `psp/CHECK_LDA04_ed48f67.json`; blob table `psp/BLOBS_ed48f67.txt` |
| `make_step1_inputs.py` | `inputs` (+ self-test), `selftest`, `jobs [--after ID]`. Writes `inputs_step1/`, `structure_check_step1.json`, `jobs_step1/` |
| `inputs_step1/` | DFPT: `step1_k3/k4/k6/k4_ec48.abi` + `mrgddb_*`/`anaddb_*` (full, pead). IPA: `ipa_gs/ipa_nscf_ibz/ipa_a1.abi`, `optic_ipa_nbs{440,330,220}.in`. `MD5SUMS.txt`, `INPUTS_DIFF.txt` |
| `step1.sh` | Job step wrapper: step.sh (7e74e8f7) + inputs-folder parameter + `optic` case + stale-memkill removal |
| `jobs_step1/s5/` | `LFC2-KDPa1-dry`, `-main`, `-ec48` (+ `ORDER.txt`; md5 in `jobs_step1/MD5SUMS`). The s3 IPA jobs are not written (placement deferred) |
| `stage_step1_s5.sh` | Pi → s5 staging, md5 both ends (`--list`, `--pi-only`, `--dry-run`) |
| `analyse_step1.py` | Gates G1–G11 and items R1–R8 → `RESULT_step1_KDPa.json`; runs on msi. `--selftest-parsers`, `--list-refs` |

## Submit sequence (s5)

**Order on s5 (strict FIFO, no backfill):** KDP_b phonon rescue (`KDP_b_ice-phr_b1` → b2 → collect → dynmat) →
KDP_b expedge group (`validation/kdpb_expedge_s5/`: `OPT1083CHK-s5`, then the e712 chain of 9 optic jobs at cores 4;
option C adds the e800 chain) → `LFC2-KDPa1-dry` → `LFC2-KDPa1-main` → `LFC2-KDPa1-ec48`. The dry job's
`depends_on` is the last e712 job, `AR1083-S5X-KDP_b_ice-e712-optic_expedge_shg312` (read from
`validation/kdpb_expedge_s5/jobs/e712/ORDER.txt`).

**Dead-man (lf1 verifier item 3).** s5 powers off 30 min after nothing is running or startable; a job waiting on a live
dependency counts, a 'blocked' one (dependency failed or not in the queue) does not. So submit this group **right after
the expedge group and before `KDP_b_ice-phr_dynmat` ends**, and only after the dependency job is in the queue.

From the Pi, repo root (`cd /root/workspace/R012_sulfa-nlo`):

```
# 0. Repo state (idempotent; ~10 s)
P=validation/lf_chi2_pilot; V=/root/.venvs/sulfa/bin/python
$V -I $P/make_step1_inputs.py inputs                  # SELFTEST PASS (9/9) ... wrote 26 inputs
$V -I $P/make_step1_inputs.py jobs                    # 3/3 OK; depends_on [...-e712-optic_expedge_shg312]
(cd $P && md5sum -c --quiet MD5SUMS_step1) && echo REPO_MD5_OK
python3 tools/gcp_vm.py status --slot s5              # RUNNING (window end ~21:28 UTC 21 Nov)

# 1. Stage Pi -> s5 (42 files, 0.9 MB; < 1 min): md5 on the Pi, rsync, md5sum -c on s5
$P/stage_step1_s5.sh --dry-run                         # STAGE_STEP1_S5_OK (s5 reachable, /data >= 60 GB free)
$P/stage_step1_s5.sh                                   # must end STAGE_STEP1_S5_OK

# 2. The dependency must already be queued (expedge group submitted first, per its README section 5)
python3 tools/gcp_vm.py --slot s5 ssh -- "sulfa-queue status | tail -30"
#    expect AR1083-S5X-KDP_b_ice-e712-optic_expedge_shg312 present (queued/submitted)

# 3. Submit (validate, then submit in ORDER.txt order)
Q='python3 /data/runs/validation/lf_chi2_pilot/tools/s5_queue.py submit /data/runs/validation/lf_chi2_pilot/jobs_step1/s5'
python3 tools/gcp_vm.py --slot s5 ssh -- "$Q"          # validate: 3/3 OK; dry run
python3 tools/gcp_vm.py --slot s5 ssh -- "$Q --yes"    # submitted 3 jobs: LFC2-KDPa1-dry ... LFC2-KDPa1-ec48
python3 tools/gcp_vm.py --slot s5 ssh -- "sulfa-queue status | tail -30"
#    expect the three LFC2-KDPa1-* jobs queued and waiting for their dependency, none 'blocked'
```

**If the expedge group is not submitted as A (e712):** change the dependency before submitting
(`make_step1_inputs.py jobs --after ID`, then rerun step 1 above, which re-copies the job files), or after submitting:
`python3 tools/gcp_vm.py --slot s5 ssh -- "python3 /data/runs/validation/lf_chi2_pilot/tools/s5_queue.py repoint LFC2-KDPa1-dry ID --yes"`
(dry run without `--yes`; works only while the dry job is still queued).
- Option B (e800 only): `ID = AR1083-S5X-KDP_b_ice-e800-optic_expedge_shg312`.
- Option C (both): keep e712. The e800 jobs were submitted earlier, so FIFO runs the whole e800 chain before the dry
  job anyway (+4.7 h).
- No expedge group: `ID = KDP_b_ice-phr_dynmat`.
- A dependency fails (`OPT1083CHK-s5` not PASS, or an optic job fails): the dry job turns 'blocked' and the queue goes
  idle, so the dead-man powers s5 off 30 min later. To run step 1 anyway, repoint at once to any `done` job
  (`KDP_b_ice-phr_dynmat`, or `LFC2-KDP0-full`).
- Not staged in time: `python3 tools/gcp_vm.py --slot s5 ssh -- "sulfa-queue hold --hours 2 --reason 'LFC2 step-1 staging'"`
  keeps the dead-man waiting, but a hold also stops new jobs from starting: set it only once the last queued job has
  started, and `sulfa-queue release` right after the submit.

**What each job does.** The first command checks the staged `step1.sh`, `mem_extrapolate.py` and both MD5SUMS files
against md5 values pinned in the job, then `md5sum -c` of the inputs and the psp folder (`STAGED_MD5_OK`). abinit runs
under `step1.sh` with `MEMLIMIT_KB=14000000` (SIGTERM above 14.0 GB summed RSS, exit 4). The dry job's last command is
the memory gate (`mem_extrapolate.py … 112 13.5`): exit 3 fails the job, main turns 'blocked' and never starts, and the
dead-man then powers s5 off.

**Estimated wall time on s5 (t2d-standard-4 on-demand; my scaling from step 0, ±30 %):**

| Job | k (half BZ) | Wall | Core-h | Peak RAM (summed) | Disk | Timeout |
|---|---|---|---|---|---|---|
| LFC2-KDPa1-dry (3³ + 4³, gate) | 14 + 36 | 2.5–5 h | 10–20 | ≤ 3.7 / ≤ 5.0 GB | ~12 GB | 8 h |
| LFC2-KDPa1-main (6³) | 112 | 6–11 h | 25–45 | 7.6–9.3 GB (gate ≤ 13.5 GB with ×1.15) | ~27 GB | 16 h |
| LFC2-KDPa1-ec48 (4³, 48 Ha, ngfft 108) | 36 | 2.5–4.5 h | 10–18 | ≤ ~7 GB | ~10.5 GB | 8 h |
| **Total** | | **11–20.5 h** | 45–80 | | ~50 GB | |

On gcp-skdt-2. Start after the rescue (~05–09 UTC 20 Nov) plus the expedge group (~5.0 h), i.e. ~10–14 UTC;
end ~21 UTC 20 Nov – 10:30 UTC 21 Nov (option C: up to ~15 UTC 21 Nov), inside s5's current window.

## Split of 20 Nov 2026: dry + ec48 on s2, main on s5 (supersedes the s5-only order above)

On 20 Nov the instruction was to keep the available machines busy. gcp-skdt-1 had 4 vCPU free (s4 32 of
36; Google will not raise CPUS_ALL_REGIONS above 36), so s2 (t2d-standard-4, now on-demand; same `/etc/sulfa-runner.json`
and same ABINIT 10.0.3 abinit/mrgddb/anaddb md5 as s5) takes `LFC2-KDPa1-dry` and `LFC2-KDPa1-ec48`. s2's `/data` has
~35 GB free and SSD_TOTAL_GB us-central1 (250 of 250) blocks growing it, so main (~27 GB) stays on s5.

- `make_step1_jobs_split.py` (md5 d9bc4bee) writes `jobs_step1/s2/` (dry `depends_on` []; ec48 `depends_on` dry, since it
  compares with dry's 42-Ha 4³ run) and `jobs_step1/s5_main_after_e712/` (main `depends_on`
  `AR1083-S5X-KDP_b_ice-e712-optic_expedge_shg312`), md5 in `jobs_step1/MD5SUMS_split`. Commands are byte-identical to
  the s5 files (asserted); only `depends_on` and `note` differ. `jobs_step1/s5/` and `MD5SUMS` are unchanged.
- `stage_step1_s2.sh` (md5 3cabb7a8; the s5 script with s2, `jobs_step1/s2` and a 32.5 GB free-space floor): 41 files,
  `STAGE_STEP1_S2_OK` on 20 Nov 03:05 UTC.
- On s5 (03:06 UTC): main's queued `job.json` got the new `depends_on` and note (status: still "waiting for
  dependencies", not blocked); then `sulfa-queue cancel` of `LFC2-KDPa1-ec48` and `LFC2-KDPa1-dry`.
- On s2 (03:07 UTC): `s5_queue.py submit .../jobs_step1/s2` (validate 2/2 OK) `--yes`; dry started 03:07 UTC.
- **Dry gate by hand:** a Pi waiter (`lf_gate_waiter.sh`, log `/root/sulfa-nlo-archive/logs/lf_gate_waiter_20261120.log`)
  polls dry every 10 min and cancels `LFC2-KDPa1-main` on s5 if dry ends in any state but done (exit 3 = memory gate).
  Dry (2.5–5 h) ends well before the e712 chain (~10–14 UTC).
- **Pull:** dry and ec48 from s2 (`.../skdt/s2/runs/validation/lf_chi2_pilot/step1/{dry,ec48}` and their `_queue`), main
  from s5 as below; put all three under one `runs/` tree on msi before `analyse_step1.py`.

## Pull and analysis (msi)

```
A=/root/sulfa-nlo-archive/skdt2/s5/runs/validation/lf_chi2_pilot/step1; mkdir -p $A
tools/vm_rsync.sh s5 pull /data/runs/validation/lf_chi2_pilot/step1/ $A/       # no *WFK*, *1WF*, *_DEN, nothing > 50 MB
for j in dry main ec48; do mkdir -p $A/$j/_queue; tools/vm_rsync.sh s5 pull /data/queue/LFC2-KDPa1-$j $A/$j/_queue/; done
python3 tools/gcp_vm.py --slot s5 ssh -- "cd /data/runs/validation/lf_chi2_pilot/step1 && find . -type f -size -50M \
  ! -name '*WFK*' ! -name '*1WF*' ! -name '*_DEN' -print0 | xargs -0 md5sum" > $A/MD5SUMS.vm
(cd $A && md5sum -c --quiet MD5SUMS.vm) && echo PULL_MD5_OK
M=/data/runs/validation/lf_chi2_pilot/step1_analysis; ssh msi "mkdir -p $M/repo $M/runs"
rsync -aR $(/root/.venvs/sulfa/bin/python -I validation/lf_chi2_pilot/analyse_step1.py --list-refs) msi:$M/repo/
rsync -a $A/ msi:$M/runs/
ssh msi "cd $M && nice -n 10 /data/miniforge3/envs/py/bin/python -I repo/validation/lf_chi2_pilot/analyse_step1.py runs RESULT_step1_KDPa.json"
rsync -a msi:$M/RESULT_step1_KDPa.json validation/lf_chi2_pilot/
```

Without `runs/ipa/run/` the analysis applies the DFPT-side gates (G1–G4, G7–G9) and marks G5, G6, G10, G11 and R1–R3,
R6 pending. After the pull, the s5 wavefunctions may be deleted by named patterns only (PLAN D11); disk does not require it.

## IPA side (inputs ready; placement deferred by the lead, 20 Nov)

Chain, one rundir `run/` under `/data/runs/validation/lf_chi2_pilot/step1/ipa/`, through `step1.sh`:
`abinit ipa_gs.abi` → `abinit ipa_nscf_ibz.abi` (46 k, 484 bands, nbdbuf 44) → `abinit ipa_a1.abi` (3 ranks,
`MEMLIMIT_KB=48000000`; ~13.55 GiB per rank) → `optic optic_ipa_nbs440.in`, `…nbs330.in`, `…nbs220.in` →
`python -I starspread.py run/a1o_1_EVK.nc 440 > run/starspread_A1.txt` (validation/optic_wfk_route/starspread.py,
b4127919; needs h5py). The inputs need `psp/ONCVPSP-LDA-PDv0.4_ed48f67/` at the same absolute path on that VM, and
`inputs_step1/`. Job files are to be written once the lead picks the machine (DESIGN_step1.md §7).
