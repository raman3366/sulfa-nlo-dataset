# LF step-1 IPA side on piserver: the lead's commands

Run these on the Pi, from the repo root. The design and the pass rule are in `README.md`.
- Poll every ≥ 5 min.
- If the same error happens twice: stop and report the exact text.
- Nothing here touches a VM, R2 or msi's queue.

```bash
cd /root/workspace/R012_sulfa-nlo
P=validation/lf_chi2_pilot/ipa_piserver_20261124
B=/data/runs/validation/lf_chi2_pilot; IP=$B/ipa_piserver; AC=$IP/armchk            # piserver paths
QP='PATH=/data/runs/b5_gamma/tools/bin:$PATH'; SUB=/data/runs/b5_gamma/tools/queue_submit.py   # as B5 SUBMIT.md
PYP=~/.venvs/sulfa/bin/python                                               # piserver venv (numpy)
```

## 0. Preconditions (Pi, read-only)

```bash
python3 -I $P/make_ipa_piserver.py check | tail -1       # CHECK PASS
python3 -I $P/make_ipa_piserver.py selftest | tail -1    # SELFTEST PASS (5/5); the comparator selftest runs in ARMCHK-T1A1-cmp
(cd $P && md5sum -c --quiet MD5SUMS) && echo TRACK_MD5_OK
ssh piserver "$QP sulfa-queue status | tail -12; free -m | head -2; vcgencmd get_throttled; df -h /data | tail -1"
```

**Choose the placement (README section 3.3):**
- **S1:** no `SA_H2PO4-b5_*` phase-B job is in piserver's queue yet. This is the normal case on 24 Nov: only the three
  `b5h_*` head jobs were there at 08:43 UTC.
- **S2:** phase-B jobs are already queued.

**Before submitting B5 phase B at all,** read README section 3.1. piserver's pw.x was measured at 13.8× s7 on the
SA_H2PO4 head, against the 2.5–4.5× the B5 plan assumed.

**Commit this folder first** (lead's review), then push.

## 1. Stage (Pi → piserver; 226 files, 314 MB; md5 both ends)

```bash
bash $P/stage_ipa_piserver.sh --dry-run      # STAGE_IPA_PISERVER_OK (passed read-only on 24 Nov 08:42 UTC)
bash $P/stage_ipa_piserver.sh                # STAGE_IPA_PISERVER_OK
```

The script refuses (and copies nothing) in any of these cases:
- a destination file exists with other content;
- one of the 9 job ids is already in piserver's queue;
- the runner daemon is not running;
- ncdump, abinit or optic is missing, the venv lacks numpy, or a PBE psp8 md5 is wrong.

## 2. Submit (S1: now, before any B5 phase-B job)

```bash
ssh piserver "$QP python3 $SUB submit $IP/jobs"          # validate: 9/9 OK; dry run
ssh piserver "$QP python3 $SUB submit $IP/jobs --yes"    # submitted 9 jobs: ARMCHK-T1A1-gs ... LFC2-KDPa1-ipa_check
ssh piserver "$QP sulfa-queue status | tail -14"
#  ARMCHK-T1A1-gs running (or 'waiting for cores' behind SA_H2PO4-b5h_setcheck); the other 8 'waiting for dependencies'
```

B5 phase B (B5 SUBMIT.md section 2) may then be built, staged and submitted at any time. It queues behind and starts
by itself when the IPA chain ends, whether the chain ends done, failed or on HOLD.

**S2 instead** (phase-B jobs already queued): submit as above, then hold back every queued B5 chunk. Insert at a chunk
boundary: the running chunk is never touched.

```bash
J=$(ssh piserver "$QP sulfa-queue status" | awk '$1 ~ /^SA_H2PO4-b5_c[0-9][0-9]$/ && $2 == "queued" {print $1}' | paste -sd,)
bash $P/s2_insert.sh insert "$J"            # dry run: prints each depends_on -> + LFC2-KDPa1-ipa_check
bash $P/s2_insert.sh insert "$J" --yes
tmux new-session -d -s ipa_s2_guard "bash $P/s2_insert.sh guard"   # restores the B5 deps if the IPA side dies
```

## 3. Optional: early G5 reference (once main's DS1 is complete on s5)

Main writes `$B/step1/main/dfpt/step1_k6.abo` on s5. DS1 is complete once "== DATASET  2" is in the file.

```bash
T=$(mktemp)
python3 tools/gcp_vm.py --slot s5 ssh -- "cat /data/runs/validation/lf_chi2_pilot/step1/main/dfpt/step1_k6.abo" > $T
python3 -I $P/tools/g5_early.py ref $T $P/g5_ref_main_DS1.json     # prints etot_DS1_Ha; refuses a file without DS2
rsync -a $P/g5_ref_main_DS1.json piserver:$IP/ && ssh piserver "md5sum $IP/g5_ref_main_DS1.json" && md5sum $P/g5_ref_main_DS1.json
rm -f $T
```

- Stage it before `LFC2-KDPa1-ipa_gs` reaches its last command (0.4 h or more after the ARM check ends).
- If it is not there in time, ipa_gs prints `G5_EARLY PENDING` and G5 is applied on msi only (as designed).
- A `G5_EARLY FAIL` (exit 3) means stop and report.

## 4. ARM check (est. 0.5 h; up to ~3 h if ABINIT on piserver is as slow as its pw.x)

```bash
ssh piserver "$QP sulfa-queue status | grep -E 'ARMCHK|LFC2'"
ssh piserver "tail -n 3 /data/queue/ARMCHK-T1A1-gs/logs/step2.seg2.log"            # LDA_CHECK PASS (leg L, libxc)
ssh piserver "tail -n 5 /data/queue/ARMCHK-T1A1-cmp/logs/step2.seg2.log"           # ARMCHK_VERDICT PASS / ARMCHK_PLACEMENT GO
ssh piserver "$PYP -I -c \"import json; r=json.load(open('$AC/ARMCHK_VERDICT.json')); print(r['verdict'], r['placement'], r['placement_basis_h'], r['failed_checks']); print(json.dumps(r['info']['ipa_speed_projection']['projected_h'])); print(json.dumps(r['info']['a1_memory']))\""
```

The segment numbers in the log names hold if no step was rerun; otherwise use `ls /data/queue/<job>/logs/`.

**What to report from the verdict:**
- verdict and placement;
- the failed checks, if any;
- ΔE of leg L (`checks.B_lda_libxc.dE_Ha`);
- the worst optic ratios (`checks.E_optic_text_*.worst_ratio`, `F_optic_nc_*.worst_rel`);
- the EVK numbers (`checks.D_evk_*`);
- the projected IPA hours;
- the A1 1-rank memory ratio (`T1_1rank_measured_over_predicted`).

## 5. Outcomes

- **PASS + GO.** The IPA chain starts by itself (step 6).
- **FAIL.** `ARMCHK-T1A1-cmp` exits 3 and every `LFC2-KDPa1-ipa_*` job shows "blocked". Nothing more runs on piserver
  for this track. Under S2, the guard restores the B5 dependencies. Report the failed checks. Per M5, the alternative is
  the IPA chain (at least A1) on x86 (README section 3.3), which is the lead's choice.
- **PASS + HOLD.** The projection is above 48 h. `LFC2-KDPa1-ipa_gs` fails at its first command (the placement grep) and
  the rest is blocked; B5 goes ahead. To run on piserver anyway (lead's decision, recorded), first re-time the queued
  IPA jobs (next paragraph), then:
  ```bash
  ssh piserver "$PYP -I $IP/tools/cmp_t1_arm.py placement --json $AC/ARMCHK_VERDICT.json --set GO --reason '<why>'"
  ssh piserver "$QP sulfa-queue retry LFC2-KDPa1-ipa_gs --from-step 0"   # keeps its queue position: runs at the next boundary
  ```
  Under S2, run this only while the guard has not yet restored the B5 dependencies (or re-insert them).

  **Before that retry, re-time the queued IPA jobs (verifier, 24 Nov).** The job timeouts (gs 8, nscf_ibz 60, a1 30,
  optic 30 h) fit only a GO projection (≤ 48 h in all). At a pw.x-like factor the NSCF alone projects to ~66 h at
  c = 0.8 (est.), past its 60 h. The runner's timeout is cumulative and `retry` does not reset `elapsed_s`, and the NSCF
  is not restartable, so a timeout would waste the whole run. Print the per-step projection, then set each queued job's
  `timeout_h` to at least 1.5 × its projected hours + 2 (A1: 2 × + 2, for swap), one job at a time, while it is queued:

```bash
ssh piserver "$PYP -I -c \"import json; print(json.load(open('$AC/ARMCHK_VERDICT.json'))['info']['ipa_speed_projection']['projected_h']['c=0.8'])\""
J=LFC2-KDPa1-ipa_nscf_ibz; H=100     # H from the line above; repeat for ipa_a1 / ipa_optic where needed (ipa_gs is
                                     # 'failed' here, so the assert stops for it; its 8 h covers ~3.9 h at 13.8x)
ssh piserver "cd /data/queue/$J && python3 -c \"import json,os; s=json.load(open('status.json')); assert s['state']=='queued', s['state']; j=json.load(open('job.json')); j['timeout_h']=float($H); json.dump(j, open('job.json.tmp','w'), indent=1); os.replace('job.json.tmp','job.json')\" && $QP sulfa-queue validate job.json > /dev/null && echo retimed $J $H"
```

  This is the same atomic `job.json` rewrite as the B5 recipe (b5_own_hw SUBMIT.md section 4); the runner re-reads
  `job.json` on each poll.
- **An ARM-check job ends in `timeout`** (gs 6 h, a1 3 h, optic 2 h, cmp 1 h): ABINIT on piserver is far slower than
  even the pw.x factor. Treat it as HOLD: the IPA jobs stay blocked and B5 goes ahead (S1). Report the job and the last
  lines of its segment log. Do not retry without first raising `timeout_h` as above, because `elapsed_s` is kept.

## 6. IPA chain (est. 12–25 h at 2× msi per core; GO only if projected ≤ 48 h)

```bash
ssh piserver "$QP sulfa-queue status | grep LFC2"
ssh piserver "tail -n 2 /data/queue/LFC2-KDPa1-ipa_gs/logs/step2.seg2.log"         # G5_EARLY PASS or PENDING
ssh piserver "tail -n 3 $B/step1/ipa/run/ipa_a1.abi.mem; free -m | head -3; vmstat 60 2 | tail -1; vcgencmd get_throttled"
```

**Stop rules.**
- A `*.memkill` (exit 4) of ipa_a1: RSS+swap went above 28,000,000 kB, or MemAvailable+SwapFree fell below 1.5 GB.
  Report it with the last `ipa_a1.abi.mem` lines. Do not retry with a higher limit; move A1 to x86.
- Sustained si/so in `vmstat` with an ipa_a1 wall time beyond about 3× the projected A1 hours: report it (the plan's
  "sustained si/so" rule). The job timeout is 30 h.
- After the chain, run `vcgencmd get_throttled` (IPA_CHECK.json also records it).

## 7. Pull to the Pi archive (md5 both ends; no WFK, no EVK)

```bash
A=/root/sulfa-nlo-archive/piserver/runs/validation/lf_chi2_pilot/ipa_piserver/armchk; mkdir -p $A
ssh piserver "cd $AC && find ARMCHK_VERDICT.json runL runF runI -type f -size -50M ! -name '*WFK*' -print0 | xargs -0 md5sum" > $A/MD5SUMS.piserver
rsync -a --files-from=<(cut -c35- $A/MD5SUMS.piserver) piserver:$AC/ $A/ && (cd $A && md5sum -c --quiet MD5SUMS.piserver) && echo PULL_ARMCHK_OK
for j in ARMCHK-T1A1-gs ARMCHK-T1A1-a1 ARMCHK-T1A1-optic ARMCHK-T1A1-cmp; do mkdir -p $A/_queue/$j; rsync -a piserver:/data/queue/$j/ $A/_queue/$j/; done

I=/root/sulfa-nlo-archive/piserver/runs/validation/lf_chi2_pilot/step1/ipa; mkdir -p $I/run
ssh piserver "cd $B/step1/ipa/run && md5sum -c --quiet IPA_SMALL_MD5SUMS && echo REMOTE_OK"
rsync -a --exclude='*WFK*' --exclude='*_EVK.nc' piserver:$B/step1/ipa/run/ $I/run/
(cd $I/run && grep -v '_EVK\.nc$' IPA_SMALL_MD5SUMS | md5sum -c --quiet -) && echo PULL_IPA_OK
for j in ipa_gs ipa_nscf_ibz ipa_a1 ipa_optic ipa_check; do mkdir -p $I/_queue/LFC2-KDPa1-$j; rsync -a piserver:/data/queue/LFC2-KDPa1-$j/ $I/_queue/LFC2-KDPa1-$j/; done
```

## 8. Analysis on msi (light, minutes; only while no B5 job runs on msi)

msi runs nothing beside a B5 chunk (resume plan section 3; b5_own_hw README risk 1: 5.3 of 6.0 GB). Run the lines
below only when `ssh msi 'sulfa-queue status' | awk '$2 == "running"'` prints nothing, i.e. at a B5 chunk boundary
that the lead has kept free for it. The alternative is piserver at nice 19 beside a B5 chunk (≥ 8 GiB available),
after the lead's `pip install h5py` into `~/.venvs/sulfa` there (verifier m5) and the same `--list-refs` repo copy.

The DFPT side (dry, main, ec48) must already be under `$M/runs`, as in the `lf_chi2_pilot/README.md` section "Pull and
analysis".

```bash
M=/data/runs/validation/lf_chi2_pilot/step1_analysis
rsync -a $I/run/ msi:$M/runs/ipa/run/ && ssh msi "cd $M/runs/ipa/run && grep -v '_EVK\.nc$' IPA_SMALL_MD5SUMS | md5sum -c --quiet - && echo MSI_COPY_OK"
ssh msi "cd $M && nice -n 19 /data/miniforge3/envs/py/bin/python -I repo/validation/lf_chi2_pilot/analyse_step1.py runs RESULT_step1_KDPa.json"
rsync -a msi:$M/RESULT_step1_KDPa.json validation/lf_chi2_pilot/
```

G5, G6 (from `starspread_A1.txt`), G10, G11 and R1–R3/R6 then leave "pending". Report R_LF(KDP_a) only after an
independent verifier, as DESIGN_step1 says.

## 9. Afterwards (lead)

- Add PROGRESS.md rows: the ARM check verdict and placement, each IPA job, the pull md5, and the analysis.
- Commit and push.
- The WFK files on piserver (step1/ipa/run: `a1o_WFK` 27.9 GB, `nscf_ibzo_WFK` ~5.9 GB, `gso_WFK`; armchk runF/runI)
  may be deleted only after the archive check and the analysis, only by named patterns with a list kept (D11; never
  `rm -rf`), and only on the lead's decision.
