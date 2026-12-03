# conv/ - Stage 3 convergence variants (PLAN.md 6.3)

One folder per variant: `conv/<tag>/<ID>/`, a complete `make_inputs.py` system folder written with
`--root conv/<tag>` and the same `--name` as `systems/<ID>/`. Production stays in `systems/<ID>/` (ecut 42 Ha,
k density 30 Å, 2.4 × nocc converged bands, broadening 0.002 Ha); it is the base point of every series below.
Nothing here is edited by hand.

## Tags

| Tag | `make_inputs.py` flags | Series | PLAN 6.3 acceptance (`optic_analysis.py --compare`) |
|---|---|---|---|
| `ecut48`, `ecut52` | `--ecut 48` / `--ecut 52` | 42 (systems/) → 48 → 52 Ha | Δn changes < 0.002, n < 0.003, max \|d\| < 3 %; PBE gap < 0.01 eV is read from the `.abo` files, not by the tool |
| `k45`, `k60` | `--kdens-optics 45` / `60` | 30 (systems/) → 45 (→ 60) Å | \|d\| < 5 %, Δn < 0.002 (0.001 reported as the strict mark), ε∞ < 0.5 % |
| `nb11` (KDP), `nb14` (SA_H2PO4) | `--nband-factor F --optic-nband-sum-scan N1,...` | `nband_sum` scan on one large-band NSCF | max \|d\| at 1064 nm changes < 5 % over the last doubling; Kleinman pairs at ω → 0 within 5 % |
| `broad` | `--optic-broadening 0.001 --optic-broadening 0.004` | 0.001 / 0.002 / 0.004 Ha | max \|d\|, n and Δn change < 1 % |
| `optb88` (SA_NO3, item 3.6) | not a flag: the structure argument. Written with `make_inputs.py --root conv/optb88` directly, not by `make_conv_series.py` (which replays `relax_fixedcell.out`): the initial CIF run, then `--from-relaxed results/stage1/SA_NO3/relax_optb88.out` with the production flags (`--hse-kmesh 1 1 1 --nband-factor 11 --scissor-ha 0.0604938 --nscf-nstep 3`); pinned env ase 3.29.0 / spglib 2.8.0 / gemmi 0.7.5; SOURCE_DATE_EPOCH 1793145600 / 1794528000 (the production generator dates, so the comment lines compare byte for byte; written 29 Nov 2026) | geometry functional: PBE-D3(BJ) (systems/) → optB88-vdW (`relax_optb88.out` 9eefe38a), same X-ray cell; everything else as production | G0 of `reports/item36_20261129/DESIGN.md` §7: only the 48 coordinate rows differ (`SA_NO3/INPUTS_DIFF.txt`, `reports/item36_20261129/g0_inputs_diff.py`); optic gates G7–G8 and the scissor (`SA_NO3/scissor/`, `SA_NO3/finish_scissor.sh` → `SA_NO3/scissor_nc.json`) as in the design |

- **Scan points** of `nb<F>`: `round_up4(f × nocc)` for f = 2.4, 4, 6, 8, 11, 14 with f < F, as `make_inputs.py`
  rounds band counts. The variants' own `optic_<variant>.in` is the F × nocc point. The 2.4 × nocc point has the
  production `nband_sum`, so it also checks the large-band NSCF against production.
- **Scan inputs** `optic_<variant>_nbs<N>.in` differ from `optic_<variant>.in` only in `nband_sum`. They are
  optional steps: `vm/submit_system.py` runs them only when named in `--steps` or with `--with-scan`.
- **Only Stage 3 matters.** The QE, phonon and DFPT inputs are written as well (the folder is a full
  `make_inputs.py` system), but `submit_system.py --tag` accepts only `--stage 3`. The driver also drops the
  QE/DFPT-only check flags (`--hse-q-test`, `--hse-ecutfock`, `--hse-nc-dir`, `--kptopt3-check`, `--extras`)
  and `--kchunks` from the replayed commands.
- **Scissor:** the variants take the scissor of the recorded `--from-relaxed` command. Until Stage 2 gives one,
  the HSE optic inputs are templates, and the PBE variant (`optic_pbe`, scissor 0) carries the convergence tests.

## Writing them

```bash
# repository root, the sulfa venv python; replays systems/<ID>/system_info.json history (initial run, then the
# latest --from-relaxed run) with --root conv/<tag> plus the tag's flags, and checks the parsed settings
python3 scripts/make_conv_series.py KDP_c_midH                     # ecut48 ecut52 k45 k60 nb11 broad
python3 scripts/make_conv_series.py SA_H2PO4 --tags nb14,k45       # after its --from-relaxed regeneration
python3 scripts/make_conv_series.py ID --dry-run                   # print the make_inputs.py commands only
```

- **No relaxed geometry yet:** a system without a `--from-relaxed` run is refused. `--allow-unrelaxed` replays the
  initial run only, for set-up or calibration.
- **Existing folders** are never regenerated without `--force`. New inputs carry a new date in their comment
  lines, so their md5s change, and a work copy of them would have to restart (`--update-inputs`). Use `--force`
  only when no job of that tag is queued or running.
- **The `broad` check:** for `broad`, the driver checks that the ABINIT inputs equal production, apart from the
  generation comment, and that the optic inputs are identical. It prints `same_as_production`.

### Written so far

| System | Date | Tags | k mesh (full BZ) | nband (converged) |
|---|---|---|---|---|
| KDP_c_midH | 29 Oct 2026 | ecut48, ecut52 | 6×6×6 (216) | 108 (96) |
| | | k45 / k60 | 9×9×9 (729) / 12×12×12 (1728) | 108 (96) |
| | | nb11 | 6×6×6 (216) | 484 (440); scan 96, 160, 240, 320 + 440 |
| | | broad | 6×6×6 (216) | 108 (96); `same_as_production` true |

## Submitting (on the VM, from the repository copy)

```bash
python3 vm/submit_system.py KDP_c_midH --tag nb11 --stage 3 --with-scan --timeout-h H --cores N --dry-run
python3 vm/submit_system.py KDP_c_midH --tag k45  --stage 3 --timeout-h H --cores N
```

- **Job ids and work copy:** jobs are `<ID>@<TAG>-<step>`, the work copy is `<workroot>/conv/<TAG>/<ID>/`, and
  dependencies stay inside the tag. This needs runner 1.2 on the VM (`vm/README.md` 3.1, 3.5).
- **Cost first:** estimate before any submission and ask Anantha above ~200 core-h (project rules). The full-BZ NSCF
  scales at least with the number of k-points and with nband: `k60` has 8× the k-points of production for KDP,
  and `nb14` for SA_H2PO4 has 1288 converged bands (about 6× production).

**`broad` without a second NSCF.** Its optic inputs read the same WFK and DDK files as production. Once the
production chain is done (`python3 <workroot>/<ID>/abinit_restart.py ab_ddk_z` prints `DONE`), link those files
into the tag's work copy before submitting only the optic steps:

```bash
W=/data/runs; ID=KDP_c_midH; D=$W/conv/broad/$ID/03_abinit_optics
mkdir -p $D
for f in $(python3 -c "import json; a=json.load(open('$W/$ID/system_info.json'))['abinit']['optic_files']; print(a['wfk'], *a['ddk'])"); do
  ln -s $W/$ID/03_abinit_optics/$f $D/$f
done
python3 vm/submit_system.py $ID --tag broad --stage 3 --steps ab_optic_pbe_b0p001,ab_optic_pbe_b0p004 \
        --assume-done ab_ddk_z --timeout-h 2
```

The work copy step copies only the recorded inputs and never touches other files, so the links stay. Without the
links, run the whole `broad` chain instead. It is identical to production and doubles that cost.

**Never mix the two ways in one work copy.** Do not submit the ABINIT steps of `broad` (`ab_gs` ... `ab_ddk_z`) in a
work copy that holds the links. ABINIT would write its WFK and DDK through the links into the production files.

## Analysing (on the Pi, outputs pulled back without wavefunctions)

```bash
rsync -a --exclude '*_WFK' --exclude '*_1WF*' --exclude '*_DEN' --exclude 'tmp/' VM:/data/runs/conv/nb11/KDP_c_midH/ R/conv/nb11/KDP_c_midH/
O=03_abinit_optics
python3 scripts/optic_analysis.py --compare R/conv/nb11/KDP_c_midH/$O/optic_pbe_nbs{96,160,240,320}.in R/conv/nb11/KDP_c_midH/$O/optic_pbe.in
python3 scripts/optic_analysis.py --compare R/KDP_c_midH/$O/optic_pbe.in R/conv/ecut48/KDP_c_midH/$O/optic_pbe.in R/conv/ecut52/KDP_c_midH/$O/optic_pbe.in
python3 scripts/optic_analysis.py --compare R/KDP_c_midH/$O/optic_pbe.in R/conv/k45/KDP_c_midH/$O/optic_pbe.in
python3 scripts/optic_analysis.py --compare R/conv/broad/KDP_c_midH/$O/optic_pbe{,_b0p001,_b0p004}.in
```

- **What the tool reads:** `system_info.json` and `gs.abi` of each pulled-back work copy, for the frame, the
  settings and the point group.
- **What it prints:** the frame with every tensor, the series it detected (or `--series`) and the PLAN 6.3
  verdicts.
- **Records:** log every number used in `results/summary.csv` with its VM path (project rules).
