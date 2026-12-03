#!/usr/bin/env bash
# after the SA_H2PO4 NC HSE run: ABINIT psp8-vs-UPF runs, then the KDP_c NC PBE cutoff series (2 ranks, one job at a time)
B=/data/runs/validation/hse_nc_crosscheck
until grep -q -E "all done|FAILED" $B/SA_H2PO4/runner_hse90.log; do sleep 30; done
grep -q FAILED $B/SA_H2PO4/runner_hse90.log && { echo "HSE failed, chain stops"; exit 1; }
cd $B/abinit_upf_vs_psp8 && bash run_abinit_piserver.sh kdpc_psp8 kdpc_upf sah2po4_gamma_psp8 sah2po4_gamma_upf > runner.log 2>&1
cd $B/KDP_c_midH && bash ../tools/run_piserver.sh pbe_nc_e80 pbe_nc_e90 pbe_nc_e100 pbe_nc_e110 > runner_pbe.log 2>&1
echo "chain1 done $(date -u +%FT%TZ)"
