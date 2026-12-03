#!/bin/bash
# 10.8.3 optic validation 2 (KDP_c, 160 bands) + MPI check (AlP), msi. 16 Nov 2026.
E=/data/miniforge3/envs/abinit1083; O=/data/build/abinit1083/abinit-10.8.3/build/src/98_main/optic; export PATH=$E/bin:$PATH
V=/data/runs/validation/optic1083
cd $V/KDP_c_nb160
for n in v1083_T v1083_Fn; do /usr/bin/time -v -o $n.time mpiexec -n 1 $O $n.in > $n.log 2>&1; echo "$(date -u +%FT%TZ) $n rc=$?" >> run_1083.log; done
mkdir -p $V/AlP_k6/v1083_F_nb38_np2 && cd $V/AlP_k6/v1083_F_nb38_np2 && sed 's/x/x/' ../v1083_F_nb38/v1083_F_nb38.in > v1083_F_nb38.in && /usr/bin/time -v -o np2.time mpiexec -n 2 $O v1083_F_nb38.in > v1083_F_nb38.log 2>&1; echo "$(date -u +%FT%TZ) AlP np2 rc=$?" >> $V/KDP_c_nb160/run_1083.log
