#!/bin/bash
# wait for proof test T1 to end, then run T2 (one extra 1-rank process on msi at a time)
B=/data/runs/phdiag_20261119/rescue_test
while pgrep -f "t1_kdpc_irr2.sh" > /dev/null; do sleep 30; done
bash $B/t2_kcl_procedure.sh
