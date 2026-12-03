#!/usr/bin/env bash
# final_compare.sh (on piserver, in /data/runs/antiresonant/analysis): all KDP_c runs -> kdpc_compare_all.{txt,json}
# and kdpc_tables.md (markdown tables for RESULT.md)
set -eu
cd /data/runs/antiresonant/analysis
R=../KDP_c_midH
PY=~/.venvs/sulfa/bin/python
$PY -I compare_kdpc.py \
  "hse nlinopt 440=data/prod_hse:optic_hse:nlin" \
  "hse nlinopt 440 piserver=$R/n1:optic_hse_n1:nlin" \
  "hse nonlin2 T 440=$R/n1:optic_hse_n1:nonlin2" \
  "hse nonlin2 F 440=$R/optic_hse_arF_zxy:optic_hse_arF_zxy:nonlin2" \
  "hse nlinopt 240=$R/optic_hse_nb240_T:optic_hse_nb240_T:nlin" \
  "hse nonlin2 T 240=$R/optic_hse_nb240_T:optic_hse_nb240_T:nonlin2" \
  "hse nonlin2 F 240=$R/optic_hse_nb240_F:optic_hse_nb240_F:nonlin2" \
  "hse nlinopt 160=$R/optic_hse_nb160_T:optic_hse_nb160_T:nlin" \
  "hse nonlin2 T 160=$R/optic_hse_nb160_T:optic_hse_nb160_T:nonlin2" \
  "hse nonlin2 F 160=$R/optic_hse_nb160_F:optic_hse_nb160_F:nonlin2" \
  "exp nlinopt 440=data/expedge_prod:optic_expedge:nlin" \
  "exp nlinopt 160=$R/optic_expedge_nb160_T:optic_expedge_nb160_T:nlin" \
  "exp nonlin2 T 160=$R/optic_expedge_nb160_T:optic_expedge_nb160_T:nonlin2" \
  "exp nonlin2 F 160=$R/optic_expedge_nb160_F:optic_expedge_nb160_F:nonlin2" \
  --ref "hse nlinopt 440" --json kdpc_compare_all.json > kdpc_compare_all.txt
$PY -I make_tables.py kdpc_compare_all.json > kdpc_tables.md
