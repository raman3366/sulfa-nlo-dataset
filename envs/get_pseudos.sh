#!/bin/bash
# Production pseudopotentials with md5 checks (the script the authors ran; it writes to /data/pseudo).
# For a download into a folder of your choice, with every file checked, use tools/get_pseudos.sh.
set -euo pipefail
P=/data/pseudo; mkdir -p $P/sssp $P/dojo_nc_pbe_standard; cd $P
curl -fsSL -o SSSP_1.3.0_PBE_efficiency.tar.gz "https://archive.materialscloud.org/api/records/rcyfm-68h65/files/SSSP_1.3.0_PBE_efficiency.tar.gz/content"
curl -fsSL -o SSSP_1.3.0_PBE_efficiency.json "https://archive.materialscloud.org/api/records/rcyfm-68h65/files/SSSP_1.3.0_PBE_efficiency.json/content"
echo "a58f1b3373f330179fd0832c48bb9a52  SSSP_1.3.0_PBE_efficiency.tar.gz" | md5sum -c
echo "3153c4b20fc90a44fba0236627525644  SSSP_1.3.0_PBE_efficiency.json" | md5sum -c
tar -xzf SSSP_1.3.0_PBE_efficiency.tar.gz -C sssp
C=134d757178552b8228a43a848b0e53f232cdda84
cd dojo_nc_pbe_standard
curl -fsSL -o standard.djson https://raw.githubusercontent.com/PseudoDojo/ONCVPSP-PBE-PDv0.4/$C/standard.djson
for e in H C N O P S Cl; do curl -fsSL -o $e.psp8 https://raw.githubusercontent.com/PseudoDojo/ONCVPSP-PBE-PDv0.4/$C/$e/$e.psp8; done
curl -fsSL -o K-sp.psp8 https://raw.githubusercontent.com/PseudoDojo/ONCVPSP-PBE-PDv0.4/$C/K/K-sp.psp8
cat > md5.txt <<'M'
20698c48a21fe3532638b4d685fd1c8b  H.psp8
8af239e6261c16367070328997070877  C.psp8
01bdf84d59ae6bc236a02b05a98ec0f5  N.psp8
abbcf0645b4a6d69360cd16bcad3e730  O.psp8
35592df3bc13b6b759c1537803003316  P.psp8
bfa270bf1631b0df1a1d98e9ab044d60  S.psp8
a99ff832005f996c014846e25d8c3f0d  Cl.psp8
9b4846a554d2721f6419834272679039  K-sp.psp8
M
md5sum -c md5.txt
ln -sf K-sp.psp8 K.psp8
ls ../sssp | grep -i -E "^(h|c|n|o|p|s|cl|k)[._]" ; echo PSEUDOS OK
