#!/bin/sh
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Anantha Raman Lakshmipathi
#
# Download the production pseudopotentials (SSSP 1.3 PBE efficiency for Quantum ESPRESSO, PseudoDojo
# ONCVPSP-PBE-PDv0.4 standard psp8 for ABINIT) into a folder of your choice and check the md5 of every file used,
# with the values listed in THIRD_PARTY.md. Nothing outside that folder is written. Needs curl, tar and md5sum.
#
# Usage: sh tools/get_pseudos.sh [FOLDER]        (default: ./pseudo)
# Then:  export ESPRESSO_PSEUDO="$FOLDER/sssp" ABI_PSPDIR="$FOLDER/dojo_nc_pbe_standard"
#
# envs/get_pseudos.sh is the script the authors ran (it writes to /data/pseudo); this one does the same downloads.
set -eu
T=${1:-pseudo}
mkdir -p "$T/sssp" "$T/dojo_nc_pbe_standard"
cd "$T"

MC=https://archive.materialscloud.org/api/records/rcyfm-68h65/files
curl -fsSL -o SSSP_1.3.0_PBE_efficiency.tar.gz "$MC/SSSP_1.3.0_PBE_efficiency.tar.gz/content"
curl -fsSL -o SSSP_1.3.0_PBE_efficiency.json "$MC/SSSP_1.3.0_PBE_efficiency.json/content"
md5sum -c - <<'M'
a58f1b3373f330179fd0832c48bb9a52  SSSP_1.3.0_PBE_efficiency.tar.gz
3153c4b20fc90a44fba0236627525644  SSSP_1.3.0_PBE_efficiency.json
M
tar -xzf SSSP_1.3.0_PBE_efficiency.tar.gz -C sssp
(cd sssp && md5sum -c - <<'M'
5d2aebdfa2cae82b50a7e79e9516da0f  C.pbe-n-kjpaw_psl.1.0.0.UPF
f52b6d4d1c606e5624b1dc7b2218f220  H.pbe-rrkjus_psl.1.0.0.UPF
7d58810084cac21f60fbe77ea2b688fd  K.pbe-spn-kjpaw_psl.1.0.0.UPF
16739722b17309cd8fe442a2ace49922  N.pbe-n-radius_5.UPF
0234752ac141de4415c5fc33072bef88  O.pbe-n-kjpaw_psl.0.1.UPF
8b930f418f0a4573dca56cd030ffe088  P.pbe-n-rrkjus_psl.1.0.0.UPF
fc6f6913ecf08c9257cb748ef0700058  cl_pbe_v1.4.uspp.F.UPF
88d86576ff6df21479756cfb9bdac1df  s_pbe_v1.4.uspp.F.UPF
M
)

C=134d757178552b8228a43a848b0e53f232cdda84
GH=https://raw.githubusercontent.com/PseudoDojo/ONCVPSP-PBE-PDv0.4/$C
cd dojo_nc_pbe_standard
for e in H C N O P S Cl; do curl -fsSL -o "$e.psp8" "$GH/$e/$e.psp8"; done
curl -fsSL -o K-sp.psp8 "$GH/K/K-sp.psp8"
md5sum -c - <<'M'
20698c48a21fe3532638b4d685fd1c8b  H.psp8
8af239e6261c16367070328997070877  C.psp8
01bdf84d59ae6bc236a02b05a98ec0f5  N.psp8
abbcf0645b4a6d69360cd16bcad3e730  O.psp8
35592df3bc13b6b759c1537803003316  P.psp8
bfa270bf1631b0df1a1d98e9ab044d60  S.psp8
a99ff832005f996c014846e25d8c3f0d  Cl.psp8
9b4846a554d2721f6419834272679039  K-sp.psp8
M
ln -sf K-sp.psp8 K.psp8
echo "pseudopotentials OK in $(cd .. && pwd)"
