#!/bin/bash
# ABINIT 10.0.3 dry runs (2 ranks, seconds each, msi) of SA_SO4's nscf_ibz.abi with kpt_distrb files: does the
# production build read the file for this input (nkpt 18), what does it estimate for a rank holding one complex k (D1) or
# two istwfk > 1 k (D2), and how does it fail on a file written for another rank count (D3: the 14-rank production map
# on 2 ranks) or for another nkpt (D4: 17 entries)? Dry runs only: nothing is computed, no WFK is read.
# usage on msi: bash dryrun_msi.sh NSCF_ABI     (NSCF_ABI = a copy of stage_v4/nb6/SA_SO4/03_abinit_optics/nscf_ibz.abi)
set -uo pipefail
ABI=$(readlink -f "$1")
HERE=$(cd "$(dirname "$0")" && pwd)
W=/data/runs/validation/balanced_k_SA_SO4_dryrun_20261119b   # ..._20261119 (first try): 'abinit --dry-run FILE' asked
                                                          # for a files file (input must come first); kept as is
[ -e "$W" ] && { echo "$W exists; refusing to overwrite" >&2; exit 2; }
[ "$(md5sum < "$ABI" | cut -d' ' -f1)" = a18b555b8f17321ecc57f070f9370493 ] || { echo "nscf_ibz.abi md5 differs" >&2; exit 3; }
source /data/miniforge3/etc/profile.d/conda.sh; conda activate abinit
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 ABI_PSPDIR=/data/pseudo/dojo_nc_pbe_standard
ones=(1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1)
d1=("${ones[@]}"); d1[1]=0                       # rank 0: k 2 (complex)
d2=("${ones[@]}"); d2[0]=0; d2[2]=0              # rank 0: k 1 and k 3 (istwfk 2 and 3)
declare -A MAP=([d1_rank0_k2]="${d1[*]}" [d2_rank0_k1k3]="${d2[*]}" [d3_map14_on_2ranks]="$(cat "$HERE/kpt_distrb")"
                [d4_17_entries]="${ones[*]:1}")
mkdir -p "$W"
for t in d1_rank0_k2 d2_rank0_k1k3 d3_map14_on_2ranks d4_17_entries; do
  mkdir "$W/$t"; cd "$W/$t"
  cp "$ABI" nscf_ibz.abi; printf '%s\n' "${MAP[$t]}" > kpt_distrb
  rc=0; timeout 300 mpirun -np 2 abinit nscf_ibz.abi --dry-run > dry.log 2>&1 < /dev/null || rc=$?
  echo "== $t: kpt_distrb '$(cat kpt_distrb)' rc=$rc"
  grep -h "mkmem =\|should need less than" nscf_ibz.abo 2>/dev/null | sed 's/^/   /'
  grep -h -A3 "kpt_distrb\|Fortran runtime error\|^ *--- !ERROR" dry.log nscf_ibz.abo 2>/dev/null | head -12 | sed 's/^/   /'
done
cd "$W" && md5sum */kpt_distrb */nscf_ibz.abi > MD5SUMS
