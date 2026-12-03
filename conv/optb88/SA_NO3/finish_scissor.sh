#!/bin/bash
# Item 3.6 (reports/item36_20261129/DESIGN.md section 5.3): once both own-hardware scissor runs are done, pull their
# outputs to the Pi with md5 on both ends, check gate G2, and write conv/optb88/SA_NO3/scissor_nc.json with
# scripts/scissor.py --nc (the production NC recipe of results/stage2/SA_NO3/scissor_nc.json).
#   NC HSE06 Gamma, piserver sulfa-queue job I36-SA_NO3optb88-nc_hse90, piserver:/data/runs/item36_optb88/SA_NO3/nc_hse
#   P4 delta_NC,    msi      sulfa-queue job I36-SA_NO3optb88-delta_nc,  msi:/data/runs/item36_optb88/delta_nc/SA_NO3
# Run on the Pi from anywhere: bash conv/optb88/SA_NO3/finish_scissor.sh
# Exit 0: scissor_nc.json written (G2 PASS). Exit 3: a job is not done yet (nothing pulled or written). Any other
# non-zero exit: a check failed (the message says which); scissor_nc.json is not written. Nothing is deleted; an
# existing scissor_nc.json is never overwritten.
set -euo pipefail
REPO=$(cd "$(dirname "$0")/../../.." && pwd)
cd "$REPO"
B=conv/optb88/SA_NO3
NC=$B/scissor/nc_hse
DN=$B/scissor/delta_nc
OUT=$B/scissor_nc.json
NC_JOB=I36-SA_NO3optb88-nc_hse90
DN_JOB=I36-SA_NO3optb88-delta_nc
NC_R=/data/runs/item36_optb88/SA_NO3/nc_hse
DN_R=/data/runs/item36_optb88/delta_nc/SA_NO3
PQ="python3 -I /data/opt/sulfa-runner/sulfa_runner.py --config /data/opt/sulfa-runner/sulfa-runner.json"
NC_FILES="hse_nc_e90.out hse_nc_e90.err hse_nc_e90.time.r0 hse_nc_e90.time.r1 hse_nc_e90.power_before.txt hse_nc_e90.power_after.txt power_samples.txt run.log"
NC_INPUTS="hse_nc_e90.in hse_nc_e90.make.json ref_us_hse_gap.in"
DN_FILES="gamma_pbe.abo gamma_pbe.log gamma_pbe.time gamma_pbeo_EIG gamma_pbeo_GSR.nc gamma_pbeo_GSR_eigenvalues.txt run.log"
die() { echo "finish_scissor: $*" >&2; exit 1; }

[ -e "$OUT" ] && die "$OUT exists already; it is never overwritten (inspect it)"

# 1. both jobs done
s_nc=$(ssh piserver "$PQ status" | awk -v j=$NC_JOB '$1==j{print $2}')
s_dn=$(ssh msi "sulfa-queue status" | awk -v j=$DN_JOB '$1==j{print $2}')
echo "$(date '+%F %T %Z') $NC_JOB: ${s_nc:-?}; $DN_JOB: ${s_dn:-?}"
if [ "$s_nc" != done ] || [ "$s_dn" != done ]; then
  case "$s_nc $s_dn" in *failed*|*cancelled*|*timeout*|*interrupted*) die "a job ended without success: $NC_JOB ${s_nc:-?}, $DN_JOB ${s_dn:-?}";; esac
  echo "not done yet: nothing pulled, nothing written"; exit 3
fi

# 2. pull with md5 on both ends: the remote MD5SUMS.out (written by the job at its end), the live remote md5 and the
#    Pi copy must agree; the staged inputs on the remote must still be the Pi's inputs
pull() {  # pull HOST REMOTE_DIR LOCAL_DIR "FILES" "INPUTS"
  local h=$1 r=$2 l=$3 files=$4 inputs=$5 f
  scp -q "$h:$r/MD5SUMS.out" "$l/MD5SUMS.out.remote.tmp"
  for f in $files; do scp -q "$h:$r/$f" "$l/$f"; done
  ssh "$h" "cd $r && md5sum $files" > "$l/md5.live.tmp"
  (cd "$l" && md5sum $files) > "$l/md5.local.tmp"
  cmp -s "$l/md5.live.tmp" "$l/md5.local.tmp" || die "$h:$r: live remote md5 != Pi copy"
  for f in $files $inputs; do
    w=$(awk -v f="$f" '$2==f{print $1}' "$l/MD5SUMS.out.remote.tmp")
    [ -n "$w" ] || continue                    # files the job does not list (none expected)
    g=$(md5sum < "$l/$f" | cut -c1-32)
    [ "$w" = "$g" ] || die "$l/$f: md5 $g != remote MD5SUMS.out $w"
  done
  mv "$l/MD5SUMS.out.remote.tmp" "$l/MD5SUMS.out"
  mv "$l/md5.live.tmp" "$l/MD5SUMS.remote_live.txt"
  (cd "$l" && md5sum -c --quiet MD5SUMS.out) || die "$l: md5sum -c MD5SUMS.out failed"
  mv "$l/md5.local.tmp" "$l/MD5SUMS.pi.txt"
  ssh "$h" "cat /data/queue/$6/status.json" > "$l/job_status.json" 2>/dev/null || true
  echo "pulled $h:$r -> $l ($(echo $files | wc -w) files, md5 = remote MD5SUMS.out = live remote)"
}
pull piserver $NC_R $NC "$NC_FILES" "$NC_INPUTS" $NC_JOB
pull msi $DN_R $DN "$DN_FILES" "gamma_pbe.abi" $DN_JOB
for f in hse_nc_e90.in hse_nc_e90.make.json ref_us_hse_gap.in; do
  (cd $NC && grep -q "  $f\$" INPUTS_MD5.txt) && (cd $NC && grep "  $f\$" INPUTS_MD5.txt | md5sum -c --quiet) ||
    die "$NC/$f: not the staged input"
done
(cd $DN && grep "  gamma_pbe.abi\$" INPUTS_MD5.txt | md5sum -c --quiet) || die "$DN/gamma_pbe.abi: not the staged input"

# 3. G2 run checks (DESIGN section 7): EXX converged as in production, ABINIT SCF converged
grep -q 'EXX self-consistency reached' $NC/hse_nc_e90.out || die "NC HSE: no 'EXX self-consistency reached'"
grep -q '^!!' $NC/hse_nc_e90.out && grep -q 'JOB DONE.' $NC/hse_nc_e90.out || die "NC HSE: no '!!' / 'JOB DONE.'"
grep -q '=>converged' $DN/gamma_pbe.abo && grep -q 'Calculation completed' $DN/gamma_pbe.abo || die "P4: not converged/completed"
echo "NC HSE: $(grep -c 'est. exchange err' $NC/hse_nc_e90.out) EXX loops, final $(grep 'est. exchange err' $NC/hse_nc_e90.out | tail -1 | sed 's/^ *//')"

# 4. control: scissor.py reproduces the production NC scissor from the production files (all fields but the note)
T=$(mktemp -d)
python3 scripts/scissor.py SA_NO3 --nc --qe-hse-nc validation/hse_nc_crosscheck/SA_NO3/hse_nc_e90.out \
  --delta-abinit validation/hse_nc_crosscheck/delta_nc/SA_NO3/gamma_pbeo_GSR_eigenvalues.txt \
  --us-scissor results/stage2/SA_NO3/scissor.json --json "$T/control.json" > /dev/null
python3 - "$T/control.json" results/stage2/SA_NO3/scissor_nc.json <<'EOF' || die "control: scissor.py does not reproduce results/stage2/SA_NO3/scissor_nc.json"
import json, sys
a, b = (json.load(open(p)) for p in sys.argv[1:3])
d = {k: (a.get(k), b.get(k)) for k in set(a) | set(b) if k != "note" and a.get(k) != b.get(k)}
print("control: production scissor_nc.json reproduced" if not d else f"control differs: {d}")
sys.exit(1 if d else 0)
EOF

# 5. the optB88 NC scissor (DESIGN 5.3)
python3 scripts/scissor.py SA_NO3 --nc --qe-hse-nc $NC/hse_nc_e90.out \
  --delta-abinit $DN/gamma_pbeo_GSR_eigenvalues.txt --us-scissor results/stage2/SA_NO3/scissor.json \
  --system-info $B/system_info.json \
  --note "optB88-vdW geometry (item 3.6); us_comparison is the PBE-D3(BJ)-geometry US scissor" \
  --json "$T/scissor_nc.json" > /dev/null
python3 - "$T/scissor_nc.json" results/stage2/SA_NO3/scissor_nc.json <<'EOF' || die "G2 failed (see above); $OUT not written"
import json, sys
n, p = (json.load(open(f)) for f in sys.argv[1:3])
ok = n["plan_6_3_check"].startswith("pass") and abs(n["qe_minus_abinit_eV"]) <= 0.05
print(f"optB88: E_g(PBE, NC) {n['gap_pbe_eV']} eV, E_g(HSE06, NC) {n['gap_hse_eV']} eV, Delta_HSE^NC {n['delta_hse_eV']} eV, "
      f"QE - ABINIT {n['qe_minus_abinit_eV']} eV ({n['plan_6_3_check']}), delta_NC {n['delta_nc_eV']} eV, "
      f"scissor_NC {n['scissor_eV']} eV = {n['scissor_Ha']} Ha")
print(f"production (PBE-D3(BJ) geometry): scissor_NC {p['scissor_eV']} eV = {p['scissor_Ha']} Ha; "
      f"optB88 - production {round(n['scissor_eV'] - p['scissor_eV'], 4)} eV")
print("G2: " + ("PASS" if ok else "FAIL"))
sys.exit(0 if ok else 1)
EOF
cp "$T/scissor_nc.json" "$OUT"
echo "wrote $OUT md5 $(md5sum < $OUT | cut -c1-32)"
echo "next: python3 scripts/make_ar1083_inputs.py s36"
