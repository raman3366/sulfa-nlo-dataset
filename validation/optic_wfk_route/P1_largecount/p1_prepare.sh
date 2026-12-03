#!/bin/bash
# p1_prepare.sh P1DIR -- fetch the pinned Si-GGA.psp8 and v8/t59.abi of ABINIT 10.0.3 (psp_manifest.tsv: commit
# f77dbb1 = tag 10.0.3, git blob SHA-1 checked by vm/validate/lib/fetch_pinned.py) into the validation cache, copy the
# psp to P1DIR/psp/ and check md5 f4861344 (the T0b record) and v8/t59 = ../T0b/inputs/v8_t59.abi (70230197).
# Run by the first P1 job (D2-P1-gs) on s4. Standard tools only; the fetch is a download from raw.githubusercontent.com
# (no R2). Last line P1_PREPARE_OK or P1_PREPARE_FAIL.
set -uo pipefail
P=${1:?P1DIR}
REPO=${SULFA_REPO:-/home/ubuntu/sulfa-nlo}
SRC=$REPO/validation/optic_wfk_route/P1_largecount
CACHE=${VALIDATE_CACHE:-${SULFA_DATA:-/data}/validate/_cache}/abinit-10.0.3-p1
fail() { echo "P1_PREPARE_FAIL: $*"; exit 1; }
/usr/bin/python3 -I "$REPO/vm/validate/lib/fetch_pinned.py" "$SRC/psp_manifest.tsv" "$CACHE" || fail "fetch_pinned.py"
mkdir -p "$P/psp" || fail "mkdir $P/psp"
cp -f "$CACHE/tests/Psps_for_tests/Si-GGA.psp8" "$P/psp/Si-GGA.psp8" || fail "copy psp"
[ "$(md5sum < "$P/psp/Si-GGA.psp8" | cut -d' ' -f1)" = f4861344137dc89ccaa7f5930949dd50 ] || fail "Si-GGA.psp8 md5"
[ "$(md5sum < "$CACHE/tests/v8/Input/t59.abi" | cut -d' ' -f1)" = 70230197f3f32b42d8eba583d461182a ] || fail "t59.abi md5"
[ "$(md5sum < "$REPO/validation/optic_wfk_route/T0b/inputs/v8_t59.abi" | cut -d' ' -f1)" = 70230197f3f32b42d8eba583d461182a ] || fail "repo v8_t59.abi md5"
( cd "$SRC" && md5sum -c --quiet INPUTS_MD5.txt ) || fail "INPUTS_MD5.txt of the repo copy"
echo "psp $(md5sum < "$P/psp/Si-GGA.psp8" | cut -d' ' -f1) Si-GGA.psp8; inputs md5 OK"
echo P1_PREPARE_OK
