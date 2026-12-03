#!/bin/bash
# Write results/stage5/SA_SO4/emacro_cart.txt with its '== sciss0' section (run on the Pi, repository root).
# Same format as results/stage5/SA_Cl/emacro_cart.txt (1945f0d): ncdump -v emacro_cart of the anaddb .nc, made on msi
# with the ABINIT env's ncdump (anaddb 10.0.3 does not print eps_inf in its .abo), on the mirror copy of
# anaddb_eps_sciss0_anaddb.nc (md5 checked: keeper MD5SUMS = Pi copy = msi mirror copy). The hse case is appended later
# after these bytes (as ../../q2_SA_Cl_rithpc_20261126/analysis_hse/add_emacro_hse.sh did for SA_Cl); nothing here
# needs to change for that. Refuses to overwrite an existing file. Ends with EMACRO_SCISS0_OK.
set -euo pipefail
REPO=/root/workspace/R012_sulfa-nlo; MIR='~/sulfa-nlo'; F=results/stage5/SA_SO4/emacro_cart.txt
NC=results/stage5/SA_SO4/anaddb_eps_sciss0_anaddb.nc
AB=/root/sulfa-nlo-archive/rit-hpc/autobackup/SA_SO4-dfpt_anaddb_sciss0
NCD=/data/miniforge3/envs/abinit/bin/ncdump
cd "$REPO"
[ -e "$F" ] && { echo "STOP: $F exists (this script writes the first section only)"; exit 1; }
pi=$(md5sum < "$NC" | cut -c1-32)
kp=$(awk '$2 == "anaddb_eps_sciss0_anaddb.nc" {print $1}' "$AB/work/MD5SUMS")
[ "$pi" = "$kp" ] || { echo "STOP: $NC md5 Pi $pi != keeper MD5SUMS $kp"; exit 1; }
rsync -a --checksum --relative "$NC" msi:$MIR/
ms=$(ssh -o BatchMode=yes msi "md5sum < $MIR/$NC | cut -c1-32")
[ "$pi" = "$ms" ] || { echo "STOP: $NC md5 Pi $pi != msi $ms"; exit 1; }
dump=$(ssh -o BatchMode=yes msi "$NCD -v emacro_cart $MIR/$NC")
ver=$(ssh -o BatchMode=yes msi "$NCD 2>&1 | grep -o 'netcdf library version [0-9.]*' | awk '{print \$4}'")
body=$(echo "$dump" | sed -n '/^ emacro_cart =/,/;$/p')
[ "$(echo "$body" | wc -l)" = 4 ] || { echo "STOP: unexpected ncdump body"; echo "$dump"; exit 1; }
ended=$(python3 -I -c "import json,sys; print(json.load(open(sys.argv[1]))['ended_at'][:16] + 'Z')" "$AB/queue/status.json")
today=$(TZ=Asia/Kolkata date +'%-d %b %Y')
{ echo "== sciss0"; echo "$body"
  echo "(ncdump -v emacro_cart of anaddb_eps_sciss0_anaddb.nc (md5 ${pi:0:8}; rit-hpc run, anaddb ended $ended), ABINIT env on msi ($(dirname "$(dirname "$NCD")"), ncdump netCDF $ver), $today; section hse to be added when the HSE-scissor case finishes)"
} > "$F"
# proof: the section parses as scripts/dfpt_eps_lf.py read_emacro parses it (9 values, section sciss0 only)
python3 -I - "$F" <<'PY'
import re, sys
t = open(sys.argv[1]).read()
p = re.split(r"^== (\S+)\s*$", t, flags=re.M)
sec = {p[i]: p[i + 1] for i in range(1, len(p) - 1, 2)}
assert sorted(sec) == ["sciss0"], sorted(sec)
m = re.search(r"emacro_cart\s*=\s*(.*?);", sec["sciss0"], flags=re.S)
v = [float(x) for x in m.group(1).replace("\n", " ").split(",") if x.strip()]
assert len(v) == 9, v
print("section sciss0 parses to 9 values; diagonal", v[0], v[4], v[8])
PY
md5sum "$F"
echo EMACRO_SCISS0_OK
