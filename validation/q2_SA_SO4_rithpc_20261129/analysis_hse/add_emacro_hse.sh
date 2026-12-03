#!/bin/bash
# Append the '== hse' section to results/stage5/SA_SO4/emacro_cart.txt (run on the Pi, repository root).
# Adapted from ../../q2_SA_Cl_rithpc_20261126/analysis_hse/add_emacro_hse.sh (30 Nov) with the three-way md5 check of
# ../analysis_sciss0/add_emacro_sciss0.sh: ncdump -v emacro_cart runs on msi with the ABINIT env's ncdump, on the mirror
# copy of anaddb_eps_hse_anaddb.nc (md5 checked first: keeper MD5SUMS = Pi copy = msi mirror copy). The existing file
# (sciss0 section, commit f5243d1) is kept byte for byte: the new file is the old bytes followed by the hse section, and
# the check below proves it (prefix cmp against the committed blob + the sciss0 section as dfpt_eps_lf.py parses it).
# Refuses to run twice. Ends with EMACRO_HSE_OK.
set -euo pipefail
REPO=/root/workspace/R012_sulfa-nlo; MIR='~/sulfa-nlo'; F=results/stage5/SA_SO4/emacro_cart.txt
NC=results/stage5/SA_SO4/anaddb_eps_hse_anaddb.nc; BASE=f5243d1
AB=/root/sulfa-nlo-archive/rit-hpc/autobackup/SA_SO4-dfpt_anaddb_hse
NCD=/data/miniforge3/envs/abinit/bin/ncdump
cd "$REPO"
grep -q '^== hse' "$F" && { echo "STOP: $F already has an hse section"; exit 1; }
git show "$BASE:$F" | cmp - "$F" || { echo "STOP: $F differs from $BASE before the append"; exit 1; }
pi=$(md5sum < "$NC" | cut -c1-32)
kp=$(awk '$2 == "anaddb_eps_hse_anaddb.nc" {print $1}' "$AB/work/MD5SUMS")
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
old_size=$(stat -c %s "$F")
{ echo "== hse"; echo "$body"
  echo "(ncdump -v emacro_cart of anaddb_eps_hse_anaddb.nc (md5 ${pi:0:8}; rit-hpc run, anaddb ended $ended), ABINIT env on msi ($(dirname "$(dirname "$NCD")"), ncdump netCDF $ver), $today; appended after the sciss0 section, which is unchanged)"
} >> "$F"
# proof: the first old_size bytes are the committed file; the parsed sciss0 section is identical; hse parses to 9 values
head -c "$old_size" "$F" | cmp - <(git show "$BASE:$F") && echo "prefix of $old_size bytes = $BASE:$F (cmp)"
python3 -I - "$F" "$BASE" <<'PY'
import re, subprocess, sys
f, base = sys.argv[1], sys.argv[2]
def secs(t):
    p = re.split(r"^== (\S+)\s*$", t, flags=re.M)   # the split of scripts/dfpt_eps_lf.py read_emacro
    return {p[i]: p[i + 1] for i in range(1, len(p) - 1, 2)}
new = secs(open(f).read()); old = secs(subprocess.run(["git", "show", f"{base}:{f}"], capture_output=True, text=True, check=True).stdout)
assert sorted(old) == ["sciss0"] and sorted(new) == ["hse", "sciss0"], (sorted(old), sorted(new))
assert new["sciss0"] == old["sciss0"], "sciss0 section changed"
m = re.search(r"emacro_cart\s*=\s*(.*?);", new["hse"], flags=re.S)
v = [float(x) for x in m.group(1).replace("\n", " ").split(",") if x.strip()]
assert len(v) == 9, v
print("sections", sorted(new), "| sciss0 section string-identical to", base, "| hse diagonal", v[0], v[4], v[8])
PY
md5sum "$F"
echo EMACRO_HSE_OK
