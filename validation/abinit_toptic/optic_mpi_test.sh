#!/bin/bash
# Test T2 (fleet plan, 30 Oct 2026): is ABINIT 10.0.3 `optic` under MPI quality-neutral and faster?
# Runs the tutorial toptic_1 (GS + DDK) once, then optic toptic_2 serially and with 4 and 16 MPI ranks, each in its
# own copy of the directory, and compares every linopt / ChiTotRe / ChiTotIm column with the serial run.
# Accept (PLAN rule "shown by a test"): every column agrees within 1e-6 of that component's maximum |value|.
set -euo pipefail
source /data/miniforge3/etc/profile.d/conda.sh; conda activate abinit
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for v in ALLREDUCE BCAST REDUCE BARRIER; do export MPIR_CVAR_${v}_POSIX_INTRA_ALGORITHM=mpir; done
W=/data/validate/optic_mpi; mkdir -p $W/psp/Pseudodojo_nc_sr_04_pw_largecore_psp8 $W/base; cd $W/base
R=https://raw.githubusercontent.com/abinit/abinit/10.0.3/tests
curl -fsSL -o toptic_1.abi $R/tutorespfn/Input/toptic_1.abi
curl -fsSL -o toptic_2.abi $R/tutorespfn/Input/toptic_2.abi
for p in Ga-low.psp8 As.psp8; do
  curl -fsSL -o $W/psp/Pseudodojo_nc_sr_04_pw_largecore_psp8/$p $R/Psps_for_tests/Pseudodojo_nc_sr_04_pw_largecore_psp8/$p
done
export ABI_PSPDIR=$W/psp
t0=$(date +%s); mpirun -np 4 abinit toptic_1.abi > log1 2> err1; echo "toptic_1 (abinit, 4 ranks): $(( $(date +%s) - t0 )) s"
for n in 1 4 16; do
  rm -rf $W/np$n; mkdir $W/np$n; cd $W/np$n
  ln -s $W/base/* . 2>/dev/null || true
  rm -f toptic_2_* log2* err2*
  t0=$(date +%s)
  if [ $n = 1 ]; then optic toptic_2.abi > log2 2> err2; else mpirun -np $n optic toptic_2.abi > log2 2> err2; fi
  echo "optic np=$n: rc=$? $(( $(date +%s) - t0 )) s; $(grep -m1 -i 'mpi_procs' log2 || true)"
  cd $W/base
done
python3 - "$W" <<'EOF'
import glob, os, sys
W = sys.argv[1]
def cols(p):
    rows = []
    for l in open(p):
        if not l.strip() or l.lstrip().startswith("#"):
            continue
        try:
            rows.append([float(x) for x in l.split()])
        except ValueError:
            continue
    return list(zip(*rows))
ok, worst = True, 0.0
ref = sorted(glob.glob(f"{W}/np1/toptic_2_*-linopt.out") + glob.glob(f"{W}/np1/toptic_2_*-ChiTot*.out"))
if not ref:
    sys.exit("no serial optic outputs")
for n in (4, 16):
    for p in ref:
        q = p.replace("/np1/", f"/np{n}/")
        if not os.path.exists(q):
            print(f"np{n}: missing {os.path.basename(q)}"); ok = False; continue
        a, b = cols(p), cols(q)
        if len(a) != len(b) or any(len(x) != len(y) for x, y in zip(a, b)):
            print(f"np{n}: shape differs in {os.path.basename(p)}"); ok = False; continue
        for x, y in zip(a[1:], b[1:]):
            m = max(abs(v) for v in x) or 1.0
            d = max(abs(u - v) for u, v in zip(x, y)) / m
            worst = max(worst, d)
            if d > 1e-6:
                ok = False
    print(f"np{n}: compared {len(ref)} files")
print(f"worst relative deviation {worst:.2e}: {'PASS' if ok else 'FAIL'} (tolerance 1e-6 of each column's max)")
EOF
