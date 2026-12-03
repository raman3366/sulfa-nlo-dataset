#!/usr/bin/env bash
# alp_split_test.sh -- P6/P7 split check on the piserver ARM64 optic 10.8.3 (md5 f311c739), AlP k6 nband_sum 38, .FALSE.:
# the full input (lin 11 + SHG 123) against the two one-component inputs make_ar1083_inputs.py writes for P6/P7
# (num_lin_comp = 1 / num_nonlin_comp = 0, and num_lin_comp = 0 / num_nonlin_comp = 1), plus a second run of the lin11
# input in the same folder (the restart case after a power cut: do existing outputs stop optic?).
# Inputs: the P5 AlP input /data/runs/validation/optic1083_arm64/AlP_k6/v1083_F_nb38/v1083_F_nb38.in (nonlin2 off here).
# usage (piserver): bash alp_split_test.sh WORKDIR
set -u
wd=$1; mkdir -p "$wd"; cd "$wd" || exit 2
E=/data/miniforge3/envs/abinit_new
O=/data/runs/antiresonant/build/src/abinit-10.8.3/build/src/98_main/optic
export PATH=$E/bin:$PATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
src=/data/runs/validation/optic1083_arm64/AlP_k6/v1083_F_nb38/v1083_F_nb38.in
echo "optic md5 $(md5sum < $O | cut -d' ' -f1); source $src md5 $(md5sum < $src | cut -d' ' -f1)"
sed 's/^ num_nonlin2_comp = 1,$/ num_nonlin2_comp = 0,/; /^ nonlin2_comp = 123,$/d' $src > alp.in
sed 's/^ num_nonlin_comp = 1,$/ num_nonlin_comp = 0,/; /^ nonlin_comp = 123,$/d' alp.in > alp_lin11.in
sed 's/^ num_lin_comp = 1,$/ num_lin_comp = 0,/; /^ lin_comp = 11,$/d' alp.in > alp_shg123.in
grep -h 'comp' alp.in alp_lin11.in alp_shg123.in
run() { /usr/bin/time -f "%e s %M kB" -o $1.time mpiexec -n 1 $O $1.in > $1.log 2>&1; echo "$1 rc $? $(cat $1.time) $(grep -c 'Calculation completed' $1.log) completed"; }
run alp; run alp_lin11; run alp_shg123
cmp alp_0001_0001-linopt.out alp_lin11_0001_0001-linopt.out && echo "linopt 11: identical"
for x in ChiTotRe ChiTotIm ChiRe ChiIm; do
  cmp alp_0001_0002_0003-$x.out alp_shg123_0001_0002_0003-$x.out && echo "123 $x: identical"; done
md5sum alp_lin11_0001_0001-linopt.out > lin11_first.md5
run alp_lin11
md5sum -c lin11_first.md5 && echo "rerun in place: same linopt"
ls alp_lin11* | sort
vcgencmd get_throttled
