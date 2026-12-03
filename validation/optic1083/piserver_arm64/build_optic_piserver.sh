#!/bin/bash
# P5 (plan 16 Nov): ABINIT 10.8.3 optic, ARM64, same recipe as msi (validation/optic1083/RESULT.md): CMake Release -O2, dumper pre-generated.
set -e
E=/data/miniforge3/envs/abinit_new
/data/miniforge3/bin/mamba install -y -p $E -c conda-forge --override-channels cmake make pkg-config > /data/build/abinit1083/install_cmake.log 2>&1
export PATH=$E/bin:$PATH
S=/data/runs/antiresonant/build/src/abinit-10.8.3
cd $S && python3 config/scripts/make-cppopts-dumper
rm -rf build && mkdir build && cd build
CC=mpicc FC=mpif90 CXX=mpicxx cmake .. -DCMAKE_BUILD_TYPE=Release -DCMAKE_Fortran_FLAGS_RELEASE="-O2" -DCMAKE_C_FLAGS_RELEASE="-O2" -DCMAKE_CXX_FLAGS_RELEASE="-O2" -DCMAKE_PREFIX_PATH=$E > /data/build/abinit1083/cmake_configure.log 2>&1
make -j3 optic > /data/build/abinit1083/make_optic.log 2>&1
echo "make_optic_rc=$? $(date -u +%FT%TZ)" >> /data/build/abinit1083/make_optic.log
md5sum $S/build/src/98_main/optic >> /data/build/abinit1083/make_optic.log
