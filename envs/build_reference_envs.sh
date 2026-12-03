#!/usr/bin/env bash
# Build the sulfa-nlo reference software environments ONCE (on GCP VM snlo-r1, 28 Oct 2026) and export exact lock files.
# Every other machine (the GCP VMs, own hardware msi) is then built from envs/locks/*.lock.txt by vm/setup.sh, so all are
# identical.
#
#   bash build_reference_envs.sh        (as user ubuntu on the VM; needs sudo for the data disk)
#
# Pins (PLAN.md rev. 3.1 section 4.1; reference/plan_research_2026-10-28/plan_software_result.json):
#   qe     : Quantum ESPRESSO 7.5, conda-forge build h19104ac_2 (OpenMPI 5, ScaLAPACK, ELPA), OpenBLAS
#   abinit : ABINIT 10.0.3 build h56c00c8_2 plus the exact mpich 4.3.0 and 9 library builds of the list pinned on
#            28 Oct 2026 (vm/envs/abinit.spec)
#   py     : Python 3.12, PySCF 2.14.0, ASE 3.29.0, spglib 2.8.0, gemmi 0.7.5, phonopy, numpy, scipy, h5py, pandas
set -euo pipefail

DATA_DEV=/dev/disk/by-id/google-data
DATA=/data
MF_VER=26.7.2-0
MF=Miniforge3-${MF_VER}-Linux-x86_64.sh

# 1. persistent data disk (never re-format a disk that already has a filesystem)
if ! sudo blkid "$DATA_DEV" >/dev/null 2>&1; then
    sudo mkfs.ext4 -q -m 0 -E lazy_itable_init=0,lazy_journal_init=0,discard -L snlo-data "$DATA_DEV"
fi
sudo mkdir -p "$DATA"
mountpoint -q "$DATA" || sudo mount -o discard,defaults "$DATA_DEV" "$DATA"
grep -q 'LABEL=snlo-data' /etc/fstab || echo 'LABEL=snlo-data /data ext4 discard,defaults,nofail 0 2' | sudo tee -a /etc/fstab >/dev/null
sudo chown ubuntu:ubuntu "$DATA"
mkdir -p "$DATA/locks" "$DATA/dl"

# 2. Miniforge, checksum-verified
cd "$DATA/dl"
if [ ! -x "$DATA/miniforge3/bin/conda" ]; then
    curl -fsSLO "https://github.com/conda-forge/miniforge/releases/download/${MF_VER}/${MF}"
    curl -fsSLO "https://github.com/conda-forge/miniforge/releases/download/${MF_VER}/${MF}.sha256"
    sha256sum -c "${MF}.sha256"
    bash "$MF" -b -p "$DATA/miniforge3"
fi
# shellcheck disable=SC1091
source "$DATA/miniforge3/etc/profile.d/conda.sh"
conda config --set channel_priority strict
conda config --set always_yes true

# 3. environments
conda env list | grep -q '^qe ' || conda create -n qe -c conda-forge \
    "qe=7.5=h19104ac_2" "libblas=*=*openblas"
conda env list | grep -q '^abinit ' || conda create -n abinit -c conda-forge \
    "abinit=10.0.3=h56c00c8_2" "mpich=4.3.0=h1a8bee6_100" "fftw=3.3.10=mpi_mpich_hbcf76dd_10" \
    "hdf5=1.14.3=mpi_mpich_h7f58efa_9" "libnetcdf=4.9.2=mpi_mpich_h344dfa8_16" \
    "netcdf-fortran=4.6.1=mpi_mpich_h2e543cf_8" "libpnetcdf=1.14.0=mpi_mpich_hdce4f7b_100" \
    "libxc=4.3.4=hd8f1df9_4" "libopenblas=0.3.29=pthreads_h94d23a6_0" \
    "libblas=3.9.0=31_h59b9bed_openblas" "liblapack=3.9.0=31_h7ac8fdf_openblas"
conda env list | grep -q '^py ' || conda create -n py -c conda-forge \
    "python=3.12" "pyscf=2.14.0" "ase=3.29.0" "spglib=2.8.0" "gemmi=0.7.5" phonopy numpy scipy h5py pandas

# 4. lock files and a version record
for e in qe abinit py; do
    conda list -n "$e" --explicit --md5 > "$DATA/locks/$e.lock.txt"
    conda list -n "$e" > "$DATA/locks/$e.list.txt"
done
{
    echo "built: $(date -u +%FT%TZ) on $(hostname) ($(lscpu | sed -n 's/^Model name:\s*//p'))"
    echo "miniforge: $MF_VER"
    conda run -n qe pw.x -h 2>&1 | head -0 || true
    echo "qe: $(conda list -n qe '^qe$' | tail -1)"
    echo "abinit: $(conda run -n abinit abinit --version 2>&1 | tail -1)"
    echo "optic: $(ls "$DATA/miniforge3/envs/abinit/bin/optic")"
    echo "pyscf: $(conda run -n py python -c 'import pyscf; print(pyscf.__version__)')"
} > "$DATA/locks/versions.txt"
cat "$DATA/locks/versions.txt"
echo "ENVS OK"
