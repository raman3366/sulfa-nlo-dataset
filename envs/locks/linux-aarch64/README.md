# envs/locks/linux-aarch64 — QE and ABINIT envs for ARM64 (piserver, 14 Nov 2026)

Explicit locks (`conda list --explicit --md5`) of the `qe` and `abinit` envs built on piserver (Raspberry Pi 5,
4 × Cortex-A76, Ubuntu 26.04.1 aarch64) under `/data/miniforge3` (Miniforge 26.7.2-0 Linux-aarch64, the same
release as on the GCP VMs and msi; installer sha256 89b786c8d2c8b0fda7553914c1314ae4ddaa094503802f279377b19ac4463cb2,
equal to the GitHub release asset digest and the published `.sha256` file, read 14 Nov 2026).

| File | What |
|---|---|
| `qe.lock.txt`, `qe.list.txt` | QE 7.5 env, 50 packages, OpenMPI 5.0.11 |
| `abinit.lock.txt`, `abinit.list.txt` | ABINIT 10.0.3 env, 58 packages, MPICH 4.3.1 |

Rebuild on another aarch64 machine without solving: `conda create -n qe --file qe.lock.txt` (same for abinit).
`vm/setup.sh` uses the linux-64 locks in `envs/locks/` and refuses non-x86 machines; it was not used here.
The `py` env was not built: the validation scripts compare with the system `/usr/bin/python3` (standard library
only), and a separate analysis venv exists on piserver.

## How the envs were made

The linux-64 locks cannot be installed on aarch64 (other URLs and md5). Every package of the linux-64 list
(`envs/locks/{qe,abinit}.list.txt`) was pinned by **version** (and MPI / BLAS variant), with the only aarch64 builds of
the two codes, and solved once by conda 26.7.2 (libmamba) from conda-forge on 14 Nov 2026. The installed envs equal
the dry-run solutions package for package. `vm/tools/check_env.py --mpi openmpi|mpich`: one MPI per env, no
`external_*` MPI builds.

Every package has a different build hash (the hash covers the platform); the tables list only what differs in
**version or build number**.

### qe (OpenMPI, as linux-64)

| Package | linux-64 (`envs/locks/qe.lock.txt`) | linux-aarch64 | Why |
|---|---|---|---|
| qe | 7.5 h19104ac_2 (build 2, uploaded 2025-12-19) | 7.5 hc91ee90_1 (build 1, 2025-09-24) | the newest of the two aarch64 7.5 builds; h8f6a5eb_0 needs OpenMPI 4 and ELPA 2021 |

All other 49 packages have the same version and build number, including openmpi 5.0.11, elpa 2025.06.001
(mpi_openmpi), fftw 3.3.11 (nompi), hdf5 1.14.6 (mpi_openmpi, build 10), scalapack 2.2.0, libblas/libcblas/liblapack/
liblapacke 3.11.0 build 11 (openblas; build 11 pinned, the solver's default is the newer build 12 of 4 Nov 2026),
libopenblas 0.3.34 (pthreads), ucx 1.22.0, ucc 1.8.0, libfabric 2.7.0, libpmix 5.0.8, libhwloc 2.13.0, gcc runtime
16.2.0. Both qe builds have the same dependency ranges (openmpi >=5.0.8,<6; hdf5 1.14.6 mpi_openmpi; elpa 2025.06.001
mpi_openmpi; scalapack 2.2; fftw >=3.3.10). QE's conda build does not use libxc in either platform.

### abinit (MPICH, as linux-64)

The only aarch64 ABINIT 10.0.3 build, hcc374b7_3 (build 3, uploaded 2026-04-06, gfortran 14.3), was built against
newer libraries than linux-64 h56c00c8_2 (build 2, 2024-12-10, gfortran 13.3): it requires hdf5 1.14.6, libnetcdf
4.9.3, netcdf-fortran 4.6.2 and libxc >=6.2.2,<7. libnetcdf 4.9.3 (mpich) requires libpnetcdf 1.14.1, which requires
mpich >=4.3.1. The compression libraries (blosc, lz4-c, snappy, hdf4, libzip, ...) were pinned back to the linux-64
versions, which the solver accepts.

| Package | linux-64 | linux-aarch64 | Why |
|---|---|---|---|
| abinit | 10.0.3 h56c00c8_2 | 10.0.3 hcc374b7_3 | only aarch64 build |
| hdf5 | 1.14.3 mpi_mpich (build 9) | 1.14.6 mpi_mpich (build 7) | abinit hcc374b7_3 needs 1.14.6 |
| libnetcdf | 4.9.2 mpi_mpich (build 16) | 4.9.3 mpi_mpich (build 2) | abinit needs 4.9.3 |
| netcdf-fortran | 4.6.1 mpi_mpich (build 8) | 4.6.2 mpi_mpich (build 2) | abinit needs 4.6.2 |
| libxc | 4.3.4 (build 4) | 6.2.2 cpu (build 6) + libxc-c 6.2.2 | abinit needs >=6.2.2,<7 |
| libpnetcdf | 1.14.0 mpi_mpich | 1.14.1 mpi_mpich | libnetcdf 4.9.3 needs 1.14.1 |
| mpich | 4.3.0 (build 100) | 4.3.1 (build 100) | libpnetcdf 1.14.1 needs >=4.3.1; lowest allowed taken |
| icu | 75.1 | not installed | aarch64 libxml2 2.13.9 h72433aa_0 does not depend on icu |
| attr, libattr | not installed | 2.5.2 | new dependency of the aarch64 libnetcdf 4.9.3 |

Same version and build number as linux-64: fftw 3.3.10 (mpi_mpich, build 10), libblas/liblapack 3.9.0 build 31
(openblas), libopenblas 0.3.29 (pthreads), ucx 1.18.1, libfabric 2.7.0, libhwloc 2.11.2, libxml2 2.13.9, gcc runtime
16.2.0 and the rest.

**libxc does not enter the sulfa-nlo results.** Production ABINIT inputs use `ixc 11` (ABINIT's native PBE, the
psp8 files' `pspxc 11`; `scripts/make_inputs.py` stops on any other pspxc), and the toptic test does the same, so the
libxc 4 → 6 change is not exercised. hdf5/netcdf only affect file I/O.

## Validation

`NP=4 bash vm/validate/run_all.sh` on piserver, 14 Nov 2026: **PASS with differences**
(`validation/piserver_20261114/RESULT.md`). The QE test-suite (vdw-d3, hse-si111, hse-si222), the D3(BJ) energies
and the ph.x baseline match the linux-64 reference VM at the printed precision; ph.x frequencies differ by at most
0.0074 cm⁻¹. d3hess.x works as on x86. The ABINIT toptic check passes; its optic outputs differ from x86 only in the
last printed digit (relative ≤ 1e-6), and the DDK shortcut is byte-identical to the converged DDK run, as on x86.

Pseudopotentials on piserver (`/data/pseudo`) are a copy of msi's, md5-identical file by file.
