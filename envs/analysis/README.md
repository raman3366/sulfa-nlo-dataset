# Analysis Python environment (Pi and piserver)

The project's Python analysis (`scripts/optic_analysis.py`, `scripts/expedge_rows.py`, `scripts/optics_tools.py`,
`scripts/build_kdp_models.py`, `scripts/make_inputs.py`, `scripts/check_cifs.py`, `scripts/compare_to_xrd.py`, the
`validation/*/cmp_*.py` helpers) runs in one venv, `~/.venvs/sulfa`: CPython 3.12.3 on linux aarch64 with the 18
packages in `requirements-pi.txt`. Each package is pinned to one wheel by its sha256. These are the package versions
of the VM conda `py` env (`envs/locks/py.lock.txt`: numpy 2.5.4, scipy 1.18.1, ase 3.29.0, spglib 2.8.0, gemmi
0.7.5), but with PyPI wheels and Python 3.12.3 in place of conda-forge builds and 3.12.16. On 13 Nov,
`make_inputs.py` was run once through `uv` with the same pins.

The heavy-run environments are separate conda envs from `envs/locks/` (QE, ABINIT, and the VM `py` env with PySCF
2.14.0 for `scripts/ff_hyperpol_ionpair_SAPonly.py` and dftd3 for `vm/validate/qe_d3_reference.py`). Nothing in the
analysis imports netCDF4, h5py, pandas or matplotlib. `validation/optic_evk_rerun/cmp_nc.py` is standard-library
Python, but it reads `ncdump` text, and `ncdump` comes from the ABINIT conda env (libnetcdf), not from this venv.

## arya Pi (reference, built 28 Oct 2026)

- Base interpreter: Ubuntu 24.04's `/usr/bin/python3.12`, i.e. 3.12.3 (GCC 13.3.0 build).
- Built with `/usr/bin/python3 -m venv /root/.venvs/sulfa`, as `pyvenv.cfg` records. The packages are binary
  wheels from PyPI. The `REQUESTED` markers show which ones were named directly: pip (upgraded to 26.2.2), ase, gemmi,
  matplotlib, numpy, pandas, scipy and spglib. The rest came in as dependencies, unpinned at the time.
- `requirements-pi.txt` was generated on 14 Nov 2026 from the installed `*.dist-info` (name, version, WHEEL tag set)
  and the PyPI JSON API: for each package, the one PyPI file with the same tag set, and that file's sha256.
- To rebuild it on an Ubuntu 24.04 aarch64 machine:
  `/usr/bin/python3.12 -m venv ~/.venvs/sulfa && ~/.venvs/sulfa/bin/python -m pip install --require-hashes --no-deps --only-binary=:all: -r envs/analysis/requirements-pi.txt`

## piserver (built 14 Nov 2026)

piserver's system Python is 3.14 and there is no sudo, so the base interpreter is python-build-standalone CPython
3.12.3. It comes from release `20240415`, file `cpython-3.12.3+20240415-aarch64-unknown-linux-gnu-install_only.tar.gz`,
sha256 `ec8126de97945e629cca9aedc80a29c4ae2992c9d69f2655e27ae73906ba187d`. Three sources give the same hash: the
release's `SHA256SUMS`, the asset's `.sha256` file, and uv 0.12.13's `download-metadata.json`. It is the file
`uv python install 3.12.3` would fetch. It is unpacked in `~/.local/opt/cpython-3.12.3+20240415/`.

```
bash envs/analysis/build_venv_pbs.sh            # -> ~/.venvs/sulfa, wheels cached in /data/wheelhouse/sulfa-analysis-cp312-aarch64
```

The script:
1. downloads and checks the interpreter if it is missing;
2. runs `python3.12 -m venv`;
3. runs `pip download --require-hashes`, which accepts only the listed wheel files;
4. runs `pip install --no-index --require-hashes --no-deps --only-binary=:all:` from the wheelhouse;
5. runs `pip check` and checks that `pip freeze` equals the pins.

The same script built a second venv in a scratch folder on 14 Nov. It matched as well.

Check, 14 Nov 2026 (`validation/piserver_20261114/ANALYSIS_ENV.md`): the 7,645 files in site-packages, outside
`__pycache__`, have identical sha256 on the Pi and on piserver. On both machines, every RECORD hash matches its
installed file. Only the interpreter itself differs: Ubuntu's 3.12.3 build on glibc 2.39 against
python-build-standalone's 3.12.3 build on glibc 2.43. The re-run analyses give the same bytes on both machines.

Use on piserver: `~/.venvs/sulfa/bin/python scripts/optic_analysis.py ...`. Run it from a copy of the repo, for
example `~/sulfa-nlo`.
