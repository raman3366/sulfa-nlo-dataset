#!/usr/bin/env bash
# Build the sulfa-nlo analysis venv on a Linux aarch64 machine without sudo and without a system Python 3.12.3
# (piserver: Ubuntu 26.04, system Python 3.14). Same CPython version (3.12.3) and the same wheels as the arya Pi's
# ~/.venvs/sulfa (envs/analysis/requirements-pi.txt). See envs/analysis/README.md.
# usage: bash envs/analysis/build_venv_pbs.sh [VENV=~/.venvs/sulfa] [WHEELHOUSE=/data/wheelhouse/sulfa-analysis-cp312-aarch64]
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
VENV=${1:-$HOME/.venvs/sulfa}
WH=${2:-/data/wheelhouse/sulfa-analysis-cp312-aarch64}
REQ=$HERE/requirements-pi.txt
# python-build-standalone 20240415, CPython 3.12.3, aarch64 glibc, install_only. sha256 identical in the release's
# SHA256SUMS, its .sha256 asset and uv 0.12.13's download-metadata.json (checked 14 Nov 2026).
PBS_NAME=cpython-3.12.3+20240415-aarch64-unknown-linux-gnu-install_only.tar.gz
PBS_URL=https://github.com/astral-sh/python-build-standalone/releases/download/20240415/cpython-3.12.3%2B20240415-aarch64-unknown-linux-gnu-install_only.tar.gz
PBS_SHA256=ec8126de97945e629cca9aedc80a29c4ae2992c9d69f2655e27ae73906ba187d
BASE=$HOME/.local/opt/cpython-3.12.3+20240415
PY=$BASE/python/bin/python3.12

[ "$(uname -m)" = aarch64 ] || { echo "aarch64 only (the pinned wheels are manylinux aarch64)"; exit 1; }
[ -e "$VENV" ] && { echo "$VENV exists; remove it or pass another path"; exit 1; }
if [ ! -x "$PY" ]; then
  dl=$(mktemp -d)
  curl -sSfL -o "$dl/$PBS_NAME" "$PBS_URL"
  echo "$PBS_SHA256  $dl/$PBS_NAME" | sha256sum -c -
  mkdir -p "$BASE"
  tar -xzf "$dl/$PBS_NAME" -C "$BASE" --no-same-owner
  rm "$dl/$PBS_NAME" && rmdir "$dl"
fi
[ "$("$PY" -c 'import platform; print(platform.python_version())')" = 3.12.3 ] || { echo "$PY is not 3.12.3"; exit 1; }
"$PY" -m venv "$VENV"
mkdir -p "$WH"
# wheels: only the files whose sha256 is in requirements-pi.txt are accepted (download once, then offline)
"$VENV/bin/python" -m pip download --disable-pip-version-check --only-binary=:all: --no-deps --require-hashes \
    -r "$REQ" -d "$WH"
"$VENV/bin/python" -m pip install --disable-pip-version-check --no-index --find-links "$WH" --require-hashes \
    --no-deps --only-binary=:all: -r "$REQ"
"$VENV/bin/python" -m pip check
# the venv must freeze to exactly the pins of requirements-pi.txt (pip is pinned there too)
diff <(grep -E '^[A-Za-z0-9_.-]+==' "$REQ" | sed 's/ .*//' | grep -v '^pip==' | sort -f) \
     <("$VENV/bin/python" -m pip freeze | sort -f) && echo "freeze matches requirements-pi.txt"
"$VENV/bin/python" -m pip --version
"$VENV/bin/python" -VV
