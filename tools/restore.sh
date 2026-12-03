#!/bin/sh
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Anantha Raman Lakshmipathi
#
# Restore the xz-compressed files of this dataset (optic spectrum tables, anaddb netCDF files) next to their
# .xz copies, then check the restored files against XZ_ORIGINAL_MD5SUMS. After this, the paths and md5 values given
# in results/summary.csv match the files. The .xz copies are kept. Needs xz and md5sum.
# Usage: sh tools/restore.sh        (from anywhere; works on the dataset folder that contains this script)
set -eu
cd "$(dirname "$0")/.."
n=0
while read -r sum path; do
    if [ ! -e "$path" ]; then
        xz -dkc -- "$path.xz" > "$path.part" && mv -- "$path.part" "$path"
        n=$((n + 1))
    fi
done < XZ_ORIGINAL_MD5SUMS
echo "restored $n files"
md5sum -c --quiet XZ_ORIGINAL_MD5SUMS && echo "all $(wc -l < XZ_ORIGINAL_MD5SUMS) restored files match their original md5"
