#!/bin/bash
# E-field runs read the three full-Sternheimer DDK files as ddki_1WF<pert> (irdddk 1).
set -euo pipefail
cd "$(dirname "$0")"
ln -sfn ddk_xo_1WF151 ddki_1WF151
ln -sfn ddk_yo_1WF152 ddki_1WF152
ln -sfn ddk_zo_1WF153 ddki_1WF153
