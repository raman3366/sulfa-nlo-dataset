#!/bin/bash
# E-field runs read the three full-Sternheimer DDK files as ddki_1WF<pert> (irdddk 1).
set -euo pipefail
cd "$(dirname "$0")"
ln -sfn ddk_xo_1WF541 ddki_1WF541
ln -sfn ddk_yo_1WF542 ddki_1WF542
ln -sfn ddk_zo_1WF543 ddki_1WF543
