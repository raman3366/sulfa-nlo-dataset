#!/bin/bash
# E-field runs read the three full-Sternheimer DDK files as ddki_1WF<pert> (irdddk 1).
set -euo pipefail
cd "$(dirname "$0")"
ln -sfn ddk_xo_1WF49 ddki_1WF49
ln -sfn ddk_yo_1WF50 ddki_1WF50
ln -sfn ddk_zo_1WF51 ddki_1WF51
