#!/bin/bash
# E-field runs read the three full-Sternheimer DDK files as ddki_1WF<pert> (irdddk 1).
set -euo pipefail
cd "$(dirname "$0")"
ln -sfn ddk_xo_1WF163 ddki_1WF163
ln -sfn ddk_yo_1WF164 ddki_1WF164
ln -sfn ddk_zo_1WF165 ddki_1WF165
