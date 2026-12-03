#!/bin/bash
# E-field runs read the three full-Sternheimer DDK files as ddki_1WF<pert> (irdddk 1).
set -euo pipefail
cd "$(dirname "$0")"
ln -sfn ddk_xo_1WF97 ddki_1WF97
ln -sfn ddk_yo_1WF98 ddki_1WF98
ln -sfn ddk_zo_1WF99 ddki_1WF99
