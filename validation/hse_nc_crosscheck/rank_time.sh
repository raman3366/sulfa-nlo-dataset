#!/usr/bin/env bash
# per-rank peak memory: /usr/bin/time -v around each MPI rank -> $TIME_PREFIX.r<rank>
exec /usr/bin/time -v -o "${TIME_PREFIX:-time}.r${OMPI_COMM_WORLD_RANK:-${PMI_RANK:-0}}" "$@"
