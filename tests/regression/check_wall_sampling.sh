#!/usr/bin/env bash
# SPDX-FileCopyrightText: 2026 DOPAMINE contributors
# SPDX-License-Identifier: AGPL-3.0-only
#
# Run the wallsample case, restart it from the step-7 checkpoint and check the wall shear sample files.
#
#   check_wall_sampling.sh <np> <workroot>
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd "$here/../.." && pwd)"
np="$1"; workroot="$2"
workdir="$workroot/wallsample_np${np}"
"$here/run_case.sh" wallsample "$workdir" "$np"

restart="$workdir/restart"
rm -rf "$restart"
mkdir -p "$restart"
cp -r "$workdir/case" "$workdir/case_sample_wall_walls.nc" "$restart/"
ln -sf "$(readlink -f "$workdir/mesh.msh")" "$restart/mesh.msh"
sed 's/^  checkpoint_interval = 7/  checkpoint_interval = 7\n  restart_enabled = .true.\n  restart_dir = '"'"'case'"'"'\n  restart_step = 7/' \
  "$workdir/case.input" > "$restart/case.input"
cd "$restart"
# shellcheck disable=SC2086
"${MPIRUN:-mpirun}" -np "$np" ${MPIRUN_FLAGS:---bind-to none} "${DOPAMINE_BIN:-$root/build/dopamine}" case.input > run.log 2>&1 \
  || { tail -20 run.log >&2; exit 1; }
exec python3 "$here/check_wall_sampling.py" "$workdir/case_sample_wall_walls.nc" \
  "$restart/case_sample_wall_walls.nc" "$workdir/case_stats.csv"
