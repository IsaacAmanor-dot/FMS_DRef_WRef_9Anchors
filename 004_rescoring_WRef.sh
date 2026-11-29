#!/bin/bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/000.config.sh"
method=WRef
prefix=WRef_OFF
scripts="$ROOT/$method/zzz.scripts"
results="$scripts/results"
input="$scripts/rescore_grid_fms.in"
[[ -s "$results/${prefix}.completed.denovo_build.mol2" && -s "$input" ]] || { echo 'Missing completed molecules or rescoring input' >&2; exit 1; }
[[ ! -e "$results/Rescored_${prefix}_ranked.mol2" ]] || { echo 'Refusing to overwrite ranked output' >&2; exit 1; }
cd "$results"
"$DOCK_BIN" -i "$input" -o "$results/${prefix}.rescore_grid_fms.dockout" > "$results/${prefix}.rescore_grid_fms.log" 2>&1
[[ -s "$results/Rescored_${prefix}_ranked.mol2" ]] || { echo 'No ranked rescored MOL2 produced; inspect DOCK output' >&2; exit 1; }
echo "$method Grid + FMS rescoring complete."
