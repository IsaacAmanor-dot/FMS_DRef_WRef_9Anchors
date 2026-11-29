#!/bin/bash
#SBATCH --job-name=2GQG_FMS_9anchors
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --array=1-2
#SBATCH --time=4-00:00:00
#SBATCH --output=002_Denovo.%A_%a.out
#SBATCH --error=002_Denovo.%A_%a.err
set -euo pipefail

if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
    source "$PROJECT_ROOT/000.config.sh"
    exec sbatch --chdir="$ROOT" --partition="$PARTITION" --time="$WALLTIME" \
        --export=ALL "$ROOT/002_Denovo.slurm" "$ROOT"
fi

PROJECT_ROOT="${1:-${SLURM_SUBMIT_DIR:?Missing project root}}"
source "$PROJECT_ROOT/000.config.sh"

module purge
unset LD_LIBRARY_PATH
hash -r
module load "$MODULE_SETUP"

case "$SLURM_ARRAY_TASK_ID" in
  1) method=DRef; prefix=DRef_ON ;;
  2) method=WRef; prefix=WRef_OFF ;;
  *) echo 'Invalid Slurm array index' >&2; exit 1 ;;
esac

scripts="$ROOT/$method/zzz.scripts"
results="$scripts/results"
input="$scripts/dn_generic.in"
completed="$results/${prefix}.completed.denovo_build.mol2"
[[ -s "$input" && -x "$DOCK_BIN" ]] || { echo 'Missing DOCK or input' >&2; exit 1; }
[[ ! -e "$completed" ]] || { echo "Refusing overwrite: $completed" >&2; exit 1; }

cd "$results"
echo "Method: $method; Host: $(hostname); Executable: $DOCK_BIN"
"$DOCK_BIN" -i "$input" -o "$results/${prefix}.denovo.dockout" > "$results/${prefix}.stdout.log" 2>&1
[[ -s "$completed" ]] || { echo "Missing completed molecules: $completed" >&2; exit 1; }
echo "$method complete."
