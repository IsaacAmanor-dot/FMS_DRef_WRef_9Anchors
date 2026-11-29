#!/bin/bash
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/000.config.sh"

[[ -x "$DOCK_BIN" ]] || { echo "Missing executable: $DOCK_BIN" >&2; exit 1; }
[[ -f "$SCAFFOLD" ]] || {
    echo "Missing scaffold library: $SCAFFOLD" >&2
    exit 1
}
for file in "$LINKER" "$SIDECHAIN" "$TORENV" \
    "$REFERENCE" "$SPHERES" "${GRID_PREFIX}.bmp" "${GRID_PREFIX}.nrg" \
    "$PARAM_DIR/vdw_de_novo.defn" "$PARAM_DIR/flex.defn" "$PARAM_DIR/flex_drive.tbl"; do
    [[ -s "$file" ]] || { echo "Missing required input: $file" >&2; exit 1; }
done

write_input() {
    local dest="$1" array_name="$2"
    local -n settings="$array_name"
    [[ ! -e "$dest" ]] || { echo "Refusing to replace: $dest" >&2; return 1; }
    while IFS= read -r key; do
        printf '%-60s %s\n' "$key" "${settings[$key]}"
    done < <(printf '%s\n' "${!settings[@]}" | LC_ALL=C sort) > "$dest"
}

for method in DRef WRef; do
    if [[ "$method" == DRef ]]; then dynamic=yes; else dynamic=no; fi
    scripts="$ROOT/${method}/zzz.scripts"
    results="$scripts/results"
    mkdir -p "$results"
    prefix="${method}_ON"
    [[ "$method" == WRef ]] && prefix="WRef_OFF"

    declare -A growth=() rescore=()
    for key in "${!DN[@]}"; do growth[$key]="${DN[$key]}"; done
    for key in "${!RESCORE[@]}"; do rescore[$key]="${RESCORE[$key]}"; done

    growth[descriptor_use_dynamic_reference]="$dynamic"
    growth[dn_output_prefix]="$prefix"
    rescore[ligand_atom_file]="$results/${prefix}.completed.denovo_build.mol2"
    rescore[ligand_outfile_prefix]="$results/Rescored_${prefix}"

    write_input "$scripts/dn_generic.in" growth
    write_input "$scripts/rescore_grid_fms.in" rescore
    echo "$method: generated inputs in $scripts"
    unset growth rescore
done

sha256sum "$DOCK_BIN" > "$ROOT/dock6_executable.sha256"
echo "Configuration generated. Check inputs before submission."
