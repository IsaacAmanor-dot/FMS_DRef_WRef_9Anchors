# 2GQG FMS: DRef versus WRef (9 anchors)

Reproducible DOCK6.14 de novo molecular-growth comparison with Dynamic Referencing (DRef) and Whole Referencing (WRef) using the same 2GQG focused fragment library.

Both methods use **9 automatically selected anchors**, **9 growth layers**, identical growth and scoring parameters, and write **both standard and completed growth trees**. Only DRef enables dynamic partial references. After growth, the final completed molecules are independently rescored against the same **complete 2GQG reference** using **single Grid + FMS Descriptor Score** (weights 1 and 1, no minimization). Multigrid is explicitly disabled. Top 50 molecules per method are selected by the combined rescored Descriptor Score; their separate FMS values are compared.

## Setup

Place the DOCK6 executable, parameters, molecular files, receptor spheres, and grid files in locations accessible to the checkout. Edit **only `000.config.sh`** to set their paths **relative to the repository root**, focused fragment library names, job settings, and all DOCK parameters. For example, the defaults expect an `inputs/` directory containing the 2GQG files and a sibling `../dock6_dev/` directory. No machine-specific absolute paths are committed. Paths are resolved to absolute paths at runtime, as required by DOCK6.

The focused fragment library must include scaffold, linker, sidechain, and torsion-table files. `descriptor_weight_pharmacophore_score` in `DN` defaults to **10** for continuity with the preceding FMS generation experiment; adjust it in `000.config.sh` before generating inputs if the planned experiment is weight **1**. Both methods always receive the same generation weight. Rescoring weights are independently fixed at 1 each in `RESCORE`.

## Run

```bash
bash 001.write_scripts.sh
bash 002_Denovo.slurm
# After both array tasks finish successfully:
bash 003_rescoring_DRef.sh
bash 004_rescoring_WRef.sh
python3 005.plot_top50_fms.py
```

`002_Denovo.slurm` submits a two-task SLURM array. Both rescoring scripts run directly in the calling shell; they do not submit SLURM jobs. Use a compute node for direct rescoring. The plotting script requires `matplotlib`.

## Output layout

```text
DRef/zzz.scripts/dn_generic.in
DRef/zzz.scripts/rescore_grid_fms.in
DRef/zzz.scripts/results/   # all molecular outputs, growth trees, ranked rescoring, logs
WRef/zzz.scripts/dn_generic.in
WRef/zzz.scripts/rescore_grid_fms.in
WRef/zzz.scripts/results/   # all molecular outputs, growth trees, ranked rescoring, logs
analysis/                     # top-50 figure, CSV, summary, input checksums
```

The project deliberately keeps both generated input files and calculation results under each method's `zzz.scripts/`, as specified for this experiment. Large results are ignored by Git; archive separately when publishing scientific results. Reruns refuse to overwrite existing generated input files or completed molecules.

## Interpretation

FMS is minimized: lower indicates better pharmacophore agreement. Grid + FMS is a combined ranking criterion, so the top 50 selected by Descriptor Score are not necessarily the top 50 by FMS alone. Examine the individual score components as well as their sum. Validate DOCK6 compilation and FMS tags before using the results in a publication.
# FMS_DRef_WRef_9Anchors
