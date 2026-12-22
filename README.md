# ALMaSS landscape generator for Denmark

Builds the landscapes of the agent-based model ALMaSS (github.com/TheALMaSS/ALMaSS_pub) for all of Denmark from
public registers and map data: 653 landscapes of 10 × 10 km at 1 m resolution, with fields, farms and farm types,
soil, flower curves, elevation, slope and aspect. This repository holds the code that produced the published
landscapes, **version 2026.02** (Zenodo, community `almass`: https://doi.org/10.5281/zenodo.24845879).

The method follows Ziółkowska et al. (2026); the Danish implementation is described in the paper (see
`CITATION.cff`) and, with every rule and threshold, in `docs/method.md`.

## Pipeline

| Stage | Script | Runs | Output |
|---|---|---|---|
| 0 farm classification | `farm_classification/farm_classification.py` | once for the country | field table with ALMaSS crop, element type, farm and farm type (`MarkerInputs_2024.csv`); crop shares per farm type |
| 1 rasterise and stack | `lsgen/part1_rasterize.py` | per landscape | raw 1 m map, 10 m elevation, field lookup |
| 2 clean, element types, polygons | `lsgen/part2_postprocess.py` | per landscape | polygon map and attribute tables (city merge in urban landscapes) |
| 3 ALMaSS files | `lsgen/part3_reformat.py` | per landscape | `<ID>.lsb.gz`, `<ID>.lse`, `<ID>.lss`, `<ID>.lsa`, `<ID>_polyref.txt`, `<ID>_farmref.txt`, `<ID>_farm_ids.csv` |

Stage 3 also sets soil (`lsgen/soil.py`), flower curves (`lsgen/flower_curves.py`), openness as ALMaSS computes it
(`lsgen/openness.py`), and checks every condition under which ALMaSS would stop or mishandle a landscape
(`lsgen/checks.py`); a landscape that fails is not written. File formats: `docs/method.md`, Section S1.8.

## Quick start

```
conda env create -f environment.yml && conda activate almass_lsg

# 1. inputs: see inputs/README.md for the data folder layout and where each file comes from
python farm_classification/download_fvm_data.py 2024 <data>/inputs
python inputs/download_hrl.py <data>/inputs/HRL2018

# 2. Stage 0, once
python farm_classification/farm_classification.py 2024 <data>/inputs <data>/outputs/farm_classification

# 3. Stages 1-3 for all 653 landscapes on a Slurm cluster (4 cores, 48 GB, up to 1 h per landscape)
export SBATCH_ACCOUNT=<account> SBATCH_PARTITION=<partition>
hpc/submit.sh --data <data>                 # or --array 0-9 for a test; --dry-run to check

# one landscape without Slurm
LSGEN_REPO=$PWD LSGEN_DATA=<data> SLURM_ARRAY_TASK_ID=299 bash hpc/run_one.sh   # row 299 = DK_ID300
```

The landscapes are written to `<data>/outputs/part3/`. `notebooks/display_lsb.ipynb` draws a landscape.
`config/dk/runs.csv` lists the 653 landscapes and their extents (rebuilt by `hpc/generate_runs.py` from the
national 10 km grid); the other tables in `config/dk/` set the map layers and buffers (`queries_geodanmark.csv`),
the translation of layer codes to element types (`reclass.csv`) and the flower curve of each element type
(`pn_lookup.csv`).

## Other files that ALMaSS reads

Weather and flower tables are made by separate code (`extras/`) and published with the landscapes. Field-boundary
classes (`extras/boundary_classes/`) were made only for the study areas of the regenerative-farming study and are
not published.

## The paper's analyses

`validation/` holds the scripts behind the numbers, tables and Figs 1-4 of the paper: composition, farm types,
field area, run time, and the comparisons with the earlier ArcGIS-built landscapes and with Basemap04
(`validation/README.md`).

## Reproducibility

Run on the inputs listed in `inputs/MANIFEST.csv`, Stages 0-3 reproduce the published landscapes byte for byte
(checked for DK_ID014, DK_ID116 and DK_ID300). Registers and map products change over time, so a new download
gives different landscapes; record the download dates.

## Licence

BSD 3-Clause (`LICENSE`), except `lsgen/utm2latlng.py`, which is code by Staale from Stack Overflow
(https://stackoverflow.com/a/344083) under CC BY-SA 4.0. The published landscapes, weather files and flower tables
are released under CC BY 4.0 (https://doi.org/10.5281/zenodo.24845879); the input data are subject to the terms of
their providers (`inputs/README.md`).
