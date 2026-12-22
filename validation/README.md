# The paper's analyses

Scripts behind the numbers, tables and Figs 1-4 of the paper. Set two folders first:

```
export LSGEN_DATA=<data>            # the pipeline's data folder (inputs/, outputs/)
export VALIDATION_DIR=<work>        # reference data (below) and results
cd validation
```

| Script | Paper | Output in `$VALIDATION_DIR` |
|---|---|---|
| `composition.py` | Sections 3.1-3.2, Table 2 | `composition_by_tole.csv`, `per_landscape_stats.csv`, `table2.csv` |
| `paper_numbers.py` (after `composition.py`) | Sections 3.1-3.3, Table 3 (farm types) | printed |
| `field_area.py` | Section 3.1 (field area outside the land outline; about 32 GB of memory) | printed |
| `runtime.py` (`sacct ... \| python runtime.py`, see the script) | Section 3.4 (CPU hours and allocated core-hours) | `runtime_national_run.csv` |
| `arcgis_compare.py`, then `arcgis_tole_diff.py` | Section 3.5, Fig. 4a-b | `arcgis_vs_open_by_landscape.csv`, `arcgis_vs_open_skipped.csv`, `arcgis_vs_open_by_tole.csv` |
| `basemap_compare.py <first> <last>` (row ranges of `config/dk/runs.csv`, e.g. 0 100, 100 200, ...), then `basemap_summary.py` | Section 3.6, Fig. 4c-d | `basemap_parts/`, `basemap_vs_open_by_landscape.csv`, `basemap_confusion.npy` |
| `paper_figures.py [1,2,3,4,5]` (after `composition.py`, `runtime.py` and both comparisons) | Figs 1-5 as published | `fig1.pdf` ... `fig5.pdf` and `.png` (600 dpi) |
| `arcgis_margins_verges.py` (after `arcgis_compare.py`) | Section 4.2 (field margins and road verges, by urban simplification) | printed |
| `urban_simplification.py` | Sections 2.6 and 4.2 (effect of the simplified urban areas) | `urban_simplification_by_landscape.csv` |

`groups.py` defines the element groups of Fig. 2 and Fig. 4; `paths.py` the folders and file readers.

Reference data in `$VALIDATION_DIR`:

- `arcgis/ATTR_store/ATTR_<ID>.csv`, `arcgis/Fields/FIELDS_<ID>.csv`, `arcgis/TFW/<ID>.tfw`: Stage-2 raster
  attribute tables, field tables and world files of the Danish landscapes built earlier with the ArcGIS
  implementation (2021 field register; 502 study areas, numbered differently). These ArcGIS-based landscape models
  are not public, so the comparison can be rerun only by those who hold them; the scripts document how it was done.
- `basemap04/lu_agg_2021.tif`: Basemap04, land use 2021 at 10 m (Levin, 2022).

The paper's Fig. 5 (Osmia bicornis per landscape) draws results of ALMaSS model runs that are not made here;
`paper_figures.py` draws it only when `OSMIA_RESULTS` points to the folder with those results
(`ecags_final_by_landscape.csv`, `landscape_drivers/landscape_table.csv`).
