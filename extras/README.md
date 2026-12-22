# Extras: other per-landscape files that ALMaSS uses

The pipeline (Stages 0-3) writes the map, polygon, farm and terrain files of each landscape. ALMaSS also reads
the files below; they are made by separate code. Weather and flower tables are published with the landscapes on
Zenodo (https://doi.org/10.5281/zenodo.24845879); field-boundary classes were made only for the study areas of the
regenerative-farming study and are not published.

| File per landscape | Made by | Folder |
|---|---|---|
| `<ID>_era5.pre`, hourly weather 2016-2025 | ERA5-Land point time series (Copernicus Climate Data Store) | `weather/` |
| `flower_resource_<ID>.csv`, flower table of each habitat curve | flower resource model (separate repository) | `flower_tables/` |
| `<ID>_boundary_classes.csv`, four field-boundary vegetation classes | one hidden year of the ALMaSS soil-water model + classifier | `boundary_classes/` |
