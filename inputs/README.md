# Input data

No input data are kept in this repository. The pipeline reads them from a data folder (`<data>`, given to
`hpc/submit.sh --data`) with this layout:

```
<data>/
├── inputs/
│   ├── Marker_2024.gpkg                field parcels 2024                   Stages 0, 1
│   ├── Oekologiske_arealer_2024.gpkg   organic areas 2024                   Stage 0
│   ├── CHR24.gpkg                      livestock register 2024              Stage 0
│   ├── GeoDanmark.gdb                  GeoDanmark vector data, 12 Jan 2026  Stages 1, 2
│   ├── BES_NATURTYPER_GDB.gdb          protected nature types (§ 3)         Stage 1
│   ├── Markkrat_2024.gpkg              scrub on farmland 2024               Stage 1
│   ├── GLM_Fortidsminder_2024.gpkg     ancient monuments on farmland 2024   Stage 1
│   ├── DHM_2015.gdb                    elevation model 2015, 10 m terrain   Stage 1
│   ├── USDAsoiltype.gdb                 soil map, USDA classes               Stages 2, 3
│   ├── HRL2018/DLT/<ID>.tif            Copernicus dominant leaf type 2018   Stage 3
│   ├── HRL2018/IMD/<ID>.tif            Copernicus imperviousness 2018       Stage 3
│   └── DK_10km_grid.gdb                the 653 landscape squares            hpc/generate_runs.py only
└── outputs/                            written by the pipeline
    ├── farm_classification/            Stage 0
    └── part1/ part2/ part3/            Stages 1-3; part3 holds the ALMaSS files
```

`MANIFEST.csv` lists every input as used for the published landscapes (version 2026.02) with its size and
SHA-256 (for a folder: the SHA-256 of the sorted `sha256sum` list of its files, without GDAL `*.lock` files).
`make_manifest.sh <data>/inputs` writes the same table for your own copy, so that a download can be checked
against it. Registers and map products are updated by their providers; a later download will usually
differ and give different landscapes.

## Where each input comes from

| Input | Provider | How to obtain |
|---|---|---|
| Field parcels, organic areas, livestock register (`Marker_2024`, `Oekologiske_arealer_2024`, `CHR24`) | Danish agricultural agency (Ministry of Food, Agriculture and Fisheries), public WFS `https://geodata.fvm.dk/geoserver/ows` | `python farm_classification/download_fvm_data.py 2024 <data>/inputs` |
| Scrub and ancient monuments on farmland (`Markkrat_2024`, `GLM_Fortidsminder_2024`) | Danish agricultural agency | same WFS, layers `GB_og_bioordninger:Markkrat_2024` and `GB_MFO_og_groenne_krav:GLM_Fortidsminder_2024` |
| GeoDanmark (`GeoDanmark.gdb`) | Klimadatastyrelsen, Dataforsyningen (`https://dataforsyningen.dk`) | GeoDanmark vector data, file geodatabase, version of 12 January 2026 |
| Protected nature types (`BES_NATURTYPER_GDB.gdb`) | Danish Environmental Protection Agency (Danmarks Miljøportal) | national export of § 3 nature types, downloaded April 2026 (the register is updated continuously) |
| Elevation (`DHM_2015.gdb`, raster `DHM2015_terraen_10m`) | Klimadatastyrelsen, Dataforsyningen | Danish Elevation Model 2015, terrain, resampled to 10 m |
| Soil (`USDAsoiltype.gdb`, raster `FAO_ALMaSS_22h25`, USDA soil-texture classes) | Aarhus University (Adhikari et al., 2014) | from the authors; raster values are already ALMaSS soil codes (`config/dk/soil_usda_to_almass.csv`) |
| Copernicus High Resolution Layers 2018 (`HRL2018/`) | Copernicus Land Monitoring Service (EEA) | `python inputs/download_hrl.py <data>/inputs/HRL2018`; the tiles used are listed with their SHA-256 in `hrl2018_sources.tsv` |
| Landscape squares (`DK_10km_grid.gdb`, layer `DKKN_10km_etrs89_19a24_intersect_dkland_26d28`) | the 10 km cells of the Danish national square grid (Det Danske Kvadratnet, DKN) that contain land, prepared at Aarhus University | only needed to rebuild `config/dk/runs.csv`, which is in the repository |

All data are in ETRS89 / UTM zone 32N (EPSG:25832).

## Licences and attribution

Each provider's terms apply to its data and to products derived from it. Danish public geodata from
Dataforsyningen are free under the Danish terms for free geographic data; Copernicus data are free and open under
the Copernicus data policy and require the attribution "Generated using European Union's Copernicus Land Monitoring
Service information" (High Resolution Layers 2018, modified). The agricultural agency's WFS layers, the
Environmental Protection Agency's nature types and the Aarhus University soil map are used under the terms set by
their providers.
