# Technical description of the pipeline

*This is the technical supplement (S1) of the paper, written against this repository. It gives the rules, thresholds and file formats of each stage.*

## S1.1 Scope and conventions

This supplement gives the rules, thresholds and file formats of each stage of the pipeline summarised in Section 2.3 of the main text. The pipeline follows the methodology of Ziółkowska et al. (2026). Stage 0 runs once for the whole country; Stages 1–3 run once per 10 × 10 km landscape (Table S1.1).

Conventions used throughout:

- All rasters are in ETRS89 / UTM zone 32N (EPSG:25832). The landscape map has 1 m cells, so a pixel count equals an area in m².
- A **gridcode** is the integer that a map layer burns into the raw map in Stage 1. Gridcodes 0–999 identify layers; every field parcel gets its own gridcode ≥ 1000. Gridcodes are translated to ALMaSS element types (**TOLE** codes) in Stage 2.
- **Polygon** means a connected group of map cells with one polygon number in the final map.
- File names are given as in the repository. `<ID>` is the landscape name (`DK_ID001` … `DK_ID653`).

**Table S1.1.** Stages, scripts and outputs.

| Stage | Script | Runs | Main outputs |
|---|---|---|---|
| 0 Farm classification | `farm_classification/farm_classification.py` | once per register year | `MarkerInputs_2024.csv`, crop shares per farm type |
| 1 Rasterise and stack | `lsgen/part1_rasterize.py` | per landscape | `MapRaw.tif` (1 m), `Elevation_<ID>.tif` (10 m), `fieldsLookup_<ID>.csv` |
| 2 Clean, element types, polygons | `lsgen/part2_postprocess.py` | per landscape | polygon map, attribute table, field and soil tables |
| 3 ALMaSS files | `lsgen/part3_reformat.py` with the helpers in `lsgen/` | per landscape | `.lsb.gz`, `.lse`, `.lss`, `.lsa`, `_polyref.txt`, `_farmref.txt`, `_farm_ids.csv` |

Stages 1–3 are chained for one landscape by `hpc/run_one.sh`; `hpc/submit.sh` submits all landscapes as one Slurm array (Section S1.7).

## S1.2 Input files

Table 1 of the main text lists the datasets. Table S1.2 gives the files that the code reads. Paths are relative to the `inputs/` folder of the data directory (`inputs/README.md`).

**Table S1.2.** Input files read by the pipeline.

| File | Read by | Content used |
|---|---|---|
| `Marker_2024.gpkg` | Stages 0 and 1 | field parcels: `Marknr`, `Journalnr`, `CVR`, `Afgkode`, `IMK_areal`, geometry |
| `Oekologiske_arealer_2024.gpkg` | Stage 0 | `FSjournal` (journal numbers of organic areas) |
| `CHR24.gpkg` | Stage 0 | `CVRNR`, `DYRKODE`, `BSTR1`, `BSTR2`, `BSTR4` (animal counts) |
| `GeoDanmark.gdb` | Stages 1 and 2 | 25 topographic layers (Table S1.7) and the land outline `dkland_26c05_kommuneDissolve` |
| `BES_NATURTYPER_GDB.gdb` | Stage 1 | protected nature types, attribute `Natyp_kode` |
| `Markkrat_2024.gpkg` | Stage 1 | scrub on farmland |
| `GLM_Fortidsminder_2024.gpkg` | Stage 1 | ancient monuments on farmland |
| `DHM_2015.gdb`, raster `DHM2015_terraen_10m` | Stage 1 | terrain elevation, 10 m |
| `USDAsoiltype.gdb` | Stages 2 and 3 | USDA soil-texture class raster |
| `HRL2018/DLT/<ID>.tif`, `HRL2018/IMD/<ID>.tif` | Stage 3 | Copernicus dominant leaf type and imperviousness density 2018, 10 m, clipped per landscape (Copernicus Land Monitoring Service, 2020a, 2020b) |
| `DK_10km_grid.gdb`, layer `DKKN_10km_etrs89_19a24_intersect_dkland_26d28` | `hpc/generate_runs.py` | the 653 landscape squares |

The three agricultural registers are downloaded by `farm_classification/download_fvm_data.py` from the web feature service `https://geodata.fvm.dk/geoserver/ows` (layers `Marker:Marker_<year>`, `Miljoe_og_oekologitilsagn:Oekologiske_arealer_<year>` and `Jordbrugsanalyser:CHR<yy>`), 2,000 features per request. Layers with more than 100,000 features are requested in an 8 × 8 grid of tiles over the bounding box 440,000–900,000 E, 6,050,000–6,420,000 N, with two parallel requests, and duplicates at tile edges are removed on the column `id`.

The landscape list `config/dk/runs.csv` has one row per landscape with its name, its extent (`xmn`, `xmx`, `ymn`, `ymx`; every square is exactly 10,000 × 10,000 m), the input paths, the field table (`farm_classification/MarkerInputs_2024.csv`, relative to the output folder) and the flag `inland` (0 for all 653 landscapes).

## S1.3 Stage 0: farm classification

Stage 0 is run as `python farm_classification/farm_classification.py 2024 <data>/inputs <data>/outputs/farm_classification`. It reads the three registers, builds one record per farm, classifies the farms and writes the field table used by Stage 1. The classification rules follow the original Danish ALMaSS farm-type classification (C.J. Topping, unpublished C++ code `FarmTypeologies_NationalDataset`), adapted from Ziółkowska et al. (2026).

### Crop names and element types

Each declared crop code (`Afgkode`) is translated with the table `farm_classification/afgkode_tov_tole_2024.csv` (columns `afgkode`, `tov_name`, `tole_conv`, `tole_org`, `afgroede`; the further columns `New_tov`, `New_tole_conv` and `New_tole_org` are not read). The table has 317 crop codes and 49 crop names; the 2024 field register contains 303 of these codes (165 parcels have no crop code). A field's ALMaSS crop is `tov_DK<name>` for conventional and `tov_DKO<name>` for organic fields, where a field is organic if its journal number appears in the organic register (below). The element type is `tole_conv` or `tole_org` accordingly. A code missing from the table becomes `Undefined` with element type 20; a field without a crop code gets code 0 and is treated the same way.

**Table S1.3.** Element types of field polygons by crop name (from `afgkode_tov_tole_2024.csv`).

| Crop names | Crop codes | TOLE conventional | TOLE organic |
|---|---|---|---|
| All rotational crops (34 names, e.g. SpringBarley, WinterWheat, Potato, SugarBeets, CloverGrassGrazed1, SetAside) | 212 | 20 Field | 20 Field |
| GrassGrazed_Perm | 15 | 35 PermPasture | 514 OPermPasture |
| GrassLowYield_Perm | 6 | 26 PermPastureLowYield | 515 OPermPastureLowYield |
| Undefined | 8 | 33 PermanentSetaside | 33 PermanentSetaside |
| OrchApple, OrchPear, OrchCherry, OrchOther | 16 | 56 Orchard | 503 OOrchard |
| BushFruit_Perm1, BushFruit_Perm2 | 19 | 504 BushFruit | 505 OBushFruit |
| PlantNursery_Perm | 13 | 214 PlantNursery | 214 PlantNursery |
| ChristmasTrees_Perm | 2 | 506 ChristmasTrees | 507 OChristmasTrees |
| EnergyCrop_Perm | 6 | 508 EnergyCrop | 509 OEnergyCrop |
| FarmForest_Perm | 10 | 510 FarmForest | 511 OFarmForest |
| GrazingPigs_Perm | 1 | 512 PermPasturePigs | 513 OPermPasturePigs |
| FarmYoungForest_Perm | 9 | 516 FarmYoungForest | 517 OFarmYoungForest |

### Farms

Farms are the CVR numbers of the field register. A field without a CVR number is given a fictive CVR derived from its journal number: `9,000,000,000 + (MD5(Journalnr) AND 0x7FFFFFFF)`, using the MD5 hash so that the number is the same on every run and Python version. Fields without CVR that share a journal number therefore form one fictive farm. The farm number (`FARM_ID`) is the position of the CVR in the sorted list of all CVR numbers (0-based).

The farm's crop areas are the declared areas (`IMK_areal`, in ha) summed by crop name; every field with a crop code is counted. Fields without a crop code are left out of the classification.

### Livestock

Animal numbers come from the livestock register (CHR), by species code `DYRKODE` (Table S1.4). They are summed per CVR, rounded to whole animals and converted to cattle equivalents as in the original classification; they are not livestock units.

**Table S1.4.** Livestock numbers per farm.

| `DYRKODE` | Species group | Head count used | Factor |
|---|---|---|---|
| 12 | cattle | `BSTR1 + BSTR2 + BSTR4` | × 1 |
| 15 | pigs | `BSTR1 + BSTR2 + BSTR4` | × 1 |
| 13, 14, 21 | sheep, goats, deer (CHR `DYRTEKST` Får, Geder, Hjorte) | `BSTR2` (total) | ÷ 2.5 |
| all other codes | horses (11), poultry, fur animals and others | `BSTR2` (total) | ÷ 100 |

The total `animals` = cattle + pigs + sheep/2.5 + other/100 is used in the rules below.

### Organic status

The journal numbers of the organic register (`FSjournal`) are matched to the journal numbers of the field register (`Journalnr`). A field whose journal number matches is organic and gets the organic crop name and element type. For the farm type, the organic flag is taken from the livestock input file, which has one row per CVR found in the livestock register and one row without animals for every other farm with organic fields; a farm is flagged organic if any of its fields matched.

### Crop categories

The crop categories used by the rules are read from `farm_classification/CropCategories.csv` (one row per crop name, one 0/1 column per category; Table S1.5).

**Table S1.5.** Crop categories (`CropCategories.csv`).

| Category | Use | Crop names |
|---|---|---|
| Vegetables | Pass 1 | Carrots, MixedVeg, Cabbages, VegSeeds |
| Potatoes | Pass 1 | Potato, PotatoIndustry, PotatoSeed |
| Beet | Pass 1 | SugarBeets |
| Grazing pigs | Pass 2 | GrazingPigs, GrazingPigs_Perm |
| Fodder grass | Pass 3 | CloverGrassGrazed1, GrassGrazed_Perm, GrassLowYield_Perm, GrassTussocky_Perm, FodderGrass, SpringFodderGrass, WinterFodderGrass, MaizeSilage, SpringBarleySilage, SpringBarley_Green, CerealLegume_Whole, SeedGrassRye_Spring, SeedGrassFescue_Spring, CloverSeed, Potato, PotatoIndustry, PotatoSeed, Carrots, MixedVeg, Cabbages (20 names) |
| Grass | no rule uses it | CloverGrassGrazed1–3, GrassGrazed_Perm, GrassLowYield_Perm, GrassTussocky_Perm, FodderGrass, SpringFodderGrass, WinterFodderGrass, SpringBarleyCloverGrass, WinterCloverGrassGrazedSown (11 names) |
| Ignored | left out of the Pass 1 and 2 shares | SetAside, SetAside_AnnualFlower, SetAside_PerennialFlower, SetAside_SummerMow, OptimalFlowerMix1–3 |
| Permanent | removed from the rotation shares | GrassGrazed_Perm, GrassLowYield_Perm, GrassTussocky_Perm, Undefined, OrchApple, OrchPear, OrchCherry, OrchOther, OrchardCrop_Perm, BushFruit_Perm1, BushFruit_Perm2, PlantNursery_Perm, FarmForest_Perm, FarmYoungForest_Perm, ChristmasTrees_Perm, EnergyCrop_Perm, SetAside_PerennialFlower |

Field peas, faba beans and lupins (Legume_Peas, Legume_Beans, Lupines) belong to no category and count as arable crops. All shares are fractions of the farm's total field area, which includes the ignored crops.

### Classification rules

Farms are classified in three passes; within a pass the first rule that applies is used. The organic or conventional variant of a type follows the farm's organic flag, except for OtherFarmTypes, which has no organic variant.

**Table S1.6a.** Farm-type rules.

| Pass | Applies to | Rule | Farm type |
|---|---|---|---|
| 1 | all farms | vegetable share ≥ 0.50 | Vegetable |
| 1 | | total field area < 2 ha | OtherFarmTypes |
| 1 | | potato share ≥ 0.20 | Potato |
| 1 | | beet share ≥ 0.20 | Beet |
| 2 | farms not classified in Pass 1 | animals < 20 and field area < 20 ha | Hobby |
| 2 | | animals < 20 and field area ≥ 20 ha | (left for Pass 3) |
| 2 | | animals ≥ 20 and (cattle + sheep/2.5) / animals ≥ 0.75 | Cattle |
| 2 | | animals ≥ 20 and (pigs / animals ≥ 0.75 or grazing-pig share > 0.15) | Pig |
| 2 | | animals ≥ 20, otherwise | MixedStock |
| 3 | farms with < 20 animals and ≥ 20 ha | fodder-grass share ≥ 0.40 | Cattle |
| 3 | | fodder-grass share ≥ 0.20 | MixedStock |
| 3 | | otherwise | Arable |

**Table S1.6b.** Farm types and their codes. The classifier uses 0–16; the farm reference file uses the code + 32 (32–48), as ALMaSS requires (Section S1.6).

| Code | Conventional | Code | Organic |
|---|---|---|---|
| 0 | ConventionalPig | 8 | OrganicPig |
| 1 | ConventionalCattle | 9 | OrganicCattle |
| 2 | ConventionalArable | 10 | OrganicArable |
| 3 | ConventionalHobby | 11 | OrganicHobby |
| 4 | ConventionalMixedStock | 12 | OrganicMixedStock |
| 5 | ConventionalPotato | 13 | OrganicPotato |
| 6 | ConventionalBeet | 14 | OrganicBeet |
| 7 | ConventionalVeg | 15 | OrganicVeg |
| 16 | OtherFarmTypes | | |

### Crop shares for the rotations

For each farm type, `FarmTypePercentages_2024.txt` gives the mean over its farms of each crop's share of the farm's field area (an unweighted mean of farm shares). For `FarmRotationPercentages_2024.txt` the permanent crops and every share below 0.01 are set to zero, the remaining shares are rescaled to sum to 1 and written as whole percentages (rounded half up, so a column need not sum exactly to 100). `FarmRotationHelperOutput_2024.txt` repeats each crop name as many times as its percentage, as a starting point for the ALMaSS rotation files.

### Outputs of Stage 0

| File | Content |
|---|---|
| `FieldInputs_2024.txt` | per field: farm number, crop code, area (input to the classifier) |
| `AnimalInput_2024.txt` | per farm in the livestock register: organic flag, cattle, pigs, sheep, other |
| `FarmsDataRaw_2024.txt`, `FarmsDataProps_2024.txt` | per farm: crop areas and crop shares with the assigned type |
| `FarmTypePercentages_2024.txt`, `FarmRotationPercentages_2024.txt`, `FarmRotationHelperOutput_2024.txt` | crop shares per farm type (above) |
| `MarkerInputs_2024.csv` | one row per field, 23 columns, among them `FIELD_ID` (1-based row number), `Marknr`, `Journalnr`, `CVR`, `Afgkode`, `organic`, `TOV`, `TOLE`, `FARM_ID`, `FarmType` (0–16) |

In the 2024 table every field has a farm type (no `FarmType` = −1).

## S1.4 Stage 1: rasterising and stacking map layers

### Extent

Each landscape is processed on its square enlarged by a 200 m buffer on every side (10,400 × 10,400 cells of 1 m). Map layers are read for the buffered extent. Field parcels are read for the unbuffered square (all parcels that intersect it), as in the ArcGIS implementation. The buffer is removed in Stage 2.

### Map layers

The layers are defined by `config/dk/queries_geodanmark.csv` (one row per gridcode; rows with `runmode` = 0 are skipped). Each row gives the source layer, an optional attribute query, the gridcode (`yes_val`), the value of cells outside the features (`no_val`, 1 for every map layer), a buffer distance and a theme. The 42 active map rows read 43 layers (the scrub row reads two sources) from four sources: 25 GeoDanmark layers, the protected nature types, scrub on farmland and ancient monuments on farmland (Table S1.7). Two further rows read the field parcels and the land outline, and one row the elevation raster. Inactive rows: pylons (150; no 2026 point layer), churchyards in the built-up theme (225; churchyards are read in the cultural theme as 627), low cover (632) and an unused land-cover row.

**Table S1.7.** Active rows of `queries_geodanmark.csv`. Buffer 0 means the features are burned without buffering.

| Gridcode | Theme | Source layer (file) | Attribute query | Buffer (m) |
|---|---|---|---|---|
| 105 | road | `skraent` (GeoDanmark) | – | 2.5 |
| 110 | road | `vejkant` (GeoDanmark) | – | 1.75 |
| 112 | road | `vejmidte` (GeoDanmark) | `vejkategori` in Cykelbane langs vej, Cykelsti langs vej, Hovedsti, Mindre sti | 1.51 |
| 114 | road | `parkering` (GeoDanmark) | – | 3 |
| 115 | road | `vejmidte` (GeoDanmark) | `overflade` = Ubefæstet and `vejkategori` in Lille vej, Anden vej, Adgangsvej | 1.75 |
| 120 | road | `jernbane` (GeoDanmark) | – | 3.01 |
| 122 | road | `vejmidte` (GeoDanmark) | `overflade` = Befæstet and `vejkategori` in Lille vej, Anden vej, Adgangsvej | 2.25 |
| 125 | road | `vejmidte` (GeoDanmark) | `overflade` = Befæstet and `vejkategori` = Mellem vej | 3 |
| 130 | road | `vejmidte` (GeoDanmark) | `overflade` = Befæstet and `vejkategori` in Stor vej, Fordelingsrute, Gennemfartsrute, Hovedrute | 5 |
| 155 | road | `vindmoelle` (GeoDanmark) | – | 4.01 |
| 205 | builtup | `lavbebyggelse` (GeoDanmark) | – | 0 |
| 210 | builtup | `hoejbebyggelse` (GeoDanmark) | – | 0 |
| 215 | builtup | `bykerne` (GeoDanmark) | – | 0 |
| 220 | builtup | `erhverv` (GeoDanmark) | – | 0 |
| 250 | buildings | `bygning` (GeoDanmark) | – | 0 |
| 310 | nature | `skov` (GeoDanmark) | – | 0 |
| 315 | nature | `kratbevoksning` (GeoDanmark) and `Markkrat_2024` (Markkrat_2024.gpkg) | – | 0 |
| 320 | nature | `sandklit` (GeoDanmark) | – | 0 |
| 325 | nature | `hede` (GeoDanmark) | – | 0 |
| 330 | nature | `vaadomraade` (GeoDanmark) | – | 0 |
| 355 | nature | `BES_NATURTYPER` | `Natyp_kode` = 1 (meadow) | 3 |
| 360 | nature | `BES_NATURTYPER` | `Natyp_kode` = 2 (heath) | 3 |
| 370 | nature | `BES_NATURTYPER` | `Natyp_kode` = 4 (dry grassland) | 3 |
| 375 | nature | `BES_NATURTYPER` | `Natyp_kode` = 5 (salt marsh) | 3 |
| 365 | wetnature | `BES_NATURTYPER` | `Natyp_kode` = 3 (bog) | 3 |
| 380 | wetnature | `BES_NATURTYPER` | `Natyp_kode` = 6 (lake) | 1 |
| 440 | water | `soe` (GeoDanmark) | – | 0 |
| 420 | water | `soe` (GeoDanmark) | – (lake margin) | 2.05 |
| 435 | water | `vandloebsmidte` (GeoDanmark) | `vandloebstype` = Almindelig and `midtebredde` in 0-2.5, Ukendt | 0.95 |
| 425 | water | `vandloebsmidte` (GeoDanmark) | as 435 (stream margin) | 2.01 |
| 436 | water | `vandloebsmidte` (GeoDanmark) | `vandloebstype` = Almindelig and `midtebredde` = 2.5-12 | 3 |
| 426 | water | `vandloebsmidte` (GeoDanmark) | as 436 (stream margin) | 5 |
| 437 | water | `vandloebsmidte` (GeoDanmark) | `vandloebstype` = Almindelig and `midtebredde` = 12- | 5 |
| 427 | water | `vandloebsmidte` (GeoDanmark) | as 437 (stream margin) | 7 |
| 620 | cultural | `dige` (GeoDanmark) | – | 1.2 |
| 625 | cultural | `GLM_Fortidsminder_2024` (GLM_Fortidsminder_2024.gpkg) | – | 0 |
| 627 | cultural | `begravelsesomraade` (GeoDanmark) | – | 0 |
| 630 | cultural | `tekniskareal` (GeoDanmark) | `arealtype` = Sportsanlæg | 0 |
| 635 | cultural | `hegn` (GeoDanmark) | `hegnstype` = Levende | 2 |
| 640 | cultural | `traegruppe` (GeoDanmark) | – | 8 |
| 641 | cultural | `trae` (GeoDanmark) | – | 4 |
| 650 | cultural | `raastofomraade` (GeoDanmark) | – | 0 |
| ≥ 1000 | fields | `Marker_2024` (Marker_2024.gpkg), unbuffered extent | – | 0 |
| 1 (land) / 0 (sea) | sea | `dkland_26c05_kommuneDissolve`, the national land outline (municipality polygons dissolved into land), a layer of the GeoDanmark geodatabase used here | – | 0 |

Attribute queries are written in SQL style and translated to pandas syntax (`=` → `==`, `AND`/`OR` → `and`/`or`).

### Rasterisation and buffering

Features are rasterised at 1 m with `rasterio.features.rasterize`, which burns a cell when its centre falls inside a feature. Of the 43 layers, 27 have a buffer. Buffering is done on the raster, as ArcGIS Euclidean allocation does: the features are first rasterised to a binary mask, the Euclidean distance of every other cell to the nearest feature cell is computed (`scipy.ndimage.distance_transform_edt`), and cells with a distance strictly smaller than the buffer are burned, together with the feature cells. Buffers widen centre lines (roads, paths, railways, streams, hedges, dikes), points (wind turbines, tree groups, individual trees) and some polygon layers (car parks, protected nature types by 3 m, protected lakes by 1 m). Where several layers of one row or one theme overlap, the higher gridcode is kept (`numpy.maximum`).

### Stacking

The themes are stacked in the order of Table S1.8, starting from a map in which every cell is 1 (unclassified background). A later theme overwrites the map wherever its value is greater than 1; across themes, therefore, the order decides, not the gridcode. The theme `cultivable` is part of the order but has no active layer.

**Table S1.8.** Stacking order (later rows overwrite earlier ones).

| Order | Theme | Rule |
|---|---|---|
| 1 | builtup | overwrites where > 1 |
| 2 | nature | overwrites where > 1 |
| 3 | cultivable | (no layer) |
| 4 | fields | overwrites where > 1 (one gridcode per field) |
| 5 | cultural | overwrites where > 1 |
| 6 | water | overwrites where > 1; the cells it writes are remembered |
| 7 | wetnature | overwrites where > 1, except cells written by the water theme |
| 8 | road | overwrites where > 1 |
| 9 | buildings | overwrites where > 1 |
| 10 | sea | cells outside the land outline are set to 0 (sea); skipped for landscapes flagged `inland` |

### Field parcels

The parcels are joined to `MarkerInputs_2024.csv` on the field-level key `Marknr` + `Journalnr` (the journal number alone identifies a farm, not a field), which attaches `FIELD_ID`, `TOV`, `TOLE`, `FARM_ID`, `FarmType` and `organic`. The parcels of the landscape are numbered 1000, 1001, … in reading order, and this gridcode is burned for each parcel; where parcels overlap, the one burned last is kept. The raw map is stored as unsigned 16-bit integers, which limits a landscape to 64,536 parcels. The table `fieldsLookup_<ID>.csv` (gridcode, `FIELD_ID`, `FARM_ID`, `TOV`, `TOLE`, `organic`, `FarmType`) passes the field attributes to Stages 2 and 3.

### Elevation

The window of the buffered extent (1,040 × 1,040 cells of 10 m) is read from `DHM2015_terraen_10m`. Cells with no data, NaN, or values above 1,000 m or below −100 m are filled after stacking, using the raw map: a 10 m cell is water if more than half of its 100 underlying 1 m cells have gridcode 0, 380, 435, 436, 437 or 440 (sea, lakes and streams; the lake and stream margins 420 and 425–427 and bog 365 are not water here). Missing cells over water are set to 0 m; missing cells over land take the value of the nearest valid cell (Euclidean distance transform). The buffered elevation is kept so that slope and aspect can be computed with valid neighbours at the edge of the square (Section S1.6).

### Outputs of Stage 1

| File | Content |
|---|---|
| `part1/<ID>/MapRaw.tif` | raw map, 1 m, uint16, buffered extent |
| `part1/<ID>/Elevation_<ID>.tif` | elevation, 10 m, float32, buffered extent, nodata −9999 |
| `part1/<ID>/fieldsLookup_<ID>.csv` | field attributes by gridcode |

## S1.5 Stage 2: cleaning, element types and polygons

Stage 2 reproduces the ArcGIS scripts `lsgenDK_pt2AB`, `pt2C`, `pt2D` and `pt2E` (E. Ziółkowska and G.B. Groom) and the cleaning sequence of Ziółkowska et al. (2026). Vector steps use polygons made from the raster with `rasterio.features.shapes` (4-connectivity). "Nibbling" a set of cells means replacing each with the value of the nearest cell outside the set (Euclidean distance transform, the open-source equivalent of ArcGIS Nibble; for masks covering more than 0.5 % of the map it is applied per connected component on a patch padded by 10 cells).

### Cleaning steps

**Table S1.9.** Cleaning steps of Stage 2. Areas in m², perimeters in m. The minimum bounding circle is approximated by the circle whose diameter is the diagonal of the minimum rotated rectangle.

| Step | Action | Rule |
|---|---|---|
| 0 | Mask water | cells with gridcode 0, 380, 435, 436, 437 or 440 are marked as water (value −9997 + gridcode) |
| 1 | Vectorise | the masked map is converted to polygons |
| 2 | Remove elongated background | background polygons (gridcode 1) with area / bounding-circle area < 0.05, area / perimeter < 4 and area < 1,500 are nibbled |
| 3 | Remove field fragments | for fields that form more than one polygon, every 4-connected part smaller than 1,000 cells is nibbled |
| 4 | Restore water | cells marked in step 0 get their raw-map gridcode back, also where steps 2–3 nibbled them; remaining no-data cells get gridcode 520 |
| 5 | Assign remaining background | each background polygon is assigned by its border with neighbours (Table S1.10) |
| 6 | Remove field slivers | field polygons with area / bounding-circle area < 0.1 and area / perimeter < 4 whose crop name does not contain "tov" are nibbled (every field crop name of the field table contains "tov", so this step acts only on fields without register attributes) |
| 7 | Dissolve | polygons are dissolved by gridcode and split into single parts; any remaining background becomes gridcode 290 |

In step 5, the border shares are the length of the shared boundary with a class of neighbours divided by the perimeter of the background polygon: RBff, fields (gridcode ≥ 1000); RBroads, gridcodes 115–199; RBbu, gridcodes 210–299 and 650; RBskov, gridcodes 310–315. P/A is perimeter divided by area (in m⁻¹).

**Table S1.10.** Assignment of background polygons in step 5 (first matching rule).

| Rule | Condition | Gridcode | TOLE after reclassification |
|---|---|---|---|
| 1 | RBff ≥ 0.55, area < 2,000, P/A > 0.5 | 160 | 160 FieldBoundary |
| 2 | RBff ≥ 0.10, area < 25 | 160 | 160 FieldBoundary |
| 3 | RBff ≥ 0.55, area ≥ 2,000, P/A < 0.5 | 211 | 210 UnknownGrass |
| 4 | RBbu > 0.25, RBff < 0.25 | 290 | 209 Wasteland |
| 5 | RBroads ≥ 0.9, area < 50 | 122 | 122 SmallRoad |
| 6 | RBroads ≥ 0.5, area < 1,000 | 110 | 13 RoadsideVerge |
| 7 | RBskov ≥ 0.25, area < 1,000, P/A > 0.22 | 217 | 217 WoodlandMargin |
| 8 | RBbu ≥ 0.1, area ≥ 500 | 200 | 9 UrbanVeg |
| 9 | area ≥ 500 | 211 | 210 UnknownGrass |
| 10 | RBroads ≥ 0.25, area < 1,000 | 110 | 13 RoadsideVerge |
| 11 | RBff ≥ 0.1 | 160 | 160 FieldBoundary |
| 12 | otherwise | 211 | 210 UnknownGrass |

### Clipping and reclassification

The cleaned map is rasterised and clipped to the exact 10 × 10 km square, which removes the buffer. Any remaining no-data cell is set to 0. Non-field gridcodes are then translated to element types with `config/dk/reclass.csv` (53 rules, Table S1.11); a gridcode without a rule keeps its value (this applies to 160, which is also TOLE FieldBoundary). Field cells get the element type of their parcel from `fieldsLookup` (20 if the parcel is missing from it).

**Table S1.11.** Reclassification of gridcodes to element types (`config/dk/reclass.csv`).

| Gridcode | Origin | TOLE | Element type |
|---|---|---|---|
| 0 | sea | 80 | Saltwater |
| 105 | `skraent` | 201 | RoadsideSlope |
| 110 | `vejkant`; step 5 | 13 | RoadsideVerge |
| 112 | `vejmidte` (paths) | 123 | Track |
| 114 | `parkering` | 203 | Carpark |
| 115 | `vejmidte` (unpaved) | 123 | Track |
| 120 | `jernbane` | 118 | Railway |
| 122 | `vejmidte` (small); step 5 | 122 | SmallRoad |
| 125 | `vejmidte` (medium) | 122 | SmallRoad |
| 130 | `vejmidte` (large) | 121 | LargeRoad |
| 150 | pylons (inactive) | 212 | Pylon |
| 155 | `vindmoelle` | 211 | WindTurbine |
| 200 | step 5 | 9 | UrbanVeg |
| 205 | `lavbebyggelse` | 11 | Garden |
| 210 | `hoejbebyggelse` | 16 | BuiltUpWithParkland |
| 211 | step 5 | 210 | UnknownGrass |
| 215 | `bykerne` | 8 | UrbanNoVeg |
| 217 | step 5 | 217 | WoodlandMargin |
| 220 | `erhverv` | 8 | UrbanNoVeg |
| 225 | churchyard (inactive) | 204 | Churchyard |
| 250 | `bygning` | 5 | Building |
| 255 | (not produced) | 5 | Building |
| 290 | steps 5 and 7 | 209 | Wasteland |
| 310 | `skov` | 60 | MixedForest |
| 315 | `kratbevoksning`, `Markkrat_2024` | 70 | Scrub |
| 320 | `sandklit` | 100 | Coast |
| 325 | `hede` | 110 | NaturalGrassDry |
| 330 | `vaadomraade` | 205 | NaturalGrassWet |
| 355 | protected meadow | 205 | NaturalGrassWet |
| 360 | protected heath | 94 | Heath |
| 365 | protected bog | 95 | Marsh |
| 370 | protected dry grassland | 110 | NaturalGrassDry |
| 375 | protected salt marsh | 206 | Saltmarsh |
| 380 | protected lake | 90 | Freshwater |
| 420 | lake margin | 98 | RiversidePlants |
| 425, 426, 427 | stream margins | 98 | RiversidePlants |
| 435 | small stream | 207 | Stream |
| 436, 437 | medium and large stream | 96 | River |
| 440 | `soe` | 90 | Freshwater |
| 505 | (not produced) | 160 | FieldBoundary |
| 520 | step 4 (no-data fill) | 98 | RiversidePlants |
| 620 | `dige` | 140 | HedgeBank |
| 625 | ancient monuments | 208 | HeritageSite |
| 627 | `begravelsesomraade` | 204 | Churchyard |
| 630 | `tekniskareal` (sports grounds) | 12 | AmenityGrass |
| 632 | low cover (inactive) | 209 | Wasteland |
| 635 | `hegn` | 130 | Hedges |
| 640 | `traegruppe` | 41 | Copse |
| 641 | `trae` | 213 | IndividualTree |
| 650 | `raastofomraade` | 115 | ActivePit |

### Polygons

Connected cells of equal value are numbered in one pass with `skimage.measure.label` (8-connectivity). Field cells are grouped by their parcel gridcode and all other cells by element type, so that neighbouring fields of the same element type, of the same or of different farms, remain separate polygons. A per-class `scipy.ndimage.label` loop is used if scikit-image is not available.

Small polygons are then nibbled: every polygon of one cell, and every polygon of 2–5 cells unless its element type is 5 Building, 13 RoadsideVerge, 130 Hedges, 211 WindTurbine, 212 Pylon, 213 IndividualTree or 219 Pond. Field polygons are never nibbled. Only the classes whose cells changed are labelled again, and the polygons are renumbered 1, 2, …. Any cell still without a polygon (a gap with no labelled neighbour within reach of the local nibble) is given the polygon of the nearest labelled cell. Farm number and crop name are attached to each final polygon from one of its field cells.

### City merge

Landscapes with more than 50,000 polygons at this point are simplified in their towns. The city zone is the union of the GeoDanmark layers `lavbebyggelse`, `hoejbebyggelse`, `erhverv` and `bykerne`, buffered by 50 m and clipped to the square. Inside the zone every polygon is merged into one new polygon per 8-connected part of the zone, with element type 16 BuiltUpWithParkland, except field polygons and the element types in Table S1.12. A polygon that crosses the edge of the zone keeps its outside part under its own number.

**Table S1.12.** Element types never merged into a city polygon.

| TOLE | Element types |
|---|---|
| 40, 41, 50, 55, 60, 70, 400 | DeciduousForest, Copse, ConiferousForest, YoungForest, MixedForest, Scrub, SwampForest |
| 80, 90, 96, 100, 207, 219, 221 | Saltwater, Freshwater, River, Coast, Stream, Pond, RiverBed |
| 94, 95, 97, 98, 110, 205, 206 | Heath, Marsh, RiversideTrees, RiversidePlants, NaturalGrassDry, NaturalGrassWet, Saltmarsh |

### Soil (Stage 2 table)

Each polygon gets the majority USDA soil-texture class of its 1 m cells. The soil raster (about 30 m) is read for the square and each 1 m row and column is mapped to a soil cell by proportional index. Stage 3 recomputes the soil with the same majority rule plus the land-soil rule (Section S1.6), so the Stage 2 table is kept for reference only.

### Outputs of Stage 2

| File | Content |
|---|---|
| `part2/ATTR/ATTR_<ID>.csv` | one row per polygon: `OBJECTID`, `Value` (polygon number), `Count` (cells), `LINK` (TOLE), `FARM_ID` (national farm number, −1 for non-fields), `TOV` |
| `part2/ascii/ASCII_<ID>.txt`, `part2/ascii/<ID>.tfw` | polygon map as ASCII grid, and its world file |
| `part2/tif/<ID>.tif`, `part2/tif/<ID>_LINK.tif` | polygon numbers and element types as GeoTIFF |
| `part2/Fields/FIELDS_<ID>.csv` | the field lookup of Stage 1 |
| `part2/Soil/SOIL_<ID>.csv` | majority soil per polygon (`OID`, `Value`, `COUNT`, `AREA`, `MAJORITY`) |

## S1.6 Stage 3: ALMaSS files

Stage 3 reads the Stage 2 outputs and the elevation of Stage 1. In the national run it is called with `--consolidate-polys --remove-small-polys --min-poly-area 5 --compress-lsb --pn-lookup config/dk/pn_lookup.csv --soil <USDAsoiltype.gdb> --hrl-dir <HRL2018>`. The operations run in the order below.

### 1. Polygon and farm tables

The polygon table starts from the Stage 2 attribute table: element type (`LINK`), polygon number, area and national farm number. The farm table lists the national farm numbers of the fields in `FIELDS_<ID>.csv`, numbered locally 0, 1, … in ascending order, with the farm type of the field table + 32. Field polygons get the local number of their farm; all other polygons get −1. If a field had no farm number, a nominal farm with the most common farm type of the landscape would be created for it; with fictive CVR numbers this does not occur in the Danish data.

### 2. Landscape manipulations

These replicate the manipulations of the ALMaSS landscape constructor (`lsgen/landscape_manipulations.py`):

1. **Remove small polygons.** Polygons with fewer than 5 cells, except field polygons, are filled from their neighbours: up to 50 passes of a 3 × 3 maximum filter (each cell takes the highest neighbouring polygon number), then any remaining cell takes the nearest polygon.
2. **Consolidate polygons.** As in ALMaSS `ConsolidatePolys`, all polygons of each of the following 16 element types are given the number of the first polygon of that type, so that each type forms a single (non-contiguous) polygon: 8 UrbanNoVeg, 11 Garden, 15 StoneWall, 16 BuiltUpWithParkland, 69 BareRock, 80 Saltwater, 96 River, 97 RiversideTrees, 98 RiversidePlants, 100 Coast, 101 SandDune, 203 Carpark, 204 Churchyard, 208 HeritageSite, 213 IndividualTree, 214 PlantNursery.
3. **Renumber** polygons consecutively over the numbers present on the map.
4. **Centroids.** For each polygon, start at the centre of its bounding box; if that cell is not in the polygon, search outwards in square rings until a cell of the polygon is found; then, of the four axes (horizontal, vertical and the two diagonals) through that cell, take the one with the longest run of polygon cells and move to the middle of that run.
5. **Areas** are recounted from the map.

Farms that no longer have a field polygon in the square (fields lying entirely in the buffer, or merged away by consolidation) are removed from the farm table, and the remaining farms are renumbered from 0. Finally the map and the polygon table are renumbered together to 0 … N − 1 in ascending order. A polygon number on the map without a table row stops the landscape; a table row without cells on the map is dropped.

### 3. Soil

`lsgen/soil.py`, on the final polygon numbers:

1. Majority USDA texture class over the polygon's 1 m cells (soil cells mapped to the 1 m grid by proportional index; codes 0–15 counted).
2. For a polygon that is not water (not TOLE 80, 90, 96 or 100) and whose majority is not a land soil (1–14): the most common land soil among its cells; if it has none, the class of the nearest land-soil cell, searched in the soil raster around the square enlarged by 5 km (or by 50 km if there is no land soil within 5 km) and looked up at the polygon's mean row and column.
3. Water polygons keep their majority class; a polygon with no soil cell at all keeps −9999, which fails the checks.

### 4. Flower curves

`lsgen/flower_curves.py` assigns each polygon a pollen and nectar curve number:

1. **Lookup by element type** from `config/dk/pn_lookup.csv` (109 element types). Rotational fields (20), FlowerStripWithRotation (530) and UnsprayedFieldMargin (31) get −3 (flowers come from the crop); 51 non-habitat types (buildings, roads, water and others) get −1 (no flowers). A polygon type missing from the table stops the landscape.
2. **Forest by leaf type.** For forest polygons (TOLE 40, 50, 60, 510 and 511) the Copernicus dominant leaf type raster (10 m; 1 = broadleaf, 2 = coniferous; Copernicus Land Monitoring Service, 2020a) is repeated onto the 1 m grid, and the broadleaf share = broadleaf / (broadleaf + coniferous) cells of the polygon is computed. Share ≥ 0.70 gives curve 3 (deciduous), share ≤ 0.475 curve 4 (coniferous), otherwise, or without tree cells, curve 5 (mixed).
3. **Built-up with parkland by green share.** The imperviousness density raster (10 m, per cent sealed, values above 100 = no data; Copernicus Land Monitoring Service, 2020b) is averaged over all TOLE 16 cells of the landscape; green share = 1 − mean / 100, and the curve is 84 + min(⌊10 × green share⌋, 9), i.e. one of curves 84–93. One curve is used for the whole landscape, which after consolidation has a single TOLE 16 polygon.

Curves 38, 43, 53 and 70, which carry no flowers in the habitat tables, are never assigned.

**Table S1.13.** Flower curves of the lookup table for the main habitat element types (all 109 rows are in `config/dk/pn_lookup.csv`).

| TOLE | Element type | Curve |
|---|---|---|
| 20, 31, 530 | Field, UnsprayedFieldMargin, FlowerStripWithRotation | −3 |
| 26, 27, 515, 521 | low-yield and tussocky permanent pasture, organic low-yield pasture, NaturalFarmGrass | 82 |
| 35, 210, 512, 513, 514 | PermPasture, UnknownGrass, pig pastures, organic pasture | 73 |
| 33 | PermanentSetaside | 24 |
| 13, 201 | RoadsideVerge, RoadsideSlope | 17 |
| 160, 141, 226, 520 | FieldBoundary, BeetleBank, WaterBufferZone, FarmBufferZone | 27 |
| 130, 140 | Hedges, HedgeBank | 32 |
| 41 / 217 / 70 / 213 | Copse / WoodlandMargin / Scrub / IndividualTree | 95 / 96 / 97 / 98 |
| 55, 516, 517 | YoungForest, farm young forest | 94 |
| 94 / 95 / 110 / 205 / 206 | Heath / Marsh / NaturalGrassDry / NaturalGrassWet / Saltmarsh | 77 / 78 / 79 / 80 / 81 |
| 97, 98 | RiversideTrees, RiversidePlants | 29 |
| 56, 57, 503 | orchards | 41 |
| 504, 505 | bush fruit | 44 |
| 216, 508, 509 | energy crops | 74 |
| 11 / 9, 12, 58 / 209 | Garden / UrbanVeg, AmenityGrass, MownGrass / Wasteland | 34 / 83 / 23 |
| 40, 50, 60, 510, 511 | forests (fallback without leaf-type raster) | 3 / 4 / 5 / 5 / 5 |
| 16 | BuiltUpWithParkland (fallback without imperviousness raster) | 35 |

### 5. Openness

`lsgen/openness.py` re-implements `Landscape::CalculateOpenness`, `CalculateFieldOpennessAllCells` and `LineHighTest` of ALMaSS (`Landscape.cpp`), so that the openness written to the polygon table is the value ALMaSS would compute with `MAP_CALC_OPENNESS` (ALMaSS reads openness from the polygon table). It is computed with numba in parallel over sample cells. The constants are in `lsgen/almass_rules.py` (Table S1.14).

- Only the scored element types get a value; all other polygons get 0.
- Sample cells: the cells (x, y) with x = min x, min x + 10, … ≤ max x and y likewise over the polygon's bounding box, that belong to the polygon. A polygon that no sample cell hits gets 0.
- From each sample cell, 180 line directions are tested: 90 with direction (dx, −1) for dx = −1, −1 + 1/45, …, and 90 with direction (1, dy) for dy = 1, 1 − 1/45, … (offsets accumulated in double precision as in the C++ code). Each line is followed both ways and the shorter distance is taken.
- Along a line, the position after k steps is (x + k·dx, y + k·dy), each truncated to an integer towards zero as in C++. The distance k is returned when the position reaches the map border (x < 1, x ≥ width − 2, y < 1 or y ≥ height − 2), when it falls on a ray-stop type, or when it falls on a tall type and the next position along the line is also tall. There is no maximum distance; the initial value is the larger map dimension (10,000).
- The openness of a sample cell is the minimum over all directions; that of the polygon is the maximum over its sample cells. Distances are counted in steps along the line, so a diagonal step covers √2 cells.

**Table S1.14.** Openness constants (`lsgen/almass_rules.py`, from the ALMaSS source).

| Set | TOLE codes |
|---|---|
| Scored types | 20, 26, 27, 33, 35, 70, 95, 110, 205 |
| Tall types (`ClassificationHigh`) | 5, 8, 9, 11, 15, 16, 40, 41, 50, 55, 56, 57, 60, 70, 75, 97, 115, 130, 211, 212, 213, 214, 216, 217, 400, 401–412, 510, 511 |
| Ray-stop types | 121 LargeRoad, 122 SmallRoad, 140 HedgeBank |

### 6. Elevation, slope and aspect

Slope and aspect are computed from the buffered 10 m elevation before it is clipped, so that cells at the edge of the square have neighbours. The gradient is computed with `numpy.gradient`, i.e. central differences of the four direct neighbours, (z(x+1) − z(x−1)) / 20 m. Slope = arctan(√((∂z/∂x)² + (∂z/∂y)²)) in degrees. Aspect is the downslope direction in degrees clockwise from north (ArcGIS convention), computed as 57.29578 × atan2(∂z/∂y, −∂z/∂x) with ∂z/∂y taken from north to south and converted to compass degrees; cells with zero gradient get −1. Elevation, slope and aspect are then clipped to the square (1,000 × 1,000 cells) with the same offsets. A landscape without elevation stops.

### 7. Checks

Before the polygon and farm tables are written, `lsgen/checks.py` tests every condition under which ALMaSS stops or mishandles a landscape (Table S1.15). If any test fails, the files already written for that landscape are removed and Stage 3 exits with an error. The same checks can be run on a finished folder with `python -m common.checks <folder> [--flower-dir <dir>]`, which can also test that every curve > 0 exists and carries flowers in the habitat tables.

**Table S1.15.** Checks applied before writing (`lsgen/checks.py`).

| Check | ALMaSS behaviour otherwise |
|---|---|
| Map width and height are multiples of 10 | 10 m rasters do not match the map |
| `PolyRefNum` = 0 … N − 1 in order; every map value in 0 … N − 1 | dump and exit |
| `Area` equals the pixel count of the polygon and is > 0 | dump and exit |
| Centroid lies inside its own polygon | dump and exit |
| Soil 1–14 on every polygon except TOLE 80, 90, 96, 100 | exit (landscape year ≥ 2026) |
| Every element type is known to ALMaSS | exit |
| No TOLE 30, 218 or 2112 | exit at start-up or map rebuild |
| No TOLE 500, 501, 520–525, 528 | exit (no Danish management for these field types) |
| Every polygon-table column is an integer without missing values | corrupted read |
| Field types (Table S1.16) have a farm; other types have none | exit |
| `FarmRef` < number of farms | exit |
| Farm types within 32–48 | wrong or no farm type |
| Flower curve is −3, −1 or > 0, and not 38, 43, 53 or 70 | no flowers |
| Header reads `DK Latitude … Longitude …`, with latitude and longitude ≠ 0 | exit if the country is not DK |
| `.lse`, `.lss` and `.lsa` exist, are finite and have the map size / 10 | exit (landscape year 2026) |

**Table S1.16.** Field element types (`FIELD_TYPES`, from `Landscape::ClassificationFieldType`): 20, 26, 27, 33, 35, 55, 56, 214, 216, 401–409, 411, 412 and 500–528. TOLE 215 Vildtager is not a field type.

`config/dk/TOLE_list.csv` (122 element types with names and a field flag, as in ALMaSS) is read only by `notebooks/display_lsb.ipynb`.

### 8. Writing

The files are written as described in Section S1.8. Latitude and longitude in the polygon-table header are those of the upper-left corner of the square, converted from UTM zone 32N.

## S1.7 Run configuration

All 653 landscapes are run as one Slurm array job, one landscape per task, submitted by `hpc/submit.sh --data <data>` after Stage 0. Run times and memory of the national run are reported in Section 3.4 of the main text.

**Table S1.17.** Settings of the national run (`hpc/run_one.sh`, `hpc/submit.sh`).

| Setting | Value |
|---|---|
| Tasks | 653 (array 0–652), at most 50 running at once |
| Resources per task | 4 cores, 48 GB memory, 4 h time limit |
| Threads | `NUMBA_NUM_THREADS` = number of cores of the task (4) |
| Stage 1 | `--buffer 200` (default), themes in the order of Table S1.8 |
| Stage 2 | `--reclass config/dk/reclass.csv --soil USDAsoiltype.gdb --bbox <square> --merge-city --merge-city-threshold 50000 --merge-city-gdb GeoDanmark.gdb --merge-city-layers lavbebyggelse,hoejbebyggelse,erhverv,bykerne` (city buffer 50 m by default) |
| Stage 3 | `--consolidate-polys --remove-small-polys --min-poly-area 5 --compress-lsb --pn-lookup config/dk/pn_lookup.csv --soil USDAsoiltype.gdb --hrl-dir HRL2018` |
| Stage 0 | run once before, output in `outputs/farm_classification/` |

**Software.** `environment.yml` (conda environment `almass_lsg`): Python 3.11, NumPy 2.4.3, SciPy 1.17.1, pandas 3.0.2, GeoPandas 1.1.3, Shapely 2.1.2, rasterio 1.4.4 (GDAL 3.12.3), Fiona 1.10.1, pyproj 3.7.2, scikit-image 0.26.0, numba 0.68.1.

## S1.8 Output file formats

Each landscape has seven files in `outputs/part3/`.

**Table S1.18.** Output files per landscape.

| File | Format |
|---|---|
| `<ID>.lsb.gz` | gzip (level 6) of the binary map: 12 bytes `An LSB File\0`, width and height as little-endian int32, then width × height polygon numbers as little-endian int32, row by row from the north-west corner. A 10 × 10 km map is 10,000 × 10,000 cells (400,000,020 bytes uncompressed). ALMaSS recognises the compression from the file content. |
| `<ID>.lse`, `<ID>.lss`, `<ID>.lsa` | elevation (m), slope (degrees) and aspect (degrees clockwise from north, −1 = flat): 12-byte header (`An LSE File\0`, `An LSS File\0`, `An LSA File\0`), width and height (map size / 10) as int32, then float32 values row by row; 1,000 × 1,000 cells (4,000,020 bytes). The ALMaSS reader (`Landscape::ReadLSFile`) does not test the header text. |
| `<ID>_polyref.txt` | line 1 `DK Latitude <lat> Longitude <lon>`; line 2 the number of polygons; line 3 the tab-separated header `PolyType PolyRefNum Area FarmRef UnsprayedMarginRef SoilType Openness CentroidX CentroidY Elevation Slope Aspect PollenNectarCurve`; then one tab-separated integer row per polygon, sorted by `PolyRefNum`. `UnsprayedMarginRef` is −1. `Elevation`, `Slope` and `Aspect` are 0, because ALMaSS reads them from the 10 m rasters. Centroids are cell coordinates from the north-west corner. |
| `<ID>_farmref.txt` | line 1 the number of farms; then one tab-separated row per farm: local farm number (0 … F − 1), farm type (32–48) |
| `<ID>_farm_ids.csv` | `farm_local`, `farm_national` (`FARM_ID` of Stage 0), `farm_type`, so that farm types can be changed later without rebuilding the landscape |
