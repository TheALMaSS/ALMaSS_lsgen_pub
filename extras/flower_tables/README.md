# Flower tables: `flower_resource_<ID>.csv`

Each polygon of a landscape carries a pollen and nectar curve number (Stage 3, `lsgen/flower_curves.py`).
The flower table of a landscape gives, for each curve, the daily flower, pollen and nectar resource that ALMaSS
reads. The tables are built by the flower resource model from plant community composition (Danish FRC
data), flowering phenology driven by the landscape's weather, and per-species pollen and nectar production.

The code and its inputs are released in their own repository, https://github.com/TheALMaSS/ALMaSS_Flower. The
published tables match ALMaSS_Flower version 1.0.0: the habitat composition, production and
flower longevity files named in the first line of each table are byte-identical to `data/habitats/habitat_stacks_DK.csv`,
`data/production/species_production.csv` and `data/longevity/flower_longevity.csv` of that repository.
