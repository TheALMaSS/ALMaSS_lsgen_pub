"""Polygon-type (TOLE) sets that ALMaSS uses when it reads a landscape, as numeric polyref codes.

Derived from the ALMaSS source (github.com/TheALMaSS/ALMaSS_pub) by translating the
element types in each classification function back to the numeric codes of
LE_TypeClass::TranslateEleTypes (Landscape/Elements.cpp):

- FIELD_TYPES   Landscape::ClassificationFieldType. A polygon of these types must belong to a farm and
                every polygon that belongs to a farm must be one of these, or ALMaSS exits
                (Landscape::ReadPolys, "Farm polygon does not belong to a farm" / "does not have element
                type tole_Field"). 218 is listed there but has no element class, so ALMaSS exits on it
                anyway (see FORBIDDEN_TYPES); 215 Vildtager is commented out, so it is NOT a field type.
- TALL_TYPES    Landscape::ClassificationHigh, which includes ClassificationForest: the "high" flag used
                by the openness calculation.
- OPENNESS_TYPES  Landscape::CalculateOpenness: the only types that get an openness score; all other
                polygons get 0.
- RAY_STOP_TYPES  Landscape::LineHighTest: a ray stops at the first cell of these types.
- WATER_SOIL_TYPES  polygons exempt from the soil 1-14 rule (Landscape.cpp soil check, year >= 2026).
"""

FIELD_TYPES = frozenset([20, 26, 27, 33, 35, 55, 56, 214, 216, 401, 402, 403, 404, 405, 406, 407, 408,
                         409, 411, 412] + list(range(500, 529)))

TALL_TYPES = frozenset([5, 8, 9, 11, 15, 16, 40, 41, 50, 55, 56, 57, 60, 70, 75, 97, 115, 130, 211, 212,
                        213, 214, 216, 217, 400, 401, 402, 403, 404, 405, 406, 407, 408, 409, 410, 411,
                        412, 510, 511])

OPENNESS_TYPES = frozenset([20, 26, 27, 33, 35, 70, 95, 110, 205])

RAY_STOP_TYPES = frozenset([121, 122, 140])          # LargeRoad, SmallRoad, HedgeBank

WATER_SOIL_TYPES = frozenset([80, 90, 96, 100])      # Saltwater, Freshwater, River, Coast

# Codes ALMaSS cannot build an element for (exit at start-up): 30 (rejected in Elements.cpp) and 218
# (PermPastureTussockyWet: translated, but NewElement has no case for it); 2112 is 'missing', which makes
# ALMaSS rebuild the map and dump.
FORBIDDEN_TYPES = frozenset([30, 218, 2112])

# Every numeric code LE_TypeClass::TranslateEleTypes knows; any other code makes ALMaSS exit.
# (150 Chameleon is replaced by MAP_CHAMELEON_REPLACE_NUM, 2112 is 'missing'.)
VALID_TYPES = frozenset([5, 8, 9, 11, 12, 13, 14, 15, 16, 17, 20, 26, 27, 31, 33, 35, 40, 41, 50, 55, 56, 57, 58, 60, 69, 70, 75, 80, 90, 94, 95, 96, 97, 98, 100, 101, 110, 115, 118, 121, 122, 123, 130, 140, 141, 150, 160, 201, 202, 203, 204, 205, 206, 207, 208, 209, 210, 211, 212, 213, 214, 215, 216, 217, 218, 219, 220, 221, 222, 223, 224, 225, 226, 300, 301, 302, 303, 304, 400, 401, 402, 403, 404, 405, 406, 407, 408, 409, 410, 411, 412, 413, 500, 501, 502, 503, 504, 505, 506, 507, 508, 509, 510, 511, 512, 513, 514, 515, 516, 517, 518, 519, 520, 521, 522, 523, 524, 525, 526, 527, 528, 529, 530, 999, 2112])

# Field types whose management ALMaSS cannot set for a Danish landscape: Farm::InitiateManagement has no
# "DK" branch for them and exits (Vineyard, OliveGrove, FarmBufferZone, NaturalFarmGrass, GreenFallow,
# FarmFeedingGround, FlowersPerm, AsparagusPerm, OAsparagusPerm).
DK_EXIT_TYPES = frozenset([500, 501, 520, 521, 522, 523, 524, 525, 528])

# Farm types in the farmref: 0-based classifier types + 32 (ALMaSS UserDefinedFarm numbering), 17 types.
FARM_TYPE_RANGE = (32, 48)

# Flower curves that exist in the habitat tables but carry no flowers; never assign them.
EMPTY_CURVES = frozenset([38, 43, 53, 70])
