"""
farm_classification.py

Full farm classification pipeline in a single script.

Usage:
  python farm_classification.py <year> <data_dir> [output_dir]

Example:
  python farm_classification/farm_classification.py 2024 <data>/inputs <data>/outputs/farm_classification

Reads (from data_dir):
  Marker_{year}.gpkg              — GLR crop/field polygons
  Oekologiske_arealer_{year}.gpkg — organic field registrations
  CHR{yy}.gpkg                    — CHR animal registrations

Writes (to output_dir, default .):
  FieldInputs_{year}.txt            — per-field crop/area data (FarmTypeologies input)
  AnimalInput_{year}.txt            — per-farm animal data (FarmTypeologies input)
  FarmsDataRaw_{year}.txt           — per-farm raw areas before classification
  FarmsDataProps_{year}.txt         — per-farm crop proportions + farm type
  FarmTypePercentages_{year}.txt    — mean crop % per farm type
  FarmRotationPercentages_{year}.txt — rotation-ready crop %, permanent removed, rounded
  FarmRotationHelperOutput_{year}.txt — expanded rotation helper for ALMaSS .rot files
  MarkerInputs_{year}.csv           — 23-column ALMaSS field input file
"""

import math
import sys
import hashlib
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import geopandas as gpd
import pandas as pd


# ===========================================================================
# Farm classification constants (from the C++ FarmTypeologies_NationalDataset of C.J. Topping)
# ===========================================================================

HOBBY_ANIMAL_THRESHOLD   = 20
HOBBY_AREA_THRESHOLD     = 20      # ha
CATTLE_THRESHOLD         = 0.75
CATTLE_GRASS_THRESHOLD   = 0.40
PIG_THRESHOLD            = 0.75
MIXED_STOCK_GRASS_MINIMUM = 0.20
POTATO_FARM_MINIMUM      = 0.20
BEET_FARM_MINIMUM        = 0.20
VEG_FARM_MINIMUM         = 0.50
MIN_PIG_FARM_GRAZING     = 0.15

TOF_CONV_PIG         = 0
TOF_CONV_CATTLE      = 1
TOF_CONV_ARABLE      = 2
TOF_CONV_HOBBY       = 3
TOF_CONV_MIXED_STOCK = 4
TOF_CONV_POTATO      = 5
TOF_CONV_BEET        = 6
TOF_CONV_VEG         = 7
TOF_ORG_PIG          = 8
TOF_ORG_CATTLE       = 9
TOF_ORG_ARABLE       = 10
TOF_ORG_HOBBY        = 11
TOF_ORG_MIXED_STOCK  = 12
TOF_ORG_POTATO       = 13
TOF_ORG_BEET         = 14
TOF_ORG_VEG          = 15
TOF_OTHER            = 16
TOF_FOOBAR           = 17

FARM_TYPE_NAMES = [
    "ConventionalPig", "ConventionalCattle", "ConventionalArable",
    "ConventionalHobby", "ConventionalMixedStock", "ConventionalPotato",
    "ConventionalBeet", "ConventionalVeg",
    "OrganicPig", "OrganicCattle", "OrganicArable",
    "OrganicHobby", "OrganicMixedStock", "OrganicPotato",
    "OrganicBeet", "OrganicVeg", "OtherFarmTypes",
]

def load_crop_categories(script_dir: Path):
    """Load tov_name category sets from CropCategories.csv (next to this script)."""
    csv_path = script_dir / 'CropCategories.csv'
    df = pd.read_csv(csv_path)
    def _set(col):
        return set(df.loc[df[col] == 1, 'crop'].tolist())
    return (
        _set('GRASS_NAMES'),
        _set('POTATO_NAMES'),
        _set('BEET_NAMES'),
        _set('VEG_NAMES'),
        _set('GRAZE_PIG_NAMES'),
        _set('FODDER_GRASS_NAMES'),
        _set('PERMANENT_NAMES'),
        _set('Ignore'),
    )

# tov_name sets used for farm type classification — loaded from CropCategories.csv at startup
(GRASS_NAMES, POTATO_NAMES, BEET_NAMES, VEG_NAMES, GRAZE_PIG_NAMES,
 FODDER_GRASS_NAMES, PERMANENT_NAMES, IGNORE_NAMES) = load_crop_categories(Path(__file__).parent)


# ===========================================================================
# FarmData and FarmClassifier
# ===========================================================================

@dataclass
class FarmData:
    farm_id: int
    crop_areas: list = field(default_factory=lambda: [0.0] * 500)
    total_field_area: float = 0.0
    total_crop_area: float = 0.0
    total_grass_area: float = 0.0
    total_beet_area: float = 0.0
    total_potato_area: float = 0.0
    total_veg_area: float = 0.0
    total_grazing_pig: float = 0.0
    cattle: float = 0.0
    pigs: float = 0.0
    sheep: float = 0.0
    other: float = 0.0
    organic: bool = False
    farm_type: int = TOF_FOOBAR

    def add_area(self, crop_index: int, area: float):
        self.crop_areas[crop_index] += area


class FarmClassifier:
    """Encapsulates all FarmTypeologies state and operations for one classification run."""

    def __init__(self, out_dir: Path, year: int, afgkode_tov_name: dict):
        self.out_dir = out_dir
        self.year = year
        self.afgkode_tov_name = afgkode_tov_name
        self.farms: list[FarmData] = []
        self.cropnames: list[str] = []
        self.ft_cpcts: list[list[float]] = [[0.0] * 200 for _ in range(TOF_FOOBAR)]
        self._farm_id_index: dict[int, int] = {}

    # -----------------------------------------------------------------------
    # Crop/farm lookup helpers
    # -----------------------------------------------------------------------

    def _get_tov_name(self, afgkode: int) -> str:
        name = self.afgkode_tov_name.get(afgkode)
        if name is None:
            print(f'WARNING: No tov_name mapping for afgkode {afgkode}, defaulting to Undefined')
            return 'Undefined'
        return name

    def _check_farm_id(self, farm_id: int) -> int:
        idx = self._farm_id_index.get(farm_id, -1)
        if idx == -1:
            idx = len(self.farms)
            self.farms.append(FarmData(farm_id=farm_id))
            self._farm_id_index[farm_id] = idx
        return idx

    def _check_farm_id_no_add(self, farm_id: int) -> int:
        return self._farm_id_index.get(farm_id, -1)

    def _check_crop_name(self, tov_name: str) -> int:
        for i, name in enumerate(self.cropnames):
            if name == tov_name:
                return i
        self.cropnames.append(tov_name)
        return len(self.cropnames) - 1

    # -----------------------------------------------------------------------
    # File readers
    # -----------------------------------------------------------------------

    def read_data_crops(self, fname: str):
        with open(fname) as f:
            tokens = f.read().split()
        it = iter(tokens)
        headers = [next(it) for _ in range(5)]
        if headers[-1] != 'ALMaSScode':
            sys.exit(f'Column error in {fname}')

        last_farm_id = -99999
        farm_index = 0
        while True:
            try:
                next(it)  # FID
                farm_id    = int(next(it))
                cropcode   = int(next(it))
                area       = float(next(it))
                almass_ele = int(next(it))
            except StopIteration:
                break
            if farm_id != last_farm_id:
                farm_index = self._check_farm_id(farm_id)
                last_farm_id = farm_id
            if almass_ele in (20, 35):
                tov_name = self._get_tov_name(cropcode)
                crop_index = self._check_crop_name(tov_name)
                self.farms[farm_index].add_area(crop_index, area)

    def read_data_animals(self, fname: str):
        with open(fname) as f:
            tokens = f.read().split()
        it = iter(tokens)
        headers = [next(it) for _ in range(6)]
        if headers[-1] != 'ANDET':
            sys.exit(f'Column error in {fname}')

        while True:
            try:
                farm_id = int(next(it))
                organic = int(next(it))
                cattle  = int(next(it))
                pigs    = int(next(it))
                sheep   = int(next(it))
                other   = int(next(it))
            except StopIteration:
                break
            idx = self._check_farm_id_no_add(farm_id)
            if idx == -1:
                continue
            self.farms[idx].cattle = max(cattle, 0)
            self.farms[idx].pigs   = max(pigs, 0)
            self.farms[idx].sheep  = max(sheep, 0) / 2.5
            self.farms[idx].other  = max(other, 0) / 100.0
            if organic == 1:
                self.farms[idx].organic = True

    # -----------------------------------------------------------------------
    # Output
    # -----------------------------------------------------------------------

    def output1(self, fname: str):
        with open(fname, 'w') as out:
            out.write('FarmID\tFarm Type\tTotal Crop Area')
            for name in self.cropnames:
                out.write(f'\t{name}')
            out.write('\tNo.Cattle\tNo.Pigs\tNo.Sheep\tNo.Other\n')
            for farm in self.farms:
                out.write(f'{farm.farm_id}\t{farm.farm_type}\t{farm.total_field_area}')
                for i in range(len(self.cropnames)):
                    out.write(f'\t{farm.crop_areas[i]}')
                out.write(f'\t{farm.cattle}\t{farm.pigs}\t{farm.sheep}\t{farm.other}\n')

    # -----------------------------------------------------------------------
    # Classification
    # -----------------------------------------------------------------------

    def calc_crop_proportions(self):
        for farm in self.farms:
            farm.total_field_area = sum(farm.crop_areas[:500])
            if farm.total_field_area > 0.0:
                farm.crop_areas = [a / farm.total_field_area for a in farm.crop_areas]

    def assign_farm_type(self):
        # Pass 1: veg, tiny, potato, beet
        for farm in self.farms:
            pct_grass = pct_crops = pct_veg = pct_beet = pct_potatoes = pct_graze_pig = 0.0
            for i, name in enumerate(self.cropnames):
                area = farm.crop_areas[i]
                if name in IGNORE_NAMES:
                    pass  # excluded from classification thresholds, kept in rotation output
                elif name in GRASS_NAMES:
                    pct_grass += area
                elif name in POTATO_NAMES:
                    pct_potatoes += area; pct_crops += area
                elif name in BEET_NAMES:
                    pct_beet += area; pct_crops += area
                elif name in VEG_NAMES:
                    pct_veg += area; pct_crops += area
                elif name in GRAZE_PIG_NAMES:
                    pct_graze_pig += area; pct_crops += area
                else:
                    pct_crops += area
            farm.total_crop_area  = pct_crops
            farm.total_grass_area = pct_grass
            farm.total_potato_area = pct_potatoes
            farm.total_beet_area  = pct_beet
            farm.total_veg_area   = pct_veg
            farm.total_grazing_pig = pct_graze_pig

            if farm.total_veg_area >= VEG_FARM_MINIMUM:
                farm.farm_type = TOF_ORG_VEG if farm.organic else TOF_CONV_VEG
            elif farm.total_field_area < 2:
                farm.farm_type = TOF_OTHER
            elif farm.total_potato_area >= POTATO_FARM_MINIMUM:
                farm.farm_type = TOF_ORG_POTATO if farm.organic else TOF_CONV_POTATO
            elif farm.total_beet_area >= BEET_FARM_MINIMUM:
                farm.farm_type = TOF_ORG_BEET if farm.organic else TOF_CONV_BEET

        # Pass 2: hobby and livestock-based
        for farm in self.farms:
            if farm.farm_type != TOF_FOOBAR:
                continue
            animals = farm.cattle + farm.pigs + farm.sheep + farm.other
            if animals < HOBBY_ANIMAL_THRESHOLD:
                if farm.total_field_area < HOBBY_AREA_THRESHOLD:
                    farm.farm_type = TOF_ORG_HOBBY if farm.organic else TOF_CONV_HOBBY
                continue
            is_cattle = (farm.cattle + farm.sheep) / animals >= CATTLE_THRESHOLD
            is_pig = (farm.pigs / animals >= PIG_THRESHOLD) or (farm.total_grazing_pig > MIN_PIG_FARM_GRAZING)
            if farm.organic:
                farm.farm_type = TOF_ORG_CATTLE if is_cattle else (TOF_ORG_PIG if is_pig else TOF_ORG_MIXED_STOCK)
            else:
                farm.farm_type = TOF_CONV_CATTLE if is_cattle else (TOF_CONV_PIG if is_pig else TOF_CONV_MIXED_STOCK)

        # Pass 3: grass-heavy arable fallback
        for farm in self.farms:
            if farm.farm_type != TOF_FOOBAR:
                continue
            area_fodder_grass = sum(
                farm.crop_areas[i]
                for i, name in enumerate(self.cropnames)
                if name in FODDER_GRASS_NAMES
            )
            if area_fodder_grass >= CATTLE_GRASS_THRESHOLD:
                farm.farm_type = TOF_ORG_CATTLE if farm.organic else TOF_CONV_CATTLE
            elif area_fodder_grass >= MIXED_STOCK_GRASS_MINIMUM:
                farm.farm_type = TOF_ORG_MIXED_STOCK if farm.organic else TOF_CONV_MIXED_STOCK
            else:
                farm.farm_type = TOF_ORG_ARABLE if farm.organic else TOF_CONV_ARABLE

    # -----------------------------------------------------------------------
    # Aggregated crop percentage outputs
    # -----------------------------------------------------------------------

    def calc_farm_type_crop_pct(self):
        self.ft_cpcts = [[0.0] * len(self.cropnames) for _ in range(TOF_FOOBAR)]
        areas = [0.0] * TOF_FOOBAR
        for farm in self.farms:
            ty = farm.farm_type
            if farm.total_field_area > 0:
                areas[ty] += 1
            for i in range(len(self.cropnames)):
                self.ft_cpcts[ty][i] += farm.crop_areas[i]
        for t in range(TOF_FOOBAR):
            for i in range(len(self.cropnames)):
                self.ft_cpcts[t][i] = 0.0 if areas[t] < 0.001 else self.ft_cpcts[t][i] / areas[t]

        with open(self.out_dir / f'FarmTypePercentages_{self.year}.txt', 'w') as out:
            out.write('Farm Type')
            for name in self.cropnames:
                out.write(f'\t{name}')
            out.write('\n')
            for i in range(TOF_FOOBAR):
                out.write(FARM_TYPE_NAMES[i])
                for j in range(len(self.cropnames)):
                    out.write(f'\t{self.ft_cpcts[i][j]}')
                out.write('\n')

    def calc_farm_rotation_pcts(self):
        for i, name in enumerate(self.cropnames):
            for t in range(TOF_FOOBAR):
                if name in PERMANENT_NAMES or self.ft_cpcts[t][i] < 0.01:
                    self.ft_cpcts[t][i] = 0.0
        for t in range(TOF_FOOBAR):
            total = sum(self.ft_cpcts[t])
            scale = 0.0 if total < 0.001 else 1.0 / total
            for i in range(len(self.cropnames)):
                self.ft_cpcts[t][i] *= scale

        with open(self.out_dir / f'FarmRotationPercentages_{self.year}.txt', 'w') as out:
            out.write('Farm Type:')
            for t in range(TOF_FOOBAR):
                out.write(f'\t{FARM_TYPE_NAMES[t]}')
            out.write('\n')
            for i, name in enumerate(self.cropnames):
                out.write(name)
                for t in range(TOF_FOOBAR):
                    out.write(f'\t{int(math.floor(100 * self.ft_cpcts[t][i] + 0.5))}')
                out.write('\n')

    def save_rotation_helper_output(self):
        with open(self.out_dir / f'FarmRotationHelperOutput_{self.year}.txt', 'w') as out:
            for t in range(TOF_FOOBAR):
                out.write(FARM_TYPE_NAMES[t])
                for i, name in enumerate(self.cropnames):
                    count = int(math.floor(100 * self.ft_cpcts[t][i] + 0.5))
                    for _ in range(count):
                        out.write(f'\t{name}')
                out.write('\n')

    # -----------------------------------------------------------------------
    # Full run (convenience)
    # -----------------------------------------------------------------------

    def run(self, field_txt: str, animal_txt: str) -> dict[int, int]:
        """Run the full classification pipeline. Returns farm_id -> farm_type mapping."""
        self.read_data_crops(field_txt)
        self.read_data_animals(animal_txt)
        self.output1(str(self.out_dir / f'FarmsDataRaw_{self.year}.txt'))
        self.calc_crop_proportions()
        self.assign_farm_type()
        self.output1(str(self.out_dir / f'FarmsDataProps_{self.year}.txt'))
        self.calc_farm_type_crop_pct()
        self.calc_farm_rotation_pcts()
        self.save_rotation_helper_output()
        return {farm.farm_id: farm.farm_type for farm in self.farms}


# ===========================================================================
# Pipeline constants
# ===========================================================================

DYRKODE_KVAEG      = {12}
DYRKODE_SVIN       = {15}
DYRKODE_FAAR       = {13, 14, 21}
FICTIVE_CVR_PREFIX = 9_000_000_000


# ===========================================================================
# Afgkode mapping loader
# ===========================================================================

def load_afgkode_mapping(year: int) -> tuple[dict, dict, dict]:
    """Load afgkode->tov_name and afgkode->tole from afgkode_tov_tole_{year}.csv."""
    csv_path = Path(__file__).parent / f'afgkode_tov_tole_{year}.csv'
    if not csv_path.exists():
        raise FileNotFoundError(
            f'Mapping file not found: {csv_path}\n'
            f'Create afgkode_tov_tole_{year}.csv next to farm_classification.py'
        )
    df = pd.read_csv(csv_path, dtype={'afgkode': int, 'tov_name': str, 'afgroede': str},
                     usecols=['afgkode', 'tov_name', 'tole_conv', 'tole_org', 'afgroede'])
    afgkode_tov_name  = dict(zip(df['afgkode'], df['tov_name']))
    afgkode_tole_conv = dict(zip(df['afgkode'], df['tole_conv'].astype(int)))
    afgkode_tole_org  = dict(zip(df['afgkode'], df['tole_org'].astype(int)))
    print(f'Loaded {len(afgkode_tov_name)} afgkode mappings from {csv_path.name}')
    return afgkode_tov_name, afgkode_tole_conv, afgkode_tole_org


# ===========================================================================
# Helpers
# ===========================================================================

def find_file(data_dir: Path, stem: str) -> Path:
    p = data_dir / f'{stem}.gpkg'
    if p.exists():
        return p
    raise FileNotFoundError(f'Could not find {stem}.gpkg in {data_dir}')


def journalnr_to_fictive_cvr(journalnr: str) -> int:
    h = int(hashlib.md5(str(journalnr).encode()).hexdigest(), 16)
    return FICTIVE_CVR_PREFIX + (h & 0x7FFFFFFF)


def assign_fictive_cvr(marker: pd.DataFrame) -> tuple[pd.DataFrame, int]:
    marker = marker.copy()
    marker['CVR'] = pd.to_numeric(marker['CVR'], errors='coerce')
    no_cvr_mask = marker['CVR'].isna()
    marker.loc[no_cvr_mask, 'CVR'] = (
        marker.loc[no_cvr_mask, 'Journalnr'].map(journalnr_to_fictive_cvr)
    )
    marker['CVR'] = marker['CVR'].astype(int)
    return marker, int(no_cvr_mask.sum())


def build_cvr_to_farm_id(marker: pd.DataFrame) -> dict:
    unique_cvrs = sorted(marker['CVR'].unique())
    return {cvr: i for i, cvr in enumerate(unique_cvrs)}


# ===========================================================================
# Step 1 helpers — build FarmTypeologies inputs
# ===========================================================================

def build_field_inputs(marker: pd.DataFrame, cvr_to_farm_id: dict) -> pd.DataFrame:
    df = pd.DataFrame({
        'CVR':      marker['CVR'],
        'Afgkode':  pd.to_numeric(marker['Afgkode'], errors='coerce'),
        'AnmAreal': pd.to_numeric(marker['IMK_areal'], errors='coerce').fillna(0.0),
        'GB':       pd.to_numeric(marker['GB'], errors='coerce').fillna(0).astype(int),
    })
    df['ALMaSScode'] = np.where(df['GB'] == 1, 20, 35)
    df['ALM_ID'] = df['CVR'].map(cvr_to_farm_id)
    df = df.dropna(subset=['ALM_ID', 'Afgkode']).copy()
    df['ALM_ID'] = df['ALM_ID'].astype(int)
    df['Afgkode'] = df['Afgkode'].astype(int)
    df = df.reset_index(drop=True)
    df['FID'] = df.index + 1
    return df[['FID', 'ALM_ID', 'Afgkode', 'AnmAreal', 'ALMaSScode']].rename(
        columns={'Afgkode': 'AfgKode'}
    )


def build_animal_inputs(chr_gdf: pd.DataFrame, cvr_to_farm_id: dict,
                        organic_cvrs: set) -> pd.DataFrame:
    # Use raw head counts as intended by the original C++ (col comments: "no. cattle",
    # "no. pigs", "no. other animals"). Per-species head count rules:
    #   Cattle (12): BSTR1+BSTR2+BSTR4 = Bulls+Heifers+Cows (genuine breakdown)
    #   Pigs   (15): BSTR1+BSTR2+BSTR4 = Sows+Finishers+Piglets (genuine breakdown)
    #   Sheep/Goat/Deer (13,14,21): BSTR2 only = "Dyr i alt" (total; BSTR1 is a subset)
    #   Other: BSTR2 only = "Dyr i alt" (most species store total in BSTR2)
    df = chr_gdf[['CVRNR', 'DYRKODE', 'BSTR1', 'BSTR2', 'BSTR4']].copy()
    df['CVRNR'] = pd.to_numeric(df['CVRNR'], errors='coerce')
    df = df.dropna(subset=['CVRNR']).copy()
    df['CVRNR'] = df['CVRNR'].astype(int)
    for col in ['BSTR1', 'BSTR2', 'BSTR4']:
        df[col] = pd.to_numeric(df[col], errors='coerce').fillna(0.0).clip(lower=0)

    # Cattle and pigs: sum all three sub-categories
    cattle_pig_mask = df['DYRKODE'].isin(DYRKODE_KVAEG | DYRKODE_SVIN)
    # Sheep/goat/deer and all others: BSTR2 is "Dyr i alt" (total)
    df['N'] = np.where(cattle_pig_mask,
                       df['BSTR1'] + df['BSTR2'] + df['BSTR4'],
                       df['BSTR2'])

    df['KVAEG'] = np.where(df['DYRKODE'].isin(DYRKODE_KVAEG), df['N'], 0.0)
    df['SVIN']  = np.where(df['DYRKODE'].isin(DYRKODE_SVIN),  df['N'], 0.0)
    df['FAAR']  = np.where(df['DYRKODE'].isin(DYRKODE_FAAR),  df['N'], 0.0)
    df['ANDET'] = np.where(
        ~df['DYRKODE'].isin(DYRKODE_KVAEG | DYRKODE_SVIN | DYRKODE_FAAR),
        df['N'], 0.0
    )

    agg = df.groupby('CVRNR')[['KVAEG', 'SVIN', 'FAAR', 'ANDET']].sum().reset_index()
    agg['ALM_ID'] = agg['CVRNR'].map(cvr_to_farm_id)
    agg = agg.dropna(subset=['ALM_ID']).copy()
    agg['ALM_ID'] = agg['ALM_ID'].astype(int)
    agg['OKO'] = agg['CVRNR'].isin(organic_cvrs).astype(int)

    for col in ['KVAEG', 'SVIN', 'FAAR', 'ANDET']:
        agg[col] = agg[col].round().astype(int)

    # The animal file is the classifier's only source of the organic flag, so organic farms without livestock
    # records must be in it too (zero animals). Without these rows, farms whose fields are in the organic
    # register but that keep no animals were classified as conventional (1,959 farms, 100,621 ha in 2024).
    have = set(agg['CVRNR'])
    extra = sorted(c for c in organic_cvrs if c in cvr_to_farm_id and c not in have)
    if extra:
        add = pd.DataFrame({'CVRNR': extra, 'KVAEG': 0, 'SVIN': 0, 'FAAR': 0, 'ANDET': 0, 'OKO': 1})
        add['ALM_ID'] = add['CVRNR'].map(cvr_to_farm_id).astype(int)
        agg = pd.concat([agg, add], ignore_index=True)

    return agg[['ALM_ID', 'OKO', 'KVAEG', 'SVIN', 'FAAR', 'ANDET']].sort_values('ALM_ID')


# ===========================================================================
# Step 3 helpers — build MarkerInputs
# ===========================================================================

def make_tole(afgkode_series: pd.Series, organic_series: pd.Series,
              afgkode_tole_conv: dict, afgkode_tole_org: dict) -> pd.Series:
    def _tole(afgkode, is_organic):
        if pd.isna(afgkode):
            return 20
        code = int(afgkode)
        return afgkode_tole_org.get(code, 20) if is_organic else afgkode_tole_conv.get(code, 20)
    return pd.Series([_tole(a, o) for a, o in zip(afgkode_series, organic_series)],
                     index=afgkode_series.index)


def make_tov(afgkode_series: pd.Series, organic_series: pd.Series,
             afgkode_tov_name: dict) -> pd.Series:
    def _tov(afgkode, is_organic):
        if pd.isna(afgkode):
            return 'tov_DKUndefined'
        name = afgkode_tov_name.get(int(afgkode), 'Undefined')
        prefix = 'O' if is_organic else ''
        return f'tov_DK{prefix}{name}'
    return pd.Series([_tov(a, o) for a, o in zip(afgkode_series, organic_series)],
                     index=afgkode_series.index)


def build_marker_inputs(marker: pd.DataFrame, oeko: pd.DataFrame,
                        cvr_to_farm_id: dict, farm_type_map: dict,
                        afgkode_tov_name: dict, afgkode_tole_conv: dict,
                        afgkode_tole_org: dict, year: int) -> pd.DataFrame:
    oeko_journals = set(oeko['FSjournal'].dropna().unique())

    out = marker[['Marknr', 'IMK_areal', 'Journalnr', 'CVR', 'Afgkode', 'Afgroede',
                  'GB', 'GBanmeldt', 'Markblok', 'Shape_Length', 'Shape_Area']].copy()

    out['organic'] = marker['Journalnr'].isin(oeko_journals).astype(int)
    out = out.reset_index(drop=True)
    out['FIELD_ID']  = out.index + 1
    out['OID_']      = out['FIELD_ID']
    out['ID']        = out['FIELD_ID']
    out['IMK_ID']    = out['FIELD_ID']
    out['AAR_IMKID'] = [f'{year}-{i:06d}' for i in out['FIELD_ID']]

    out['Afgkode'] = pd.to_numeric(out['Afgkode'], errors='coerce').fillna(0).astype(int)
    out['GB']      = pd.to_numeric(out['GB'],      errors='coerce').fillna(0).astype(int)
    out['CVR']     = out['CVR'].astype(str)

    out['FARM_ID']       = out['CVR'].map(lambda c: cvr_to_farm_id.get(int(c), -1))
    out['FarmType']      = out['FARM_ID'].map(farm_type_map).fillna(-1).astype(int)
    out['FarmType_JCv2'] = out['FarmType']
    out['CVR_D']         = pd.to_numeric(out['CVR'], errors='coerce').fillna(-1).astype(int)

    out['TOV']  = make_tov(out['Afgkode'], out['organic'], afgkode_tov_name)
    out['TOLE'] = make_tole(out['Afgkode'], out['organic'], afgkode_tole_conv, afgkode_tole_org)

    return out[['OID_', 'Marknr', 'IMK_areal', 'Journalnr', 'CVR', 'Afgkode', 'Afgroede',
                'GB', 'GBanmeldt', 'Markblok', 'IMK_ID', 'AAR_IMKID', 'organic',
                'ID', 'FIELD_ID', 'TOV', 'TOLE', 'FARM_ID', 'FarmType', 'FarmType_JCv2',
                'CVR_D', 'Shape_Length', 'Shape_Area']]


# ===========================================================================
# Main
# ===========================================================================

def main():
    if len(sys.argv) not in (3, 4):
        print('Usage: python farm_classification.py <year> <data_dir> [output_dir]')
        sys.exit(1)

    year     = int(sys.argv[1])
    data_dir = Path(sys.argv[2])
    out_dir  = Path(sys.argv[3]) if len(sys.argv) == 4 else Path('.')
    yy       = str(year)[2:]
    out_dir.mkdir(parents=True, exist_ok=True)

    afgkode_tov_name, afgkode_tole_conv, afgkode_tole_org = load_afgkode_mapping(year)

    # --- Read source files ---------------------------------------------------

    marker_path = find_file(data_dir, f'Marker_{year}')
    oeko_path   = find_file(data_dir, f'Oekologiske_arealer_{year}')
    chr_path    = find_file(data_dir, f'CHR{yy}')

    print(f'Reading {marker_path.name} ...')
    marker = gpd.read_file(marker_path)
    marker = marker.set_crs(marker.crs, allow_override=True).to_crs('EPSG:25832')
    marker['Shape_Length'] = marker.geometry.length
    marker['Shape_Area']   = marker.geometry.area
    marker = marker.drop(columns='geometry')
    print(f'  {len(marker):,} field records')

    print(f'Reading {oeko_path.name} ...')
    oeko = gpd.read_file(oeko_path)
    oeko = oeko.drop(columns='geometry')
    print(f'  {len(oeko):,} organic records')

    print(f'Reading {chr_path.name} ...')
    chr_gdf = gpd.read_file(chr_path)
    chr_gdf = chr_gdf.drop(columns='geometry')
    print(f'  {len(chr_gdf):,} CHR records')

    # --- CVR / farm ID setup -------------------------------------------------

    marker, n_no_cvr = assign_fictive_cvr(marker)
    print(f'  {n_no_cvr:,} no-CVR rows assigned fictive CVR from Journalnr')

    cvr_to_farm_id = build_cvr_to_farm_id(marker)
    n_real    = sum(1 for c in cvr_to_farm_id if c < FICTIVE_CVR_PREFIX)
    n_fictive = len(cvr_to_farm_id) - n_real
    print(f'  {n_real:,} real farms + {n_fictive:,} fictive farms = {len(cvr_to_farm_id):,} total')

    oeko_journals = set(oeko['FSjournal'].dropna().unique())
    organic_cvrs  = set(marker[marker['Journalnr'].isin(oeko_journals)]['CVR'].unique())
    print(f'  {len(organic_cvrs):,} organic CVRs (via FSjournal match, incl. fictive)')

    # --- Step 1: write FarmTypeologies inputs --------------------------------

    print(f'\nBuilding FieldInputs_{year}.txt ...')
    field_df = build_field_inputs(marker, cvr_to_farm_id)
    field_out = out_dir / f'FieldInputs_{year}.txt'
    field_df.to_csv(field_out, sep='\t', index=False)
    print(f'  Written {len(field_df):,} rows → {field_out}')

    print(f'Building AnimalInput_{year}.txt ...')
    animal_df = build_animal_inputs(chr_gdf, cvr_to_farm_id, organic_cvrs)
    animal_out = out_dir / f'AnimalInput_{year}.txt'
    animal_df.to_csv(animal_out, sep='\t', index=False)
    print(f'  Written {len(animal_df):,} rows → {animal_out}')

    # --- Step 2: run FarmTypeologies classification --------------------------

    print(f'\nRunning FarmTypeologies classification ...')
    classifier = FarmClassifier(out_dir, year, afgkode_tov_name)
    farm_type_map = classifier.run(str(field_out), str(animal_out))
    print(f'  Classification complete. Results in {out_dir}')

    # --- Step 3: build MarkerInputs ------------------------------------------

    print(f'\nBuilding MarkerInputs_{year}.csv ...')
    print('  Computing TOLE and TOV ...')
    marker_out = build_marker_inputs(marker, oeko, cvr_to_farm_id, farm_type_map,
                                     afgkode_tov_name, afgkode_tole_conv, afgkode_tole_org, year)
    out_csv = out_dir / f'MarkerInputs_{year}.csv'
    marker_out.to_csv(out_csv, index=False)
    print(f'  Written {len(marker_out):,} rows → {out_csv}')

    # --- Summary -------------------------------------------------------------

    print()
    print('FarmType distribution:')
    print(marker_out['FarmType'].value_counts().sort_index().to_string())
    print()
    fictive_rows = (marker_out['CVR_D'] >= FICTIVE_CVR_PREFIX).sum()
    no_farmtype  = (marker_out['FarmType'] == -1).sum()
    print(f'Fictive CVR rows: {fictive_rows:,}')
    print(f'FarmType=-1:      {no_farmtype:,}')


if __name__ == '__main__':
    main()
