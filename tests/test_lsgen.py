"""Small synthetic checks of the Stage-3 helpers: file format, soil majority and the ALMaSS checks.

Run from the repository root: python -m pytest tests
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "lsgen"))
from ascii2lsb import ascii2lsb                                  # noqa: E402
from checks import LandscapeCheckError, check_landscape, read_lsb  # noqa: E402
from soil import majority_soil_per_polygon                       # noqa: E402

COLS = ["PolyType", "PolyRefNum", "Area", "FarmRef", "UnsprayedMarginRef", "SoilType", "Openness",
        "CentroidX", "CentroidY", "Elevation", "Slope", "Aspect", "PollenNectarCurve"]


def two_polygons():
    """20 x 20 m map: a field (polygon 0, type 20, farm 0) west, a deciduous wood (polygon 1, type 40) east."""
    lsb = np.zeros((20, 20), np.int32)
    lsb[:, 10:] = 1
    df = pd.DataFrame([[20, 0, 200, 0, -1, 1, 5, 4, 10, 0, 0, 0, -3],
                       [40, 1, 200, -1, -1, 1, 0, 15, 10, 0, 0, 0, 3]], columns=COLS)
    grids = {k: np.zeros((2, 2), np.float32) for k in ("lse", "lss", "lsa")}
    return lsb, df, grids


def test_lsb_round_trip(tmp_path):
    lsb, _, _ = two_polygons()
    asc = tmp_path / "map.asc"
    with open(asc, "w") as f:
        f.write("ncols 20\nnrows 20\nxllcorner 0\nyllcorner 0\ncellsize 1\nNODATA_value -9999\n")
        for row in lsb:
            f.write(" ".join(map(str, row)) + "\n")
    ascii2lsb(str(asc), str(tmp_path / "map.lsb"))
    raw = (tmp_path / "map.lsb").read_bytes()
    assert raw[:12] == b"An LSB File\0" and len(raw) == 20 + 4 * 400
    assert np.array_equal(read_lsb(str(tmp_path / "map.lsb")), lsb)


def test_majority_soil():
    lsb, _, _ = two_polygons()
    soil = np.full((2, 2), 3, np.int32)       # coarser soil grid, mapped onto the map by index
    soil[:, 1] = 7
    hist = majority_soil_per_polygon(lsb, soil)
    assert hist[0].argmax() == 3 and hist[1].argmax() == 7
    assert hist.sum() == lsb.size


def test_checks_pass():
    lsb, df, g = two_polygons()
    check_landscape(lsb, df, n_farms=1, header_line="DK Latitude 56.1 Longitude 9.5", **g, farm_types=[33])


@pytest.mark.parametrize("col,value,message", [
    ("Area", 199, "Area differs from pixel count"),
    ("SoilType", 0, "soil not 1-14 on a land polygon"),
    ("CentroidX", 15, "centroid not inside its polygon"),
    ("FarmRef", -1, "field type without a farm"),
    ("PollenNectarCurve", 38, "empty flower curve"),
])
def test_checks_fail(col, value, message):
    lsb, df, g = two_polygons()
    df.loc[0, col] = value
    with pytest.raises(LandscapeCheckError, match=message):
        check_landscape(lsb, df, n_farms=1, header_line="DK Latitude 56.1 Longitude 9.5", **g)
