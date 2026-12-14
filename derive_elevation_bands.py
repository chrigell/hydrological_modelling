"""Derive the catchment hypsometry from the bundled 10 m swissALTIRegio grid.

The terrain tiles and catchment polygon use the same projected coordinates
(Swiss LV95, metres). Every grid cell represents the same horizontal area.
"""

import csv
from hashlib import file_digest
import json
import lzma

import numpy as np
from shapely import contains_xy, prepare
from shapely.geometry import shape


CELL_SIZE_M = 10
TILE_SIDE_M = 10000

# Across the basin's roughly 1,755 m of relief, the same storm can bring rain
# to the valley and snow to higher slopes. We chose five bands to represent
# this contrast while sharing one set of snow parameters across the basin.
# The experiment compares one and five snow stores. The band count is fixed
# by design and the terrain data determine the limits, weights and means.
BAND_COUNT = 5


def tile_elevations(path, tile, catchment, *, with_xy=False):
    """Return elevations (m), or full XYZ rows for mapping, inside the basin.

    Check the compressed XYZ file against its entry in the terrain manifest.
    Verifying coordinates also detects swapped tiles and unexpected grid order.
    """
    with path.open("rb") as stream:
        digest = file_digest(stream, "sha256").hexdigest()
    if digest != tile["packed_sha256"]:
        raise ValueError(f"Tile differs from the recorded dataset snapshot: {path.name}")
    with lzma.open(path, "rb") as stream:
        if stream.readline().decode().lower().split() != ["x", "y", "z"]:
            raise ValueError(f"Unexpected XYZ header in {path.name}")
        xyz = np.loadtxt(stream)

    side = TILE_SIDE_M // CELL_SIZE_M
    grid = xyz.reshape(side, side, 3)
    # The origin is the southwest corner. The file starts in the northwest,
    # so northings decrease down the grid. Centres lie half a cell inwards.
    centres = np.arange(side) * CELL_SIZE_M + CELL_SIZE_M / 2
    eastings = tile["grid_origin_easting_m"] + centres
    northings = tile["grid_origin_northing_m"] + centres[::-1]
    if not (np.all(grid[:, :, 0] == eastings) and np.all(grid[:, :, 1] == northings[:, None])):
        raise ValueError(f"Expected regular 10 m cell centres in {path.name}")

    inside = contains_xy(catchment, xyz[:, 0], xyz[:, 1])
    selected = xyz[inside] if with_xy else xyz[inside, 2]
    elevations = selected[:, 2] if with_xy else selected
    if not np.isfinite(elevations).all() or (elevations <= 0).any():
        raise ValueError(f"Missing terrain elevation inside Kleine Emme in {path.name}")
    return selected


def band_raster(cells, groups):
    """Place the model's band numbers on the original LV95 grid, south row first."""
    # Each centre is 5 m inside its 10 m cell. Use the outer cell edges for
    # the image extent so that the raster aligns with the vector boundary.
    east, north = (cells[:, :2] / CELL_SIZE_M).astype(np.int32).T
    west, east_edge = east.min(), east.max() + 1
    south, north_edge = north.min(), north.max() + 1
    grid = np.zeros((north_edge - south, east_edge - west), dtype=np.uint8)
    grid[north - south, east - west] = groups + 1  # zero is outside the basin
    if np.count_nonzero(grid) != len(groups):
        raise ValueError("More than one terrain cell maps to the same grid position.")
    extent = (west * CELL_SIZE_M, east_edge * CELL_SIZE_M, south * CELL_SIZE_M, north_edge * CELL_SIZE_M)
    return grid, extent


def derive_elevation_bands(terrain_directory, output_directory, *, return_map=False):
    """Write five area weights and representative elevations for gauge 2487.

    The CSV gives elevation limits and means in metres, areas in km² and
    dimensionless area fractions. The JSON summary records the grid coverage
    and the actual minimum and maximum elevations before rounding. When
    requested, also return the classified grid, extent, polygon and summary.
    """
    sources = json.loads((terrain_directory / "terrain_sources.json").read_text(encoding="utf-8"))
    basin = json.loads((terrain_directory / "basin_2487_lv95.geojson").read_text(encoding="utf-8"))
    feature, = basin["features"]
    catchment = shape(feature["geometry"])
    if feature["properties"]["gauge_id"] != 2487 or not catchment.is_valid or catchment.is_empty:
        raise ValueError("Expected a valid Kleine Emme polygon for gauge 2487.")
    # Prepare the polygon once for the point-in-polygon test on every tile.
    prepare(catchment)
    cells = np.concatenate([
        tile_elevations(terrain_directory / tile["packed_file"], tile, catchment, with_xy=return_map)
        for tile in sources["tiles"]
    ])
    elevations = cells[:, 2].copy() if return_map else cells
    cell_area_km2 = CELL_SIZE_M ** 2 / 1e6
    vector_area = catchment.area / 1e6
    raster_area = len(elevations) * cell_area_km2
    # A centre-based raster mask approximates the polygon along its boundary.
    # A discrepancy above 1% would suggest incomplete or misaligned coverage.
    if not np.isclose(vector_area, raster_area, rtol=0.01, atol=0):
        raise ValueError("The area of selected terrain cells differs from the catchment polygon by more than 1%.")

    # The digital elevation model (DEM) spans 592.72 to 2,347.64 m inside
    # the catchment. Round outwards to the nearest 100 m to cover every cell.
    # Dividing (2,400 - 500) m by five gives a vertical interval of 380 m.
    # The resulting edges are 500, 880, 1,260, 1,640, 2,020 and 2,400 m.
    edges = np.linspace(
        100 * np.floor(elevations.min() / 100),
        100 * np.ceil(elevations.max() / 100),
        BAND_COUNT + 1,
    )
    # A cell exactly on an internal boundary belongs to the higher band.
    groups = np.digitize(elevations, edges[1:-1])
    columns = ("band", "lower_elevation_m", "upper_elevation_m", "grid_cells",
               "area_km2", "area_fraction", "mean_elevation_m")
    rows = []
    for i in range(BAND_COUNT):
        subset = elevations[groups == i]
        if not len(subset):
            raise ValueError(f"Elevation band {i + 1} is empty.")
        # Each 10 m cell covers 100 m², so its band's share of all cells is
        # also its area weight. For the temperature adjustment we use the
        # mean elevation of the cells inside the band, which can differ from
        # the interval midpoint if most terrain lies near one edge.
        area_fraction = len(subset) / len(elevations)
        mean_elevation = float(subset.mean())
        rows.append((
            f"Band {i + 1}", int(edges[i]), int(edges[i + 1]), len(subset),
            len(subset) * cell_area_km2, area_fraction, mean_elevation,
        ))
    with (output_directory / "elevation_bands.csv").open("w", newline="", encoding="utf-8") as output:
        writer = csv.writer(output)
        writer.writerow(columns)
        writer.writerows(rows)

    summary = {
        "grid_cells_in_basin": int(len(elevations)),
        "vector_area_km2": float(vector_area),
        "raster_area_km2": raster_area,
        "cell_size_m": CELL_SIZE_M,
        "dem_min_m": float(elevations.min()),
        "dem_max_m": float(elevations.max()),
        "dem_mean_m": float(elevations.mean()),
        "band_rule": "Five equal-width intervals between the DEM extremes rounded outward to 100 m.",
        "boundary_rule": "Count 10 m cells whose centres are inside the CAMELS-CH polygon.",
    }
    (output_directory / "terrain_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"      {BAND_COUNT} bands from {len(elevations):,} cells covering {raster_area:.3f} km2.", flush=True)
    if return_map:
        # Reuse the classification above, including cells on band boundaries.
        grid, extent = band_raster(cells, groups)
        return grid, extent, catchment, summary
