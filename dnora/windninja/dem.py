from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from dnora.grid import Grid

from .windninja import WindNinjaError


def mesh_resolutions(dem: str | Path) -> dict[str, dict[str, float]]:
    """Return WindNinja 4.0's nominal preset mesh spacings in metres for a DEM.

    Both solvers use coarse, medium and fine (highest detail). These are the
    default preset calculations before DEM resampling, not output pixel sizes.
    The returned mapping is keyed by solver (``mass`` or ``momentum``),
    then preset. The DEM must have a projected metre CRS and finite,
    complete elevations.
    """
    import rasterio

    with rasterio.open(dem) as terrain:
        if terrain.crs is None or not terrain.crs.is_projected or terrain.crs.linear_units_factor[1] != 1:
            raise ValueError("Mesh presets require a DEM in a projected metre CRS")
        width = terrain.bounds.right - terrain.bounds.left
        height = terrain.bounds.top - terrain.bounds.bottom
        elevation = terrain.read(1, masked=True)
    if elevation.mask.any() or not np.isfinite(elevation).all():
        raise ValueError("Mesh presets require a DEM with complete, finite elevations")

    names = ("coarse", "medium", "fine")
    mass = {
        name: (width + height) / (2 * math.sqrt(count))
        for name, count in zip(names, (4000, 10000, 20000))
    }
    relief = float(elevation.max()) - float(elevation.min())
    block_height = max(0.1 * max(width, height), 1.1 * relief)
    block_volume = width * height * 0.95 * block_height
    momentum = {}
    for name, count in zip(names, (25000, 50000, 100000)):
        side = (block_volume / (count / 2)) ** (1 / 3)
        lowest_layer = int(width / side) * int(height / side)
        if lowest_layer == 0:
            raise ValueError(f"DEM is too narrow for the {name} momentum mesh preset")
        refined_cells = rounds = 0
        while refined_cells < count / 2:
            refined_cells += 7 * lowest_layer
            lowest_layer *= 4
            rounds += 1
        momentum[name] = side / (2 * rounds)
    return {"mass": mass, "momentum": momentum}


def import_dem(
    grid: Grid,
    destination: str | Path,
    *,
    resolution_m: float = 30,
    source: str | Path | None = None,
) -> Path:
    """Import metre elevations over a DNORA grid into a north-up UTM GeoTIFF.

    The geographic grid bounds select the area; its spacing and bathymetry
    are not used. By default, read the intersecting Copernicus GLO-30 tiles.
    A local or remote georeferenced elevation raster can be supplied instead.
    ``resolution_m`` sets the DEM pixel size, independently of the solver
    mesh and output resolution. Return the destination path; an existing
    destination or incomplete source coverage raises an error.
    """
    import rasterio
    from rasterio.transform import from_origin
    from rasterio.warp import Resampling, reproject, transform_bounds

    west, east = grid.edges("lon")
    south, north = grid.edges("lat")
    if not (-180 <= west < east <= 180 and -80 <= south < north <= 84):
        raise ValueError("DEM import requires nonempty WGS84 bounds within the UTM latitude range")
    if east - west >= 180:
        raise ValueError("DEM import requires a local grid that does not cross the antimeridian")
    if not math.isfinite(resolution_m) or resolution_m <= 0:
        raise ValueError("DEM resolution_m must be finite and positive")

    path = Path(destination).expanduser()
    if path.exists():
        raise FileExistsError(path)
    center_lon = (west + east) / 2
    zone = math.floor((center_lon + 180) / 6) + 1
    crs = rasterio.crs.CRS.from_epsg((32600 if south + north >= 0 else 32700) + zone)
    left, bottom, right, top = transform_bounds("EPSG:4326", crs, west, south, east, north)
    width = math.ceil((right - left) / resolution_m)
    height = math.ceil((top - bottom) / resolution_m)
    transform = from_origin(left, top, resolution_m, resolution_m)
    if source is None:
        bounds = transform_bounds(
            crs, "EPSG:4326", left, top - height * resolution_m, left + width * resolution_m, top,
        )
        sources = list(_copernicus_tiles(*bounds))
    else:
        sources = [str(Path(source).expanduser()) if isinstance(source, Path) or "://" not in source else source]

    elevations = np.full((height, width), np.nan, dtype="float32")
    for filename in sources:
        try:
            with rasterio.open(filename) as dem:
                if dem.crs is None or dem.count != 1:
                    raise ValueError(f"Elevation source must be a georeferenced single-band raster: {filename}")
                reproject(
                    source=rasterio.band(dem, 1), destination=elevations,
                    dst_crs=crs, dst_transform=transform, dst_nodata=np.nan,
                    init_dest_nodata=False, resampling=Resampling.bilinear,
                )
        except rasterio.errors.RasterioError as exc:
            raise WindNinjaError(f"Could not import elevation from {filename}") from exc
    if not np.isfinite(elevations).all():
        raise WindNinjaError("Elevation data does not fully cover the projected DEM; choose a covered area or source")

    with rasterio.open(
        path, "w", driver="GTiff", count=1, dtype=elevations.dtype, crs=crs,
        transform=transform, width=width, height=height, compress="deflate",
    ) as dem:
        dem.write(elevations, 1)
        dem.set_band_unit(1, "m")
        dem.update_tags(elevation_sources="\n".join(sources))
    return path


def _copernicus_tiles(west, south, east, north):
    for lat in range(math.floor(south), math.ceil(north)):
        for lon in range(math.floor(west), math.ceil(east)):
            latitude = f"{'N' if lat >= 0 else 'S'}{abs(lat):02d}"
            longitude = f"{'E' if lon >= 0 else 'W'}{abs(lon):03d}"
            tile = f"Copernicus_DSM_COG_10_{latitude}_00_{longitude}_00_DEM"
            yield f"https://copernicus-dem-30m.s3.amazonaws.com/{tile}/{tile}.tif"