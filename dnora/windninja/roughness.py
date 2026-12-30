from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class RasterRoughness:
    """Sample a roughness or land-cover raster on an open DEM's grid.

    ``source`` may be a local path or accessible remote raster.
    ``class_to_z0`` maps all sampled land-cover codes to positive roughness
    lengths in metres. For a metre-valued source instead,
    ``zero_roughness_m`` optionally replaces valid zeros; it does not fill
    NoData. Sampling uses nearest-neighbor reprojection.
    """

    source: str | Path
    class_to_z0: Mapping[int, float] | None = None
    zero_roughness_m: float | None = None

    def __post_init__(self):
        if self.class_to_z0 is not None and self.zero_roughness_m is not None:
            raise ValueError("Set water roughness in the class lookup when using land-cover codes")
        values = self.class_to_z0.values() if self.class_to_z0 is not None else ()
        if self.zero_roughness_m is not None:
            values = (self.zero_roughness_m,)
        if any(not np.isfinite(value) or value <= 0 for value in values):
            raise ValueError("Roughness lengths must be finite, positive metres")

    def __call__(self, dem):
        import rasterio
        from rasterio.vrt import WarpedVRT
        from rasterio.warp import Resampling

        source = str(self.source)
        if "://" not in source:
            source = Path(source).expanduser()
        with rasterio.open(source) as raster:
            if raster.crs is None or raster.count != 1:
                raise ValueError("Roughness source must be a georeferenced single-band raster")
            with WarpedVRT(
                raster, crs=dem.crs, transform=dem.transform, width=dem.width, height=dem.height,
                dtype="float64", nodata=np.nan, resampling=Resampling.nearest,
            ) as warped:
                sampled = warped.read(1, masked=True).filled(np.nan)

        metadata = {"roughness_source": str(source)}
        if self.class_to_z0 is not None:
            import json

            covered = np.isfinite(sampled)
            missing = sorted(set(np.unique(sampled[covered])) - self.class_to_z0.keys())
            if missing:
                raise ValueError(f"No roughness length for land-cover codes: {missing}")
            roughness = np.full_like(sampled, np.nan)
            for code, length in self.class_to_z0.items():
                roughness[sampled == code] = length
            metadata["roughness_class_to_z0_m"] = json.dumps(dict(self.class_to_z0), sort_keys=True)
            return roughness, metadata
        if self.zero_roughness_m is not None:
            sampled[sampled == 0] = self.zero_roughness_m
            metadata["roughness_zero_replacement_m"] = str(self.zero_roughness_m)
        return sampled, metadata


def import_roughness(dem: str | Path, destination: str | Path, *, reader) -> Path:
    """Write WindNinja z0 on the exact DEM grid, without modifying the DEM.

    A reader is called with the open DEM and returns a pair of aligned
    2-D metre-valued data and provenance tags. See :class:`RasterRoughness`.
    Values must be finite and positive over the whole DEM. Returns the new
    GeoTIFF path; an existing destination is not overwritten.
    """
    import rasterio

    path = Path(destination).expanduser()
    if path.exists():
        raise FileExistsError(path)
    with rasterio.open(Path(dem).expanduser()) as terrain:
        if terrain.crs is None:
            raise ValueError("The DEM must have a CRS to import roughness")
        values, metadata = reader(terrain)
        values = np.ma.asarray(values, dtype="float32").filled(np.nan)
        if values.shape != terrain.shape:
            raise ValueError("The roughness reader must return data on the DEM grid")
        if not np.isfinite(values).all() or (values <= 0).any():
            raise ValueError("Roughness must cover the entire DEM with finite, positive metres and no NoData")
        profile = dict(
            driver="GTiff", crs=terrain.crs, transform=terrain.transform,
            width=terrain.width, height=terrain.height, count=1, dtype="float32", compress="deflate",
        )
    with rasterio.open(path, "w", **profile) as raster:
        raster.write(values, 1)
        raster.set_band_unit(1, "m")
        raster.update_tags(**metadata)
    return path