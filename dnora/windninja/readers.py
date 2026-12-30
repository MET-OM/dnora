from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy.interpolate import RegularGridInterpolator

from dnora.read.wind.metno import NORA3
from dnora.type_manager.data_sources import DataSource
from dnora.utils.io import get_url


NORA3_SPACING_M = 3000


@dataclass(frozen=True)
class WindNinjaReaderNORA3:
    """Stage one NORA3 10 m wind snapshot around a projected DEM.

    Supply a local NORA3 NetCDF or OPeNDAP URL, or omit it to read the
    monthly MET Norway product directly. Fimex is not required. The selected
    time must be an available exact UTC hour, and the source must cover the
    DEM and its buffer. True east/north components are interpolated onto a
    buffered 3 km grid in the DEM CRS before conversion to grid-relative
    wind-from bearings.
    """

    source: str | Path | None = None

    def source_for(self, time: str | pd.Timestamp) -> str | Path:
        """Resolve the configured source or the remote file for the UTC month."""
        if self.source is None:
            product = NORA3.product_configuration
            return get_url(
                product.default_folders[DataSource.REMOTE], product.filename, pd.to_datetime(time, utc=True),
            )
        if "://" in str(self.source):
            return self.source
        return Path(self.source).expanduser()

    def __call__(
        self, *, dem: str | Path, time: str | pd.Timestamp, folder: Path,
    ) -> tuple[Path, Path]:
        """Write speed and direction GeoTIFFs in ``folder`` and return their paths.

        The speed is in m/s and direction is wind-from degrees clockwise
        from grid north. ``time`` is converted to UTC; naive times mean UTC.
        Missing hours, incomplete coverage, and inaccessible sources raise
        errors rather than yielding a partial wind field.
        """
        import rasterio
        from pyproj import CRS, Proj, Transformer
        from rasterio.transform import from_origin

        time = pd.to_datetime(time, utc=True).tz_localize(None)
        if pd.isna(time) or time != time.floor("h"):
            raise ValueError("NORA3 requires an exact UTC hour")

        with rasterio.open(dem) as terrain:
            bounds = terrain.bounds
            terrain_crs = CRS.from_user_input(terrain.crs)

        spacing = NORA3_SPACING_M
        east = np.arange(bounds.left - spacing, bounds.right + 2 * spacing, spacing)
        north = np.arange(bounds.top + spacing, bounds.bottom - 2 * spacing, -spacing)
        east_grid, north_grid = np.meshgrid(east, north)
        source = self.source_for(time)
        access_error = f"Could not access NORA3 source: {source}."
        if isinstance(source, str) and "://" in source:
            access_error += " The server or dataset may be unavailable."
        try:
            dataset = xr.open_dataset(source, engine="netcdf4")
        except (OSError, RuntimeError) as exc:
            raise OSError(f"{access_error} {exc}") from exc

        with dataset as data:
            if data.height4.values.tolist() != [10.0]:
                raise ValueError("Expected the NORA3 10 m wind variables")
            available_times = pd.DatetimeIndex(data.time.values).dropna()
            if time not in available_times:
                if available_times.empty:
                    hint = "The source contains no valid timestamps."
                else:
                    nearest = available_times[abs(available_times - time).argmin()]
                    hint = f"Nearest available timestep: {nearest} UTC."
                raise ValueError(f"NORA3 does not contain the requested UTC hour: {time}. {hint} Source: {source}")
            nora3_crs = CRS.from_cf(data.projection_lambert.attrs)
            to_nora3 = Transformer.from_crs(terrain_crs, nora3_crs, always_xy=True)
            model_x, model_y = to_nora3.transform(east_grid, north_grid)
            slices = {}
            for name, coordinates in (("x", model_x), ("y", model_y)):
                low, high = np.searchsorted(data[name].values, [coordinates.min(), coordinates.max()])
                slices[name] = slice(max(0, low - 1), high + 1)
            subset = data[NORA3.product_configuration.data_vars].sel(time=time).isel(height4=0, **slices)
            try:
                subset.load()
            except (OSError, RuntimeError) as exc:
                raise OSError(f"{access_error} {exc}") from exc
            speed = subset.wind_speed.transpose("y", "x").values
            bearing = np.deg2rad(subset.wind_direction.transpose("y", "x").values)
            winds = np.stack((-speed * np.sin(bearing), -speed * np.cos(bearing)), axis=-1)
            if min(speed.shape) < 2:
                raise ValueError("The DEM and its input buffer must be inside NORA3 coverage")
            remap = RegularGridInterpolator(
                (subset.y.values, subset.x.values), winds, bounds_error=False, fill_value=np.nan,
            )
            components = remap(np.stack((model_y, model_x), axis=-1))
        if not np.isfinite(components).all():
            raise ValueError("The DEM and its input buffer must have complete NORA3 wind coverage")

        true_east, true_north = components[..., 0], components[..., 1]
        to_geodetic = Transformer.from_crs(terrain_crs, terrain_crs.geodetic_crs, always_xy=True)
        convergence = Proj(terrain_crs).get_factors(
            *to_geodetic.transform(east_grid, north_grid)
        ).meridian_convergence
        grid_bearing = (np.rad2deg(np.arctan2(-true_east, -true_north)) - convergence) % 360

        profile = dict(
            driver="GTiff", count=1, dtype="float32", width=east.size, height=north.size,
            crs=terrain_crs.to_wkt(), transform=from_origin(east[0] - spacing / 2, north[0] + spacing / 2, spacing, spacing),
        )
        speed_path, direction_path = folder / "speed.tif", folder / "direction.tif"
        for path, values in ((speed_path, np.hypot(true_east, true_north)), (direction_path, grid_bearing)):
            with rasterio.open(path, "w", **profile) as raster:
                raster.write(values.astype("float32"), 1)
        return speed_path, direction_path