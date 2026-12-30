from __future__ import annotations

import math
import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Literal, Protocol

import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator

from dnora.grid import Grid
from dnora.wind import Wind


class WindNinjaError(RuntimeError):
    """WindNinja could not execute or produce usable output."""


@dataclass(frozen=True)
class WindNinjaConfig:
    """Configure one-snapshot runs of a separately installed WindNinja CLI.

    ``executable`` is the CLI or AppImage; ``dem`` is a single-band,
    north-up elevation GeoTIFF with square pixels in a projected metre CRS.
    Each run is retained in a new directory under ``work_dir``.

    ``solver`` selects mass conservation or momentum, while ``variant``
    identifies the supplied standard or extended executable; it does not
    select or download one. ``extract_and_run`` enables AppImage extraction.
    ``num_threads``, ``timeout``, ``vegetation``, and the input/output wind
    heights control the CLI run. Heights are metres above ground.

    ``mesh_choice`` selects a preset unless ``mesh_resolution_m`` is set.
    ``output_resolution_m`` controls output pixel spacing; when omitted it
    defaults to the explicit mesh resolution, if any. Otherwise WindNinja
    chooses the output spacing.

    ``roughness_length_grid`` (positive metres, exactly DEM-aligned),
    ``spatial_wind``, and ``turbulence_model`` require an extended momentum
    executable. These options require the corresponding extended OpenFOAM 11
    implementation; they are independent and disabled by default.
    """

    executable: str | Path
    dem: str | Path
    work_dir: str | Path
    solver: Literal["mass", "momentum"] = "mass"
    variant: Literal["standard", "extended"] = "standard"
    extract_and_run: bool = True
    num_threads: int = 1
    input_height: float = 10.0
    output_height: float = 10.0
    vegetation: Literal["grass", "brush", "trees"] = "grass"
    mesh_choice: Literal["coarse", "medium", "fine"] = "coarse"
    timeout: float | None = None
    mesh_resolution_m: float | None = None
    output_resolution_m: float | None = None
    roughness_length_grid: str | Path | None = None
    spatial_wind: bool = False
    turbulence_model: Literal["RNGkEpsilon", "realizableKE"] | None = None

    def __post_init__(self):
        if self.solver not in ("mass", "momentum"):
            raise ValueError("solver must be 'mass' or 'momentum'")
        if self.variant not in ("standard", "extended"):
            raise ValueError("variant must be 'standard' or 'extended'")
        if self.vegetation not in ("grass", "brush", "trees"):
            raise ValueError("vegetation must be 'grass', 'brush' or 'trees'")
        if self.mesh_choice not in ("coarse", "medium", "fine"):
            raise ValueError("mesh_choice must be 'coarse', 'medium' or 'fine'")
        if type(self.num_threads) is not int or self.num_threads < 1:
            raise ValueError("num_threads must be a positive integer")
        for name in ("input_height", "output_height", "timeout", "mesh_resolution_m", "output_resolution_m"):
            value = getattr(self, name)
            if value is None and name not in ("input_height", "output_height"):
                continue
            if not math.isfinite(value) or value <= 0:
                raise ValueError(f"{name} must be finite and positive")
        if self.turbulence_model not in (None, "RNGkEpsilon", "realizableKE"):
            raise ValueError("turbulence_model must be RNGkEpsilon or realizableKE")
        if (
            self.roughness_length_grid is not None or self.spatial_wind
            or self.turbulence_model is not None
        ) and (self.solver != "momentum" or self.variant != "extended"):
            raise ValueError("Spatial inputs and turbulence_model require extended momentum WindNinja")


class _WindReader(Protocol):
    def __call__(
        self, *, dem: str | Path, time: str | pd.Timestamp, folder: Path,
    ) -> tuple[Path, Path]: ...


class WindNinja:
    """Stage, execute, and decode a local WindNinja run without a GUI.

    ``wind_reader`` is optional and is called with keyword arguments ``dem``
    (the resolved elevation path), ``time``, and ``folder`` (a temporary
    directory). It returns speed and direction GeoTIFF paths in that order.
    The rasters must share a north-up square-pixel grid in the DEM CRS,
    cover the DEM, and contain speed in m/s and wind-from bearings clockwise
    from grid north. Provide an extra buffer for solver mesh resampling.

    Use :meth:`run` for a reader or scalar wind, or call
    :meth:`prepare_gridded`, :meth:`execute`, and :meth:`decode` explicitly.
    Each prepared run persists under ``config.work_dir``.
    """

    def __init__(self, config: WindNinjaConfig, *, wind_reader: _WindReader | None = None):
        self.config = config
        self.wind_reader = wind_reader
        self.executable = Path(config.executable).expanduser().resolve()
        self.dem = Path(config.dem).expanduser().resolve()
        self.work_dir = Path(config.work_dir).expanduser().resolve()

    def prepare(self, *, speed: float, direction: float) -> Path:
        """Stage domain-average wind and return the new run directory.

        Speed is in m/s; direction is a wind-from bearing clockwise from true
        north in [0, 360]. This path is incompatible with ``spatial_wind``.
        """
        if self.config.spatial_wind:
            raise ValueError("spatial_wind requires prepare_gridded or a wind_reader")
        if not math.isfinite(speed) or speed < 0:
            raise ValueError("speed must be finite and nonnegative")
        if not math.isfinite(direction) or not 0 <= direction <= 360:
            raise ValueError("direction must be between 0 and 360 degrees")
        return self._prepare({
            "initialization_method": "domainAverageInitialization",
            "input_speed": speed,
            "input_direction": direction % 360,
        })

    def prepare_gridded(self, *, speed_grid: str | Path, direction_grid: str | Path) -> Path:
        """Copy gridded wind and return a run directory ready for execution.

        Inputs must be single-band GeoTIFFs sharing the same north-up,
        square-pixel grid and DEM CRS, covering the DEM. Speed is in m/s and
        wind-from direction is clockwise from grid north in degrees.
        """
        return self._prepare({
            "initialization_method": "griddedInitialization",
            "input_speed_grid": "input_speed.tif",
            "input_dir_grid": "input_direction.tif",
        }, {"input_speed.tif": speed_grid, "input_direction.tif": direction_grid})

    def prepare_from_reader(self, *, time: str | pd.Timestamp) -> Path:
        """Call the configured reader and copy its rasters into a new run.

        Reader output is created in temporary scratch space, which is removed
        after staging. ``time`` is passed to the reader as supplied; unlike
        :meth:`run`, this method does not normalize it first.
        """
        if self.wind_reader is None:
            raise ValueError("prepare_from_reader requires a wind_reader")
        with tempfile.TemporaryDirectory() as scratch:
            speed_grid, direction_grid = self.wind_reader(dem=self.dem, time=time, folder=Path(scratch))
            return self.prepare_gridded(speed_grid=speed_grid, direction_grid=direction_grid)

    def _prepare(self, initialization, grids=None) -> Path:
        import rasterio

        with rasterio.open(self.dem) as dem:
            if (
                dem.driver != "GTiff"
                or dem.count != 1
                or dem.crs is None
                or not dem.crs.is_projected
                or dem.crs.linear_units_factor[1] != 1.0
                or dem.transform.b != 0
                or dem.transform.d != 0
                or dem.transform.a <= 0
                or dem.transform.e >= 0
                or not math.isclose(dem.transform.a, -dem.transform.e)
            ):
                raise ValueError(
                    "DEM must be a single-band, north-up GeoTIFF with square "
                    "pixels in a projected metre CRS"
                )
            if grids:
                layout = None
                for path in grids.values():
                    with rasterio.open(path) as grid:
                        transform = grid.transform
                        grid_layout = (grid.shape, transform)
                        if (
                            grid.driver != "GTiff" or grid.count != 1 or grid.crs != dem.crs
                            or transform.b != 0 or transform.d != 0 or transform.a <= 0
                            or not math.isclose(transform.a, -transform.e)
                            or (layout is not None and grid_layout != layout)
                            or grid.bounds.left > dem.bounds.left
                            or grid.bounds.bottom > dem.bounds.bottom
                            or grid.bounds.right < dem.bounds.right
                            or grid.bounds.top < dem.bounds.top
                        ):
                            raise ValueError(
                                "Input wind GeoTIFFs must share a north-up, square-pixel grid "
                                "in the DEM CRS and cover the DEM"
                            )
                        layout = grid_layout
            roughness = self.config.roughness_length_grid
            if roughness is not None:
                roughness = Path(roughness).expanduser()
                with rasterio.open(roughness) as raster:
                    if (
                        raster.driver != "GTiff" or raster.count != 1 or raster.crs != dem.crs
                        or raster.shape != dem.shape or raster.transform != dem.transform
                    ):
                        raise ValueError("Roughness GeoTIFF must align exactly with the DEM")
                    values = raster.read(1, masked=True)
                    if np.ma.getmaskarray(values).any() or not np.isfinite(values).all() or (values <= 0).any():
                        raise ValueError("Roughness lengths must be finite, positive metres with no NoData")

        self.work_dir.mkdir(parents=True, exist_ok=True)
        run_dir = Path(tempfile.mkdtemp(prefix="windninja-", dir=self.work_dir))
        shutil.copyfile(self.dem, run_dir / "terrain.tif")
        for name, path in (grids or {}).items():
            shutil.copyfile(Path(path).expanduser(), run_dir / name)
        (run_dir / "output").mkdir()
        settings = {
            "num_threads": self.config.num_threads,
            "elevation_file": "terrain.tif",
            **initialization,
            "momentum_flag": str(self.config.solver == "momentum").lower(),
            "input_speed_units": "mps",
            "input_wind_height": self.config.input_height,
            "units_input_wind_height": "m",
            "output_wind_height": self.config.output_height,
            "units_output_wind_height": "m",
            "output_speed_units": "mps",
            "vegetation": self.config.vegetation,
            "write_geotiff_output": "true",
            "output_path": "output",
        }
        if roughness is not None:
            shutil.copyfile(roughness, run_dir / "roughness.tif")
            settings["roughness_length_grid"] = "roughness.tif"
        if self.config.spatial_wind:
            settings["spatial_wind"] = "true"
        if self.config.turbulence_model is not None:
            settings["turbulence_model"] = self.config.turbulence_model
        if self.config.mesh_resolution_m is None:
            settings["mesh_choice"] = self.config.mesh_choice
        else:
            settings.update(
                mesh_resolution=self.config.mesh_resolution_m,
                units_mesh_resolution="m",
            )
        output_resolution = self.config.output_resolution_m or self.config.mesh_resolution_m
        if output_resolution is not None:
            settings.update(
                geotiff_out_resolution=output_resolution,
                units_geotiff_out_resolution="m",
            )
        (run_dir / "run.cfg").write_text(
            "".join(f"{key} = {value}\n" for key, value in settings.items()),
            encoding="ascii",
        )
        return run_dir

    def execute(self, run_dir: Path) -> None:
        """Run ``run.cfg`` in the staged directory and retain combined output.

        Standard output and errors are written to a new ``windninja.log``.
        Launch and solver failures raise :class:`WindNinjaError` with the log
        path; a failed process also includes a bounded tail where available.
        """
        run_dir = Path(run_dir).resolve()
        config_file = run_dir / "run.cfg"
        if not config_file.is_file():
            raise WindNinjaError(f"Missing WindNinja configuration: {config_file}")

        env = os.environ.copy()
        for name in ("DISPLAY", "WAYLAND_DISPLAY", "APPIMAGE_EXTRACT_AND_RUN"):
            env.pop(name, None)
        if self.config.extract_and_run:
            env["APPIMAGE_EXTRACT_AND_RUN"] = "1"

        log_path = run_dir / "windninja.log"
        try:
            with log_path.open("x", encoding="utf-8") as log:
                subprocess.run(
                    [str(self.executable), config_file.name],
                    cwd=run_dir,
                    env=env,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    check=True,
                    timeout=self.config.timeout,
                )
        except (OSError, subprocess.SubprocessError) as exc:
            details = ""
            if isinstance(exc, subprocess.CalledProcessError):
                try:
                    with log_path.open("rb") as failed_log:
                        failed_log.seek(-min(8192, log_path.stat().st_size), os.SEEK_END)
                        lines = failed_log.read().decode("utf-8", errors="replace").strip().splitlines()
                    if lines:
                        details = "\nWindNinja output (last lines):\n" + "\n".join(lines[-12:])
                except OSError:
                    pass
            raise WindNinjaError(
                f"WindNinja {self.config.variant}/{self.config.solver} failed: "
                f"{exc}. Log path: {log_path}{details}"
            ) from exc

    def decode(self, run_dir: Path, *, grid: Grid, time: str | pd.Timestamp) -> Wind:
        """Remap one matching native speed/direction pair to a DNORA grid.

        The target has one-dimensional WGS84 longitude and latitude axes.
        Bearings are converted to true east/north components before bilinear
        interpolation. Uncovered or NoData targets remain NaN; an entirely
        uncovered target raises :class:`WindNinjaError`. ``time`` labels the
        result in UTC, with timezone-aware values converted to naive UTC.
        """
        return self._decode(Path(run_dir).resolve(), *_target(grid, time))

    def run(
        self, *, grid: Grid, time: str | pd.Timestamp,
        speed: float | None = None, direction: float | None = None,
    ) -> Wind:
        """Stage, execute, and decode one snapshot as a DNORA :class:`Wind`.

        Supply either a configured reader or both scalar ``speed`` (m/s) and
        ``direction`` (wind-from degrees clockwise from true north), not both
        input modes. ``time`` labels the output and is passed as naive UTC to
        the reader. Use :meth:`prepare_gridded` for already staged rasters.
        """
        target = _target(grid, time)
        if self.wind_reader is not None:
            if speed is not None or direction is not None:
                raise ValueError("Pass a wind_reader or speed and direction, not both")
            run_dir = self.prepare_from_reader(time=target[2])
        else:
            if speed is None or direction is None:
                raise ValueError("Pass a wind_reader or both speed and direction")
            run_dir = self.prepare(speed=speed, direction=direction)
        self.execute(run_dir)
        return self._decode(run_dir, *target)

    def _decode(self, run_dir, lon, lat, time) -> Wind:
        import rasterio
        from pyproj import CRS, Proj, Transformer

        output_dir = run_dir / "output"
        speeds = list(output_dir.glob("*_vel.tif"))
        directions = list(output_dir.glob("*_ang.tif"))
        if (
            len(speeds) != 1
            or len(directions) != 1
            or speeds[0].name[:-8] != directions[0].name[:-8]
        ):
            raise WindNinjaError(
                f"Expected one matching speed/direction GeoTIFF pair in {output_dir}. "
                f"See {run_dir / 'windninja.log'}"
            )

        try:
            with rasterio.open(speeds[0]) as velocity, rasterio.open(directions[0]) as bearing:
                transform = velocity.transform
                crs = velocity.crs
                if (
                    velocity.count != 1
                    or bearing.count != 1
                    or (velocity.shape, transform, crs)
                    != (bearing.shape, bearing.transform, bearing.crs)
                    or crs is None
                    or not crs.is_projected
                    or transform.b != 0
                    or transform.d != 0
                    or transform.a <= 0
                    or transform.e >= 0
                ):
                    raise WindNinjaError(f"WindNinja GeoTIFFs must share one projected north-up grid: {output_dir}")
                speed = velocity.read(1, out_dtype="float64", masked=True).filled(np.nan)
                direction = bearing.read(1, out_dtype="float64", masked=True).filled(np.nan)
        except rasterio.errors.RasterioError as exc:
            raise WindNinjaError(
                f"Could not read WindNinja GeoTIFFs in {output_dir}. See {run_dir / 'windninja.log'}"
            ) from exc

        projected = CRS.from_wkt(crs.to_wkt())
        rows, cols = np.indices(speed.shape, dtype=float)
        east = transform.c + transform.a * (cols + 0.5)
        north = transform.f + transform.e * (rows + 0.5)
        to_geodetic = Transformer.from_crs(projected, projected.geodetic_crs, always_xy=True)
        source_lon, source_lat = to_geodetic.transform(east, north)
        convergence = Proj(projected).get_factors(source_lon, source_lat).meridian_convergence

        valid_direction = np.isfinite(direction) & (direction >= 0) & (direction <= 360)
        valid = np.isfinite(speed) & (speed >= 0) & (
            (valid_direction & np.isfinite(convergence)) | (speed == 0)
        )
        # WindNinja's GeoTIFFs store FROM bearings relative to projected north.
        angle = np.deg2rad(np.where(valid & (speed > 0), direction + convergence, 0))
        speed = np.where(valid, speed, 0)
        components = np.stack((-speed * np.sin(angle), -speed * np.cos(angle), valid), axis=-1)

        to_projected = Transformer.from_crs("EPSG:4326", projected, always_xy=True)
        east, north = to_projected.transform(*np.meshgrid(lon, lat))
        target_col = (east - transform.c) / transform.a
        target_row = (north - transform.f) / transform.e
        target_pixels = np.stack((target_row - 0.5, target_col - 0.5), axis=-1)
        nearest = target_pixels.round()
        target_pixels = np.where(np.abs(target_pixels - nearest) < 1e-7, nearest, target_pixels)
        interpolated = RegularGridInterpolator(
            tuple(np.arange(size) for size in speed.shape), components,
            bounds_error=False, fill_value=np.nan,
        )(target_pixels)
        covered = interpolated[..., 2] >= 1 - 1e-10
        if not covered.any():
            raise WindNinjaError(f"Target grid has no valid WindNinja coverage in {output_dir}")
        vectors = np.where(covered[..., None], interpolated[..., :2], np.nan)

        wind = Wind(time=[time], lon=lon, lat=lat)
        wind.set_u(vectors[None, ..., 0])
        wind.set_v(vectors[None, ..., 1])
        wind.meta.set({
            "source": "WindNinja",
            "windninja_run_dir": str(run_dir),
            "windninja_solver": self.config.solver,
            "windninja_variant": self.config.variant,
            "windninja_output_height_m_agl": self.config.output_height,
            "windninja_native_crs_wkt": projected.to_wkt(),
        })
        return wind


def _target(grid, time):
    lon = np.asarray(grid.lon(), dtype=float)
    lat = np.asarray(grid.lat(), dtype=float)
    for axis in (lon, lat):
        if axis.ndim != 1 or not axis.size or not np.isfinite(axis).all():
            raise ValueError("Target grid must have finite one-dimensional longitude and latitude axes")
    if np.any(np.abs(lat) > 90):
        raise ValueError("Target grid latitudes must be within [-90, 90] degrees")
    timestamp = pd.Timestamp(time)
    if pd.isna(timestamp):
        raise ValueError("A valid snapshot time is required")
    if timestamp.tzinfo is not None:
        timestamp = timestamp.tz_convert("UTC").tz_localize(None)
    return lon, lat, timestamp