"""Downscale one MET Norway NORA3 hour and plot terrain, wind and optional roughness."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
import rasterio
import xarray as xr
from matplotlib.colors import LogNorm
from matplotlib.figure import Figure
from pyproj import CRS, Proj, Transformer
from rasterio.plot import plotting_extent
from rasterio.transform import from_origin
from rasterio.warp import transform_bounds
from scipy.interpolate import RegularGridInterpolator

from dnora.grid import Grid
from dnora.windninja import RasterRoughness, WindNinja, WindNinjaConfig, WindNinjaError, import_dem, import_roughness


NORA3_URL = "https://thredds.met.no/thredds/dodsC/nora3_subset_atmos/atm_hourly_v2"
NORA3_SPACING = 3000
DEFAULT_RESOLUTION = 200
CONTOUR_INTERVAL = 100


def stage_nora3(source, time, dem, folder):
    with rasterio.open(dem) as terrain:
        bounds = terrain.bounds
        terrain_crs = CRS.from_wkt(terrain.crs.to_wkt())

    spacing = NORA3_SPACING
    east = np.arange(bounds.left - spacing, bounds.right + 2 * spacing, spacing)
    north = np.arange(bounds.top + spacing, bounds.bottom - 2 * spacing, -spacing)
    east_grid, north_grid = np.meshgrid(east, north)
    with xr.open_dataset(source, engine="netcdf4") as data:
        if data.height4.values.tolist() != [10.0]:
            raise ValueError("Expected the NORA3 10 m wind variables")
        nora3_crs = CRS.from_cf(data.projection_lambert.attrs)
        to_nora3 = Transformer.from_crs(terrain_crs, nora3_crs, always_xy=True)
        model_x, model_y = to_nora3.transform(east_grid, north_grid)
        slices = {}
        for name, coordinates in (("x", model_x), ("y", model_y)):
            axis = data[name].values
            low, high = np.searchsorted(axis, [coordinates.min(), coordinates.max()])
            slices[name] = slice(max(0, low - 1), high + 1)
        if time.to_datetime64() not in data.time.values:
            raise ValueError(f"NORA3 does not contain the requested UTC hour: {time}")
        subset = data[["wind_speed", "wind_direction"]].sel(time=time).isel(height4=0, **slices)
        speed = subset.wind_speed.transpose("y", "x").values
        bearing = np.deg2rad(subset.wind_direction.transpose("y", "x").values)
        # Interpolate true east/north vectors rather than cyclic bearings.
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


def make_illustrative_roughness(dem, output):
    """Create a DEM-aligned two-value z0 raster for example runs only."""
    with rasterio.open(dem) as terrain:
        elevation = terrain.read(1, masked=True)
        profile = terrain.profile
    if np.ma.getmaskarray(elevation).any() or not np.isfinite(elevation).all():
        raise ValueError("Illustrative roughness needs a DEM with no missing elevations")
    values = np.where(elevation <= 0, 0.0002, 0.1).astype("float32")
    profile.update(driver="GTiff", count=1, dtype="float32", nodata=None)
    with rasterio.open(output, "w", **profile) as raster:
        raster.write(values, 1)
        raster.set_band_unit(1, "m")
        raster.update_tags(roughness_source="Illustrative: 0.0002 m at DEM <= 0 m, 0.1 m otherwise")
    return output


def plot_run(run_dir, output_speed, output_direction, time, *, solver, resolution, area_label):
    roughness_path = run_dir / "roughness.tif"
    has_roughness = roughness_path.is_file()
    figure = Figure(figsize=(18.5 if has_roughness else 14, 5), layout="constrained")
    panels = figure.subplots(1, 4 if has_roughness else 3)
    terrain_axes = panels[0]
    source_axes, result_axes = panels[-2:]
    figure.suptitle(
        f"NORA3 downscaling with WindNinja {solver} solver | {time:%Y-%m-%d %H:%M} UTC\n{area_label}"
    )
    with rasterio.open(run_dir / "terrain.tif") as terrain:
        origin_east, right, origin_north, top = plotting_extent(terrain)
        extent = (0, right - origin_east, 0, top - origin_north)
        elevation = np.ma.masked_invalid(terrain.read(1, masked=True))
        terrain_x = terrain.transform.c - origin_east + (np.arange(terrain.width) + 0.5) * terrain.transform.a
        terrain_y = terrain.transform.f - origin_north + (np.arange(terrain.height) + 0.5) * terrain.transform.e
    panel = terrain_axes.imshow(elevation, extent=extent, cmap="terrain")
    figure.colorbar(panel, ax=terrain_axes, shrink=0.75, label="Elevation (m)")
    terrain_axes.set_title("Terrain")
    if has_roughness:
        roughness_axes = panels[1]
        with rasterio.open(roughness_path) as raster:
            roughness = raster.read(1, masked=True)
        panel = roughness_axes.imshow(
            roughness, extent=extent, cmap="cividis", norm=LogNorm(), interpolation="nearest",
        )
        figure.colorbar(panel, ax=roughness_axes, shrink=0.75, label=r"Roughness length $z_0$ (m)")
        roughness_axes.set_title("Roughness length input")

    contour_levels = []
    if elevation.count() and elevation.min() < elevation.max():
        interval = CONTOUR_INTERVAL
        first = max(0, int(np.ceil(elevation.min() / interval)) * interval)
        last = int(np.floor(elevation.max() / interval)) * interval
        contour_levels = list(range(first, last + 1, interval))
    if contour_levels:
        figure.supxlabel(f"Wind panels: elevation contours every {CONTOUR_INTERVAL} m", fontsize=9)

    wind_panels = (
        (source_axes, run_dir / "input_speed.tif", run_dir / "input_direction.tif", "NORA3 input (~3 km)"),
        (result_axes, output_speed, output_direction, f"WindNinja output ({resolution:g} m pixels)"),
    )
    wind_limits = []
    for _, path, _, _ in wind_panels:
        with rasterio.open(path) as raster:
            wind_limits.append(float(raster.read(1, masked=True).max()))
    max_speed = max(1e-6, *wind_limits)
    for axes, speed_path, bearing_path, title in wind_panels:
        with rasterio.open(speed_path) as speed, rasterio.open(bearing_path) as bearing:
            speed_values = speed.read(1, masked=True)
            left, right, bottom, top = plotting_extent(speed)
            wind_extent = (left - origin_east, right - origin_east, bottom - origin_north, top - origin_north)
            panel = axes.imshow(
                speed_values, extent=wind_extent, cmap="viridis", vmin=0,
                vmax=max_speed, interpolation="nearest",
            )
            if contour_levels:
                axes.contour(terrain_x, terrain_y, elevation, levels=contour_levels,
                             colors="#101820", linewidths=0.55, alpha=0.65)
            step = max(1, max(speed.shape) // 12)
            rows, cols = np.mgrid[:speed.height:step, :speed.width:step]
            x_offset = speed.transform.c - origin_east + (cols + 0.5) * speed.transform.a
            y_offset = speed.transform.f - origin_north + (rows + 0.5) * speed.transform.e
            sampled_speed = speed_values[::step, ::step]
            angle = np.deg2rad(bearing.read(1, masked=True)[::step, ::step])
            axes.quiver(x_offset, y_offset, -sampled_speed * np.sin(angle), -sampled_speed * np.cos(angle),
                        angles="xy", pivot="mid", scale_units="inches", scale=6 * max_speed,
                        color="white", zorder=3)
        axes.set_title(title)
    figure.colorbar(panel, ax=[source_axes, result_axes], shrink=0.75, label="Wind speed at 10 m (m/s)")
    for axes in panels:
        axes.set(xlim=extent[:2], ylim=extent[2:], xlabel="X: distance east (m)")
        axes.ticklabel_format(style="plain", useOffset=False)
    terrain_axes.set_ylabel("Y: distance north (m)")
    figure.savefig(run_dir / "comparison.png", dpi=160)


def main(*, sites=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True, help="WindNinja CLI or AppImage (standard or extended)")
    if sites is None:
        domain = parser.add_mutually_exclusive_group(required=True)
        domain.add_argument("--dem", type=Path, help="Projected metre elevation GeoTIFF in NORA3 coverage")
        domain.add_argument("--bounds", type=float, nargs=4, metavar=("WEST", "SOUTH", "EAST", "NORTH"),
                            help="WGS84 DNORA grid bounds for automatic DEM import")
    else:
        parser.set_defaults(dem=None, bounds=None)
        parser.add_argument("--site", choices=sites, action="append",
                            help="Site to run (repeatable; default: all sites)")
    parser.add_argument("--dem-source", help="Elevation raster for DEM import (default: Copernicus GLO-30)")
    parser.add_argument("--dem-resolution", type=float, help="Imported DEM spacing in metres (default: 30)")
    parser.add_argument("--time", "--date", default="2022-04-01T12:00:00Z",
                        help="NORA3 hour (UTC if no offset; a date alone uses midnight)")
    parser.add_argument("--resolution", type=float, default=DEFAULT_RESOLUTION,
                        help="Native GeoTIFF pixel spacing in metres (default: %(default)s)")
    parser.add_argument("--solver", choices=("mass", "momentum"), default="mass",
                        help="WindNinja solver (default: %(default)s)")
    mesh = parser.add_mutually_exclusive_group()
    mesh.add_argument("--mesh-choice", choices=("coarse", "medium", "fine"), default="coarse",
                      help="Momentum solver mesh preset (default: %(default)s)")
    mesh.add_argument("--mesh-resolution", type=float,
                      help="Nominal simulation mesh spacing in metres (mass defaults to --resolution)")
    roughness = parser.add_mutually_exclusive_group()
    roughness.add_argument("--roughness-length-grid", type=Path, help="Extended momentum z0 GeoTIFF in metres, aligned to the DEM")
    roughness.add_argument("--illustrative-roughness", action="store_true",
                           help="Generate a demo z0 raster per DEM using a sea-level elevation threshold")
    roughness.add_argument("--roughness-source", help="Georeferenced z0 or land-cover raster (path or URL), aligned by DNORA")
    conversion = parser.add_mutually_exclusive_group()
    conversion.add_argument("--roughness-classes", type=Path, help="JSON lookup from raster class codes to positive z0 in metres")
    conversion.add_argument("--zero-roughness-m", type=float, help="Positive replacement for valid zero z0 pixels, not NoData")
    parser.add_argument("--spatial-wind", action="store_true", help="Use local NORA3 wind for extended momentum initialization and inflow")
    parser.add_argument("--turbulence-model", choices=("RNGkEpsilon", "realizableKE"), help="Extended momentum RAS model")
    parser.add_argument("--nora3-file", type=Path, help="Optional local NetCDF of the same NORA3 product")
    parser.add_argument("--work-dir", type=Path, default=Path("windninja-runs"))
    args = parser.parse_args()
    try:
        time = pd.to_datetime(args.time, utc=True).tz_localize(None)
    except ValueError:
        parser.error("--time must be an ISO date or timestamp")
    if pd.isna(time) or time != time.floor("h"):
        parser.error("--time must be an exact UTC hour")
    if not np.isfinite(args.resolution) or args.resolution <= 0:
        parser.error("--resolution must be finite and positive")
    if args.mesh_resolution is not None and (not np.isfinite(args.mesh_resolution) or args.mesh_resolution <= 0):
        parser.error("--mesh-resolution must be finite and positive")
    if (args.roughness_classes or args.zero_roughness_m is not None) and not args.roughness_source:
        parser.error("--roughness-classes and --zero-roughness-m require --roughness-source")
    args.roughness_reader = None
    if args.roughness_source:
        try:
            classes = None
            if args.roughness_classes:
                table = json.loads(args.roughness_classes.expanduser().read_text(encoding="utf-8"))
                if not isinstance(table, dict) or not table:
                    raise ValueError("Expected a nonempty JSON object of class codes and roughness lengths")
                classes = {int(code): float(value) for code, value in table.items()}
            args.roughness_reader = RasterRoughness(args.roughness_source, classes, args.zero_roughness_m)
        except (OSError, ValueError, TypeError) as exc:
            parser.error(str(exc))
    args.extended = bool(
        args.roughness_length_grid or args.illustrative_roughness or args.roughness_reader
        or args.spatial_wind or args.turbulence_model
    )
    if args.extended and args.solver != "momentum":
        parser.error("spatial inputs and --turbulence-model require --solver momentum and an extended executable")
    if sites is not None and args.roughness_length_grid and len(args.site or sites) != 1:
        parser.error("--roughness-length-grid applies to one DEM; select one --site")
    if args.dem and (args.dem_source or args.dem_resolution is not None):
        parser.error("--dem-source and --dem-resolution require --bounds")
    if args.bounds:
        west, south, east, north = args.bounds
        if not (-180 <= west < east <= 180 and -80 <= south < north <= 84):
            parser.error("--bounds must be ordered WEST SOUTH EAST NORTH and lie within the UTM latitude range")
    source = args.nora3_file or f"{NORA3_URL}/arome3km_1hr_{time:%Y%m}.nc"
    if sites is None:
        run_case(args, time, source, bounds=args.bounds, work_dir=args.work_dir)
    else:
        for site in args.site or sites:
            print(f"Running site: {site}", flush=True)
            run_case(args, time, source, bounds=sites[site], work_dir=args.work_dir / site)


def run_case(args, time, source, *, bounds, work_dir):
    mesh_resolution = args.mesh_resolution
    if mesh_resolution is None and args.solver == "mass":
        mesh_resolution = args.resolution
    with TemporaryDirectory() as scratch:
        scratch = Path(scratch)
        dem = args.dem
        if bounds is not None:
            west, south, east, north = bounds
            grid = Grid(lon=(west, east), lat=(south, north))
            dem = import_dem(
                grid, scratch / "dem.tif", source=args.dem_source,
                resolution_m=30 if args.dem_resolution is None else args.dem_resolution,
            )
        roughness = args.roughness_length_grid
        if args.illustrative_roughness:
            roughness = make_illustrative_roughness(dem, scratch / "z0.tif")
        elif args.roughness_reader is not None:
            roughness = import_roughness(dem, scratch / "z0.tif", reader=args.roughness_reader)
        adapter = WindNinja(WindNinjaConfig(
            args.executable, dem, work_dir, solver=args.solver, mesh_choice=args.mesh_choice,
            mesh_resolution_m=mesh_resolution,
            output_resolution_m=args.resolution,
            variant="extended" if args.extended else "standard",
            roughness_length_grid=roughness, spatial_wind=args.spatial_wind,
            turbulence_model=args.turbulence_model,
        ))
        with rasterio.open(adapter.dem) as terrain:
            west, south, east, north = transform_bounds(terrain.crs, "EPSG:4326", *terrain.bounds)
        area_label = (
            f"Simulated area (WGS84): lon {west:.4f} to {east:.4f}, lat {south:.4f} to {north:.4f}"
        )
        inputs = stage_nora3(source, time, adapter.dem, scratch)
        run_dir = adapter.prepare_gridded(speed_grid=inputs[0], direction_grid=inputs[1])
    print(f"Run directory: {run_dir}\n{area_label}", flush=True)
    if args.solver == "momentum":
        mesh_label = args.mesh_choice if mesh_resolution is None else f"{mesh_resolution:g} m nominal"
        print(f"Momentum mesh: {mesh_label}; requested output pixels: {args.resolution:g} m", flush=True)
    adapter.execute(run_dir)

    speed_files = list((run_dir / "output").glob("*_vel.tif"))
    if len(speed_files) != 1:
        raise WindNinjaError(f"Expected one native speed raster; see {run_dir / 'windninja.log'}")
    speed = speed_files[0]
    direction = speed.with_name(speed.name.removesuffix("_vel.tif") + "_ang.tif")
    with rasterio.open(speed) as output:
        if not np.allclose(output.res, args.resolution, rtol=0, atol=1e-6):
            raise WindNinjaError(f"Expected {args.resolution:g} m native output pixels, got {output.res}: {speed}")
        west, south, east, north = transform_bounds(output.crs, "EPSG:4326", *output.bounds)
        grid = Grid(lon=np.linspace(west, east, output.width), lat=np.linspace(south, north, output.height))

    wind = adapter.decode(run_dir, grid=grid, time=time)
    wind.meta.set({"wind_input": str(source), "windninja_native_resolution_m": args.resolution})
    wind.ds().to_netcdf(run_dir / "wind.nc")
    plot_run(run_dir, speed, direction, time, solver=args.solver, resolution=args.resolution, area_label=area_label)
    print(
        f"Native output ({args.resolution:g} m): {speed.parent}\n"
        f"DNORA wind: {run_dir / 'wind.nc'}\nPlot: {run_dir / 'comparison.png'}"
    )


if __name__ == "__main__":
    main()