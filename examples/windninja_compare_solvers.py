"""Compare archived WindNinja solvers with their WorldCover roughness input."""

import argparse
import json
from pathlib import Path

import numpy as np
import rasterio
from matplotlib.colors import BoundaryNorm, ListedColormap, Normalize
from matplotlib.figure import Figure
from matplotlib.patches import Patch
from rasterio.plot import plotting_extent

from dnora.windninja import RasterRoughness


WORLDCOVER = {
    10: ("Tree cover", "#006400"),
    20: ("Shrubland", "#ffbb22"),
    30: ("Grassland", "#ffff4c"),
    40: ("Cropland", "#f096ff"),
    50: ("Built-up", "#fa0000"),
    60: ("Bare / sparse", "#b4b4b4"),
    70: ("Snow and ice", "#f0f0f0"),
    80: ("Water", "#0064c8"),
    90: ("Wetland", "#0096a0"),
    95: ("Mangroves", "#00cf75"),
    100: ("Moss and lichen", "#fae6a0"),
}


def read_worldcover(dem, roughness_path):
    with rasterio.open(roughness_path) as roughness:
        if (roughness.crs, roughness.transform, roughness.shape) != (dem.crs, dem.transform, dem.shape):
            raise ValueError(f"Roughness is not aligned to the DEM: {roughness_path}")
        tags = roughness.tags()
        values = roughness.read(1)
    sources = tags.get("roughness_source", "").splitlines()
    if not sources or any("ESA_WorldCover_10m_2021_v200_" not in source for source in sources):
        raise ValueError(f"Expected ESA WorldCover v200 tiles in roughness provenance: {roughness_path}")
    lookup = {int(code): length for code, length in json.loads(tags["roughness_class_to_z0_m"]).items()}
    classes = np.full(dem.shape, np.nan)
    for source in sources:
        sampled, _ = RasterRoughness(source)(dem)
        np.copyto(classes, sampled, where=np.isnan(classes) & np.isfinite(sampled))
    present = set(np.unique(classes))
    if not np.isfinite(classes).all() or present - (WORLDCOVER.keys() & lookup.keys()):
        raise ValueError(f"Missing or unknown WorldCover classes on the DEM: {roughness_path}")
    reconstructed = np.empty_like(values)
    for code in present:
        reconstructed[classes == code] = lookup[code]
    if not np.array_equal(reconstructed, values):
        raise ValueError(f"WorldCover classes do not reproduce the staged roughness: {roughness_path}")
    return classes.astype("uint8"), lookup


def wind_layer(path, crs, origin, *, resolution=None):
    with rasterio.open(path) as raster:
        if raster.crs != crs or (resolution is not None and not np.allclose(raster.res, resolution)):
            raise ValueError(f"Unexpected wind raster grid: {path}")
        left, right, bottom, top = plotting_extent(raster)
        west, south = origin
        values = np.ma.masked_invalid(raster.read(1, masked=True))
        if not values.count():
            raise ValueError(f"No valid wind speeds: {path}")
    return values, ((left - west) / 1000, (right - west) / 1000, (bottom - south) / 1000, (top - south) / 1000)


def load_site(runs, resolution):
    mass, standard, extended = runs
    for name in ("terrain.tif", "input_speed.tif", "input_direction.tif"):
        with rasterio.open(extended / name) as reference:
            pixels = reference.read(1)
            for run in (mass, standard):
                with rasterio.open(run / name) as raster:
                    if (raster.crs, raster.transform) != (reference.crs, reference.transform) or not np.array_equal(
                        raster.read(1), pixels, equal_nan=True
                    ):
                        raise ValueError(f"Solver inputs differ: {run / name}")
    with rasterio.open(extended / "terrain.tif") as dem:
        west, south, east, north = dem.bounds
        crs = dem.crs
        classes, lookup = read_worldcover(dem, extended / "roughness.tif")
    extent = (0, (east - west) / 1000, 0, (north - south) / 1000)
    winds = [wind_layer(extended / "input_speed.tif", crs, (west, south))]
    for run in runs:
        speed, = (run / "output").glob("*_vel.tif")
        winds.append(wind_layer(speed, crs, (west, south), resolution=resolution))
    return classes, lookup, extent, winds


def plot_comparison(sites, output, *, time, resolution):
    max_speed = max(float(values.max()) for _, _, _, _, winds in sites for values, _ in winds)
    wind_norm = Normalize(0, 6)
    codes = list(WORLDCOVER)
    palette = ListedColormap([WORLDCOVER[code][1] for code in codes])
    class_norm = BoundaryNorm([*codes, 101], len(codes))
    figure = Figure(figsize=(17, 2.9 * len(sites) + 2), layout="constrained")
    grid = figure.add_gridspec(len(sites) + 1, 5, height_ratios=[*[1] * len(sites), 0.18])
    axes = grid[:-1, :].subgridspec(len(sites), 5).subplots(squeeze=False)
    figure.suptitle(f"WindNinja solver comparison | {time} | {resolution:g} m output pixels", fontsize=17)
    titles = ("Roughness by land cover", "NORA3 input", "Mass", "Momentum", "Extended momentum")
    for axis, title in zip(axes[0], titles):
        axis.set_title(title, fontsize=11)

    legend_lengths = {}
    for row, (name, classes, lookup, extent, winds) in enumerate(sites):
        for code in np.unique(classes):
            length = lookup[code]
            if legend_lengths.setdefault(code, length) != length:
                raise ValueError(f"Sites use different roughness lengths for WorldCover class {code}")
        axes[row, 0].imshow(classes, extent=extent, cmap=palette, norm=class_norm, interpolation="nearest")
        axes[row, 0].set_ylabel(f"{name}\nDistance north (km)")
        for axis, (values, wind_extent) in zip(axes[row, 1:], winds):
            wind_image = axis.imshow(values, extent=wind_extent, cmap="viridis", norm=wind_norm, interpolation="nearest")
            axis.tick_params(labelleft=False)
        for axis in axes[row]:
            axis.set(xlim=extent[:2], ylim=extent[2:])
            axis.tick_params(labelsize=8)
            if row == len(sites) - 1:
                axis.set_xlabel("Distance east (km)")

    legend_axis = figure.add_subplot(grid[-1, :])
    legend_axis.set_axis_off()
    legend_axis.legend(
        handles=[Patch(facecolor=WORLDCOVER[code][1], edgecolor="0.5",
                       label=f"{WORLDCOVER[code][0]}: {legend_lengths[code]:g}")
                 for code in codes if code in legend_lengths],
        loc="center", ncols=5, frameon=False, title=r"WorldCover classes and illustrative $z_0$ (m)", fontsize=9,
    )
    figure.colorbar(wind_image, ax=axes[:, 1:].ravel().tolist(), label="Wind speed at 10 m (m/s)", shrink=0.9)
    figure.supxlabel("Data: ESA WorldCover project 2021 / Copernicus Sentinel data processed by ESA WorldCover consortium", fontsize=8)
    figure.savefig(output, dpi=160)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site", nargs=4, action="append", required=True, metavar=("NAME", "MASS", "MOMENTUM", "EXTENDED"))
    parser.add_argument("--time", required=True, help="UTC timestamp label for the shared NORA3 input")
    parser.add_argument("--resolution", type=float, default=200, help="Expected native output pixel spacing in metres")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not np.isfinite(args.resolution) or args.resolution <= 0:
        parser.error("--resolution must be finite and positive")
    sites = [(name, *load_site(tuple(map(Path, runs)), args.resolution)) for name, *runs in args.site]
    plot_comparison(sites, args.output, time=args.time, resolution=args.resolution)


if __name__ == "__main__":
    main()