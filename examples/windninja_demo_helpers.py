"""Run and visualize the experiments in the NORA3 demonstration notebook."""

import json
import os
import socket
from contextlib import contextmanager
from dataclasses import replace
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory, mkdtemp
from time import perf_counter

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from IPython.display import Image, display
from matplotlib.colors import LogNorm
from rasterio.plot import plotting_extent
from rasterio.warp import transform_bounds

from dnora.grid import Grid
from dnora.windninja import RasterRoughness, WindNinja, WindNinjaConfig, WindNinjaReaderNORA3
from windninja_compare_solvers import wind_layer


STANDARD_IMAGE = "WindNinja-4.0.0-3b87bdbc-x86_64.AppImage"
EXTENDED_IMAGE = "WindNinja-4.0.0-3b87bdbc-extended-x86_64.AppImage"
LYSEFJORD_WORLDCOVER = (
    "https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/"
    "ESA_WorldCover_10m_2021_v200_N57E006_Map.tif"
)


def demo_root():
    return Path(os.environ.get("WINDNINJA_DEMO_ROOT", Path(__file__).resolve().parents[2])).expanduser()


def cpu_budget():
    affinity = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1
    slots = os.environ.get("NSLOTS", "")
    if slots.isdigit() and int(slots) > 0:
        return min(affinity, int(slots))
    if slots or os.environ.get("JOB_ID") or socket.gethostname().split(".")[0].endswith("-compute"):
        return 1
    return affinity


@contextmanager
def solver_environment(variant):
    settings = {
        "WINDNINJA_APPIMAGE": EXTENDED_IMAGE if variant == "extended" else STANDARD_IMAGE,
        "MPI_BUFFER_SIZE": os.environ.get("MPI_BUFFER_SIZE") or "20000000",
    }
    previous = {name: os.environ.get(name) for name in settings}
    os.environ.update(settings)
    try:
        yield
    finally:
        for name, value in previous.items():
            if value is None:
                os.environ.pop(name, None)
            else:
                os.environ[name] = value


def native_winds(run_dir):
    speeds = list((run_dir / "output").glob("*_vel.tif"))
    if len(speeds) != 1:
        raise ValueError(f"Expected one native wind output; see {run_dir / 'windninja.log'}")
    speed = speeds[0]
    direction = speed.with_name(speed.name.removesuffix("_vel.tif") + "_ang.tif")
    if not direction.is_file():
        raise FileNotFoundError(direction)
    return speed, direction


class Nora3Demo:
    def __init__(self, root, *, dem, time, nora3_file=None, resolution=200):
        self.root = Path(root).expanduser().resolve()
        self.dem = Path(dem).expanduser().resolve()
        self.nora3_file = None if nora3_file is None else Path(nora3_file).expanduser().resolve()
        self.time = pd.to_datetime(time, utc=True).tz_localize(None)
        if pd.isna(self.time) or self.time != self.time.floor("h"):
            raise ValueError("Choose an exact NORA3 hour in UTC.")
        self.wind_reader = WindNinjaReaderNORA3(self.nora3_file)
        self.nora3_source = self.wind_reader.source_for(self.time)
        self.resolution = resolution
        self.work_dir = self.root / "runs" / "nora3-notebook"
        self.launcher = self.root / "bin" / "windninja-container"
        self.inputs = None

    def config(self, *, solver="mass", variant="standard", **options):
        image = EXTENDED_IMAGE if variant == "extended" else STANDARD_IMAGE
        executable = self.launcher if self.launcher.is_file() else self.root / "windninja-appimage" / "dist" / image
        options.setdefault("output_resolution_m", self.resolution)
        if solver == "mass":
            options.setdefault("mesh_resolution_m", self.resolution)
        return WindNinjaConfig(executable, self.dem, self.work_dir, solver=solver, variant=variant, **options)

    def _check_host(self):
        if self.launcher.is_file() and not (
            os.environ.get("JOB_ID") or socket.gethostname().split(".")[0].endswith("-compute")
        ):
            raise RuntimeError("Start the notebook kernel on an HPC compute node before running WindNinja.")

    def stage_inputs(self, folder):
        """Fetch the selected NORA3 hour and write the wind input GeoTIFFs."""
        return self.wind_reader(dem=self.dem, time=self.time, folder=folder)

    def run(self, adapter, *, staged_winds=None):
        """Stage the shared NORA3 winds, run one case, and write DNORA wind.nc."""
        self._check_host()
        required = {"Terrain DEM": self.dem}
        if staged_winds is None and self.inputs is None and self.nora3_file is not None:
            required["NORA3 NetCDF"] = self.nora3_file
        if adapter.config.roughness_length_grid is not None:
            required["Roughness raster"] = Path(adapter.config.roughness_length_grid).expanduser().resolve()
        missing = [f"  {label}: {path}" for label, path in required.items() if not path.is_file()]
        if missing:
            raise FileNotFoundError(
                "Required input files are missing from the notebook kernel's filesystem:\n"
                + "\n".join(missing)
                + "\nStage these files or update the paths in the notebook's setup cell."
            )
        if staged_winds is None and self.inputs is not None:
            staged_winds = self.inputs / "input_speed.tif", self.inputs / "input_direction.tif"
        if staged_winds is None:
            with TemporaryDirectory() as scratch:
                speed_input, direction_input = self.stage_inputs(Path(scratch))
                run_dir = adapter.prepare_gridded(speed_grid=speed_input, direction_grid=direction_input)
        else:
            speed_input, direction_input = staged_winds
            run_dir = adapter.prepare_gridded(speed_grid=speed_input, direction_grid=direction_input)
        self.inputs = run_dir
        with solver_environment(adapter.config.variant):
            adapter.execute(run_dir)
        speed, _ = native_winds(run_dir)
        with rasterio.open(speed) as raster:
            if not np.allclose(raster.res, self.resolution, rtol=0, atol=1e-6):
                raise ValueError(f"Unexpected output pixel spacing: {raster.res}; see {run_dir}")
            west, south, east, north = transform_bounds(raster.crs, "EPSG:4326", *raster.bounds)
            grid = Grid(lon=np.linspace(west, east, raster.width), lat=np.linspace(south, north, raster.height))
        wind = adapter.decode(run_dir, grid=grid, time=self.time)
        wind.meta.set({"wind_input": str(self.nora3_source), "windninja_native_resolution_m": self.resolution})
        wind.ds().to_netcdf(run_dir / "wind.nc")
        print(f"DNORA wind and solver log: {run_dir}")
        return run_dir

    def benchmark(self, source, *, counts, solvers=("mass", "momentum"), repeats=3, tolerance=0.02):
        """Time separate fresh cases and compare each solver to its own serial baseline."""
        self._check_host()
        if any(type(count) is not int or count < 1 for count in counts) or 1 not in counts:
            raise ValueError("CPU counts must be positive integers and include 1.")
        if not solvers or len(set(solvers)) != len(solvers) or set(solvers) - {"mass", "momentum"}:
            raise ValueError("Choose mass and/or standard momentum, without duplicates.")
        if repeats < 2:
            raise ValueError("Use at least two timing repetitions.")
        active = sorted({count for count in counts if count <= cpu_budget()})
        print(f"CPU counts: {active}; skipped (outside the allocation): {sorted(set(counts) - set(active))}")
        if len(active) < 2:
            print("No parallel sweep: start the kernel in a single-node allocation with more CPU slots.")
            return None
        if source is None:
            raise ValueError("Run an experiment first or point benchmark_input_dir at a retained run.")
        source = Path(source).expanduser().resolve()
        terrain = source / "terrain.tif"
        speed_input = source / "input_speed.tif"
        direction_input = source / "input_direction.tif"
        for path in (terrain, speed_input, direction_input):
            with rasterio.open(path) as raster:
                if raster.count != 1:
                    raise ValueError(f"Expected a single-band raster: {path}")
        self.work_dir.mkdir(parents=True, exist_ok=True)
        output = Path(mkdtemp(prefix="solver-scaling-", dir=self.work_dir))

        def run_trial(config, count):
            adapter = WindNinja(replace(config, dem=terrain, work_dir=output / config.solver, num_threads=count))
            run_dir = adapter.prepare_gridded(speed_grid=speed_input, direction_grid=direction_input)
            with solver_environment(config.variant):
                start = perf_counter()
                adapter.execute(run_dir)
                seconds = perf_counter() - start
            return seconds, run_dir

        records = []
        for solver in solvers:
            config = self.config(solver=solver)
            print(f"{solver}: one-CPU warm-up", flush=True)
            _, warmup = run_trial(config, 1)
            reference = vector_components(warmup)
            for trial in range(1, repeats + 1):
                for count in (active if trial % 2 else reversed(active)):
                    seconds, run_dir = run_trial(config, count)
                    delta = component_difference(reference, run_dir)
                    records.append({"solver": solver, "cpus": count, "trial": trial, "seconds": seconds,
                                    "max_component_delta_mps": delta, "within_tolerance": delta <= tolerance,
                                    "run_dir": str(run_dir)})
                    print(f"{solver}, trial {trial}, {count} CPUs: {seconds:.2f} s", flush=True)
        save_scaling(pd.DataFrame(records), output)
        return output


def vector_components(run_dir):
    layers = []
    for path in native_winds(run_dir):
        with rasterio.open(path) as raster:
            layers.append(((raster.crs, raster.transform, raster.shape),
                           raster.read(1, masked=True).astype("float64").filled(np.nan)))
    (speed_grid, speed), (direction_grid, direction) = layers
    if speed_grid != direction_grid:
        raise ValueError(f"Speed/direction grids differ: {run_dir}")
    bearing = np.deg2rad(direction)
    return speed_grid, np.stack((-speed * np.sin(bearing), -speed * np.cos(bearing)))


def component_difference(reference, run_dir):
    reference_grid, expected = reference
    grid, actual = vector_components(run_dir)
    valid = np.isfinite(expected)
    if grid != reference_grid or not valid.any() or not np.array_equal(valid, np.isfinite(actual)):
        return np.inf
    return float(np.max(np.abs(actual[valid] - expected[valid])))


def show_archive(root):
    candidates = (root / "inputs" / "western-norway.png",
                  root / "windninja-runs" / "solver-comparison" / "western-norway.png")
    for path in candidates:
        if path.is_file():
            display(Image(filename=str(path)))
            return
    print(f"To show the archived comparison, place western-norway.png in {root / 'inputs'}.")


def lysefjord_roughness_reader():
    lookup = json.loads(Path(__file__).with_name("windninja_worldcover_demo_z0.json").read_text())
    return RasterRoughness(LYSEFJORD_WORLDCOVER, class_to_z0={int(code): length for code, length in lookup.items()})


def show_input_raster(path, *, title, units, cmap="viridis", logarithmic=False):
    """Display a projected input raster with its native pixel size."""
    with rasterio.open(path) as raster:
        values = raster.read(1, masked=True)
        extent = tuple(coordinate / 1000 for coordinate in plotting_extent(raster))
        dx, dy = raster.res
    norm = None
    if logarithmic:
        low, high = float(values.min()), float(values.max())
        norm = LogNorm(low, max(high, low * 1.01))
    fig, axis = plt.subplots(figsize=(7, 3.5), layout="constrained")
    layer = axis.imshow(values, extent=extent, cmap=cmap, norm=norm, interpolation="nearest")
    axis.set(title=f"{title} | {dx:g} x {dy:g} m pixels", xlabel="Easting (km)", ylabel="Northing (km)")
    fig.colorbar(layer, ax=axis, label=units)
    with BytesIO() as buffer:
        fig.savefig(buffer, format="png", dpi=140)
        plt.close(fig)
        display(Image(data=buffer.getvalue(), format="png"))


def show_winds(runs, demo, *, include_roughness=True):
    if not runs:
        print("No live runs selected. The archived comparison above can be shown on its own.")
        return
    reference = next(iter(runs.values()))
    with rasterio.open(reference / "terrain.tif") as terrain:
        west, south, east, north = terrain.bounds
        crs = terrain.crs
    origin = (west, south)
    fields = [("NORA3 input", wind_layer(reference / "input_speed.tif", crs, origin))]
    for label, path in runs.items():
        speed, _ = native_winds(path)
        fields.append((label, wind_layer(speed, crs, origin, resolution=demo.resolution)))
    roughness = None
    if include_roughness:
        roughness = next((path / "roughness.tif" for path in runs.values() if (path / "roughness.tif").is_file()), None)
    columns = len(fields) + int(roughness is not None)
    fig, axes = plt.subplots(1, columns, figsize=(3.3 * columns, 4), layout="constrained")
    if roughness is not None:
        with rasterio.open(roughness) as raster:
            z0 = raster.read(1, masked=True)
            left, right, bottom, top = plotting_extent(raster)
        low, high = float(z0.min()), float(z0.max())
        extent = ((left - west) / 1000, (right - west) / 1000, (bottom - south) / 1000, (top - south) / 1000)
        layer = axes[0].imshow(z0, extent=extent, cmap="cividis", norm=LogNorm(low, max(high, low * 1.01)))
        axes[0].set_title("Surface roughness")
        fig.colorbar(layer, ax=axes[0], label="Roughness length (m)", shrink=0.75)
    wind_axes = axes[-len(fields):]
    wind_max = max(1.0, max(float(values.max()) for _, (values, _) in fields))
    for axis, (label, (values, extent)) in zip(wind_axes, fields):
        layer = axis.imshow(values, extent=extent, cmap="viridis", vmin=0, vmax=wind_max, interpolation="nearest")
        axis.set_title(label)
    for axis in axes:
        axis.set(xlim=(0, (east - west) / 1000), ylim=(0, (north - south) / 1000), xlabel="East (km)")
    axes[0].set_ylabel("North (km)")
    fig.colorbar(layer, ax=wind_axes.tolist(), label="10 m wind speed (m/s)", shrink=0.75)
    fig.suptitle(f"{demo.time:%Y-%m-%d %H:%M} UTC | {demo.resolution:g} m output pixels")
    output = reference / "solver-comparison.png"
    fig.savefig(output, dpi=160)
    plt.close(fig)
    display(Image(filename=str(output)))


def save_scaling(timings, output):
    summary = timings.groupby(["solver", "cpus"], as_index=False).agg(
        median_seconds=("seconds", "median"), min_seconds=("seconds", "min"), max_seconds=("seconds", "max"),
        max_component_delta_mps=("max_component_delta_mps", "max"), all_within_tolerance=("within_tolerance", "all"),
    )
    baselines = summary.loc[summary.cpus.eq(1)].set_index("solver").median_seconds
    summary["speedup"] = summary.solver.map(baselines) / summary.median_seconds
    timings.to_csv(output / "trials.csv", index=False)
    summary.to_csv(output / "summary.csv", index=False)
    fig, (runtime_axis, speedup_axis) = plt.subplots(1, 2, figsize=(9, 3.5), layout="constrained")
    for solver, measured in summary.groupby("solver"):
        runtime_axis.plot(measured.cpus, measured.median_seconds, "o-", label=solver.capitalize())
        speedup_axis.plot(measured.cpus, measured.speedup, "o-", label=solver.capitalize())
    counts = sorted(summary.cpus.unique())
    speedup_axis.plot(counts, counts, "--", color="0.5", label="Ideal linear")
    runtime_axis.set_ylabel("Median wall time (s)")
    speedup_axis.set_ylabel("Speedup vs. 1 CPU")
    for axis in (runtime_axis, speedup_axis):
        axis.set(xlabel="CPU count", xticks=counts)
        axis.legend()
    fig.savefig(output / "scaling.png", dpi=160)
    plt.close(fig)


def show_benchmark(output):
    if output is None:
        return
    output = Path(output)
    summary = pd.read_csv(output / "summary.csv")
    display(Image(filename=str(output / "scaling.png")))
    display(summary.round(3))
    if not summary.all_within_tolerance.all():
        print("Some wind outputs differ beyond the tolerance. Review those trials before interpreting speedup.")
    print(f"Timing tables and solver logs: {output}")