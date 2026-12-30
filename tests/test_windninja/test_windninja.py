import configparser
from dataclasses import replace
import os
from pathlib import Path
import re
import subprocess

import numpy as np
import pytest
import xarray as xr

from dnora.grid import Grid
from dnora.modelrun import ModelRun
from dnora.wind import Wind
from dnora.windninja import (
    RasterRoughness, WindNinja, WindNinjaConfig, WindNinjaError, WindNinjaReaderNORA3,
    import_dem, import_roughness, mesh_resolutions,
)

rasterio = pytest.importorskip("rasterio")
pyproj = pytest.importorskip("pyproj")


def write_raster(path, values, crs="EPSG:3857", transform=None):
    values = np.asarray(values, dtype="float32")
    with rasterio.open(
        path, "w", driver="GTiff", count=1, dtype=values.dtype, crs=crs,
        width=values.shape[1], height=values.shape[0], nodata=-9999,
        transform=transform or rasterio.transform.from_origin(-100, 100, 100, 100),
    ) as dataset:
        dataset.write(values, 1)


def test_mesh_resolutions_for_lysefjord_domain(tmp_path):
    dem = tmp_path / "elevation.tif"
    elevation = np.zeros((237, 354))
    elevation[0, 0] = 1049.4835
    write_raster(dem, elevation, "EPSG:32632", rasterio.transform.from_origin(339000, 6549000, 50, 50))

    presets = mesh_resolutions(dem)
    assert presets["mass"] == pytest.approx({"coarse": 233.61, "medium": 147.75, "fine": 104.48}, abs=0.01)
    assert presets["momentum"] == pytest.approx({"coarse": 152.22, "medium": 120.81, "fine": 47.95}, abs=0.01)


@pytest.fixture
def adapter(tmp_path):
    dem = tmp_path / "dem.tif"
    write_raster(dem, [[10, 20], [30, 40]])
    return WindNinja(WindNinjaConfig(
        executable=tmp_path / "WindNinja.AppImage", dem=dem, work_dir=tmp_path / "runs",
        solver="momentum", variant="extended", timeout=5,
    ))


def test_prepare_and_execute(adapter, monkeypatch):
    first = adapter.prepare(speed=5, direction=360)
    second = adapter.prepare(speed=3, direction=270)
    assert first != second
    assert (first / "terrain.tif").read_bytes() == adapter.dem.read_bytes()
    config = configparser.ConfigParser()
    config.read_string("[run]\n" + (first / "run.cfg").read_text())
    assert config["run"].getboolean("momentum_flag")
    assert config["run"].getfloat("input_direction") == 0.0
    assert config["run"]["elevation_file"] == "terrain.tif"
    assert config["run"]["output_path"] == "output"

    def fail(command, *, cwd, env, stdout, stderr, check, timeout):
        assert command == [str(adapter.executable), "run.cfg"]
        assert cwd == first
        assert "DISPLAY" not in env and "WAYLAND_DISPLAY" not in env
        assert env["APPIMAGE_EXTRACT_AND_RUN"] == "1"
        assert stderr == subprocess.STDOUT and check and timeout == 5
        stdout.write("mesh progress\n" * 1000 + "ERROR: The requested mesh resolution is too coarse.\n")
        raise subprocess.CalledProcessError(2, command)

    monkeypatch.setenv("DISPLAY", ":0")
    monkeypatch.setenv("WAYLAND_DISPLAY", "wayland-0")
    monkeypatch.setattr(subprocess, "run", fail)
    with pytest.raises(WindNinjaError, match=r"extended/momentum.*windninja\.log") as error:
        adapter.execute(first)
    assert "The requested mesh resolution is too coarse." in str(error.value)
    assert str(error.value).count("mesh progress") < 12
    assert (first / "windninja.log").read_text().count("mesh progress") == 1000


def test_rejects_geographic_dem(adapter):
    write_raster(adapter.dem, [[10, 20], [30, 40]], crs="EPSG:4326")
    with pytest.raises(ValueError, match="projected metre CRS"):
        adapter.prepare(speed=5, direction=270)
    assert not adapter.work_dir.exists()


def test_import_dem_reprojects_grid_bounds_without_changing_bathymetry(tmp_path):
    source = tmp_path / "source.tif"
    write_raster(source, [[-5, 12], [35, 56]], crs="EPSG:4326",
                 transform=rasterio.transform.from_origin(9, 61, 0.5, 0.5))
    grid = Grid(lon=(9.2, 9.8), lat=(60.2, 60.8))
    before = grid.ds().copy(deep=True)
    path = import_dem(grid, tmp_path / "terrain.tif", source=source, resolution_m=1000)
    with rasterio.open(path) as terrain:
        assert terrain.crs.to_epsg() == 32632
        assert terrain.res == (1000, 1000)
        assert terrain.units == ("m",)
        assert terrain.tags()["elevation_sources"] == str(source)
        values = terrain.read(1)
        assert np.isfinite(values).all()
        assert values.min() < 0 < values.max()
        assert values[0].mean() < values[-1].mean()
        left, bottom, right, top = rasterio.warp.transform_bounds(
            "EPSG:4326", terrain.crs, 9.2, 60.2, 9.8, 60.8,
        )
        assert terrain.bounds.left == pytest.approx(left)
        assert terrain.bounds.top == pytest.approx(top)
        assert terrain.bounds.right >= right and terrain.bounds.bottom <= bottom
    assert grid.ds().identical(before)


def test_import_dem_rejects_incomplete_coverage(tmp_path):
    source = tmp_path / "source.tif"
    write_raster(source, [[5, 5], [5, 5]], crs="EPSG:4326",
                 transform=rasterio.transform.from_origin(9, 61, 0.5, 0.5))
    output = tmp_path / "terrain.tif"
    grid = Grid(lon=(9.5, 10.5), lat=(60.2, 60.8))
    with pytest.raises(WindNinjaError, match="does not fully cover"):
        import_dem(grid, output, source=source, resolution_m=1000)
    assert not output.exists()


def test_import_roughness_land_cover(adapter):
    from rasterio.warp import transform_bounds

    source = adapter.dem.parent / "cover.tif"
    bounds = transform_bounds("EPSG:3857", "EPSG:4326", -100, -100, 100, 100)
    transform = rasterio.transform.from_bounds(*bounds, 4, 4)
    write_raster(source, np.repeat(np.repeat([[311, 523], [231, 111]], 2, axis=0), 2, axis=1),
                 crs="EPSG:4326", transform=transform)
    lookup = {311: 1, 523: 0.0002, 231: 0.03, 111: 0.5}
    path = import_roughness(adapter.dem, source.with_name("z0.tif"), reader=RasterRoughness(source, lookup))
    model = WindNinja(replace(adapter.config, roughness_length_grid=path))
    run = model.prepare(speed=5, direction=270)
    with rasterio.open(run / "roughness.tif") as roughness, rasterio.open(adapter.dem) as terrain:
        assert (roughness.crs, roughness.transform, roughness.shape) == (terrain.crs, terrain.transform, terrain.shape)
        np.testing.assert_allclose(roughness.read(1), [[1, 0.0002], [0.03, 0.5]])
        assert roughness.units == ("m",)
        assert roughness.tags()["roughness_source"] == str(source)


def test_import_roughness_zero_is_not_nodata(adapter):
    source = adapter.dem.parent / "raw-z0.tif"
    path = source.with_name("aligned-z0.tif")
    write_raster(source, [[0, 0.2], [0.1, 0.3]])
    with pytest.raises(ValueError, match="finite, positive"):
        import_roughness(adapter.dem, path, reader=RasterRoughness(source))
    reader = RasterRoughness(source, zero_roughness_m=0.0002)
    import_roughness(adapter.dem, path, reader=reader)
    with rasterio.open(path) as roughness:
        np.testing.assert_allclose(roughness.read(1), [[0.0002, 0.2], [0.1, 0.3]])
    write_raster(source, [[0, -9999]])
    missing = path.with_name("missing-z0.tif")
    with pytest.raises(ValueError, match="cover the entire DEM"):
        import_roughness(adapter.dem, missing, reader=reader)
    assert not missing.exists()


def test_import_roughness_rejects_unmapped_land_cover(adapter):
    classes = adapter.dem.parent / "classes.tif"
    write_raster(classes, [[523, 311], [523, 523]])
    with pytest.raises(ValueError, match="No roughness length for land-cover codes:.*311"):
        import_roughness(adapter.dem, classes.with_name("z0.tif"), reader=RasterRoughness(classes, {523: 0.0002}))


@pytest.mark.parametrize("solver,mesh_resolution", [("mass", 200), ("momentum", None), ("momentum", 50)])
def test_prepare_gridded_at_fixed_resolution(adapter, solver, mesh_resolution):
    model = WindNinja(WindNinjaConfig(
        adapter.executable, adapter.dem, adapter.work_dir, solver=solver,
        mesh_resolution_m=mesh_resolution, output_resolution_m=300,
    ))
    speed = adapter.dem.parent / "speed.tif"
    direction = adapter.dem.parent / "direction.tif"
    write_raster(speed, [[5, 6], [7, 8]])
    write_raster(direction, [[270, 275], [280, 285]])
    run_dir = model.prepare_gridded(speed_grid=speed, direction_grid=direction)
    config = configparser.ConfigParser()
    config.read_string("[run]\n" + (run_dir / "run.cfg").read_text())
    assert config["run"]["initialization_method"] == "griddedInitialization"
    assert config["run"].getboolean("momentum_flag") == (solver == "momentum")
    assert config["run"].getfloat("geotiff_out_resolution") == 300
    assert not {"roughness_length_grid", "spatial_wind", "turbulence_model"} & config["run"].keys()
    if mesh_resolution is not None:
        assert config["run"].getfloat("mesh_resolution") == mesh_resolution
        assert config["run"]["units_mesh_resolution"] == "m"
        assert "mesh_choice" not in config["run"]
    else:
        assert config["run"]["mesh_choice"] == "coarse"
        assert "mesh_resolution" not in config["run"]
    assert (run_dir / config["run"]["input_speed_grid"]).read_bytes() == speed.read_bytes()
    assert (run_dir / config["run"]["input_dir_grid"]).read_bytes() == direction.read_bytes()


def test_prepare_extended_momentum(adapter):
    roughness = adapter.dem.parent / "local-z0.tif"
    write_raster(roughness, [[0.0002, 0.01], [0.1, 0.4]])
    model = WindNinja(replace(
        adapter.config, roughness_length_grid=roughness, spatial_wind=True,
        turbulence_model="realizableKE",
    ))
    with pytest.raises(ValueError, match="requires prepare_gridded"):
        model.prepare(speed=5, direction=270)
    run_dir = model.prepare_gridded(speed_grid=adapter.dem, direction_grid=adapter.dem)
    config = configparser.ConfigParser()
    config.read_string("[run]\n" + (run_dir / "run.cfg").read_text())
    assert config["run"].getboolean("spatial_wind")
    assert config["run"]["turbulence_model"] == "realizableKE"
    assert (run_dir / config["run"]["roughness_length_grid"]).read_bytes() == roughness.read_bytes()


def test_run_with_wind_reader(adapter, monkeypatch):
    scratch_folders = []

    def read_wind(*, dem, time, folder):
        assert dem == adapter.dem
        assert time.isoformat() == "2022-04-01T12:00:00"
        scratch_folders.append(folder)
        speed, direction = folder / "speed.tif", folder / "direction.tif"
        write_raster(speed, [[5, 5], [5, 5]])
        write_raster(direction, [[270, 270], [270, 270]])
        return speed, direction

    def execute(run_dir):
        assert not scratch_folders[0].exists()
        assert "initialization_method = griddedInitialization" in (run_dir / "run.cfg").read_text()
        for name, suffix in (("speed", "vel"), ("direction", "ang")):
            (run_dir / f"output/case_{suffix}.tif").write_bytes((run_dir / f"input_{name}.tif").read_bytes())

    ninja = WindNinja(adapter.config, wind_reader=read_wind)
    monkeypatch.setattr(ninja, "execute", execute)
    grid = Grid(lon=0, lat=0)
    time = "2022-04-01T14:00+02:00"
    with pytest.raises(ValueError, match="not both"):
        ninja.run(grid=grid, time=time, speed=5, direction=270)
    with pytest.raises(ValueError, match="both speed and direction"):
        adapter.run(grid=grid, time=time, speed=5)
    wind = ninja.run(grid=grid, time=time)
    assert len(scratch_folders) == 1
    np.testing.assert_allclose(wind.u(), 5)
    np.testing.assert_allclose(wind.v(), 0, atol=1e-12)


def test_nora3_reader_projects_buffered_wind(tmp_path):
    crs = pyproj.CRS.from_epsg(32632)
    dem = tmp_path / "dem.tif"
    write_raster(dem, [[10, 20], [30, 40]], crs.to_wkt(),
                 rasterio.transform.from_origin(350100, 6540100, 100, 100))
    x = np.arange(338000, 362000, 3000)
    y = np.arange(6530000, 6550000, 3000)
    dims = ("time", "height4", "y", "x")
    shape = (2, 1, y.size, x.size)
    source = tmp_path / "nora3.nc"
    xr.Dataset(
        {
            "wind_speed": (dims, np.full(shape, 5.0)),
            "wind_direction": (dims, np.broadcast_to(np.resize([359.0, 1.0], x.size), shape)),
            "projection_lambert": xr.DataArray(0, attrs=crs.to_cf()),
        },
        coords={
            "time": np.array(["2022-04-01T08:00", "2022-04-01T12:00"], dtype="datetime64[ns]"),
            "height4": [10.0], "x": x, "y": y,
        },
    ).to_netcdf(source)

    reader = WindNinjaReaderNORA3(source)
    with pytest.raises(
        ValueError, match="does not contain the requested UTC hour: 2022-04-01 11:00:00",
    ) as error:
        reader(dem=dem, time="2022-04-01T11:00Z", folder=tmp_path)
    assert "Nearest available timestep: 2022-04-01 12:00:00 UTC" in str(error.value)
    assert str(source) in str(error.value)
    speed, direction = reader(dem=dem, time="2022-04-01T14:00+02:00", folder=tmp_path)
    with rasterio.open(dem) as terrain, rasterio.open(speed) as velocity, rasterio.open(direction) as bearing:
        assert velocity.crs == bearing.crs == terrain.crs
        assert velocity.transform == bearing.transform
        assert velocity.res == (3000, 3000)
        assert velocity.bounds.left < terrain.bounds.left < terrain.bounds.right < velocity.bounds.right
        assert velocity.bounds.bottom < terrain.bounds.bottom < terrain.bounds.top < velocity.bounds.top
        np.testing.assert_allclose(velocity.read(1), 5, atol=0.01)
        to_lonlat = pyproj.Transformer.from_crs(crs, 4326, always_xy=True)
        lon, lat = to_lonlat.transform(*bearing.xy(*np.indices(bearing.shape)))
        convergence = pyproj.Proj(crs).get_factors(lon, lat).meridian_convergence
        true_angle = (bearing.read(1).ravel() + convergence + 180) % 360 - 180
        np.testing.assert_allclose(abs(true_angle), 0.933, atol=0.01)


def test_nora3_reader_uses_utc_month_in_remote_url():
    url = WindNinjaReaderNORA3().source_for("2022-05-01T00:00+02:00")
    assert url == (
        "https://thredds.met.no/thredds/dodsC/nora3_subset_atmos/atm_hourly_v2/arome3km_1hr_202204.nc"
    )


def test_nora3_reader_reports_unavailable_server(adapter, monkeypatch):
    reader = WindNinjaReaderNORA3()
    time = "2025-10-03T00:00Z"
    failure = OSError("NetCDF: I/O failure")

    def fail_open(source, *, engine):
        assert source == reader.source_for(time)
        assert engine == "netcdf4"
        raise failure

    monkeypatch.setattr(xr, "open_dataset", fail_open)
    with pytest.raises(OSError, match="The server or dataset may be unavailable") as error:
        reader(dem=adapter.dem, time=time, folder=adapter.dem.parent)
    assert reader.source_for(time) in str(error.value)
    assert error.value.__cause__ is failure


@pytest.mark.parametrize("values, message", [
    ([[0.1]], "align exactly"),
    ([[0.1, 0], [0.2, 0.3]], "finite, positive"),
    ([[0.1, -9999], [0.2, 0.3]], "no NoData"),
])
def test_rejects_invalid_roughness_grid(adapter, values, message):
    roughness = adapter.dem.parent / "local-z0.tif"
    write_raster(roughness, values)
    model = WindNinja(replace(adapter.config, roughness_length_grid=roughness))
    with pytest.raises(ValueError, match=message):
        model.prepare(speed=5, direction=270)
    assert not adapter.work_dir.exists()


@pytest.mark.parametrize("solver, variant", [("mass", "extended"), ("momentum", "standard")])
def test_extended_settings_require_extended_momentum(adapter, solver, variant):
    with pytest.raises(ValueError, match="require extended momentum"):
        replace(adapter.config, solver=solver, variant=variant, turbulence_model="realizableKE")


def test_decodes_components_before_interpolation(adapter):
    run_dir = adapter.prepare(speed=5, direction=0)
    write_raster(run_dir / "output/case_vel.tif", [[10, 10], [4, 4]])
    write_raster(run_dir / "output/case_ang.tif", [[359, 1], [359, 1]])
    to_lonlat = pyproj.Transformer.from_crs(3857, 4326, always_xy=True)
    outside_lon, _ = to_lonlat.transform(500, 0)
    _, north_lat = to_lonlat.transform(0, 50)
    _, south_lat = to_lonlat.transform(0, -50)
    grid = Grid(lon=[0, outside_lon], lat=[south_lat, 0, north_lat])
    wind = adapter.decode(run_dir, grid=grid, time="2020-01-01T01:00:00+01:00")

    assert isinstance(wind, Wind)
    assert wind.size() == (1, 3, 2)
    np.testing.assert_array_equal(wind.time(), [np.datetime64("2020-01-01")])
    east, north = wind.ds()["u"].values, wind.ds()["v"].values
    np.testing.assert_allclose(east[0, :, 0], 0, atol=1e-12)
    np.testing.assert_allclose(north[0, :, 0], -np.array([4, 7, 10]) * np.cos(np.deg2rad(1)))
    assert np.isnan(east[0, :, 1]).all()
    assert np.isnan(north[0, :, 1]).all()


def test_rotates_grid_north_and_preserves_nodata(adapter):
    run_dir = adapter.prepare(speed=5, direction=0)
    transform = rasterio.transform.from_origin(740_000, 6_600_000, 100, 100)
    write_raster(run_dir / "output/case_vel.tif", [[5, 5], [5, -9999]], "EPSG:32633", transform)
    write_raster(run_dir / "output/case_ang.tif", [[0, 0], [0, 0]], "EPSG:32633", transform)

    to_lonlat = pyproj.Transformer.from_crs(32633, 4326, always_xy=True)
    east, north = 740_050, 6_599_850
    lon, lat = to_lonlat.transform(east, north)
    north_lon, north_lat = to_lonlat.transform(east, north + 1)
    angle, _, _ = pyproj.Geod(ellps="WGS84").inv(lon, lat, north_lon, north_lat)
    assert angle > 1
    midpoint_lon, _ = to_lonlat.transform(east + 50, north)
    wind = adapter.decode(run_dir, grid=Grid(lon=[lon, midpoint_lon], lat=lat), time="2020-01-01")
    u_values, v_values = wind.ds()["u"].values, wind.ds()["v"].values
    np.testing.assert_allclose(u_values[0, 0, 0], -5 * np.sin(np.deg2rad(angle)), atol=1e-6)
    np.testing.assert_allclose(v_values[0, 0, 0], -5 * np.cos(np.deg2rad(angle)), atol=1e-6)
    assert np.isnan(u_values[0, 0, 1]) and np.isnan(v_values[0, 0, 1])


def test_rejects_misaligned_outputs(adapter):
    run_dir = adapter.prepare(speed=5, direction=0)
    write_raster(run_dir / "output/case_vel.tif", [[5, 5], [5, 5]])
    write_raster(run_dir / "output/case_ang.tif", [[0, 0], [0, 0]], transform=
                 rasterio.transform.from_origin(-50, 100, 100, 100))
    with pytest.raises(WindNinjaError, match="share one projected north-up grid"):
        adapter.decode(run_dir, grid=Grid(lon=0, lat=0), time="2020-01-01")


def test_rejects_unreadable_outputs_with_windninja_error(adapter):
    run_dir = adapter.prepare(speed=5, direction=0)
    (run_dir / "output/case_vel.tif").write_bytes(b"not a GeoTIFF")
    write_raster(run_dir / "output/case_ang.tif", [[0, 0], [0, 0]])
    with pytest.raises(WindNinjaError, match=r"Could not read.*windninja\.log"):
        adapter.decode(run_dir, grid=Grid(lon=0, lat=0), time="2020-01-01")


@pytest.mark.parametrize("solver", ["mass", "momentum"])
def test_big_butte_appimage(tmp_path, solver):
    executable = os.environ.get("DNORA_WINDNINJA_EXECUTABLE")
    terrain = os.environ.get("DNORA_WINDNINJA_DEM")
    if not executable or not terrain:
        pytest.skip("Set DNORA_WINDNINJA_EXECUTABLE and DNORA_WINDNINJA_DEM (Big Butte)")

    with rasterio.open(terrain) as dem:
        lon, lat = pyproj.Transformer.from_crs(dem.crs, 4326, always_xy=True).transform(
            (dem.bounds.left + dem.bounds.right) / 2, (dem.bounds.bottom + dem.bounds.top) / 2,
        )
    grid = Grid(lon=np.linspace(lon - 0.01, lon + 0.01, 7), lat=np.linspace(lat - 0.01, lat + 0.01, 7))
    adapter = WindNinja(WindNinjaConfig(executable, terrain, tmp_path, solver=solver))
    model = ModelRun(grid)
    model["wind"] = adapter.run(speed=5, direction=270, grid=grid, time="2020-01-01")
    wind = model.wind()
    assert wind.size() == (1, 7, 7)
    np.testing.assert_array_equal(wind.lon(), grid.lon())
    np.testing.assert_array_equal(wind.lat(), grid.lat())
    assert np.isfinite(wind.u()).all() and np.isfinite(wind.v()).all()
    assert wind.u().mean() > 0
    run_dir = Path(wind.ds().attrs["windninja_run_dir"])
    assert (run_dir / "windninja.log").stat().st_size > 0
    assert (run_dir / "run.cfg").is_file()
    assert (run_dir / "terrain.tif").is_file()
    assert len(list((run_dir / "output").glob("*.tif"))) == 2


def test_big_butte_extended_momentum(tmp_path, monkeypatch):
    executable = os.environ.get("DNORA_WINDNINJA_EXTENDED_EXECUTABLE")
    terrain = os.environ.get("DNORA_WINDNINJA_DEM")
    if not executable or not terrain:
        pytest.skip("Set DNORA_WINDNINJA_EXTENDED_EXECUTABLE and DNORA_WINDNINJA_DEM (Big Butte)")

    with rasterio.open(terrain) as dem:
        transform, crs = dem.transform, dem.crs
        rows, cols = np.indices(dem.shape)
        height, width = dem.shape
    roughness, speed, direction = (tmp_path / f"{name}.tif" for name in ("z0", "speed", "direction"))
    zones = [0.0002, 0.016, 0.35]
    write_raster(roughness, np.choose(3 * rows // height, zones), crs, transform)
    padding = 8
    wind_transform = transform * rasterio.Affine.translation(-padding, -padding)
    write_raster(speed, np.pad(4 + 5 * rows / (height - 1), padding, mode="edge"), crs, wind_transform)
    write_raster(direction, np.pad(235 + 70 * cols / (width - 1), padding, mode="edge"), crs, wind_transform)

    adapter = WindNinja(WindNinjaConfig(
        executable, terrain, tmp_path, solver="momentum", variant="extended", spatial_wind=True,
        roughness_length_grid=roughness, turbulence_model="realizableKE",
    ))
    run_dir = adapter.prepare_gridded(speed_grid=speed, direction_grid=direction)
    monkeypatch.setenv("CPL_TMPDIR", str(run_dir))
    monkeypatch.setenv("NINJAFOAM_ITERATIONS", "100")
    adapter.execute(run_dir)

    (solver_log,) = run_dir.glob("NINJAFOAM_*/log.simpleFoam")
    assert "Selecting RAS turbulence model realizableKE" in solver_log.read_text()
    case = solver_log.parent
    assert "Applied spatial momentum initial conditions" in (case / "log.applyInit").read_text()
    initial_fields = min(
        (path.parent for path in case.glob("*/U") if "inletValue" in path.read_text()),
        key=lambda path: float(path.name),
    )
    roughness_field = (initial_fields / "nut").read_text()
    roughness_values = re.search(r"z0\s+nonuniform List<scalar>\s+\d+\s*\(([^)]*)\)", roughness_field)[1]
    np.testing.assert_allclose(np.unique(np.fromstring(roughness_values, sep=" ")), zones, rtol=1e-5)
    velocity_field = (initial_fields / "U").read_text()
    assert re.search(r"internalField\s+nonuniform List<vector>", velocity_field)
    inlet_values = re.findall(r"inletValue\s+nonuniform List<vector>\s+\d+\s*\((.*?)\)\s*;", velocity_field, re.S)
    assert len(inlet_values) == 4
    north_components = [
        np.fromstring(values.replace("(", " ").replace(")", " "), sep=" ")[1::3]
        for values in inlet_values
    ]
    assert any(values.min() < 0 < values.max() for values in north_components)
    (speed_output,) = (run_dir / "output").glob("*_vel.tif")
    with rasterio.open(speed_output) as output:
        values = output.read(1, masked=True).compressed()
        assert values.size and np.isfinite(values).all() and np.ptp(values) > 0