# WindNinja integration in DNORA

This guide describes the adapter and its workflows. For a Linux build and
AppImage packaging tutorial, see [BUILD.md](BUILD.md). Commands that reference
`examples/` or `tests/` below are run from the DNORA checkout root.

From the DNORA checkout, install with `pip install -e '.[windninja]'`. Get an
executable WindNinja 4.0 CLI or AppImage separately; DNORA does not bundle it.
Given a DNORA `ModelRun` named `model` with timezone-naive UTC time bounds,
configure a reader and an executer to downscale one NORA3 snapshot on the model grid:

```python
from dnora.windninja import WindNinja, WindNinjaConfig, WindNinjaReaderNORA3

reader = WindNinjaReaderNORA3()  # Or pass a local NORA3 NetCDF path.
adapter = WindNinja(WindNinjaConfig(
		executable="/path/to/WindNinja.AppImage",
		dem="/path/to/elevation.tif",
		work_dir="./windninja-runs",
		solver="mass",  # or "momentum" with an OpenFOAM-enabled executable
), wind_reader=reader)
model["wind"] = adapter.run(grid=model.grid(), time="2022-04-01T12:00:00")
```

Like other DNORA workflows, the executer returns data to the `ModelRun` for
inspection or export, for example with `dnora.export.Netcdf(model).export_wind()`.
The reader reuses DNORA's NORA3 product definition but reads the source directly
without Fimex. It interpolates wind components once, onto a buffered 3 km grid
in the DEM projection, and stages the 10 m forcing as speed and direction rasters.

### Implementation workflow

The adapter coordinates a separate WindNinja executable; it does not implement
the solver itself. The diagram shows one snapshot. The lower-level gridded path
is also available when wind rasters have already been prepared.

```mermaid
flowchart TD
    Grid["DNORA Grid: WGS84 target"] --> DEM["Existing elevation DEM<br/>or import_dem(Grid)"]
    Source["NORA3: local NetCDF<br/>or remote monthly dataset"] --> Reader["WindNinjaReaderNORA3<br/>select UTC hour; interpolate components<br/>to buffered DEM-CRS grid"]
    DEM --> Reader
    Reader --> Grids["Speed and grid-north direction GeoTIFFs"]
    Existing["Existing speed and direction GeoTIFFs"] --> Grids
    Scalar["Scalar speed and true-north direction"] --> Prepare["Stage one run:<br/>terrain, run.cfg, inputs"]
    Grids --> Prepare
    DEM --> Prepare
    Roughness["Optional DEM-aligned roughness raster<br/>extended momentum only"] --> Prepare
    Prepare --> Execute["execute: external WindNinja CLI<br/>mass or momentum"]
    Execute --> RunFiles["Persistent run directory:<br/>config, log, native wind rasters"]
    RunFiles --> Decode["decode: grid bearings to true east/north;<br/>bilinear interpolation of components"]
    Grid --> Decode
    Decode --> Wind["DNORA Wind: u and v<br/>(time, lat, lon)"]
    Wind --> ModelRun["ModelRun / export"]
```

For code review, the main responsibilities are:

1. `import_dem` optionally creates the projected terrain domain from a DNORA
   grid; `import_roughness` optionally aligns a separate roughness source to it.
   Neither changes the DNORA grid. `mesh_resolutions(dem)` estimates preset
   mesh spacings; these are not output pixel sizes.
2. `WindNinja.run` chooses a configured reader **or** scalar inputs. The NORA3
   reader reads one exact UTC hour and interpolates true wind components before
   producing speed and grid-relative direction. For precomputed rasters, call
   `prepare_gridded`, `execute`, and `decode` in sequence instead.
3. Preparation validates inputs and copies them into a unique run directory.
   Execution writes `windninja.log` and native output there; reader scratch
   files are temporary, but staged inputs and solver outputs are retained.
4. Decoding applies meridian convergence to projected wind-from bearings,
   converts to true eastward/northward components, and interpolates those
   components to the target grid. NoData and uncovered locations remain NaN;
   entirely uncovered output raises `WindNinjaError`.

The adapter's optional `wind_reader` is a callable accepting keyword arguments
`dem`, `time`, and `folder` and returning `(speed_path, direction_path)`. Both
rasters must use the DEM CRS, share a north-up square-pixel grid and cover the
DEM. Directions are wind-from degrees clockwise from **grid** north. Leave a
margin for solver resampling. `prepare_from_reader` passes its `time` argument
through unchanged; `run` converts timezone-aware values to naive UTC first.

- The DEM defines the solver domain. Use a self-contained, single-band,
	north-up elevation GeoTIFF with square pixels in a local metre projection
	such as UTM, and elevations in metres. Use `import_dem(model.grid(), ...)`
	to build one from the model grid. Do not pass DNORA bathymetry.
- Without a reader, pass `speed` and `direction` to `run` for domain-average
	initialization (m/s and wind-from degrees clockwise from true north).
	Input and output heights default to 10 m above ground. `time` selects the
	NORA3 snapshot in UTC when using that reader and labels the output.
- The result is a DNORA `Wind` with `u` (eastward) and `v` (northward) in m/s,
	shaped `(time, lat, lon)`. The target must be a rectilinear WGS84 grid. DNORA
	applies local meridian convergence to WindNinja's grid-relative GeoTIFF
	bearings, then bilinearly interpolates the components from native pixel
	centers. It does not extrapolate or fill NoData. If no target cells have
	valid coverage, the run raises `dnora.windninja.WindNinjaError`. This
	`RuntimeError` subclass also covers solver failures and unreadable output.
- Each run keeps its staged DEM, config, log and georeferenced rasters under
	`work_dir`. Read `model.wind().ds().attrs["windninja_run_dir"]` for the path.
	You can also call `prepare_from_reader` (or `prepare_gridded` for existing
	GeoTIFFs), `execute` and `decode` separately. By default,
	AppImages run without FUSE; set `extract_and_run=False` for direct launch
	or a conventional CLI.
- `variant` identifies the explicitly configured build (`standard` by
	default), independently of `solver`. The adapter always uses the given
	executable and never falls back to another one. Automatic time-series runs
	are not implemented.

### Extended OpenFOAM 11 momentum solver

Use the extended WindNinja executable with `solver="momentum"` and
`variant="extended"`. Each option is independent and off by default:

- `roughness_length_grid`: a single-band GeoTIFF of aerodynamic roughness
	lengths (`z0`, in metres). It must match the DEM's CRS, transform, and
	dimensions exactly, with finite positive values and no NoData. The solver
	samples it per wall face and uses it for the neutral wind profiles. It
	treats custom `z0` as effective ground roughness, without a separate
	vegetation height or displacement. No land-cover-to-roughness conversion
	is performed.
- `spatial_wind=True`: supply a `wind_reader` or use `prepare_gridded` with
	precomputed speed in m/s and wind-from directions clockwise from grid north.
	The NORA3 reader provides the margin around the DEM that WindNinja needs
	for mesh resampling.
	The initial interior and lateral inflow use local projected wind;
	outflow is determined by the solved flux on each face. The input is one
	reference-height wind field, not a time series or a 3-D atmospheric profile.
- `turbulence_model="realizableKE"`: select OpenFOAM's realizable k-epsilon
	RAS model. Omit it to retain the existing `RNGkEpsilon` model on OpenFOAM 11.

For example, add these options to a NORA3 run:

```shell
python examples/windninja_nora3.py \
	--executable /path/to/WindNinja-extended.AppImage \
	--dem /path/to/terrain-utm32.tif --solver momentum \
	--roughness-length-grid /path/to/z0-utm32.tif \
	--spatial-wind --turbulence-model realizableKE \
	--time 2022-04-01T12:00:00Z --resolution 200
```

For legacy behavior, keep using the standard executable and omit all three
options. The extended executable also uses the legacy path when they are
omitted. The spatial options require a new OpenFOAM case.

With `--roughness-length-grid`, `comparison.png` includes a logarithmic map
of the staged `roughness.tif` in metres alongside terrain and the input and
output wind. The map shows the supplied raster, not the resampled OpenFOAM
wall-face values.

#### Import roughness with a reader

[Copernicus GLO-30](https://registry.opendata.aws/copernicus-dem/) supplies
surface elevation, not aerodynamic roughness length. Keep elevation and
roughness as separate inputs:

- [CORINE Land Cover](https://www.eea.europa.eu/data-and-maps/data/copernicus-land-monitoring-service-corine)
	supplies classes, not lengths. Use the original class raster (not a rendered
	map) and a lookup keyed by its actual pixel codes. The 100 m product can
	miss narrow fjord features, and reprojection does not add detail.
- [Global Wind Atlas 4](https://globalwindatlas.info/en/about/dataset)
	derives roughness from ESA WorldCover and tree-height data. For an available
	metre-valued export, use a direct raster reader without a class lookup.
	WindNinja requires positive lengths. Set `zero_roughness_m` explicitly only
	if valid zero pixels mean water; NoData is not replaced.

```python
from dnora.windninja import RasterRoughness, import_roughness

z0 = import_roughness(
		"terrain.tif", "roughness.tif",
		reader=RasterRoughness("land-cover.tif", class_to_z0=my_class_lookup),
)
# Pass z0 as roughness_length_grid in WindNinjaConfig.
```

Like other DNORA reader-based workflows, data acquisition is separate from
the model. A custom roughness reader receives the open DEM dataset and
returns an aligned 2-D array in metres and a dictionary of provenance tags.
The bundled `RasterRoughness` samples local rasters or accessible remote
rasters by nearest neighbor and checks for complete coverage. The NORA3
example accepts it via `--roughness-source`, with `--roughness-classes`
for a JSON code-to-metres lookup or `--zero-roughness-m` for physical rasters.
The [WorldCover example lookup](../../examples/windninja_worldcover_demo_z0.json)
is illustrative: it uses fixed forest and shrub lengths, not Global Wind
Atlas's tree-height method. It is not a CORINE lookup or a calibration.

### NORA3 smoke test with plots

From the DNORA checkout, run the [NORA3 example](../../examples/windninja_nora3.py):

```shell
python examples/windninja_nora3.py \
  --executable /path/to/WindNinja.AppImage \
  --dem /path/to/terrain-utm32.tif \
	--time 2022-04-01T12:00:00Z --resolution 200 --solver mass
```

Choose an available NORA3 hour with `--time`, or use `--date YYYY-MM-DD` for
midnight UTC. `--resolution` is the native GeoTIFF pixel spacing in metres.
Use `--mesh-resolution` to set the nominal simulation mesh spacing in metres
independently of the output pixels. For example, `--solver momentum
--mesh-resolution 50 --resolution 50` requests a 50 m near-terrain mesh and
50 m output pixels; the OpenFOAM mesh is coarser aloft. Without an explicit
mesh spacing, mass uses `--resolution` and momentum uses the `--mesh-choice`
preset (coarse by default). Do not combine `--mesh-resolution` and `--mesh-choice`.
Momentum needs an OpenFOAM-enabled executable and still uses a domain-mean
inlet with standard WindNinja.

### Import elevation for a DNORA grid

Use `--bounds WEST SOUTH EAST NORTH` instead of `--dem` to select a new
area and let DNORA import [Copernicus DEM GLO-30](https://registry.opendata.aws/copernicus-dem/)
surface elevation. The bounds and their wind buffer must be inside
[NORA3 coverage](https://thredds.met.no/thredds/catalog/nora3_subset_atmos/atm_hourly_v2/catalog.html).

```shell
python examples/windninja_nora3.py \
	--executable /path/to/WindNinja.AppImage \
	--bounds 10.96 60.16 11.04 60.22 --dem-resolution 50 \
	--time 2022-04-01T12:00:00Z --resolution 200 --solver mass
```

For an existing DNORA grid, use the same importer directly:

```python
from dnora.grid import Grid
from dnora.windninja import import_dem

grid = Grid(lon=(10.96, 11.04), lat=(60.16, 60.22))
dem = import_dem(grid, "terrain.tif", resolution_m=50)
```

Pass the returned path to `WindNinjaConfig(dem=...)`. The importer crops and
reprojects the source tiles to a north-up UTM rectangle enclosing the grid.
That rectangle, rounded outward to whole pixels, sets the simulation domain.
The DEM resolution (default 30 m) is independent of the grid's spacing and
the solver/output resolution. The grid's bathymetry and masks are unchanged.
The CLI retains the imported DEM as `terrain.tif` in the run directory.

Pass an alternate georeferenced elevation raster with `source=` in Python
or `--dem-source` with `--bounds`. A missing tile or incomplete elevation
coverage raises an error rather than filling the gap with zero. To skip the
import entirely, pass an existing north-up metre GeoTIFF with `--dem`.

The earlier 16 km square southern Norway demo used Copernicus tile
`N60_00_E010_00`, cropped and resampled to 50 m in UTM zone 32N:

```shell
tile=Copernicus_DSM_COG_10_N60_00_E010_00_DEM
curl -fL "https://copernicus-dem-30m.s3.amazonaws.com/$tile/$tile.tif" -o copernicus-tile.tif
rio warp --dst-crs EPSG:32632 --bounds 576000 6670000 592000 6686000 \
	--res 50 --resampling bilinear copernicus-tile.tif terrain-utm32.tif
```

The script reads a bounded subset of the MET Norway 10 m wind through
OPeNDAP, without Fimex. Use `--nora3-file` for a local NetCDF of the same
product. It interpolates the wind components to a padded ~3 km grid in the
DEM CRS and uses `prepare_gridded` to pass spatially varying speed and
grid-relative bearings into WindNinja. `wind.nc` is the remapped DNORA
longitude/latitude result, not the exact metre-spaced output grid. The script
prints the simulated DEM bounds in WGS84 and includes them in `comparison.png`,
along with the terrain, NORA3 input, downscaled output and elevation contours.
The plot axes show local distances east and north of the DEM's lower-left
corner. This does not change the coordinates stored in the output files.

### Western Norway presets

Run [the western Norway template](../../examples/windninja_western_norway.py) for
Bergen, Bjørnafjord, Lysefjord (Rogaland), and Sulafjord:

```shell
python examples/windninja_western_norway.py \
	--executable /path/to/WindNinja.AppImage \
	--time 2022-04-01T12:00:00Z --dem-resolution 50 --resolution 200 --solver mass \
	--work-dir windninja-runs/western-norway
```

For an extended momentum comparison across the same sites, generate an
illustrative roughness raster independently for each DEM:

```shell
python examples/windninja_western_norway.py \
	--executable /path/to/WindNinja-extended.AppImage \
	--solver momentum --spatial-wind --turbulence-model realizableKE \
	--illustrative-roughness --time 2022-04-01T12:00:00Z \
	--dem-resolution 50 --resolution 200 --work-dir windninja-runs/extended
```

The demo assigns 0.0002 m at elevations at or below sea level and 0.1 m
elsewhere. This is a comparison aid, not a calibrated roughness map. Each
site gets its own four-panel `comparison.png`. Use `--roughness-length-grid`
with one site instead to supply a measured or land-cover-derived raster.

Omit `--site` to run all four, or repeat it to select a subset (for example,
`--site bergen --site sulafjord`). Edit the template's `SITES` bounds to
change the domains. Each site gets its own run directory with a DEM,
native wind GeoTIFFs, `wind.nc`, and `comparison.png`.

To rerun the integration smoke tests from this checkout, install with
`pip install -e '.[windninja,test]'`, point `DNORA_WINDNINJA_EXECUTABLE` to the
AppImage and `DNORA_WINDNINJA_DEM` to WindNinja's `data/big_butte_small.tif`,
then run `pytest tests/test_windninja`. The extended momentum test additionally
requires `DNORA_WINDNINJA_EXTENDED_EXECUTABLE` and `DNORA_WINDNINJA_DEM`.
The real solver tests are skipped when their required variables are unset;
passing unit tests alone does not validate an installed executable.

