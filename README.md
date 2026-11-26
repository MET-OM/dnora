# dnora
# ![logo](https://user-images.githubusercontent.com/67804784/145466261-f50dbc27-f242-4db0-8d99-e23d0bd0dbbc.png)


Welcome to dnora version 2!


# Quick Installation 💻

To install the latest version of dnora with pip:

```shell
$ pip install dnora 
```
The tool is also compatible with WEkEO Jupyter Lab, allowing seamless integration and use. For instructions on how to install dnora in WEkEO, please refer [here](https://docs.google.com/document/d/15MKSDBaykpkUQyKRKcCPbVlzFDf7lOIMmdjbtRQhMBc/edit?usp=drive_link).

# Alternative installation 💻

```shell
$ git clone https://github.com/MET-OM/dnora.git
$ cd dnora/
$ conda config --add channels conda-forge
$ conda env create -f environment.yml
$ conda activate dnora2
$ pip install .
```
 
The latest version of the old 👴 'v1' dnora is 1.4.3, and can be installed with:

```shell
$ pip install dnora==1.4.3 
```

You can find the code of the origin dnora v1 in the branch 'v1' on GitHub. Please not that it is no longer mainained.


# What is dnora? 

dnora is a software for dynamical downscaling of wave products i.e., NORA3 wave hindcast and WW3 wave forecast from [Norwegian Meteorological Institute](https://www.met.no/) and ERA5 from [ECMWF](https://www.ecmwf.int/).

# Documentation 📚

Please  [documentation](https://dnora.readthedocs.io/en/latest/) for dnora is still ongoing, but can be found at:

Old examples for dnora-v1 on [youtube](https://youtu.be/pTmjBnsXNz8) 

# Tutorials 📜
Several examples/scripts to help you start with dnora can be found at [dnora_tutorials](https://github.com/MET-OM/dnora_tutorials)

## Local wind downscaling with WindNinja

From the DNORA checkout, install with `pip install -e '.[windninja]'`. Get an
executable WindNinja 4.0 CLI or AppImage separately; DNORA does not bundle it.
Given an existing DNORA `ModelRun` named `model`, downscale one wind snapshot:

```python
from dnora.windninja import WindNinja, WindNinjaConfig

adapter = WindNinja(WindNinjaConfig(
		executable="/path/to/WindNinja.AppImage",
		dem="/path/to/elevation.tif",
		work_dir="./windninja-runs",
		solver="mass",  # or "momentum" with an OpenFOAM-enabled executable
))
model["wind"] = adapter.run(
		speed=5.0, direction=270.0, grid=model.grid(), time="2026-11-26T12:00:00Z",
)
```

- The DEM defines the solver domain. Use a self-contained, single-band,
	north-up elevation GeoTIFF with square pixels in a local metre projection
	such as UTM, and elevations in metres. Do not pass DNORA bathymetry.
- The `run` shortcut uses domain-average initialization. Input speed is in
	m/s, and direction is where the wind comes **from**, clockwise from true
	north. Input and output heights default to 10 m above ground. `time` labels
	the snapshot in UTC; it does not drive the solver.
- The result is a DNORA `Wind` with `u` (eastward) and `v` (northward) in m/s,
	shaped `(time, lat, lon)`. The target must be a rectilinear WGS84 grid. DNORA
	applies local meridian convergence to WindNinja's grid-relative GeoTIFF
	bearings, then bilinearly interpolates the components from native pixel
	centers. It does not extrapolate or fill NoData. If no target cells have
	valid coverage, the run raises `dnora.windninja.WindNinjaError`. This
	`RuntimeError` subclass also covers solver failures and unreadable output.
- Each run keeps its staged DEM, config, log and georeferenced rasters under
	`work_dir`. Read `model.wind().ds().attrs["windninja_run_dir"]` for the path.
	You can also call `prepare`, `execute` and `decode` separately. By default,
	AppImages run without FUSE; set `extract_and_run=False` for direct launch
	or a conventional CLI.
- `variant` identifies the explicitly configured build (`standard` by
	default), independently of `solver`. The adapter always uses the given
	executable and never falls back to another one. Extended solver options
	and automatic time-series runs are not implemented.

### NORA3 smoke test with plots

From the DNORA checkout, run the [NORA3 example](examples/windninja_nora3.py):

```shell
python examples/windninja_nora3.py \
  --executable /path/to/WindNinja.AppImage \
  --dem /path/to/terrain-utm32.tif \
	--time 2022-04-01T12:00:00Z --resolution 200 --solver mass
```

Choose an available NORA3 hour with `--time`, or use `--date YYYY-MM-DD` for
midnight UTC. `--resolution` is the native GeoTIFF pixel spacing in metres.
With `--solver mass` it also sets the simulation mesh spacing. With
`--solver momentum`, use `--mesh-choice coarse|medium|fine` to select the
OpenFOAM mesh preset; the output pixel spacing does not set that mesh.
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

Run [the western Norway template](examples/windninja_western_norway.py) for
Bergen, Bjørnafjord, Lysefjord (Rogaland), and Sulafjord:

```shell
python examples/windninja_western_norway.py \
	--executable /path/to/WindNinja.AppImage \
	--time 2022-04-01T12:00:00Z --dem-resolution 50 --resolution 200 --solver mass \
	--work-dir windninja-runs/western-norway
```

Omit `--site` to run all four, or repeat it to select a subset (for example,
`--site bergen --site sulafjord`). Edit the template's `SITES` bounds to
change the domains. Each site gets its own run directory with a DEM,
native wind GeoTIFFs, `wind.nc`, and `comparison.png`.

To rerun the integration smoke tests from this checkout, install with
`pip install -e '.[windninja,test]'`, point `DNORA_WINDNINJA_EXECUTABLE` to the
AppImage and `DNORA_WINDNINJA_DEM` to WindNinja's `data/big_butte_small.tif`,
then run `pytest tests/test_windninja`. The real solver tests are skipped when
those environment variables are unset.

# Example output

Example of downscaling NORA3 using dnora/SWAN offshore Tromsø, Norway:
![dnora](https://user-images.githubusercontent.com/67804784/147151236-b9ef920c-34a2-4da0-9877-6241723eff80.gif)

Example of long-crested wave propagation at Stad, Norway, using dnora/SWASH: 
![eta](https://user-images.githubusercontent.com/67804784/160290851-ca743601-2ac7-48b5-be52-da3ec8c31e13.gif)


dnora contains the code of the function read_sms_mesh from the PyFVCOM package (distributed under the MIT License). The original code can be found at https://github.com/pwcazenave/pyfvcom

