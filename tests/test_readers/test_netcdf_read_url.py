import numpy as np
import pandas as pd
import pytest
import xarray as xr

import dnora as dn
from dnora.read.generic.generic_readers import create_filelist
from dnora.type_manager.data_sources import DataSource
from dnora.type_manager.dnora_types import DnoraDataType

URLS = [
    'https://example.invalid/dir/file.nc',
    'http://example.invalid/dir/file.nc',
    'ftp://example.invalid/dir/file.nc',
]


@pytest.mark.parametrize('url', URLS)
def test_create_filelist_keeps_single_url(url):
    assert create_filelist(url, '') == [url]


def test_create_filelist_url_in_folder():
    folder = 'https://example.invalid/dir'
    assert create_filelist('file.nc', folder) == [f'{folder}/file.nc']


def test_create_filelist_multiple_urls_unchanged():
    assert create_filelist(URLS, '') == URLS


def test_create_filelist_local_wildcard_still_globbed(tmp_path):
    names = ['test_a.nc', 'test_b.nc']
    for name in names:
        (tmp_path / name).touch()
    (tmp_path / 'other.nc').touch()
    result = create_filelist('test_*.nc', str(tmp_path))
    assert sorted(result) == sorted(str(tmp_path / name) for name in names)


@pytest.fixture
def synthetic_spectra(tmp_path):
    # Constant-model spectra written to a local file (no network)
    grid = dn.grid.Grid(lon=(0, 10), lat=(50, 60))
    grid.set_spacing(nx=10, ny=10)
    model = dn.modelrun.Constant(grid, year=2020, month=1, day=1)
    model.import_spectra(point_picker=dn.pick.Trivial())
    path = tmp_path / 'spectra.nc'
    model.spectra().ds().to_netcdf(path)
    return grid, model, str(path)


@pytest.fixture
def recorded_open(monkeypatch, synthetic_spectra):
    # Replace xr.open_dataset: record the argument, serve the local file
    local_path = synthetic_spectra[2]
    real_open = xr.open_dataset
    calls = []

    def fake_open(path, *args, **kwargs):
        calls.append(path)
        return real_open(local_path, *args, **kwargs)

    monkeypatch.setattr(xr, 'open_dataset', fake_open)
    return calls


@pytest.mark.parametrize('url', URLS)
def test_point_netcdf_get_coordinates_accepts_url(url, synthetic_spectra, recorded_open):
    grid, model, _ = synthetic_spectra
    coords = dn.read.generic.PointNetcdf().get_coordinates(
        grid=grid, start_time=None, source=DataSource.LOCAL, folder='', filename=url
    )
    assert recorded_open == [url]
    np.testing.assert_array_almost_equal(coords['lon'], model.spectra().lon())
    np.testing.assert_array_almost_equal(coords['lat'], model.spectra().lat())


def test_point_netcdf_call_accepts_url(synthetic_spectra, recorded_open):
    grid, model, _ = synthetic_spectra
    url = URLS[0]
    ds = dn.read.generic.PointNetcdf()(
        obj_type=DnoraDataType.SPECTRA,
        grid=grid,
        start_time=pd.Timestamp('2020-01-01 00:00'),
        end_time=pd.Timestamp('2020-01-01 23:00'),
        source=DataSource.LOCAL,
        folder='',
        inds=model.spectra().inds(),
        filename=url,
        convention='ocean',
    )
    assert recorded_open == [url]
    out = type(model.spectra()).from_ds(ds, name='url', dynamic=False)
    np.testing.assert_array_almost_equal(out.spec(), model.spectra().spec())
