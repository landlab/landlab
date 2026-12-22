#! /usr/bin/env python
import os

import numpy as np
import pytest
from numpy.testing import assert_array_equal

from landlab import RasterModelGrid
from landlab.io import esri_ascii
from landlab.io.netcdf import read_netcdf


def assert_saved_field(path, grid, name):
    with open(path) as stream:
        restored = esri_ascii.load(stream, name=name)
    assert restored.shape == grid.shape
    assert restored.spacing == grid.spacing
    assert restored.xy_of_lower_left == grid.xy_of_lower_left
    assert_array_equal(restored.at_node[name], grid.at_node[name])


def test_save_esri_ascii(tmpdir):
    grid = RasterModelGrid((4, 5), xy_spacing=2.0)
    grid.add_field("air__temperature", np.arange(20.0), at="node")

    with tmpdir.as_cwd():
        grid.save("test.asc", format="esri-ascii")
        assert os.path.isfile("test.asc")


def test_add_extension(tmpdir):
    grid = RasterModelGrid((4, 5), xy_spacing=2.0)
    grid.add_field("air__temperature", np.arange(20.0), at="node")

    with tmpdir.as_cwd():
        grid.save("test", format="esri-ascii")
        assert os.path.isfile("test.asc")

    with tmpdir.as_cwd():
        grid.save("test", format="netcdf")
        assert os.path.isfile("test.nc")


def test_replace_extension(tmpdir):
    grid = RasterModelGrid((4, 5), xy_spacing=2.0)
    grid.add_field("air__temperature", np.arange(20.0), at="node")

    with tmpdir.as_cwd():
        grid.save("test.nc", format="esri-ascii")
        assert os.path.isfile("test.asc")

    with tmpdir.as_cwd():
        grid.save("test.asc", format="netcdf")
        assert os.path.isfile("test.nc")


def test_guess_format(tmpdir):
    grid = RasterModelGrid((4, 5), xy_spacing=2.0)
    grid.add_field("air__temperature", np.arange(20.0), at="node")

    with tmpdir.as_cwd():
        grid.save("test.asc")
        assert os.path.isfile("test.asc")
        assert_saved_field("test.asc", grid, "air__temperature")

    with tmpdir.as_cwd():
        grid.save("test.nc")
        assert os.path.isfile("test.nc")
        read_netcdf("test.nc")


def test_names_keyword_as_str(tmpdir):
    grid = RasterModelGrid((4, 5), xy_spacing=2.0)
    grid.add_field("air__temperature", np.arange(20.0), at="node")
    grid.add_field("land_surface__elevation", -np.arange(20.0), at="node")

    with tmpdir.as_cwd():
        grid.save("test.asc", names="land_surface__elevation")
        assert os.path.isfile("test.asc")
        assert_saved_field("test.asc", grid, "land_surface__elevation")


@pytest.mark.parametrize(
    "names", [None, ["land_surface__elevation", "air__temperature"]]
)
def test_save_multiple_fields(tmp_path, names):
    grid = RasterModelGrid((4, 5), xy_spacing=2.0, xy_of_lower_left=(1.0, -3.0))
    grid.add_field("air__temperature", np.arange(20.0), at="node")
    grid.add_field("land_surface__elevation", -np.arange(20.0), at="node")

    path = os.path.join(tmp_path, "test.asc")
    grid.save(path, names=names)

    assert not os.path.exists(path)
    for name in grid.at_node:
        path = os.path.join(tmp_path, f"test_{name}.asc")
        assert_saved_field(path, grid, name)


def test_save_multiple_fields_with_existing_base_file(tmp_path):
    grid = RasterModelGrid((4, 5))
    grid.add_zeros("z", at="node")
    grid.add_ones("foo", at="node")
    path = os.path.join(tmp_path, "test.asc")
    with open(path, "w") as stream:
        stream.write("Lorem ipsum dolor sit amet")

    grid.save(path, names=["z", "foo"])

    with open(path) as stream:
        assert stream.read() == "Lorem ipsum dolor sit amet"
    for name in ("z", "foo"):
        assert_saved_field(os.path.join(tmp_path, f"test_{name}.asc"), grid, name)


@pytest.mark.parametrize("names", [["z"], ["foo", "z"]])
def test_save_existing_file(tmp_path, names):
    grid = RasterModelGrid((4, 5))
    grid.add_zeros("z", at="node")
    grid.add_zeros("foo", at="node")
    filename = "test.asc" if len(names) == 1 else "test_z.asc"
    existing = os.path.join(tmp_path, filename)
    with open(existing, "w") as stream:
        stream.write("Lorem ipsum dolor sit amet")

    with pytest.raises(ValueError, match="file must not exist"):
        grid.save(os.path.join(tmp_path, "test.asc"), names=names)

    with open(existing) as stream:
        assert stream.read() == "Lorem ipsum dolor sit amet"
    assert not os.path.exists(os.path.join(tmp_path, "test_foo.asc"))


def test_save_preserves_multiple_existing_files(tmp_path):
    grid = RasterModelGrid((4, 5))
    grid.add_zeros("foo", at="node")
    grid.add_ones("bar", at="node")

    paths = {
        os.path.join(tmp_path, "test_foo.asc"),
        os.path.join(tmp_path, "test_bar.asc"),
    }
    for path in paths:
        with open(path, "w") as stream:
            stream.write("Lorem ipsum dolor sit amet")

    with pytest.raises(ValueError, match="files must not exist"):
        grid.save(os.path.join(tmp_path, "test.asc"), names=["foo", "bar"])

    for path in paths:
        with open(path) as stream:
            assert stream.read() == "Lorem ipsum dolor sit amet"


def test_save_missing_fields(tmp_path):
    grid = RasterModelGrid((4, 5))
    with pytest.raises(ValueError, match="no node fields"):
        grid.save(os.path.join(tmp_path, "test.asc"))

    grid.add_zeros("z", at="node")
    with pytest.raises(ValueError, match="missing"):
        grid.save(os.path.join(tmp_path, "test.asc"), names=["z", "missing"])
    assert not os.listdir(tmp_path)


def test_save_unequal_spacing(tmp_path):
    grid = RasterModelGrid((4, 5), xy_spacing=(1.0, 2.0))
    grid.add_zeros("z", at="node")
    path = os.path.join(tmp_path, "test.asc")

    with pytest.raises(esri_ascii.EsriAsciiError, match="spacing must be equal"):
        grid.save(path)
    assert not os.path.exists(path)
