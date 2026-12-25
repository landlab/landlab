#! /usr/bin/env python
import copy
import os
import pickle

import pytest
from numpy.testing import assert_array_equal

from landlab import HexModelGrid
from landlab import RasterModelGrid
from landlab.components import FlowAccumulator
from landlab.io.native_landlab import load_grid
from landlab.io.native_landlab import save_grid


def _pickle_round_trip(grid):
    return pickle.loads(pickle.dumps(grid))


def compare_dictionaries(dict_1, dict_2, dict_1_name, dict_2_name, path=""):
    """Compare two dictionaries recursively to find non mathcing elements

    Args:
        dict_1: dictionary 1
        dict_2: dictionary 2

    Returns:

    """
    import numpy as np

    err = ""
    key_err = ""
    value_err = ""
    old_path = path
    for k in dict_1.keys():
        path = old_path + "[%s]" % k
        if k not in dict_2:
            key_err += f"Key {dict_2_name}{path} not in {dict_2_name}\n"
        else:
            if isinstance(dict_1[k], dict) and isinstance(dict_2[k], dict):
                err += compare_dictionaries(dict_1[k], dict_2[k], "d1", "d2", path)
            else:
                o1 = dict_1[k]
                o2 = dict_2[k]
                try:
                    if o1 != o2:
                        value_err += (
                            "Value of {}{} ({}) not same as {}{} ({})\n".format(
                                dict_1_name,
                                path,
                                dict_1[k],
                                dict_2_name,
                                path,
                                dict_2[k],
                            )
                        )
                except ValueError:
                    if not np.array_equal(np.asarray(o1), np.asarray(o1)):
                        value_err += (
                            "Value of {}{} ({}) not same as {}{} ({})\n".format(
                                dict_1_name,
                                path,
                                dict_1[k],
                                dict_2_name,
                                path,
                                dict_2[k],
                            )
                        )

    for k in dict_2.keys():
        path = old_path + "[%s]" % k
        if k not in dict_1:
            key_err += f"Key {dict_2_name}{path} not in {dict_1_name}\n"

    return key_err + value_err + err


def test_pickle():
    # Make a simple-ish grid
    mg1 = RasterModelGrid((10, 10), xy_spacing=2.0)
    z = mg1.add_zeros("topographic__elevation", at="node")
    z += mg1.node_x.copy()
    fa = FlowAccumulator(mg1, flow_director="D8")
    fa.run_one_step()

    # save it with pickle
    with open("testsavedgrid.grid", "wb") as f:
        pickle.dump(mg1, f)

    # load it with pickle
    with open("testsavedgrid.grid", "rb") as f:
        mg2 = pickle.load(f)

    os.remove("testsavedgrid.grid")

    assert mg1.shape == mg2.shape
    assert (mg1.dy, mg1.dx) == (mg2.dy, mg2.dx)
    assert_array_equal(mg1.status_at_node, mg2.status_at_node)
    for name in mg1.at_node:
        assert_array_equal(mg1.at_node[name], mg2.at_node[name])

    # compare the two
    # try:
    #     len(mg1.__dict__) == len(mg2.__dict__)
    #     # mg1keys = sorted(list(mg1.__dict__.keys()))
    #     # mg2keys = sorted(list(mg2.__dict__.keys()))
    #     mg1keys = set(mg1.__dict__.keys())
    #     mg2keys = set(mg2.__dict__.keys())

    #     assert_equal(mg1keys - mg2keys, set())
    #     assert_equal(mg2keys - mg1keys, set())
    #     # for i in range(len(mg1keys)):
    #     #     assert_equal(mg1keys[i], mg2keys[i])

    #     a = compare_dictionaries(mg1.__dict__,mg2.__dict__,'m1','m2')
    #     assert_equal(a, '')
    # except Exception:
    #     raise
    # finally:
    #     os.remove('testsavedgrid.grid')


def test_save(tmpdir):
    with tmpdir.as_cwd():
        # Make a simple-ish grid
        mg1 = RasterModelGrid((10, 10), xy_spacing=2.0)
        z = mg1.add_zeros("topographic__elevation", at="node")
        z += mg1.node_x.copy()
        fa = FlowAccumulator(mg1, flow_director="D8")
        fa.run_one_step()

        save_grid(mg1, "testsavedgrid.grid")

        mg2 = load_grid("testsavedgrid.grid")

        os.remove("testsavedgrid.grid")

        assert mg1.shape == mg2.shape
        assert (mg1.dy, mg1.dx) == (mg2.dy, mg2.dx)
        assert_array_equal(mg1.status_at_node, mg2.status_at_node)
        for name in mg1.at_node:
            assert_array_equal(mg1.at_node[name], mg2.at_node[name])

        # compare the two
        # try:
        #     len(mg1.__dict__) == len(mg2.__dict__)
        #     mg1keys = sorted(list(mg1.__dict__.keys()))
        #     mg2keys = sorted(list(mg2.__dict__.keys()))

        #     for i in range(len(mg1keys)):
        #         assert_equal(mg1keys[i], mg2keys[i])

        #     a = compare_dictionaries(mg1.__dict__,mg2.__dict__,'m1','m2')
        #     assert_equal(a, '')
        # except Exception:
        #     raise
        # finally:
        #     os.remove('testsavedgrid.grid')


def test_save_and_load_hex(tmpdir):
    """Test saving and loading of a HexModelGrid."""
    with tmpdir.as_cwd():
        mg1 = HexModelGrid((3, 3), 1.0)
        mg1.add_zeros("topographic__elevation", at="node")
        save_grid(mg1, "testsavedgrid.grid")
        mg2 = load_grid("testsavedgrid.grid")
        assert mg1.x_of_node[0] == mg2.x_of_node[0]
        assert_array_equal(mg1.status_at_node, mg2.status_at_node)
        for name in mg1.at_node:
            assert_array_equal(mg1.at_node[name], mg2.at_node[name])


@pytest.mark.parametrize("copy_grid", (_pickle_round_trip, copy.deepcopy))
@pytest.mark.parametrize("name", ("event_layers", "material_layers"))
def test_raster_copy_keeps_layers(copy_grid, name):
    grid = RasterModelGrid((4, 5), xy_spacing=2.0)
    layers = getattr(grid, name)
    layers.add(2.0, age=3.0)
    layers.add([1.0, -1.0, 0.0, 2.0, 0.5, 1.5], age=4.0)

    actual = getattr(copy_grid(grid), name)

    assert type(actual) is type(layers)
    assert actual.tracking == ["age"]
    assert_array_equal(actual.dz, layers.dz)
    assert_array_equal(actual["age"], layers["age"])
    assert_array_equal(actual.surface_index, layers.surface_index)

    # the copy can be used without changing the original
    actual.add(1.0, age=5.0)
    assert actual.number_of_layers == 3
    assert layers.number_of_layers == 2


@pytest.mark.parametrize("copy_grid", (_pickle_round_trip, copy.deepcopy))
def test_raster_copy_keeps_new_field_locations(copy_grid):
    grid = RasterModelGrid((4, 5), xy_spacing=2.0)
    grid.new_field_location("gauge", 3)
    grid.add_field("discharge", [1.0, 2.0, 3.0], at="gauge", units="m3/s")
    grid.new_field_location("empty", 2)
    grid.new_field_location("unsized")

    actual = copy_grid(grid)

    assert actual.groups == grid.groups
    assert_array_equal(actual.at_gauge["discharge"], [1.0, 2.0, 3.0])
    assert actual.field_units("discharge", at="gauge") == "m3/s"
    for name in ("gauge", "empty", "unsized"):
        assert actual[name].size == grid[name].size
        assert actual[name].fixed_size == grid[name].fixed_size


def test_raster_load_state_without_layers():
    """Grids saved by earlier versions have no layers or group sizes."""
    grid = RasterModelGrid((4, 5), xy_spacing=2.0)
    grid.add_ones("z", at="node")
    state = grid.__getstate__()
    for key in ("field_sizes", "layers"):
        del state[key]

    actual = RasterModelGrid.__new__(RasterModelGrid)
    actual.__setstate__(state)

    assert_array_equal(actual.at_node["z"], grid.at_node["z"])
    assert actual.event_layers.number_of_layers == 0
