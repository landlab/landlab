#!/usr/env/python

from collections import deque

import numpy as np
import pytest
from numpy.testing import assert_array_equal

from landlab import FieldError
from landlab import HexModelGrid
from landlab import RasterModelGrid
from landlab.components import FlowAccumulator
from landlab.components import FlowDirectorDINF
from landlab.components import FlowDirectorSteepest
from landlab.components import LakeMapperBarnes
from landlab.utils import StablePriorityQueue


@pytest.mark.parametrize(
    "surface",
    (
        [
            [1.0, 1.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
        ],
        [
            *[1.0, 1.0, 1.0],
            *[1.0, 0.0, 1.0],
            *[1.0, 1.0, 1.0],
        ],
    ),
)
def test_run_with_standalone_surfaces(surface):
    grid = RasterModelGrid((3, 3))
    fill = grid.zeros(at="node")

    mapper = LakeMapperBarnes(grid, surface=surface, fill_surface=fill)
    mapper.run_one_step()

    assert_array_equal(fill, 1.0)
    assert np.reshape(surface, shape=-1)[4] == 0.0
    assert "topographic__elevation" not in grid.at_node


@pytest.mark.parametrize("argument", ("surface", "fill_surface"))
def test_default_surface_arguments_require_elevation_field(argument):
    grid = RasterModelGrid((3, 3))
    surface = np.ones(grid.number_of_nodes)
    FlowAccumulator(grid, surface=surface)

    with pytest.raises(FieldError, match="topographic__elevation"):
        LakeMapperBarnes(grid, **{argument: surface})


def test_run_uses_replacement_surface_fields():
    grid = RasterModelGrid((3, 3))
    original_surface = grid.add_zeros("topographic__elevation", at="node")
    original_fill = grid.add_zeros("filled_elevation", at="node")
    FlowAccumulator(grid)
    mapper = LakeMapperBarnes(grid, fill_surface="filled_elevation")

    surface = np.ones(grid.number_of_nodes)
    surface[4] = 0.0
    fill = np.full(grid.number_of_nodes, -1.0)
    grid.at_node["topographic__elevation"] = surface
    grid.at_node["filled_elevation"] = fill

    mapper.run_one_step()

    assert_array_equal(fill, 1.0)
    assert_array_equal(original_fill, 0.0)
    assert_array_equal(original_surface, 0.0)

    assert surface[4] == 0.0


@pytest.mark.parametrize("replace_field", (False, True))
def test_rejects_partially_overlapping_surfaces(replace_field):
    grid = RasterModelGrid((3, 3))
    buffer = np.arange(grid.number_of_nodes + 1, dtype=float)
    surface = buffer[:-1]
    fill = buffer[1:]
    original = buffer.copy()

    FlowAccumulator(grid, surface=surface)

    if replace_field:
        grid.at_node["input_elevation"] = surface
        grid.add_zeros("filled_elevation", at="node")
        mapper = LakeMapperBarnes(
            grid, surface="input_elevation", fill_surface="filled_elevation"
        )
        grid.at_node["filled_elevation"] = fill

        with pytest.raises(ValueError, match="must not partially overlap"):
            mapper.run_one_step()
    else:
        with pytest.raises(ValueError, match="must not partially overlap"):
            LakeMapperBarnes(grid, surface=surface, fill_surface=fill)

    assert_array_equal(buffer, original)


def test_route_to_multiple_error_raised_init():
    mg = RasterModelGrid((10, 10))
    z = mg.add_zeros("topographic__elevation", at="node")
    z += mg.x_of_node + mg.y_of_node
    fa = FlowAccumulator(mg, flow_director="MFD")
    fa.run_one_step()
    with pytest.raises(NotImplementedError):
        LakeMapperBarnes(mg)


def test_bad_init_method1():
    rmg = RasterModelGrid((5, 5), xy_spacing=2.0)
    rmg.add_zeros("topographic__elevation", at="node", dtype=float)
    with pytest.raises(ValueError):
        LakeMapperBarnes(rmg, method="Nope")


def test_bad_init_method2():
    rmg = RasterModelGrid((5, 5), xy_spacing=2.0)
    rmg.add_zeros("topographic__elevation", at="node", dtype=float)
    _ = FlowAccumulator(rmg, flow_director="D8")
    with pytest.raises(ValueError):
        LakeMapperBarnes(rmg, method="d8")


def test_bad_init_gridmethod():
    hmg = HexModelGrid((30, 29), spacing=3.0)
    hmg.add_zeros("topographic__elevation", at="node", dtype=float)
    _ = FlowAccumulator(hmg, flow_director="Steepest")
    with pytest.raises(ValueError):
        LakeMapperBarnes(hmg, method="D8")


def test_closed_up_grid():
    mg = RasterModelGrid((5, 5))
    for edge in ("left", "right", "top", "bottom"):
        mg.status_at_node[mg.nodes_at_edge(edge)] = mg.BC_NODE_IS_CLOSED
    mg.add_zeros("topographic__elevation", at="node", dtype=float)
    _ = FlowAccumulator(mg, flow_director="D8")
    with pytest.raises(ValueError):
        LakeMapperBarnes(mg)


def test_neighbor_shaping_no_fldir():
    mg = RasterModelGrid((5, 5))
    mg.add_zeros("topographic__elevation", at="node", dtype=float)
    with pytest.raises(FieldError):
        LakeMapperBarnes(mg, method="D8", redirect_flow_steepest_descent=True)


def test_neighbor_shaping_no_creation():
    mg = RasterModelGrid((5, 5))
    mg.add_zeros("topographic__elevation", at="node", dtype=float)
    _ = FlowAccumulator(mg)
    lmb = LakeMapperBarnes(mg, method="D8", redirect_flow_steepest_descent=False)
    with pytest.raises(AttributeError):
        lmb._neighbor_arrays


def test_neighbor_shaping_D8():
    mg = RasterModelGrid((5, 5))
    mg.add_zeros("topographic__elevation", at="node", dtype=float)
    _ = FlowAccumulator(mg)
    lmb = LakeMapperBarnes(mg, method="D8", redirect_flow_steepest_descent=True)
    for arr in (lmb._neighbor_arrays, lmb._link_arrays):
        assert len(arr) == 2
        assert arr[0].shape == (25, 4)
        assert arr[1].shape == (25, 4)
    assert len(lmb._neighbor_lengths) == mg.number_of_d8


def test_neighbor_shaping_D4():
    mg = RasterModelGrid((5, 5))
    mg.add_zeros("topographic__elevation", at="node", dtype=float)
    _ = FlowAccumulator(mg)
    lmb = LakeMapperBarnes(mg, method="Steepest", redirect_flow_steepest_descent=True)
    for arr in (lmb._neighbor_arrays, lmb._link_arrays):
        assert len(arr) == 1
        assert arr[0].shape == (25, 4)
    assert len(lmb._neighbor_lengths) == mg.number_of_links


def test_neighbor_shaping_hex():
    hmg = HexModelGrid((6, 5), spacing=1.0)
    hmg.add_zeros("topographic__elevation", at="node", dtype=float)
    _ = FlowAccumulator(hmg)
    lmb = LakeMapperBarnes(hmg, redirect_flow_steepest_descent=True)
    for arr in (lmb._neighbor_arrays, lmb._link_arrays):
        assert len(arr) == 1
        assert arr[0].shape == (hmg.number_of_nodes, 6)
    assert len(lmb._neighbor_lengths) == hmg.number_of_links


def test_reaccumulate_flow_with_custom_surface():
    grid = RasterModelGrid((3, 3))
    surface_name = "foo"
    surface = [
        *[1.0, 1.0, 1.0],
        *[0.5, 0.0, 1.0],
        *[1.0, 1.0, 1.0],
    ]
    grid.at_node[surface_name] = np.asarray(surface)
    FlowDirectorSteepest(grid, surface=surface_name).run_one_step()

    mapper = LakeMapperBarnes(
        grid,
        surface=surface_name,
        fill_surface=surface_name,
        redirect_flow_steepest_descent=True,
        reaccumulate_flow=True,
    )

    outlet = 3
    pit = 4
    assert grid.at_node["drainage_area"][outlet] == 0.0
    mapper.run_one_step()

    assert grid.at_node["flow__receiver_node"][pit] == outlet
    assert grid.at_node["drainage_area"][outlet] == grid.cell_area_at_node[pit]
    assert "topographic__elevation" not in grid.at_node


def test_accum_wo_reroute():
    mg = RasterModelGrid((5, 5))
    mg.add_zeros("topographic__elevation", at="node", dtype=float)
    _ = FlowAccumulator(mg)
    with pytest.raises(ValueError):
        LakeMapperBarnes(
            mg,
            method="Steepest",
            redirect_flow_steepest_descent=False,
            reaccumulate_flow=True,
        )


def test_redirect_no_lakes():
    mg = RasterModelGrid((5, 5))
    mg.add_zeros("topographic__elevation", at="node", dtype=float)
    _ = FlowAccumulator(mg)
    with pytest.raises(ValueError):
        LakeMapperBarnes(
            mg, method="D8", track_lakes=False, redirect_flow_steepest_descent=True
        )


def test_route_to_many():
    mg = RasterModelGrid((5, 5))
    mg.add_zeros("topographic__elevation", at="node", dtype=float)
    fd = FlowDirectorDINF(mg, "topographic__elevation")
    FlowAccumulator(mg, flow_director=fd)
    fd.run_one_step()
    assert mg.at_node["flow__receiver_node"].shape == (mg.number_of_nodes, 2)
    with pytest.raises(NotImplementedError):
        LakeMapperBarnes(mg, method="D8", redirect_flow_steepest_descent=True)


def test_permitted_overfill():
    mg = RasterModelGrid((3, 7))
    for edge in ("top", "right", "bottom"):
        mg.status_at_node[mg.nodes_at_edge(edge)] = mg.BC_NODE_IS_CLOSED
    z = mg.add_zeros("topographic__elevation", at="node", dtype=float)
    z.reshape(mg.shape)[1, 1:-1] = [1.0, 0.2, 0.1, 1.0000000000000004, 1.5]
    _ = FlowAccumulator(mg)
    lmb = LakeMapperBarnes(mg, method="Steepest")
    lmb._closed = mg.zeros(at="node", dtype=bool)
    lmb._closed[mg.status_at_node == mg.BC_NODE_IS_CLOSED] = True
    open = StablePriorityQueue()
    edges = np.array([7])
    for edgenode in edges:
        open.add_task(edgenode, priority=z[edgenode])
    lmb._closed[edges] = True
    while True:
        try:
            lmb._fill_one_node_to_slant(
                z, mg.adjacent_nodes_at_node, lmb._pit, open, lmb._closed, True
            )
        except KeyError:
            break


def test_no_reroute():
    mg = RasterModelGrid((5, 5), xy_spacing=2.0)
    z = mg.add_zeros("topographic__elevation", at="node", dtype=float)
    z[1] = -1.0
    z[6] = -2.0
    z[19] = -2.0
    z[18] = -1.0
    z[17] = -3.0
    fd = FlowDirectorSteepest(mg)
    fa = FlowAccumulator(mg)
    lmb = LakeMapperBarnes(
        mg,
        method="Steepest",
        fill_flat=True,
        redirect_flow_steepest_descent=True,
        track_lakes=True,
    )
    openq = StablePriorityQueue()

    lake_dict = {1: deque([6]), 18: deque([17])}
    fd.run_one_step()  # fill the director fields
    fa.run_one_step()  # get a drainage_area
    orig_surf = z.copy()
    lmb._redirect_flowdirs(orig_surf, lake_dict, openq)

    assert mg.at_node["flow__receiver_node"][6] == 1
    assert mg.at_node["flow__receiver_node"][17] == 18
    assert mg.at_node["flow__receiver_node"][18] == 19
