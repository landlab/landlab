"""Routing scheme identifiers shared by directors and depression handlers."""

import pytest

from landlab import HexModelGrid
from landlab import RasterModelGrid
from landlab.components import DepressionFinderAndRouter
from landlab.components import FlowAccumulator
from landlab.components import FlowDirectorD8
from landlab.components import FlowDirectorDINF
from landlab.components import FlowDirectorMFD
from landlab.components import FlowDirectorSteepest
from landlab.components import LakeMapperBarnes
from landlab.components import SinkFiller
from landlab.components import SinkFillerBarnes
from landlab.components.flow_director.routing_method import RasterRoutingMethod
from landlab.components.flow_director.routing_method import RoutingMethod


@pytest.fixture(
    params=(RasterModelGrid, HexModelGrid),
    ids=("raster", "hex"),
)
def grid(request):
    grid = request.param((5, 5))
    grid.add_zeros("topographic__elevation", at="node")
    FlowAccumulator(grid)
    return grid


@pytest.mark.parametrize(
    "director, expected",
    (
        (FlowDirectorSteepest, RasterRoutingMethod.D4),
        (FlowDirectorD8, RasterRoutingMethod.D8),
        (FlowDirectorMFD, RoutingMethod.MFD),
        (FlowDirectorDINF, RasterRoutingMethod.DINF),
    ),
)
def test_director_routing_method(director, expected):
    grid = RasterModelGrid((5, 5))
    grid.add_zeros("topographic__elevation", at="node")
    component = director(grid)

    assert component.routing_method is expected
    assert isinstance(component.routing_method, str)
    assert component.routing_method == expected.value
    with pytest.raises(AttributeError):
        component.routing_method = expected


@pytest.mark.parametrize(
    "director, expected",
    (
        (FlowDirectorSteepest, RoutingMethod.STEEPEST),
        (FlowDirectorMFD, RoutingMethod.MFD),
    ),
)
def test_hex_director_routing_method(director, expected):
    grid = HexModelGrid((5, 5))
    grid.add_zeros("topographic__elevation", at="node")

    assert director(grid).routing_method is expected


@pytest.mark.parametrize(
    "handler, keyword, methods",
    (
        (DepressionFinderAndRouter, "routing", ("D4", "D8")),
        (SinkFiller, "routing", ("D4", "D8")),
        (LakeMapperBarnes, "method", ("Steepest", "D8")),
        (SinkFillerBarnes, "method", ("Steepest", "D8")),
    ),
)
@pytest.mark.parametrize("diagonals", (False, True), ids=("adjacent", "diagonal"))
def test_depression_handler_routing_method(grid, handler, keyword, methods, diagonals):
    if isinstance(grid, HexModelGrid) and handler is SinkFiller and diagonals:
        with pytest.raises(NotImplementedError):
            handler(grid, routing="D8")
        return

    if isinstance(grid, HexModelGrid) and keyword == "method" and diagonals:
        with pytest.raises(ValueError):
            handler(grid, **{keyword: methods[diagonals]})
        return

    component = handler(grid, **{keyword: methods[diagonals]})
    if isinstance(grid, RasterModelGrid):
        expected = RasterRoutingMethod.D8 if diagonals else RasterRoutingMethod.D4
    else:
        expected = RoutingMethod.STEEPEST

    assert component.routing_method is expected
    with pytest.raises(AttributeError):
        component.routing_method = expected


@pytest.mark.parametrize("handler", (DepressionFinderAndRouter, SinkFiller))
def test_invalid_routing_method(grid, handler):
    with pytest.raises(ValueError):
        handler(grid, routing="foo")


@pytest.mark.parametrize("handler", (LakeMapperBarnes, SinkFillerBarnes))
def test_invalid_barnes_method(grid, handler):
    with pytest.raises(ValueError):
        handler(grid, method="bar")


@pytest.mark.parametrize(
    "handler, keyword",
    (
        (DepressionFinderAndRouter, "routing"),
        (LakeMapperBarnes, "method"),
    ),
)
@pytest.mark.parametrize("routing", ("D4", "D8"))
def test_accumulator_routing_compatibility(handler, keyword, routing):
    grid = RasterModelGrid((5, 5))
    grid.add_zeros("topographic__elevation", at="node")
    FlowAccumulator(grid, flow_director=routing)
    method = "Steepest" if keyword == "method" and routing == "D4" else routing
    depression_finder = handler(grid, **{keyword: method})
    accumulator = FlowAccumulator(
        grid, flow_director=routing, depression_finder=depression_finder
    )

    assert accumulator.flow_director_raster_method() == routing
    assert accumulator.depression_handler_raster_direction_method() == routing

    other_routing = "D8" if routing == "D4" else "D4"
    with pytest.raises(ValueError, match="must use the same routing method"):
        FlowAccumulator(
            grid, flow_director=other_routing, depression_finder=depression_finder
        )
