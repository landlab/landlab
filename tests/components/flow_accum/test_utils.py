"""Tests for routing component selection and validation."""

import pytest
from requireit import ValidationError

from landlab import HexModelGrid
from landlab import RasterModelGrid
from landlab.components import DepressionFinderAndRouter
from landlab.components import FlowAccumulator
from landlab.components import FlowDirectorMFD
from landlab.components import FlowDirectorSteepest
from landlab.components import LakeMapperBarnes
from landlab.components.flow_accum._utils import make_depression_finder
from landlab.components.flow_accum._utils import make_flow_director
from landlab.components.flow_accum._utils import select_depression_finder
from landlab.components.flow_accum._utils import select_flow_director
from landlab.components.flow_accum._utils import select_keywords
from landlab.components.flow_accum._utils import validate_routing_components


@pytest.fixture
def grid():
    grid = RasterModelGrid((5, 5))
    grid.add_zeros("topographic__elevation", at="node")
    FlowAccumulator(grid)
    return grid


@pytest.mark.parametrize("select", ([], ["a", "missing"], {"a"}, ("a",)))
def test_select_keywords_preserves_values_and_input(select):
    value = object()
    keywords = {"a": value, "b": 2}
    selected = select_keywords(keywords, select)
    assert selected == ({"a": value} if "a" in select else {})
    assert keywords == {"a": value, "b": 2}


@pytest.mark.parametrize("selector", (select_flow_director, select_depression_finder))
@pytest.mark.parametrize("value", ([], {}, 42, None))
def test_selector_rejects_wrong_type(selector, value):
    with pytest.raises(ValidationError, match="must be an instance"):
        selector(value)


@pytest.mark.parametrize("selector", (select_flow_director, select_depression_finder))
@pytest.mark.parametrize("value", ("unknown", RasterModelGrid))
def test_selector_rejects_unsupported_value(selector, value):
    with pytest.raises(ValueError):
        selector(value)


def test_director_instance_grid_and_identity(grid):
    director = FlowDirectorSteepest(grid)
    assert make_flow_director(director, grid, "topographic__elevation", {}) is director
    with pytest.raises(ValueError, match="supplied grid"):
        make_flow_director(
            director, RasterModelGrid((5, 5)), "topographic__elevation", {}
        )


@pytest.mark.parametrize("handler", (DepressionFinderAndRouter, LakeMapperBarnes))
def test_finder_instance_grid_and_identity(grid, handler):
    finder = handler(grid)
    assert make_depression_finder(finder, grid, {}) is finder
    with pytest.raises(ValueError, match="supplied grid"):
        make_depression_finder(finder, RasterModelGrid((5, 5)), {})


def test_finder_none_rejects_keywords(grid):
    with pytest.raises(ValueError, match="component class or name"):
        make_depression_finder(None, grid, {"routing": "D8"})


def test_validator_rejects_different_grids(grid):
    other = RasterModelGrid((5, 5))
    other.add_zeros("topographic__elevation", at="node")
    with pytest.raises(ValueError, match="same grid"):
        validate_routing_components(
            FlowDirectorSteepest(other), DepressionFinderAndRouter(grid)
        )


def test_validator_rejects_multiple_receivers(grid):
    finder = DepressionFinderAndRouter(grid)
    director = FlowDirectorMFD(grid)
    with pytest.raises(NotImplementedError, match="does not support FlowDirectorMFD"):
        validate_routing_components(director, finder)


def test_validator_accepts_non_raster_pair():
    grid = HexModelGrid((5, 5))
    grid.add_zeros("topographic__elevation", at="node")
    FlowAccumulator(grid)
    assert (
        validate_routing_components(
            FlowDirectorSteepest(grid), DepressionFinderAndRouter(grid)
        )
        is None
    )
