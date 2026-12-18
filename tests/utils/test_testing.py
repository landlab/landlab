import pytest

from landlab.grid.raster import RasterModelGrid
from landlab.utils.testing import assert_field_references


@pytest.fixture
def grid():
    grid = RasterModelGrid((3, 4))
    grid.add_ones("height", at="node")
    grid.add_zeros("flux", at="link")
    return grid


def test_in_place_update_and_new_field(grid):
    with assert_field_references(grid):
        grid.at_node["height"][:] += 1
        grid.add_zeros("slope", at="link")


def test_replaced_and_removed_fields(grid):
    with pytest.raises(AssertionError) as exc:
        with assert_field_references(grid):
            grid.at_node["height"] = grid.at_node["height"].copy()
            grid.at_link.pop("flux")

    assert "at_node['height']" in str(exc.value)
    assert "at_link['flux']" in str(exc.value)


@pytest.mark.parametrize("at", ["node", ["node"], iter(["node"])])
def test_selected_location(grid, at):
    with assert_field_references(grid, at=at):
        grid.at_link.pop("flux")
    with pytest.raises(AssertionError, match="height"):
        with assert_field_references(grid, at="node"):
            grid.at_node.pop("height")


def test_component_error_propagates(grid):
    with pytest.raises(RuntimeError, match="component failed"):
        with assert_field_references(grid):
            grid.at_node.pop("height")
            raise RuntimeError("component failed")
