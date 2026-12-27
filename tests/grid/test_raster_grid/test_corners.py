import numpy as np
import pytest
from numpy.testing import assert_array_equal

from landlab import RasterModelGrid


def test_number_of_corners():
    """Test number of corners on a raster."""
    grid = RasterModelGrid((4, 5))
    assert grid.number_of_corners == 12


@pytest.mark.parametrize(
    ("shape", "expected"),
    [((4, 5), [0, 2, 3, 5]), ((3, 5), [0, 2, 0, 2]), ((5, 3), [0, 0, 2, 2])],
)
def test_cells_at_corners_of_grid(shape, expected):
    grid = RasterModelGrid(shape)

    assert_array_equal(grid.cells_at_corners_of_grid, expected)


def test_add_ones_at_corners():
    """Test add a field to corners."""
    grid = RasterModelGrid((4, 5))
    grid.add_ones("z", at="corner")

    assert_array_equal(
        grid.at_corner["z"],
        [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
    )


def test_add_field_at_corners():
    """Test add a field to corners."""
    grid = RasterModelGrid((4, 5))
    x = np.arange(grid.number_of_corners)
    grid.add_field("z", x, at="corner")

    assert_array_equal(grid.at_corner["z"], x)
