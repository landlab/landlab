import numpy as np
import pytest
from numpy.testing import assert_array_equal

from landlab import RasterModelGrid


@pytest.mark.parametrize(
    ("method", "grid_shape"),
    [("node_vector_to_raster", (3, 4)), ("cell_vector_to_raster", (5, 6))],
)
def test_vector_to_raster_returns_view(method, grid_shape):
    grid = RasterModelGrid(grid_shape)
    values = np.arange(12.0)
    to_raster = getattr(grid, method)

    raster = to_raster(values)
    flipped = to_raster(values, flip_vertically=True)

    assert raster.shape == flipped.shape == (3, 4)
    assert raster.flags.c_contiguous
    assert not flipped.flags.c_contiguous
    assert np.shares_memory(raster, values)
    assert np.shares_memory(flipped, values)
    assert_array_equal(raster.ravel(), values)
    assert_array_equal(flipped, [values[8:12], values[4:8], values[:4]])
