from numpy.testing import assert_array_equal

from landlab import HexModelGrid
from landlab.utils.find_pits import find_pits


def test_find_pits_on_hex_grid():
    grid = HexModelGrid((5, 3))
    z = grid.add_ones("topographic__elevation", at="node")

    z[[2, 5, 9]] = 0.0

    expected = grid.zeros(at="node", dtype=bool)
    expected[9] = True
    assert_array_equal(find_pits(grid, z), expected)
