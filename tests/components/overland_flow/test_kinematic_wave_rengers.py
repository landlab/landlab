import numpy as np

from landlab import RasterModelGrid
from landlab.components import KinematicWaveRengers


def test_step_uses_replaced_water_depth():
    grid = RasterModelGrid((5, 5), xy_spacing=10.0)
    grid.add_field("topographic__elevation", 0.05 * grid.node_x, at="node")
    original = grid.add_zeros("surface_water__depth", at="node")
    flow = KinematicWaveRengers(grid)

    depth = np.full(grid.number_of_nodes, 0.002)
    grid.at_node["surface_water__depth"] = depth
    flow.run_one_step(0.3, rainfall_intensity=1.0e-5)

    # On a uniform slope, inflow balances outflow at the center node.
    np.testing.assert_allclose(depth[12], 0.002 + 0.3 * 1.0e-5)
    np.testing.assert_array_equal(original, 0.0)
