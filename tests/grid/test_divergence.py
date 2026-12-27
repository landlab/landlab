import numpy as np
import pytest

from landlab import FramedVoronoiGrid
from landlab import HexModelGrid
from landlab import RadialModelGrid
from landlab import RasterModelGrid
from landlab import VoronoiDelaunayGrid
from landlab.grid.divergence import _calc_net_active_face_flux_at_cell
from landlab.grid.divergence import calc_flux_div_at_node


def _create_voronoi_grid():
    x, y = np.random.default_rng(1).uniform(0.0, 10.0, size=(2, 60))
    return VoronoiDelaunayGrid(x, y)


_grid_factories = {
    "raster": lambda: RasterModelGrid((6, 7), xy_spacing=(2.0, 3.0)),
    "hex": lambda: HexModelGrid((7, 7)),
    "hex-small-spacing": lambda: HexModelGrid((25, 25), spacing=1.0 / 99.0),
    "radial-3": lambda: RadialModelGrid(n_rings=2, nodes_in_first_ring=3),
    "radial-6": lambda: RadialModelGrid(n_rings=6, nodes_in_first_ring=6),
    "voronoi": _create_voronoi_grid,
    "framed-voronoi": lambda: FramedVoronoiGrid((12, 12), seed=1),
}


@pytest.fixture(params=_grid_factories.values(), ids=_grid_factories.keys())
def grid(request):
    return request.param()


def test_flux_div_of_paraboloid(grid):
    """The laplacian of (x**2 + y**2) / 4 is 1 everywhere.

    A cell's faces are perpendicular bisectors of its links, so this also holds
    for the discrete divergence. The tolerance allows for the rounding of corner
    coordinates, which matters only for the grid with a small spacing.
    """
    z = (grid.x_of_node**2 + grid.y_of_node**2) / 4.0

    actual = calc_flux_div_at_node(grid, -grid.calc_grad_at_link(z))

    assert actual[grid.node_at_cell] == pytest.approx(-1.0, abs=0.01)


def test_net_flux_is_conserved_with_closed_boundaries(grid):
    """What leaves one cell enters another, so the sum over cells is zero."""
    grid.status_at_node[grid.boundary_nodes] = grid.BC_NODE_IS_CLOSED
    flux = np.random.default_rng(2).uniform(-1.0, 1.0, size=grid.number_of_faces)

    actual = _calc_net_active_face_flux_at_cell(grid, flux)

    largest = np.abs(flux * grid.length_of_face).max()
    assert np.abs(actual).max() > 0.1 * largest
    assert actual.sum() == pytest.approx(0.0, abs=1e-9 * largest)
