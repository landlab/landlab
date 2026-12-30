import numpy as np
import pytest

from landlab import RasterModelGrid
from landlab.components import SoilDepthEvolver
from landlab.components import TaylorNonLinearDiffuser


class DummyDiffuser:
    """Simple diffuser used to test SoilDepthEvolver."""

    def __init__(self, grid, elevation_change=0.0):
        self.grid = grid
        self.elevation_change = elevation_change
        self.calls = 0

    def run_one_step(self, dt):
        self.grid.at_node["topographic__elevation"] += self.elevation_change
        self.calls += 1


@pytest.fixture
def grid():
    """Create a small Landlab grid for testing."""
    grid = RasterModelGrid((3, 3), xy_spacing=1.0)
    grid.add_zeros("topographic__elevation", at="node")
    soil_depth = grid.add_zeros("soil__depth", at="node")
    soil_depth[:] = 0.5
    return grid


def test_component_initializes(grid):
    """SoilDepthEvolver initializes with valid inputs."""
    component = SoilDepthEvolver(grid, diffuser=DummyDiffuser(grid))

    assert component.current_time == 0.0


def test_negative_initial_soil_depth_raises(grid):
    """A timestep rejects negative soil depth."""
    grid.at_node["soil__depth"][0] = -0.1
    component = SoilDepthEvolver(grid, diffuser=DummyDiffuser(grid))

    with pytest.raises(ValueError, match="soil__depth cannot contain negative values"):
        component.run_one_step(1.0)


def test_negative_soil_production_rate_raises(grid):
    """Negative soil-production rate should fail."""
    with pytest.raises(ValueError):
        SoilDepthEvolver(
            grid,
            diffuser=DummyDiffuser(grid),
            soil_production_rate=-0.0003,
        )


def test_zero_decay_depth_raises(grid):
    """Production decay depth must be positive."""
    with pytest.raises(ValueError):
        SoilDepthEvolver(
            grid,
            diffuser=DummyDiffuser(grid),
            soil_production_decay_depth=0.0,
        )


def test_zero_density_ratio_raises(grid):
    """Rock-to-soil density ratio must be positive."""
    with pytest.raises(ValueError):
        SoilDepthEvolver(
            grid,
            diffuser=DummyDiffuser(grid),
            rock_to_soil_density_ratio=0.0,
        )


def test_diffuser_is_called(grid):
    """run_one_step should call the supplied diffuser once."""
    diffuser = DummyDiffuser(grid, elevation_change=0.01)
    component = SoilDepthEvolver(grid, diffuser=diffuser)

    component.run_one_step(10.0)

    assert diffuser.calls == 1


def test_current_time_advances(grid):
    """Current time should increase by dt."""
    component = SoilDepthEvolver(grid, diffuser=DummyDiffuser(grid))

    component.run_one_step(25.0)
    assert component.current_time == 25.0

    component.run_one_step(25.0)
    assert component.current_time == 50.0


def test_soil_production_decreases_with_depth(grid):
    """Deeper soil should have a lower production rate."""
    grid.at_node["soil__depth"][:] = np.linspace(0.0, 0.8, grid.number_of_nodes)
    component = SoilDepthEvolver(grid, diffuser=DummyDiffuser(grid))

    component.run_one_step(1.0)

    assert np.all(np.diff(component.production_rate) < 0.0)


def test_soil_production_equation(grid):
    """Production rate should match the exponential production law."""
    component = SoilDepthEvolver(
        grid,
        diffuser=DummyDiffuser(grid),
        soil_production_rate=0.0003,
        soil_production_decay_depth=0.5,
        rock_to_soil_density_ratio=1.25,
    )

    component.run_one_step(1.0)

    expected = 1.25 * 0.0003 * np.exp(-0.5 / 0.5)
    np.testing.assert_allclose(component.production_rate, expected)


def test_positive_elevation_change_adds_soil(grid):
    """Deposition should increase soil depth."""
    component = SoilDepthEvolver(
        grid,
        diffuser=DummyDiffuser(grid, elevation_change=0.1),
        soil_production_rate=0.0,
    )

    component.run_one_step(1.0)

    np.testing.assert_allclose(component.elevation_change, 0.1)
    np.testing.assert_allclose(grid.at_node["soil__depth"], 0.6)
    np.testing.assert_allclose(component.soil_depth_change, 0.1)


def test_negative_elevation_change_removes_soil(grid):
    """Surface lowering should reduce soil depth."""
    component = SoilDepthEvolver(
        grid,
        diffuser=DummyDiffuser(grid, elevation_change=-0.1),
        soil_production_rate=0.0,
    )

    component.run_one_step(1.0)

    np.testing.assert_allclose(grid.at_node["soil__depth"], 0.4)
    np.testing.assert_allclose(component.soil_depth_change, -0.1)


def test_erosion_cannot_make_soil_negative(grid):
    """Erosion exceeding available soil should leave zero depth."""
    component = SoilDepthEvolver(
        grid,
        diffuser=DummyDiffuser(grid, elevation_change=-1.0),
        soil_production_rate=0.0,
    )

    component.run_one_step(1.0)

    np.testing.assert_allclose(grid.at_node["soil__depth"], 0.0)


def test_exhausted_soil_retains_new_production(grid):
    """Newly produced soil should remain after old soil is exhausted."""
    component = SoilDepthEvolver(
        grid,
        diffuser=DummyDiffuser(grid, elevation_change=-1.0),
        soil_production_rate=0.001,
        soil_production_decay_depth=0.5,
        rock_to_soil_density_ratio=1.25,
    )

    component.run_one_step(1.0)

    expected_production = 1.25 * 0.001 * np.exp(-0.5 / 0.5)
    np.testing.assert_allclose(grid.at_node["soil__depth"], expected_production)


def test_run_one_step_exposes_read_only_diagnostics(grid):
    """A timestep exposes read-only diagnostics at each node."""
    component = SoilDepthEvolver(grid, diffuser=DummyDiffuser(grid))

    assert component.run_one_step(1.0) is None

    diagnostics = (
        component.elevation_change,
        component.soil_depth_change,
        component.soil_produced,
        component.production_rate,
    )
    for values in diagnostics:
        assert values.shape == (grid.number_of_nodes,)
        assert not values.flags.writeable


def test_two_timesteps_use_previous_soil_depth(grid):
    """Second timestep should use soil depth produced by the first."""
    component = SoilDepthEvolver(
        grid,
        diffuser=DummyDiffuser(grid),
        soil_production_rate=0.001,
        soil_production_decay_depth=0.5,
    )

    component.run_one_step(1.0)
    depth_after_first = grid.at_node["soil__depth"].copy()
    rate_after_first = component.production_rate.copy()

    component.run_one_step(1.0)

    assert np.all(grid.at_node["soil__depth"] > depth_after_first)
    assert np.all(component.production_rate < rate_after_first)


def test_with_taylor_nonlinear_diffuser():
    """SoilDepthEvolver should run with a real Landlab diffuser."""
    grid = RasterModelGrid((5, 5), xy_spacing=1.0)
    elevation = grid.add_zeros("topographic__elevation", at="node")

    # Give the grid a gentle slope so the diffuser has something to act on.
    elevation[:] = grid.node_x * 0.1
    soil_depth = grid.add_zeros("soil__depth", at="node")
    soil_depth[:] = 0.5

    diffuser = TaylorNonLinearDiffuser(
        grid,
        linear_diffusivity=0.0042,
        slope_crit=1.25,
        nterms=2,
        dynamic_dt=True,
    )
    component = SoilDepthEvolver(
        grid,
        diffuser=diffuser,
        soil_production_rate=0.0003,
        soil_production_decay_depth=0.5,
        rock_to_soil_density_ratio=1.25,
    )

    component.run_one_step(1.0)

    assert component.current_time == 1.0
    assert soil_depth.shape == (grid.number_of_nodes,)
    assert np.all(np.isfinite(soil_depth))
    assert np.all(soil_depth >= 0.0)
