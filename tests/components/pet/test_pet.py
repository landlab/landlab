"""
Unit tests for landlab.components.pet.potential_evapotranspiration_field
"""

import numpy as np
import pytest
from numpy.testing import assert_array_almost_equal

from landlab import RasterModelGrid
from landlab.components.pet.potential_evapotranspiration_field import (
    PotentialEvapotranspiration,
)

_SHAPE, _SPACING, _ORIGIN = ((20, 20), (10e0, 10e0), (0.0, 0.0))
_ARGS = (_SHAPE, _SPACING, _ORIGIN)


def test_name(pet):
    assert pet.name == "PotentialEvapotranspiration"


def test_input_var_names(pet):
    assert pet.input_var_names == ("radiation__ratio_to_flat_surface",)


def test_output_var_names(pet):
    assert sorted(pet.output_var_names) == [
        "radiation__incoming_shortwave_flux",
        "radiation__net_flux",
        "radiation__net_longwave_flux",
        "radiation__net_shortwave_flux",
        "surface__potential_evapotranspiration_rate",
    ]


def test_var_units(pet):
    assert set(pet.input_var_names) | set(pet.output_var_names) == set(
        dict(pet.units).keys()
    )

    assert pet.var_units("radiation__incoming_shortwave_flux") == "W/m^2"
    assert pet.var_units("radiation__net_flux") == "W/m^2"
    assert pet.var_units("radiation__net_longwave_flux") == "W/m^2"
    assert pet.var_units("radiation__net_shortwave_flux") == "W/m^2"
    assert pet.var_units("radiation__ratio_to_flat_surface") == "None"
    assert pet.var_units("surface__potential_evapotranspiration_rate") == "mm"


def test_grid_shape(pet):
    assert pet.grid.number_of_node_rows == _SHAPE[0]
    assert pet.grid.number_of_node_columns == _SHAPE[1]


def test_grid_x_extent(pet):
    assert pet.grid.extent[1] == (_SHAPE[1] - 1) * _SPACING[1]


def test_grid_y_extent(pet):
    assert pet.grid.extent[0] == (_SHAPE[0] - 1) * _SPACING[0]


def test_field_getters(pet):
    for name in pet.grid["node"]:
        field = pet.grid["node"][name]
        assert isinstance(field, np.ndarray)
        assert field.shape == (
            pet.grid.number_of_node_rows * pet.grid.number_of_node_columns,
        )

    for name in pet.grid["cell"]:
        field = pet.grid["cell"][name]
        assert isinstance(field, np.ndarray)
        assert field.shape == (
            pet.grid.number_of_cell_rows * pet.grid.number_of_cell_columns,
        )

    with pytest.raises(KeyError):
        pet.grid["not_a_var_name"]


def test_field_initialized_to_zero(pet):
    for name in pet.grid["node"]:
        field = pet.grid["node"][name]
        assert_array_almost_equal(field, np.zeros(pet.grid.number_of_nodes))
    for name in pet.grid["cell"]:
        field = pet.grid["cell"][name]
        assert_array_almost_equal(field, np.zeros(pet.grid.number_of_cells))


def _run_priestley_taylor(day, **kwds):
    grid = RasterModelGrid((3, 3))
    grid.add_ones("radiation__ratio_to_flat_surface", at="cell")
    pet = PotentialEvapotranspiration(
        grid, method="PriestleyTaylor", current_time=(day + 0.5) / 365.0, **kwds
    )
    pet.update()
    return {name: float(grid.at_cell[name][0]) for name in pet.output_var_names}


@pytest.mark.parametrize(
    "latitude,day,extraterrestrial",
    [
        (-20.0, 246, 32.194),  # FAO-56, Example 8, rounded to 32.2 there
        (0.0, 270, 37.464),  # the same equations
        (60.0, 355, 2.116),
        (80.0, 355, 0.0),  # polar night
        (80.0, 172, 44.745),  # polar day
    ],
)
def test_priestley_taylor_shortwave(latitude, day, extraterrestrial):
    # With this temperature range and elevation the sky is clear: Rs = 0.75 Ra
    actual = _run_priestley_taylor(
        day,
        latitude=latitude,
        elevation_of_measurement=0.0,
        Tmin=10.0,
        Tmax=40.0,
        Tavg=25.0,
    )

    # 11.57 converts MJ/m^2/day to W/m^2
    assert actual["radiation__incoming_shortwave_flux"] == pytest.approx(
        0.75 * extraterrestrial * 11.57, rel=1e-3, abs=1e-6
    )


@pytest.mark.parametrize(
    "tmax,longwave,net,pet",
    [
        # Clear sky: 5.67e-8 * 8.0233e9 * (0.34 - 0.14 * sqrt(1.2266)) = 84.1 W/m^2
        (40.0, 84.14, 130.97, 4.311),
        # Clouds: Rs / Rso = 0.48, so the cloudiness function is 0.298
        (14.0, 20.67, 82.58, 2.141),
    ],
)
def test_priestley_taylor_longwave(tmax, longwave, net, pet):
    actual = _run_priestley_taylor(
        246,
        latitude=-20.0,
        elevation_of_measurement=0.0,
        albedo=0.23,
        Tmin=10.0,
        Tmax=tmax,
        Tavg=(10.0 + tmax) / 2.0,
    )

    assert actual["radiation__net_longwave_flux"] == pytest.approx(longwave, rel=1e-3)
    assert actual["radiation__net_flux"] == pytest.approx(net, rel=1e-3)
    assert actual["surface__potential_evapotranspiration_rate"] == pytest.approx(
        pet, rel=1e-3
    )


def test_priestley_taylor_polar_night():
    actual = _run_priestley_taylor(355, latitude=80.0, Tmin=-5.0, Tmax=5.0, Tavg=0.0)

    # Without sun the surface loses heat, and nothing evaporates
    assert actual["radiation__net_longwave_flux"] > 0.0
    assert actual["surface__potential_evapotranspiration_rate"] == 0.0
