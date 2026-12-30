from array import array as typed_array

import numpy as np
import pytest
from requireit import ValidationError

from landlab.core.utils import require_id_array


@pytest.mark.parametrize("array", ([-1, 2, 3], (1, 2, 3), np.arange(3)))
def test_require_id_array_valid_returns_input(array):
    assert require_id_array(array) is array


@pytest.mark.parametrize("dtype", (int, np.intp, np.int32))
def test_require_id_array_with_integers(dtype):
    require_id_array(np.array([1, 2, 3], dtype=dtype))


@pytest.mark.parametrize("array", ([1.0, 2, 3], (True, False)))
def test_require_id_array_not_integer(array):
    with pytest.raises(ValidationError):
        require_id_array(array)


def test_require_id_array_with_bad_id():
    require_id_array([-2, 1, 2, 3], bad_id=-2)
    with pytest.raises(ValidationError, match="^array must"):
        require_id_array([-1, 1, 2, 3], bad_id=None)


def test_require_id_array_with_name():
    with pytest.raises(ValidationError, match="^foobar must"):
        require_id_array([1.0, 2, 3], name="foobar")


def test_require_id_array_with_shape():
    require_id_array([[1, 2, 3]], shape=("n", 3))
    with pytest.raises(ValidationError, match="^array must"):
        require_id_array([1, 2, 3], shape=("n", 3))


@pytest.mark.parametrize(
    "array",
    (
        [],
        (),
        range(0),
        np.array([], dtype=int),
        np.array([], dtype=bool),
        typed_array("d"),
    ),
    ids=("list", "tuple", "range", "int-array", "bool-array", "float-buffer"),
)
def test_require_id_array_empty(array):
    indices = require_id_array(array)
    assert indices is array
    values = np.arange(3)
    assert values[indices,].shape == (0,)


def test_require_id_array_empty_float_array():
    with pytest.raises(ValidationError, match="^array must be a valid NumPy index"):
        require_id_array(np.array([], dtype=float))


@pytest.mark.parametrize("array", ([[], []], [np.array([]), np.array([])]))
def test_require_id_array_empty_with_shape(array):
    indices = require_id_array(array, shape=(2, 0))
    assert indices is array
    values = np.arange(3)
    assert values[indices,].shape == (2, 0)
    with pytest.raises(ValidationError, match="^array must have shape"):
        require_id_array(array, shape=(0, 2))
