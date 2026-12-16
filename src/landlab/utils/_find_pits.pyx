cimport cython
cimport numpy as cnp
from cython.parallel cimport prange

from landlab.grid.nodestatus import NodeStatus

# https://cython.readthedocs.io/en/stable/src/userguide/fusedtypes.html
ctypedef fused id_t:
    cython.integral
    long long


cdef unsigned char CORE = NodeStatus.CORE
cdef unsigned char FIXED_VALUE = NodeStatus.FIXED_VALUE
cdef unsigned char CLOSED = NodeStatus.CLOSED


@cython.boundscheck(False)
@cython.wraparound(False)
@cython.nonecheck(False)
def find_pits_generic(
    const cython.floating[::1] z,
    const unsigned char[::1] status,
    const id_t[:, ::1] neighbors,
    cnp.npy_bool[::1] is_pit,
):
    """Write the pit mask for a grid with explicit neighbor IDs.

    Each row of `neighbors` lists the nodes adjacent to one node.
    Missing neighbors are identified with -1.
    """
    cdef Py_ssize_t n_nodes = z.shape[0]
    cdef Py_ssize_t n_neighbors = neighbors.shape[1]
    cdef Py_ssize_t node
    cdef Py_ssize_t neighbor
    cdef Py_ssize_t col
    cdef double z0

    with nogil:
        for node in prange(n_nodes, schedule="static"):
            if status[node] != CORE:
                is_pit[node] = False
                continue

            z0 = z[node]

            for col in range(n_neighbors):
                neighbor = neighbors[node, col]

                if neighbor == -1:
                    continue

                if _drains_to(z0, z[neighbor], status[neighbor]):
                    is_pit[node] = False
                    break
            else:
                is_pit[node] = True


@cython.boundscheck(False)
@cython.wraparound(False)
@cython.nonecheck(False)
def find_pits_raster(
    const cython.floating[::1] z,
    const unsigned char[::1] status,
    cnp.npy_bool[::1] is_pit,
    Py_ssize_t n_cols,
    bint diagonals=False,
):
    """Write the pit mask for a raster with `n_cols` columns.

    Treat the input arrays as rows of consecutive node IDs. When `diagonals`
    is True, check diagonal neighbors, otherwise just orthogonal neighbors.
    """
    cdef Py_ssize_t n_nodes = z.shape[0]
    cdef Py_ssize_t n_rows = n_nodes // n_cols
    cdef Py_ssize_t row

    with nogil:
        is_pit[:n_cols] = False

        for row in prange(1, n_rows - 1, schedule="static"):
            _find_pits_in_row(z, status, row, n_cols, diagonals, is_pit)

        is_pit[n_nodes - n_cols:] = False


@cython.boundscheck(False)
@cython.wraparound(False)
cdef inline void _find_pits_in_row(
    const cython.floating[::1] z,
    const unsigned char [::1] status,
    const Py_ssize_t row,
    const Py_ssize_t n_cols,
    const bint diagonals,
    cnp.npy_bool[::1] is_pit,
) noexcept nogil:
    cdef Py_ssize_t first_node = row * n_cols
    cdef Py_ssize_t node
    cdef Py_ssize_t east
    cdef Py_ssize_t west
    cdef Py_ssize_t north
    cdef Py_ssize_t south
    cdef Py_ssize_t northeast
    cdef Py_ssize_t northwest
    cdef Py_ssize_t southeast
    cdef Py_ssize_t southwest
    cdef Py_ssize_t col
    cdef double z0

    is_pit[first_node] = False

    for col in range(1, n_cols - 1):
        node = first_node + col

        if status[node] != CORE:
            is_pit[node] = False
            continue

        east = node + 1
        west = node - 1
        north = node + n_cols
        south = node - n_cols

        z0 = z[node]
        if (
            _drains_to(z0, z[east], status[east])
            or _drains_to(z0, z[west], status[west])
            or _drains_to(z0, z[north], status[north])
            or _drains_to(z0, z[south], status[south])
        ):
            is_pit[node] = False
            continue

        if diagonals:
            northeast = north + 1
            northwest = north - 1
            southeast = south + 1
            southwest = south - 1

            if (
                _drains_to(z0, z[northeast], status[northeast])
                or _drains_to(z0, z[northwest], status[northwest])
                or _drains_to(z0, z[southeast], status[southeast])
                or _drains_to(z0, z[southwest], status[southwest])
            ):
                is_pit[node] = False
                continue

        is_pit[node] = True

    is_pit[first_node + n_cols - 1] = False


cdef inline bint _drains_to(
    const double z,
    const double z_neighbor,
    const unsigned char status_neighbor,
) noexcept nogil:
    if status_neighbor == CORE:
        return z_neighbor < z

    if status_neighbor == FIXED_VALUE:
        return z_neighbor <= z

    return False
