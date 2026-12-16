from numpy.typing import NDArray
from requireit import require_array

from landlab.core.component_utils import FieldLike
from landlab.core.component_utils import resolve_field
from landlab.core.component_utils import validate_field
from landlab.grid.base import ModelGrid
from landlab.grid.raster import RasterModelGrid
from landlab.utils._find_pits import find_pits_generic
from landlab.utils._find_pits import find_pits_raster


def find_pits(
    grid: ModelGrid,
    z: FieldLike,
    *,
    diagonals: bool = False,
    out: NDArray | None = None,
) -> NDArray:
    """Identify pits in a node elevation field.

    A core node is a pit if no neighboring core node is lower and no
    neighboring fixed-value boundary node is at or below its elevation.
    Raster perimeter nodes are always excluded from the set of pits.

    Parameters
    ----------
    grid : ModelGrid
        Grid on which to identify pits.
    z : field_like
        Name of a node field or an array of elevations.
    diagonals : bool, optional
        On a raster, check the four orthogonal neighbors (D4) by default.
        If True, also check the four diagonal neighbors (D8). Non-raster
        grids use neighbors connected by links and ignore this option.
    out : ndarray of bool, optional
        Array in which to store the result. If omitted, allocate a new array.

    Returns
    -------
    ndarray of bool
        One value per node, True where the node is a pit. If supplied,
        `out` is overwritten and returned.

    Examples
    --------
    The center node has a lower neighbor only along a diagonal.

    >>> from landlab import RasterModelGrid
    >>> from landlab.utils.find_pits import find_pits
    >>> grid = RasterModelGrid((3, 3))
    >>> z = [
    ...     *[0.0, 1.0, 1.0],
    ...     *[1.0, 0.5, 1.0],
    ...     *[1.0, 1.0, 1.0],
    ... ]
    >>> grid.at_node["topographic__elevation"] = z
    >>> pits = find_pits(grid, "topographic__elevation")
    >>> pits.reshape(grid.shape).astype(int)
    array([[0, 0, 0],
           [0, 1, 0],
           [0, 0, 0]])
    >>> find_pits(grid, z, diagonals=True, out=pits) is pits
    True
    >>> pits.reshape(grid.shape).astype(int)
    array([[0, 0, 0],
           [0, 0, 0],
           [0, 0, 0]])
    """
    z = validate_field(z, grid=grid, at="node")
    z_array = resolve_field(z, grid=grid, at="node")

    if out is None:
        out = grid.empty(at="node", dtype=bool)

    is_pit = require_array(
        out,
        shape=(grid.number_of_nodes,),
        dtype=bool,
        writable=True,
        contiguous=True,
        name="out",
    )

    require_array(z_array, contiguous=True, name="z")
    require_array(grid.status_at_node, contiguous=True, name="grid.status_at_node")

    if isinstance(grid, RasterModelGrid):
        find_pits_raster(z_array, grid.status_at_node, is_pit, grid.shape[1], diagonals)
    else:
        require_array(
            grid.adjacent_nodes_at_node,
            contiguous=True,
            name="grid.adjacent_nodes_at_node",
        )
        find_pits_generic(
            z_array, grid.status_at_node, grid.adjacent_nodes_at_node, is_pit
        )

    return is_pit
