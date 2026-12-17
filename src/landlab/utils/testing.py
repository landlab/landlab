from collections.abc import Iterable
from collections.abc import Iterator
from contextlib import contextmanager

from landlab.field.graph_field import GraphFields


@contextmanager
def assert_field_references(
    grid: GraphFields,
    *,
    at: str | Iterable[str] | None = None,
) -> Iterator[None]:
    """Check that non-scalar fields retain their references.

    Parameters
    ----------
    grid : GraphFields
        Grid whose fields to check.
    at : str or iterable of str, optional
        Field locations to check, such as "node" or ("node", "link").
        By default, check all locations.

    Raises
    ------
    AssertionError
        If a non-scalar field present on entry is missing or refers to a
        different array when the block exits normally.

    Examples
    --------
    >>> from landlab import RasterModelGrid

    >>> grid = RasterModelGrid((4, 5))
    >>> _ = grid.add_ones("height", at="node")
    >>> with assert_field_references(grid, at="node"):
    ...     grid.at_node["height"] += 1
    ...

    >>> with assert_field_references(grid, at="node"):
    ...     grid.at_node["height"][:] = 0.0
    ...

    >>> grid.at_grid["foo"] = 0.0
    >>> with assert_field_references(grid):
    ...     grid.at_grid["foo"] = 1.0
    ...

    Replacing an array with a copy fails the check even if the values
    are unchanged.

    >>> with assert_field_references(grid):
    ...     grid.at_node["height"] = grid.at_node["height"].copy()
    ...
    Traceback (most recent call last):
        ...
    AssertionError: field references changed: at_node['height']
    """
    if at is None:
        at = grid.groups
    elif isinstance(at, str):
        at = [at]

    before = {(group, name): grid[group][name] for group in at for name in grid[group]}

    yield

    changed = []
    for (group, name), array in before.items():
        try:
            current = grid[group][name]
        except KeyError:
            current = None
        if array.ndim > 0 and current is not array:
            changed.append(f"at_{group}[{name!r}]")

    if changed:
        raise AssertionError("field references changed: " + ", ".join(sorted(changed)))
