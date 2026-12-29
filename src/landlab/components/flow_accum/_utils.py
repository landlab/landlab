from collections.abc import Collection
from collections.abc import Mapping
from typing import Any
from typing import TypeAlias
from typing import TypeVar

import numpy as np
from numpy.typing import ArrayLike
from requireit import require_instance
from requireit import require_one_of

from landlab import ModelGrid
from landlab import RasterModelGrid
from landlab.components.depression_finder.lake_mapper import DepressionFinderAndRouter
from landlab.components.flow_director.flow_director import _FlowDirector
from landlab.components.flow_director.flow_director_d8 import FlowDirectorD8
from landlab.components.flow_director.flow_director_dinf import FlowDirectorDINF
from landlab.components.flow_director.flow_director_mfd import FlowDirectorMFD
from landlab.components.flow_director.flow_director_steepest import FlowDirectorSteepest
from landlab.components.lake_fill.lake_fill_barnes import LakeMapperBarnes
from landlab.grid.nodestatus import NodeStatus

_Value = TypeVar("_Value")
_DepressionFinder: TypeAlias = DepressionFinderAndRouter | LakeMapperBarnes

FLOW_DIRECTORS: dict[str, type[_FlowDirector]] = {
    "D4": FlowDirectorSteepest,
    "D8": FlowDirectorD8,
    "DINF": FlowDirectorDINF,
    "FlowDirectorSteepest": FlowDirectorSteepest,
    "FlowDirectorD8": FlowDirectorD8,
    "FlowDirectorMFD": FlowDirectorMFD,
    "FlowDirectorDINF": FlowDirectorDINF,
    "MFD": FlowDirectorMFD,
    "Steepest": FlowDirectorSteepest,
}

FLOW_DIRECTOR_KEYWORDS: set[str] = {"partition_method", "diagonals"}

DEPRESSION_FINDERS: dict[str, type[_DepressionFinder]] = {
    "DepressionFinderAndRouter": DepressionFinderAndRouter,
    "LakeMapperBarnes": LakeMapperBarnes,
}

DEPRESSION_FINDER_KEYWORDS: set[str] = {
    "routing",
    "pits",
    "reroute_flow",
    "surface",
    "method",
    "fill_flat",
    "fill_surface",
    "redirect_flow_steepest_descent",
    "reaccumulate_flow",
    "ignore_overfill",
    "track_lakes",
}


def find_closed_boundary_nodes(grid):
    return np.flatnonzero(grid.status_at_node == NodeStatus.CLOSED)


def select_keywords(
    keywords: Mapping[str, _Value], select: Collection[str]
) -> dict[str, _Value]:
    return {key: keywords[key] for key in set(select) & set(keywords)}


def validate_routing_components(
    flow_director: _FlowDirector,
    depression_finder: _DepressionFinder | None,
) -> None:
    if depression_finder is None:
        return

    if flow_director.grid is not depression_finder.grid:
        raise ValueError("Flow director and depression finder must use the same grid")

    if not isinstance(flow_director, (FlowDirectorSteepest, FlowDirectorD8)):
        raise NotImplementedError(
            f"Depression finding does not support {type(flow_director).__name__}. "
            "Use FlowDirectorSteepest or FlowDirectorD8."
        )

    if not isinstance(flow_director.grid, RasterModelGrid):
        return

    if flow_director.routing_method != depression_finder.routing_method:
        raise ValueError(
            "Flow director and depression finder must use the same routing method"
            f" (got {flow_director.routing_method!r} and"
            f" {depression_finder.routing_method!r}, respectively)"
        )


def select_flow_director(director: str | type[_FlowDirector]) -> type[_FlowDirector]:
    require_instance(director, types=(type, str), name="director")

    if isinstance(director, str):
        require_one_of(director, allowed=set(FLOW_DIRECTORS), name="director")
        return FLOW_DIRECTORS[director]

    if issubclass(director, tuple(FLOW_DIRECTORS.values())):
        return director

    raise ValueError(
        "director must be a supported flow director class or subclass"
        f" (got {director.__name__!r})"
    )


def make_flow_director(
    director: str | _FlowDirector | type[_FlowDirector],
    grid: ModelGrid,
    surface: str | ArrayLike,
    kwds: Mapping[str, Any],
) -> _FlowDirector:
    if isinstance(director, tuple(FLOW_DIRECTORS.values())):
        if grid is not director.grid:
            raise ValueError("director must use the supplied grid")
        if kwds:
            raise ValueError("kwds must be empty when using an existing instance")
        return director

    FlowDirector = select_flow_director(director)
    return FlowDirector(grid, surface, **kwds)


def select_depression_finder(
    finder: str | type[_DepressionFinder],
) -> type[_DepressionFinder]:
    require_instance(finder, types=(type, str), name="finder")

    if isinstance(finder, str):
        require_one_of(finder, allowed=set(DEPRESSION_FINDERS), name="finder")
        return DEPRESSION_FINDERS[finder]

    if issubclass(finder, tuple(DEPRESSION_FINDERS.values())):
        return finder

    raise ValueError(
        "finder must be a supported depression finder class or subclass"
        f" (got {finder.__name__!r})"
    )


def make_depression_finder(
    finder: str | _DepressionFinder | type[_DepressionFinder] | None,
    grid: ModelGrid,
    kwds: Mapping[str, Any],
) -> _DepressionFinder | None:
    if finder is None or isinstance(finder, tuple(DEPRESSION_FINDERS.values())):
        if finder is not None and grid is not finder.grid:
            raise ValueError("finder must use the supplied grid")
        if kwds:
            raise ValueError(
                f"kwds requires a component class or name (got {finder!r})"
            )
        return finder

    DepressionFinder = select_depression_finder(finder)
    return DepressionFinder(grid, **kwds)
