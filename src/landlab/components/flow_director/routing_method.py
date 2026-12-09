from enum import StrEnum


class RoutingMethod(StrEnum):
    MFD = "MFD"
    STEEPEST = "STEEPEST"


class RasterRoutingMethod(StrEnum):
    D4 = "D4"
    D8 = "D8"
    DINF = "DINF"
