"""Trajectory segment calculations for flight trajectory construction."""

from ._common import target
from .acc_dec import accDec, accDec_time
from .level import constantSpeedLevel
from .rating import constantSpeedRating, constantSpeedRating_time
from .rocd import constantSpeedROCD, constantSpeedROCD_time
from .slope import constantSpeedSlope, constantSpeedSlope_time

__all__ = [
    "target",
    "constantSpeedLevel",
    "constantSpeedROCD",
    "constantSpeedROCD_time",
    "constantSpeedSlope",
    "constantSpeedSlope_time",
    "constantSpeedRating",
    "constantSpeedRating_time",
    "accDec",
    "accDec_time",
]
