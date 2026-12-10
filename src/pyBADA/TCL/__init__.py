"""Trajectory Computation Light (TCL) subpackage for BADA3/BADA4/BADAH/BADAE."""

from ._common import (
    climbDescentAccelerationDeceleration,
    climbDescentRate,
    climbDescentSlope,
)
from .climb import (
    apcClimbCalculation,
    apcClimbCasMach,
    hpcClimbARPM,
    hpcClimbCalculation,
)
from .descent import (
    apcDescentCalculation,
    apcDescentCasMach,
    apcDescentEmergency,
    hpcDescentARPM,
    hpcDescentCalculation,
    hpcDescentEmergency,
)
from .envelope import apcFlightEnvelope, flightEnvelope, hpcFlightEnvelope
from .level import (
    apcLevelAccelerationDeceleration,
    apcLevelCalculation,
    apcLevelConstantSpeed,
    hpcLevelAccelerationDeceleration,
    hpcLevelCalculation,
    hpcLevelConstantSpeed,
)

__all__ = [
    "climbDescentRate",
    "climbDescentSlope",
    "climbDescentAccelerationDeceleration",
    "apcDescentEmergency",
    "hpcDescentEmergency",
    "apcClimbCasMach",
    "apcDescentCasMach",
    "hpcClimbARPM",
    "hpcDescentARPM",
    "apcClimbCalculation",
    "hpcClimbCalculation",
    "hpcDescentCalculation",
    "apcDescentCalculation",
    "hpcLevelConstantSpeed",
    "apcLevelConstantSpeed",
    "apcLevelAccelerationDeceleration",
    "hpcLevelAccelerationDeceleration",
    "hpcLevelCalculation",
    "apcLevelCalculation",
    "apcFlightEnvelope",
    "hpcFlightEnvelope",
    "flightEnvelope",
]
