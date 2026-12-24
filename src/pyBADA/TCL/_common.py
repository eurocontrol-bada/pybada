"""Shared helpers and generic vertical trajectory segments for TCL."""

from pyBADA import conversions as conv
from pyBADA import myTypes, trajectorySegments
from pyBADA.flightTrajectory import FlightTrajectory as FT
from pyBADA.myTypes import CalculationType, FlightPhase


def ensure_meteo(meteo: myTypes.Meteo | None) -> myTypes.Meteo:
    """Return provided Meteo or a default ISA/zero-wind Meteo instance."""
    return meteo if meteo is not None else myTypes.Meteo()


def resolve_speed_schedule(
    AC,
    phase: str,
    schedule: myTypes.CASMACHSpeedSchedule | None,
) -> tuple[float, float, float]:
    """Return [V1 (m/s), V2 (m/s), M (-)] using overrides or BADA defaults."""
    sched = schedule or myTypes.CASMACHSpeedSchedule()
    if (
        sched.CASbelowFL100 is not None
        and sched.CASaboveFL100 is not None
        and sched.Mach is not None
    ):
        return (
            conv.kt2ms(sched.CASbelowFL100),
            conv.kt2ms(sched.CASaboveFL100),
            sched.Mach,
        )

    v1_def, v2_def, m_def = AC.flightEnvelope.getSpeedSchedule(phase=phase)
    v1 = (
        conv.kt2ms(sched.CASbelowFL100)
        if sched.CASbelowFL100 is not None
        else v1_def
    )
    v2 = (
        conv.kt2ms(sched.CASaboveFL100)
        if sched.CASaboveFL100 is not None
        else v2_def
    )
    mach = sched.Mach if sched.Mach is not None else m_def
    return v1, v2, mach


def append_and_extract(
    trajectory: FT,
    AC,
    segment_df,
    calculation_type: myTypes.CalculationType,
    final_pressure_altitude: float,
    fields: list[str],
):
    """Append a segment, extract final values, and trim overlap in POINT mode."""
    trajectory.append(AC, segment_df)
    values = trajectory.getFinalValue(AC, fields)
    hp_idx = fields.index("Hp")
    hp_current = values[hp_idx]
    if (
        calculation_type == CalculationType.POINT
        and hp_current != final_pressure_altitude
    ):
        trajectory.removeLines(AC, numberOfLines=1)
    return values


def climbDescentRate(
    AC,
    calculationType: myTypes.CalculationType,
    pressureAltitude: myTypes.PressureAltitude,
    speed: myTypes.Speed,
    mass: float,
    meteo: myTypes.Meteo | None,
    controlTarget: myTypes.ControlTarget,
    speedBrakes: myTypes.SpeedBrakes | None = None,
) -> FT:
    """Calculates the flight trajectory in climb or descent at a specific ROCD."""
    meteo = ensure_meteo(meteo)
    trajectory = FT()

    flightTrajectory = trajectorySegments.constantSpeedROCD(
        AC=AC,
        speedType=speed.speedType,
        v=speed.initSpeed,
        ROCDtarget=controlTarget.ROCDtarget,
        Hp_init=pressureAltitude.initPressureAltitude,
        Hp_final=pressureAltitude.finalPressureAltitude,
        Hp_step=pressureAltitude.stepPressureAltitude,
        m_init=mass,
        wS=meteo.wS,
        deltaTemp=meteo.deltaTemp,
        speedBrakes=speedBrakes,
        calculationType=calculationType,
    )
    trajectory.append(AC, flightTrajectory)
    return trajectory


def climbDescentSlope(
    AC,
    calculationType: myTypes.CalculationType,
    pressureAltitude: myTypes.PressureAltitude,
    speed: myTypes.Speed,
    mass: float,
    meteo: myTypes.Meteo | None,
    controlTarget: myTypes.ControlTarget,
    speedBrakes: myTypes.SpeedBrakes | None = None,
) -> FT:
    """Calculates the flight trajectory in climb or descent at a specific slope."""
    meteo = ensure_meteo(meteo)
    trajectory = FT()

    flightTrajectory = trajectorySegments.constantSpeedSlope(
        AC=AC,
        speedType=speed.speedType,
        v=speed.initSpeed,
        slopetarget=controlTarget.slopetarget,
        Hp_init=pressureAltitude.initPressureAltitude,
        Hp_final=pressureAltitude.finalPressureAltitude,
        Hp_step=pressureAltitude.stepPressureAltitude,
        m_init=mass,
        wS=meteo.wS,
        deltaTemp=meteo.deltaTemp,
        speedBrakes=speedBrakes,
        calculationType=calculationType,
    )
    trajectory.append(AC, flightTrajectory)
    return trajectory


def climbDescentAccelerationDeceleration(
    AC,
    calculationType: myTypes.CalculationType,
    pressureAltitude: myTypes.PressureAltitude,
    flightPhase: myTypes.FlightPhase,
    speed: myTypes.Speed,
    mass: float,
    meteo: myTypes.Meteo | None,
    controlTarget: myTypes.ControlTarget,
    speedBrakes: myTypes.SpeedBrakes | None = None,
) -> FT:
    """Calculates acceleration or deceleration during climb or descent."""
    meteo = ensure_meteo(meteo)
    trajectory = FT()

    if calculationType == CalculationType.POINT:
        stepSpeed = abs(speed.finalSpeed - speed.initSpeed)
    else:
        stepSpeed = speed.stepSpeed

    if flightPhase == FlightPhase.CLIMB:
        phase = "Climb"
    elif flightPhase == FlightPhase.DESCENT:
        phase = "Descent"
    else:
        raise ValueError(f"Unsupported flightPhase: {flightPhase}")

    flightTrajectory = trajectorySegments.accDec(
        AC=AC,
        speedType=speed.speedType,
        v_init=speed.initSpeed,
        v_final=speed.finalSpeed,
        speed_step=stepSpeed,
        phase=phase,
        Hp_init=pressureAltitude.initPressureAltitude,
        m_init=mass,
        deltaTemp=meteo.deltaTemp,
        wS=meteo.wS,
        controlTarget=controlTarget,
        speedBrakes=speedBrakes,
        calculationType=calculationType,
    )
    trajectory.append(AC, flightTrajectory)
    return trajectory
