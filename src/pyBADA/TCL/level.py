"""Level flight (cruise) trajectory computations for aircraft and helicopters."""

import numpy as np

from pyBADA import atmosphere as atm
from pyBADA import conversions as conv
from pyBADA import myTypes, trajectorySegments
from pyBADA.flightTrajectory import FlightTrajectory as FT
from pyBADA.myTypes import (
    CalculationType,
    CruiseSpeedType,
    CruiseType,
    IntegrationType,
    SpeedType,
)

from ._common import ensure_meteo


def _run_level_constant_speed(
    AC,
    calculationType: myTypes.CalculationType,
    pressureAltitude: myTypes.PressureAltitude,
    speedType,
    cruiseSpeed: float,
    mass: float,
    meteo: myTypes.Meteo,
    integrationType: myTypes.IntegrationType,
    cruiseLength: float,
    stepSize: float,
    stepClimb: bool = False,
) -> FT:
    """Execute POINT sweep or INTEGRATED constant-speed level flight."""
    trajectory = FT()

    if calculationType == CalculationType.POINT:
        hp_range = np.arange(
            pressureAltitude.initPressureAltitude,
            pressureAltitude.finalPressureAltitude,
            pressureAltitude.stepPressureAltitude,
        )
        hp_range = np.append(hp_range, pressureAltitude.finalPressureAltitude)

        for Hp in hp_range:
            seg = trajectorySegments.constantSpeedLevel(
                AC=AC,
                lengthType=IntegrationType.DISTANCE,
                length=1,
                speedType=speedType,
                v=cruiseSpeed,
                Hp_init=Hp,
                m_init=mass,
                wS=meteo.wS,
                deltaTemp=meteo.deltaTemp,
                calculationType=calculationType,
            )
            trajectory.append(AC, seg)
            trajectory.removeLines(AC=AC, numberOfLines=1)

    elif calculationType == CalculationType.INTEGRATED:
        seg = trajectorySegments.constantSpeedLevel(
            AC=AC,
            lengthType=integrationType,
            length=cruiseLength,
            speedType=speedType,
            v=cruiseSpeed,
            Hp_init=pressureAltitude.initPressureAltitude,
            maxRFL=pressureAltitude.finalPressureAltitude,
            HpStep=pressureAltitude.stepPressureAltitude,
            m_init=mass,
            wS=meteo.wS,
            deltaTemp=meteo.deltaTemp,
            calculationType=calculationType,
            step_length=stepSize,
            stepClimb=stepClimb,
        )
        trajectory.append(AC, seg)

    return trajectory


def hpcLevelConstantSpeed(
    AC,
    calculationType: myTypes.CalculationType,
    pressureAltitude: myTypes.PressureAltitude,
    speed: myTypes.Speed,
    mass: float,
    meteo: myTypes.Meteo | None,
    integrationType: myTypes.IntegrationType,
    cruiseLength: float,
    stepSize: float,
) -> FT:
    """Calculates a level flight trajectory at constant speed for helicopters."""
    meteo = ensure_meteo(meteo)

    if speed.speedType in (
        CruiseSpeedType.MRC,
        CruiseSpeedType.LRC,
        CruiseSpeedType.MEC,
    ):
        speedType = SpeedType.TAS
        cruiseSpeed = AC.OPT.getOPTParam(
            speed.speedType,
            pressureAltitude.initPressureAltitude,
            mass,
            meteo.deltaTemp,
        )
    else:
        speedType = speed.speedType
        cruiseSpeed = speed.initSpeed

    return _run_level_constant_speed(
        AC=AC,
        calculationType=calculationType,
        pressureAltitude=pressureAltitude,
        speedType=speedType,
        cruiseSpeed=cruiseSpeed,
        mass=mass,
        meteo=meteo,
        integrationType=integrationType,
        cruiseLength=cruiseLength,
        stepSize=stepSize,
    )


def apcLevelConstantSpeed(
    AC,
    calculationType: myTypes.CalculationType,
    pressureAltitude: myTypes.PressureAltitude,
    speed: myTypes.Speed,
    mass: float,
    meteo: myTypes.Meteo | None,
    integrationType: myTypes.IntegrationType,
    cruiseLength: float,
    stepSize: float,
    costIndex: float,
    stepClimb: bool,
) -> FT:
    """Calculates a level flight trajectory at constant speed for fixed-wing aircraft."""
    meteo = ensure_meteo(meteo)

    if speed.speedType in (
        CruiseSpeedType.MRC,
        CruiseSpeedType.LRC,
        CruiseSpeedType.MEC,
        CruiseSpeedType.ECON,
    ):
        theta, delta, _ = atm.atmosphereProperties(
            h=conv.ft2m(pressureAltitude.initPressureAltitude),
            deltaTemp=meteo.deltaTemp,
        )
        CW = AC.OPT.CW(mass=mass, delta=delta)
        speedType = SpeedType.M
        if speed.speedType == CruiseSpeedType.ECON:
            CCI = AC.OPT.CCI(theta=theta, delta=delta, cI=costIndex)
            cruiseSpeed = AC.OPT.getOPTParam("ECON", CW, CCI)
        else:
            cruiseSpeed = AC.OPT.getOPTParam(speed.speedType, CW)
    else:
        cruiseSpeed = speed.initSpeed
        speedType = speed.speedType

    return _run_level_constant_speed(
        AC=AC,
        calculationType=calculationType,
        pressureAltitude=pressureAltitude,
        speedType=speedType,
        cruiseSpeed=cruiseSpeed,
        mass=mass,
        meteo=meteo,
        integrationType=integrationType,
        cruiseLength=cruiseLength,
        stepSize=stepSize,
        stepClimb=bool(stepClimb),
    )


def apcLevelAccelerationDeceleration(
    AC,
    calculationType: myTypes.CalculationType,
    pressureAltitude: myTypes.PressureAltitude,
    speed: myTypes.Speed,
    mass: float,
    meteo: myTypes.Meteo | None,
    controlTarget: myTypes.ControlTarget | None = None,
    speedBrakes: myTypes.SpeedBrakes | None = None,
) -> FT:
    """Calculates a level flight acceleration/deceleration segment for aircraft."""
    meteo = ensure_meteo(meteo)
    trajectory = FT()

    seg = trajectorySegments.accDec(
        AC=AC,
        speedType=speed.speedType,
        v_init=speed.initSpeed,
        v_final=speed.finalSpeed,
        speed_step=speed.stepSpeed,
        phase="Cruise",
        Hp_init=pressureAltitude.initPressureAltitude,
        m_init=mass,
        deltaTemp=meteo.deltaTemp,
        wS=meteo.wS,
        controlTarget=controlTarget,
        calculationType=calculationType,
        speedBrakes=speedBrakes,
    )
    trajectory.append(AC, seg)
    return trajectory


def hpcLevelAccelerationDeceleration(
    AC,
    calculationType: myTypes.CalculationType,
    pressureAltitude: myTypes.PressureAltitude,
    speed: myTypes.Speed,
    mass: float,
    meteo: myTypes.Meteo | None,
    controlTarget: myTypes.ControlTarget | None = None,
) -> FT:
    """Calculates a level flight acceleration/deceleration segment for helicopters."""
    return apcLevelAccelerationDeceleration(
        AC=AC,
        calculationType=calculationType,
        pressureAltitude=pressureAltitude,
        speed=speed,
        mass=mass,
        meteo=meteo,
        controlTarget=controlTarget,
        speedBrakes=None,
    )


def hpcLevelCalculation(
    cruiseType: myTypes.CruiseType,
    AC,
    calculationType: myTypes.CalculationType,
    pressureAltitude: myTypes.PressureAltitude,
    speed: myTypes.Speed,
    mass: float,
    meteo: myTypes.Meteo | None = None,
    controlTarget: myTypes.ControlTarget | None = None,
    integrationType: myTypes.IntegrationType | None = None,
    cruiseLength: float | None = None,
    stepSize: float | None = None,
) -> FT:
    """Dispatches helicopter level flight trajectory calculation."""
    match cruiseType:
        case CruiseType.CONSTANTSPEED:
            return hpcLevelConstantSpeed(
                AC=AC,
                calculationType=calculationType,
                pressureAltitude=pressureAltitude,
                speed=speed,
                mass=mass,
                meteo=meteo,
                integrationType=integrationType,
                cruiseLength=cruiseLength,
                stepSize=stepSize,
            )
        case CruiseType.ACCELERATION:
            return hpcLevelAccelerationDeceleration(
                AC=AC,
                calculationType=calculationType,
                pressureAltitude=pressureAltitude,
                speed=speed,
                mass=mass,
                meteo=meteo,
                controlTarget=controlTarget,
            )
    return FT()


def apcLevelCalculation(
    cruiseType: myTypes.CruiseType,
    AC,
    calculationType: myTypes.CalculationType,
    pressureAltitude: myTypes.PressureAltitude,
    speed: myTypes.Speed,
    mass: float,
    meteo: myTypes.Meteo | None = None,
    controlTarget: myTypes.ControlTarget | None = None,
    integrationType: myTypes.IntegrationType | None = None,
    cruiseLength: float | None = None,
    stepSize: float | None = None,
    stepClimb: bool | None = None,
    speedBrakes: myTypes.SpeedBrakes | None = None,
    costIndex: float | None = None,
) -> FT:
    """Dispatches fixed-wing aircraft level flight trajectory calculation."""
    match cruiseType:
        case CruiseType.CONSTANTSPEED:
            return apcLevelConstantSpeed(
                AC=AC,
                calculationType=calculationType,
                pressureAltitude=pressureAltitude,
                speed=speed,
                mass=mass,
                meteo=meteo,
                integrationType=integrationType,
                cruiseLength=cruiseLength,
                stepSize=stepSize,
                costIndex=costIndex,
                stepClimb=stepClimb,
            )
        case CruiseType.ACCELERATION:
            return apcLevelAccelerationDeceleration(
                AC=AC,
                calculationType=calculationType,
                pressureAltitude=pressureAltitude,
                speed=speed,
                mass=mass,
                meteo=meteo,
                controlTarget=controlTarget,
                speedBrakes=speedBrakes,
            )
    return FT()
