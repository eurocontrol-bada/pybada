"""Climb trajectory computations for fixed-wing aircraft and helicopters."""

import numpy as np

from pyBADA import atmosphere as atm
from pyBADA import constants as const
from pyBADA import conversions as conv
from pyBADA import myTypes, trajectorySegments
from pyBADA.flightTrajectory import FlightTrajectory as FT
from pyBADA.myTypes import (
    AccelerationLevelKind,
    CalculationType,
    ClimbType,
    ControlTarget,
    DepartureProfileType,
    FlightPhase,
    HClimbType,
    SpeedType,
    TakeOffProcedureBADA,
    TakeOffProcedureNADP1,
    TakeOffProcedureNADP2,
)

from ._common import (
    append_and_extract,
    climbDescentAccelerationDeceleration,
    climbDescentRate,
    ensure_meteo,
    resolve_speed_schedule,
)

_MAX_CONVERGENCE_ITER = 20


def _compute_climb_cas(
    AC,
    hp_ft: float,
    mass: float,
    theta: float,
    delta: float,
    delta_temp: float,
    speed_schedule: list[float],
    take_off_procedure: myTypes.TakeOffProcedure,
) -> float:
    """Evaluate ARPM climb CAS [kt] for the configured takeoff procedure."""
    kwargs = {
        "h": conv.ft2m(hp_ft),
        "mass": mass,
        "theta": theta,
        "delta": delta,
        "deltaTemp": delta_temp,
        "speedSchedule_default": speed_schedule,
        "applyLimits": True,
    }

    match take_off_procedure:
        case TakeOffProcedureBADA():
            pass
        case TakeOffProcedureNADP1(NADP1Threshold=threshold):
            kwargs["procedure"] = take_off_procedure.type
            if threshold is not None and threshold != 0.0:
                kwargs["NADP1_ALT"] = threshold
        case TakeOffProcedureNADP2(
            NADP2Threshold1=threshold1, NADP2Threshold2=threshold2
        ):
            kwargs["procedure"] = take_off_procedure.type
            if (
                threshold1 is not None
                and threshold2 is not None
                and threshold1 != 0.0
                and threshold2 != 0.0
            ):
                kwargs["NADP2_ALT"] = [threshold1, threshold2]

    return conv.ms2kt(AC.ARPM.climbSpeed(**kwargs)[0])


def apcClimbCasMach(
    AC,
    calculationType: myTypes.CalculationType,
    pressureAltitude: myTypes.PressureAltitude,
    speed: myTypes.Speed,
    mass: float,
    meteo: myTypes.Meteo | None,
    takeOffProcedure: myTypes.TakeOffProcedure,
    controlTarget: myTypes.ControlTarget | None = None,
    departureProfile: myTypes.DepartureProfile | None = None,
    speedBrakes: myTypes.SpeedBrakes | None = None,
    casMachSpeedSchedule: myTypes.CASMACHSpeedSchedule | None = None,
    reducedPower: bool = False,
) -> FT:
    """Calculates a complete climb trajectory using a CAS/Mach speed schedule."""
    meteo = ensure_meteo(meteo)
    controlTarget = controlTarget or myTypes.ControlTarget()
    departureProfile = departureProfile or myTypes.DepartureProfile()

    trajectory = FT()
    massCurrent = mass
    config_current = None
    stepPressureAltitude = pressureAltitude.stepPressureAltitude
    final_alt = pressureAltitude.finalPressureAltitude

    if speed.accelerationLevelKind == AccelerationLevelKind.AT:
        controlTarget = ControlTarget(
            ESFtarget=0.0,
            ROCDtarget=None,
            slopetarget=None,
            acctarget=None,
        )

    Vcl1, Vcl2, Mcl = resolve_speed_schedule(AC, "Climb", casMachSpeedSchedule)
    speedSchedule = [Vcl1, Vcl2, Mcl]

    crossoverAltitude = conv.m2ft(atm.crossOver(Vcl2, Mcl))
    tropopauseAltitude = conv.m2ft(const.h_11)
    specialAltitudes = [crossoverAltitude, tropopauseAltitude]

    is_nadp = (
        departureProfile.departureProfileType
        != DepartureProfileType.constCASbelow100
        and isinstance(
            takeOffProcedure, (TakeOffProcedureNADP1, TakeOffProcedureNADP2)
        )
    )
    configChangesGPFAltitudes = (
        [400, 2000] if (AC.BADAFamily.BADA3 and not is_nadp) else []
    )
    to_config_ceiling = None

    if (
        departureProfile.departureProfileType
        == DepartureProfileType.constCASbelow100
    ):
        procedureAltitudeList = [10000]
    else:
        match takeOffProcedure:
            case TakeOffProcedureBADA():
                if AC.engineType == "JET":
                    procedureAltitudeList = [
                        1500,
                        3000,
                        4000,
                        5000,
                        6000,
                        10000,
                    ]
                elif AC.engineType in ("TURBOPROP", "PISTON", "ELECTRIC"):
                    procedureAltitudeList = [500, 1000, 1500, 10000]
                else:
                    procedureAltitudeList = []
            case TakeOffProcedureNADP1(NADP1Threshold=threshold):
                to_config_ceiling = threshold
                procedureAltitudeList = (
                    [threshold, 10000] if threshold is not None else [10000]
                )
            case TakeOffProcedureNADP2(
                NADP2Threshold1=threshold1, NADP2Threshold2=threshold2
            ):
                to_config_ceiling = threshold1
                procedureAltitudeList = [
                    t for t in (threshold1, threshold2) if t is not None
                ] + [10000]

    altitudeClimbThresholdList = np.sort(
        np.unique(
            np.concatenate(
                (
                    procedureAltitudeList,
                    configChangesGPFAltitudes,
                    specialAltitudes,
                    [final_alt],
                )
            )
        )
    )
    altitudeClimbThresholdList = altitudeClimbThresholdList[
        (altitudeClimbThresholdList >= pressureAltitude.initPressureAltitude)
        & (altitudeClimbThresholdList <= final_alt)
    ]

    Hp_current = pressureAltitude.initPressureAltitude
    CAS_current = None
    M_current = Mcl

    if Hp_current < crossoverAltitude:
        if (
            departureProfile.departureProfileType
            == DepartureProfileType.constCASbelow100
        ):
            CAS_current = conv.ms2kt(Vcl1)
        else:
            theta, delta, _ = atm.atmosphereProperties(
                h=conv.ft2m(Hp_current), deltaTemp=meteo.deltaTemp
            )
            CAS_current = _compute_climb_cas(
                AC,
                Hp_current,
                massCurrent,
                theta,
                delta,
                meteo.deltaTemp,
                speedSchedule,
                takeOffProcedure,
            )

    for Hp_next in altitudeClimbThresholdList:
        theta, delta, _ = atm.atmosphereProperties(
            h=conv.ft2m(Hp_next), deltaTemp=meteo.deltaTemp
        )

        if (
            departureProfile.departureProfileType
            == DepartureProfileType.constCASbelow100
            and Hp_next <= 10000
        ):
            CAS_final = CAS_current
        else:
            CAS_final = _compute_climb_cas(
                AC,
                Hp_next,
                massCurrent,
                theta,
                delta,
                meteo.deltaTemp,
                speedSchedule,
                takeOffProcedure,
            )

        seg_config = (
            "TO"
            if (
                AC.BADAFamily.BADA3
                and to_config_ceiling is not None
                and Hp_next <= to_config_ceiling
            )
            else None
        )

        if Hp_next < crossoverAltitude:
            if speed.accelerationLevelKind == AccelerationLevelKind.AT:
                seg = trajectorySegments.constantSpeedRating(
                    AC=AC,
                    speedType=SpeedType.CAS,
                    v=CAS_current,
                    Hp_init=Hp_current,
                    Hp_final=Hp_next,
                    Hp_step=stepPressureAltitude,
                    m_init=massCurrent,
                    wS=meteo.wS,
                    deltaTemp=meteo.deltaTemp,
                    reducedPower=reducedPower,
                    speedBrakes=speedBrakes,
                    calculationType=calculationType,
                    config=seg_config,
                )
                CAS_current, Hp_current, massCurrent, config_current = (
                    append_and_extract(
                        trajectory,
                        AC,
                        seg,
                        calculationType,
                        final_alt,
                        ["CAS", "Hp", "mass", "config"],
                    )
                )
                if Hp_current < Hp_next:
                    break
                if abs(CAS_current - CAS_final) > 0.3:
                    seg = trajectorySegments.accDec(
                        AC=AC,
                        speedType=SpeedType.CAS,
                        v_init=CAS_current,
                        v_final=CAS_final,
                        speed_step=speed.stepSpeed,
                        Hp_init=Hp_current,
                        controlTarget=controlTarget,
                        phase="Cruise",
                        config=config_current,
                        m_init=massCurrent,
                        wS=meteo.wS,
                        deltaTemp=meteo.deltaTemp,
                        speedBrakes=speedBrakes,
                        calculationType=calculationType,
                    )
                    CAS_current, Hp_current, massCurrent, config_current = (
                        append_and_extract(
                            trajectory,
                            AC,
                            seg,
                            calculationType,
                            final_alt,
                            ["CAS", "Hp", "mass", "config"],
                        )
                    )

            elif speed.accelerationLevelKind == AccelerationLevelKind.BEFORE:
                if abs(CAS_current - CAS_final) > 0.3:
                    Hp_final = Hp_current
                    diff = Hp_next - Hp_current
                    for _ in range(_MAX_CONVERGENCE_ITER):
                        if abs(diff) <= 1:
                            break
                        traj = FT()
                        seg = trajectorySegments.accDec(
                            AC=AC,
                            speedType=SpeedType.CAS,
                            v_init=CAS_current,
                            v_final=CAS_final,
                            speed_step=speed.stepSpeed,
                            Hp_init=Hp_final,
                            controlTarget=controlTarget,
                            phase="Climb",
                            config=config_current,
                            m_init=massCurrent,
                            wS=meteo.wS,
                            deltaTemp=meteo.deltaTemp,
                            speedBrakes=speedBrakes,
                            calculationType=calculationType,
                            suppressWarnings=True,
                        )
                        traj.append(AC, seg)
                        _, Hp_end = traj.getFinalValue(AC, ["CAS", "Hp"])
                        if Hp_end is None:
                            Hp_final = Hp_next
                            break
                        diff = Hp_next - Hp_end
                        Hp_final += diff
                    Hp_final = max(Hp_current, min(Hp_final, Hp_next))
                else:
                    Hp_final = Hp_next

                if Hp_final > Hp_current:
                    seg = trajectorySegments.constantSpeedRating(
                        AC=AC,
                        speedType=SpeedType.CAS,
                        v=CAS_current,
                        Hp_init=Hp_current,
                        Hp_final=Hp_final,
                        Hp_step=stepPressureAltitude,
                        m_init=massCurrent,
                        wS=meteo.wS,
                        deltaTemp=meteo.deltaTemp,
                        reducedPower=reducedPower,
                        speedBrakes=speedBrakes,
                        calculationType=calculationType,
                        config=seg_config,
                    )
                    CAS_current, Hp_current, massCurrent, config_current = (
                        append_and_extract(
                            trajectory,
                            AC,
                            seg,
                            calculationType,
                            final_alt,
                            ["CAS", "Hp", "mass", "config"],
                        )
                    )
                    if Hp_current < Hp_final:
                        break

                if abs(CAS_current - CAS_final) > 0.3:
                    seg = trajectorySegments.accDec(
                        AC=AC,
                        speedType=SpeedType.CAS,
                        v_init=CAS_current,
                        v_final=CAS_final,
                        speed_step=speed.stepSpeed,
                        Hp_init=Hp_current,
                        controlTarget=controlTarget,
                        phase="Climb",
                        config=config_current,
                        m_init=massCurrent,
                        wS=meteo.wS,
                        deltaTemp=meteo.deltaTemp,
                        speedBrakes=speedBrakes,
                        calculationType=calculationType,
                    )
                    trajectory.append(AC, seg)
                    CAS_current, Hp_current, massCurrent, config_current = (
                        trajectory.getFinalValue(
                            AC, ["CAS", "Hp", "mass", "config"]
                        )
                    )
                    if abs(Hp_current - Hp_next) < 1:
                        trajectory.overwriteLastValue(AC, "Hp", Hp_next)
                        Hp_current = Hp_next
                    if (
                        calculationType == CalculationType.POINT
                        and Hp_current != final_alt
                    ):
                        trajectory.removeLines(AC, numberOfLines=1)

            elif speed.accelerationLevelKind == AccelerationLevelKind.AFTER:
                seg = trajectorySegments.constantSpeedRating(
                    AC=AC,
                    speedType=SpeedType.CAS,
                    v=CAS_current,
                    Hp_init=Hp_current,
                    Hp_final=Hp_next,
                    Hp_step=stepPressureAltitude,
                    m_init=massCurrent,
                    wS=meteo.wS,
                    deltaTemp=meteo.deltaTemp,
                    reducedPower=reducedPower,
                    speedBrakes=speedBrakes,
                    calculationType=calculationType,
                    config=seg_config,
                )
                CAS_current, Hp_current, massCurrent, config_current = (
                    append_and_extract(
                        trajectory,
                        AC,
                        seg,
                        calculationType,
                        final_alt,
                        ["CAS", "Hp", "mass", "config"],
                    )
                )
                if Hp_current < Hp_next:
                    break
                if abs(CAS_current - CAS_final) > 0.3:
                    seg = trajectorySegments.accDec(
                        AC=AC,
                        speedType=SpeedType.CAS,
                        v_init=CAS_current,
                        v_final=CAS_final,
                        speed_step=speed.stepSpeed,
                        Hp_init=Hp_current,
                        controlTarget=controlTarget,
                        phase="Climb",
                        config=config_current,
                        m_init=massCurrent,
                        wS=meteo.wS,
                        deltaTemp=meteo.deltaTemp,
                        speedBrakes=speedBrakes,
                        calculationType=calculationType,
                    )
                    CAS_current, Hp_current, massCurrent, config_current = (
                        append_and_extract(
                            trajectory,
                            AC,
                            seg,
                            calculationType,
                            final_alt,
                            ["CAS", "Hp", "mass", "config"],
                        )
                    )

        elif Hp_next == crossoverAltitude:
            seg = trajectorySegments.constantSpeedRating(
                AC=AC,
                speedType=SpeedType.CAS,
                v=CAS_current,
                Hp_init=Hp_current,
                Hp_final=Hp_next,
                Hp_step=stepPressureAltitude,
                m_init=massCurrent,
                wS=meteo.wS,
                deltaTemp=meteo.deltaTemp,
                reducedPower=reducedPower,
                speedBrakes=speedBrakes,
                calculationType=calculationType,
            )
            (
                CAS_current,
                Hp_current,
                massCurrent,
                M_current,
                config_current,
            ) = append_and_extract(
                trajectory,
                AC,
                seg,
                calculationType,
                final_alt,
                ["CAS", "Hp", "mass", "M", "config"],
            )
            if Hp_current < Hp_next:
                break
        else:
            seg = trajectorySegments.constantSpeedRating(
                AC=AC,
                speedType=SpeedType.M,
                v=M_current,
                Hp_init=Hp_current,
                Hp_final=Hp_next,
                Hp_step=stepPressureAltitude,
                m_init=massCurrent,
                wS=meteo.wS,
                deltaTemp=meteo.deltaTemp,
                reducedPower=reducedPower,
                speedBrakes=speedBrakes,
                calculationType=calculationType,
            )
            CAS_current, Hp_current, massCurrent, config_current = (
                append_and_extract(
                    trajectory,
                    AC,
                    seg,
                    calculationType,
                    final_alt,
                    ["CAS", "Hp", "mass", "config"],
                )
            )
            if Hp_current < Hp_next:
                break

    return trajectory


def hpcClimbARPM(
    AC,
    calculationType: myTypes.CalculationType,
    pressureAltitude: myTypes.PressureAltitude,
    speed: myTypes.Speed,
    mass: float,
    meteo: myTypes.Meteo | None,
    controlTarget: myTypes.ControlTarget | None,
    rating: myTypes.HRating,
) -> FT:
    """Calculates a helicopter climb trajectory using the ARPM model."""
    meteo = ensure_meteo(meteo)
    trajectory = FT()

    mass_current = mass
    Hp_current = pressureAltitude.initPressureAltitude
    final_alt = pressureAltitude.finalPressureAltitude

    altitudeClimbThresholdList = [final_alt]
    if 5 > Hp_current and 5 < final_alt:
        altitudeClimbThresholdList.extend(
            [5, Hp_current + pressureAltitude.stepPressureAltitude]
        )
        altitudeClimbThresholdList.sort()

    _, _, _, tas, ROCD, _, _ = AC.ARPM.ARPMProcedure(
        phase="Climb",
        h=conv.ft2m(Hp_current),
        deltaTemp=meteo.deltaTemp,
        mass=mass_current,
        rating=rating,
    )
    TAS_current = conv.ms2kt(tas)
    ROCD_current = conv.m2ft(ROCD) * 60.0

    for Hp_next in altitudeClimbThresholdList:
        if Hp_next == 5:
            seg = trajectorySegments.constantSpeedROCD(
                AC=AC,
                speedType="TAS",
                v=TAS_current,
                ROCDtarget=ROCD_current,
                Hp_init=Hp_current,
                Hp_final=5,
                Hp_step=pressureAltitude.stepPressureAltitude,
                m_init=mass_current,
                wS=meteo.wS,
                deltaTemp=meteo.deltaTemp,
                calculationType=calculationType,
            )
        else:
            if Hp_current == 5:
                _, _, _, tas, ROCD, _, _ = AC.ARPM.ARPMProcedure(
                    phase="Climb",
                    h=conv.ft2m(Hp_current + 0.1),
                    deltaTemp=meteo.deltaTemp,
                    mass=mass_current,
                    rating=rating,
                )
                TAS_current = conv.ms2kt(tas)
                ROCD_current = conv.m2ft(ROCD) * 60.0

            if rating == "ARPM":
                seg = trajectorySegments.constantSpeedROCD(
                    AC=AC,
                    speedType="TAS",
                    v=TAS_current,
                    ROCDtarget=ROCD_current,
                    Hp_init=Hp_current,
                    Hp_final=Hp_next,
                    Hp_step=pressureAltitude.stepPressureAltitude,
                    m_init=mass_current,
                    wS=meteo.wS,
                    deltaTemp=meteo.deltaTemp,
                    calculationType=calculationType,
                )
            else:
                seg = trajectorySegments.constantSpeedRating(
                    AC=AC,
                    speedType="TAS",
                    v=TAS_current,
                    Hp_init=Hp_current,
                    Hp_final=Hp_next,
                    Hp_step=pressureAltitude.stepPressureAltitude,
                    m_init=mass_current,
                    wS=meteo.wS,
                    deltaTemp=meteo.deltaTemp,
                    calculationType=calculationType,
                    initRating=rating,
                )

        TAS_current, Hp_current, mass_current = append_and_extract(
            trajectory,
            AC,
            seg,
            calculationType,
            final_alt,
            ["TAS", "Hp", "mass"],
        )

        Hp_speed = Hp_current + 0.1 if Hp_current == 5 else Hp_current
        _, _, _, tas, _, _, _ = AC.ARPM.ARPMProcedure(
            phase="Climb",
            h=conv.ft2m(Hp_speed),
            deltaTemp=meteo.deltaTemp,
            mass=mass_current,
            rating=rating,
        )
        TAS_final = conv.ms2kt(tas)

        if abs(TAS_current - TAS_final) > 3:
            seg = trajectorySegments.accDec(
                AC=AC,
                speedType=SpeedType.TAS,
                v_init=TAS_current,
                v_final=TAS_final,
                speed_step=abs(TAS_final - TAS_current),
                Hp_init=Hp_current,
                controlTarget=controlTarget,
                phase="Cruise",
                m_init=mass_current,
                wS=meteo.wS,
                deltaTemp=meteo.deltaTemp,
                calculationType=calculationType,
            )
            TAS_current, Hp_current, mass_current, _ = append_and_extract(
                trajectory,
                AC,
                seg,
                calculationType,
                final_alt,
                ["TAS", "Hp", "mass", "config"],
            )

    return trajectory


def apcClimbCalculation(
    climbType: myTypes.ClimbType,
    AC,
    pressureAltitude: myTypes.PressureAltitude,
    speed: myTypes.Speed,
    mass: float,
    calculationType: myTypes.CalculationType = myTypes.CalculationType.INTEGRATED,
    meteo: myTypes.Meteo | None = None,
    controlTarget: myTypes.ControlTarget | None = None,
    speedBrakes: myTypes.SpeedBrakes | None = None,
    CASMACHProfileConfiguration: (
        myTypes.ClimbCASMACHProfileConfiguration | None
    ) = None,
) -> FT:
    """Dispatches fixed-wing aircraft climb trajectory calculation."""
    match climbType:
        case ClimbType.RATE:
            return climbDescentRate(
                AC=AC,
                calculationType=calculationType,
                pressureAltitude=pressureAltitude,
                speed=speed,
                mass=mass,
                meteo=meteo,
                controlTarget=controlTarget,
                speedBrakes=speedBrakes,
            )
        case ClimbType.ACCELERATION:
            return climbDescentAccelerationDeceleration(
                AC=AC,
                calculationType=calculationType,
                pressureAltitude=pressureAltitude,
                flightPhase=FlightPhase.CLIMB,
                speed=speed,
                mass=mass,
                meteo=meteo,
                controlTarget=controlTarget,
                speedBrakes=speedBrakes,
            )
        case ClimbType.CASMACH:
            cfg = (
                CASMACHProfileConfiguration
                or myTypes.ClimbCASMACHProfileConfiguration()
            )
            return apcClimbCasMach(
                AC=AC,
                calculationType=calculationType,
                pressureAltitude=pressureAltitude,
                speed=speed,
                mass=mass,
                meteo=meteo,
                controlTarget=controlTarget,
                speedBrakes=speedBrakes,
                casMachSpeedSchedule=cfg.casMachSpeedSchedule,
                takeOffProcedure=cfg.takeOffProcedure,
                departureProfile=cfg.departureProfile,
                reducedPower=cfg.reducedPower,
            )
    return FT()


def hpcClimbCalculation(
    climbType: myTypes.HClimbType,
    AC,
    calculationType: myTypes.CalculationType,
    pressureAltitude: myTypes.PressureAltitude,
    speed: myTypes.Speed,
    mass: float,
    meteo: myTypes.Meteo | None = None,
    controlTarget: myTypes.ControlTarget | None = None,
    hClimbRatingConfiguration: myTypes.HClimbRatingConfiguration | None = None,
) -> FT:
    """Dispatches helicopter climb trajectory calculation."""
    match climbType:
        case HClimbType.RATE:
            return climbDescentRate(
                AC=AC,
                calculationType=calculationType,
                pressureAltitude=pressureAltitude,
                speed=speed,
                mass=mass,
                meteo=meteo,
                controlTarget=controlTarget,
            )
        case HClimbType.ACCELERATION:
            return climbDescentAccelerationDeceleration(
                AC=AC,
                calculationType=calculationType,
                pressureAltitude=pressureAltitude,
                flightPhase=FlightPhase.CLIMB,
                speed=speed,
                mass=mass,
                meteo=meteo,
                controlTarget=controlTarget,
            )
        case HClimbType.ARPM:
            return hpcClimbARPM(
                AC=AC,
                calculationType=calculationType,
                pressureAltitude=pressureAltitude,
                speed=speed,
                mass=mass,
                meteo=meteo,
                controlTarget=controlTarget,
                rating=hClimbRatingConfiguration.rating,
            )
    return FT()
