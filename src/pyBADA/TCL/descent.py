"""Descent trajectory computations for fixed-wing aircraft and helicopters."""

import numpy as np

from pyBADA import atmosphere as atm
from pyBADA import constants as const
from pyBADA import conversions as conv
from pyBADA import myTypes, trajectorySegments
from pyBADA.flightTrajectory import FlightTrajectory as FT
from pyBADA.myTypes import (
    AccelerationLevelKind,
    ArrivalProfileType,
    CalculationType,
    DescentType,
    FlightPhase,
    HDescentType,
    SpeedType,
)

from ._common import (
    append_and_extract,
    climbDescentAccelerationDeceleration,
    climbDescentRate,
    climbDescentSlope,
    ensure_meteo,
    resolve_speed_schedule,
)

_MAX_CONVERGENCE_ITER = 20


def apcDescentEmergency(
    AC,
    calculationType: myTypes.CalculationType,
    pressureAltitude: myTypes.PressureAltitude,
    speed: myTypes.Speed,
    mass: float,
    meteo: myTypes.Meteo | None,
    controlTarget: myTypes.ControlTarget | None,
    speedBrakes: myTypes.SpeedBrakes | None = None,
) -> FT:
    """Calculates an emergency descent trajectory at VMO/MMO."""
    meteo = ensure_meteo(meteo)
    trajectory = FT()

    init_alt = pressureAltitude.initPressureAltitude
    final_alt = pressureAltitude.finalPressureAltitude
    step_alt = pressureAltitude.stepPressureAltitude

    crossoverAltitude = conv.m2ft(atm.crossOver(conv.kt2ms(AC.VMO), AC.MMO))

    if init_alt > crossoverAltitude and final_alt >= crossoverAltitude:
        seg = trajectorySegments.constantSpeedRating(
            AC=AC,
            speedType="M",
            v=AC.MMO,
            Hp_init=init_alt,
            Hp_final=final_alt,
            Hp_step=step_alt,
            m_init=mass,
            deltaTemp=meteo.deltaTemp,
            wS=meteo.wS,
            speedBrakes=speedBrakes,
            calculationType=calculationType,
            expedite=True,
        )
        trajectory.append(AC, seg)

    elif init_alt > crossoverAltitude and final_alt < crossoverAltitude:
        seg_m = trajectorySegments.constantSpeedRating(
            AC=AC,
            speedType="M",
            v=AC.MMO,
            Hp_init=init_alt,
            Hp_final=crossoverAltitude,
            Hp_step=step_alt,
            m_init=mass,
            deltaTemp=meteo.deltaTemp,
            wS=meteo.wS,
            speedBrakes=speedBrakes,
            calculationType=calculationType,
            expedite=True,
        )
        _, Hp_current, mass_current, _ = append_and_extract(
            trajectory,
            AC,
            seg_m,
            calculationType,
            final_alt,
            ["CAS", "Hp", "mass", "config"],
        )

        seg_cas = trajectorySegments.constantSpeedRating(
            AC=AC,
            speedType="CAS",
            v=AC.VMO,
            Hp_init=Hp_current,
            Hp_final=final_alt,
            Hp_step=step_alt,
            m_init=mass_current,
            deltaTemp=meteo.deltaTemp,
            wS=meteo.wS,
            speedBrakes=speedBrakes,
            calculationType=calculationType,
            expedite=True,
        )
        trajectory.append(AC, seg_cas)

    else:
        seg = trajectorySegments.constantSpeedRating(
            AC=AC,
            speedType="CAS",
            v=AC.VMO,
            Hp_init=init_alt,
            Hp_final=final_alt,
            Hp_step=step_alt,
            m_init=mass,
            deltaTemp=meteo.deltaTemp,
            wS=meteo.wS,
            speedBrakes=speedBrakes,
            calculationType=calculationType,
            expedite=True,
        )
        trajectory.append(AC, seg)

    return trajectory


def hpcDescentEmergency(
    AC,
    calculationType: myTypes.CalculationType,
    pressureAltitude: myTypes.PressureAltitude,
    speed: myTypes.Speed,
    mass: float,
    meteo: myTypes.Meteo | None,
    controlTarget: myTypes.ControlTarget | None,
) -> FT:
    """Calculates an emergency descent trajectory for helicopters at VNE."""
    meteo = ensure_meteo(meteo)
    trajectory = FT()

    seg = trajectorySegments.constantSpeedRating(
        AC=AC,
        speedType="CAS",
        v=AC.vne,
        Hp_init=pressureAltitude.initPressureAltitude,
        Hp_final=pressureAltitude.finalPressureAltitude,
        Hp_step=pressureAltitude.stepPressureAltitude,
        m_init=mass,
        deltaTemp=meteo.deltaTemp,
        wS=meteo.wS,
        calculationType=calculationType,
        applyFlightEnvelope=False,
    )
    trajectory.append(AC, seg)
    return trajectory


def apcDescentCasMach(
    AC,
    calculationType: myTypes.CalculationType,
    pressureAltitude: myTypes.PressureAltitude,
    speed: myTypes.Speed,
    mass: float,
    meteo: myTypes.Meteo | None,
    controlTarget: myTypes.ControlTarget | None,
    speedBrakes: myTypes.SpeedBrakes | None,
    casMachSpeedSchedule: myTypes.CASMACHSpeedSchedule | None,
    arrivalProfile: myTypes.ArrivalProfile | None,
) -> FT:
    """Calculates a complete descent trajectory using a CAS/Mach speed schedule."""
    meteo = ensure_meteo(meteo)
    arrivalProfile = arrivalProfile or myTypes.ArrivalProfile()
    trajectory = FT()

    mass_current = mass
    config_current = None
    final_alt = pressureAltitude.finalPressureAltitude

    Vdes1, Vdes2, Mdes = resolve_speed_schedule(
        AC, "Descent", casMachSpeedSchedule
    )
    speedSchedule = [Vdes1, Vdes2, Mdes]

    expedite = arrivalProfile.arrivalProfileType == ArrivalProfileType.expedite
    crossoverAltitude = conv.m2ft(atm.crossOver(Vdes2, Mdes))
    tropopauseAltitude = conv.m2ft(const.h_11)
    specialAltitudes = [crossoverAltitude, tropopauseAltitude]
    configChangesGPFAltitudes = [3000, 8000]

    if (
        arrivalProfile.arrivalProfileType
        == ArrivalProfileType.constCASbelow100
    ):
        procedureAltitudeList = [10000]
    elif AC.engineType in ("JET", "TURBOPROP"):
        procedureAltitudeList = [1000, 1500, 2000, 3000, 6000, 10000]
    elif AC.engineType in ("PISTON", "ELECTRIC"):
        procedureAltitudeList = [500, 1000, 1500, 10000]
    else:
        procedureAltitudeList = []

    altitudeDescentThresholdList = np.sort(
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
    )[::-1]
    altitudeDescentThresholdList = altitudeDescentThresholdList[
        (altitudeDescentThresholdList <= pressureAltitude.initPressureAltitude)
        & (altitudeDescentThresholdList >= final_alt)
    ]

    Hp_current = pressureAltitude.initPressureAltitude
    theta, delta, sigma = atm.atmosphereProperties(
        h=conv.ft2m(Hp_current), deltaTemp=meteo.deltaTemp
    )
    CAS_current = conv.ms2kt(
        AC.ARPM.descentSpeed(
            h=conv.ft2m(Hp_current),
            mass=mass_current,
            theta=theta,
            delta=delta,
            deltaTemp=meteo.deltaTemp,
            applyLimits=True,
            speedSchedule_default=speedSchedule,
        )[0]
    )
    M_current = atm.cas2Mach(
        cas=conv.kt2ms(CAS_current), theta=theta, delta=delta, sigma=sigma
    )

    if (
        arrivalProfile.arrivalProfileType
        == ArrivalProfileType.constCASbelow100
    ):
        CAS_current = conv.ms2kt(Vdes1)

    for Hp_next in altitudeDescentThresholdList:
        if Hp_current is None:
            break

        theta, delta, sigma = atm.atmosphereProperties(
            h=conv.ft2m(Hp_next), deltaTemp=meteo.deltaTemp
        )
        CAS_final = conv.ms2kt(
            AC.ARPM.descentSpeed(
                h=conv.ft2m(Hp_next - 1),
                mass=mass_current,
                theta=theta,
                delta=delta,
                deltaTemp=meteo.deltaTemp,
                applyLimits=True,
                speedSchedule_default=speedSchedule,
            )[0]
        )

        if Hp_current > crossoverAltitude:
            seg = trajectorySegments.constantSpeedRating(
                AC=AC,
                speedType="M",
                v=M_current,
                Hp_init=Hp_current,
                Hp_final=Hp_next,
                Hp_step=pressureAltitude.stepPressureAltitude,
                m_init=mass_current,
                wS=meteo.wS,
                deltaTemp=meteo.deltaTemp,
                expedite=expedite,
                speedBrakes=speedBrakes,
                calculationType=calculationType,
            )
            CAS_current, Hp_current, mass_current, config_current = (
                append_and_extract(
                    trajectory,
                    AC,
                    seg,
                    calculationType,
                    final_alt,
                    ["CAS", "Hp", "mass", "config"],
                )
            )
            if Hp_current is None or Hp_current > Hp_next:
                break
            continue

        if arrivalProfile.arrivalProfileType in (
            ArrivalProfileType.constCASbelow100,
            ArrivalProfileType.expedite,
        ):
            CAS_final = conv.ms2kt(Vdes1)

        if speed.accelerationLevelKind in (
            AccelerationLevelKind.AT,
            AccelerationLevelKind.AFTER,
        ):
            seg = trajectorySegments.constantSpeedRating(
                AC=AC,
                speedType="CAS",
                v=CAS_current,
                Hp_init=Hp_current,
                Hp_final=Hp_next,
                Hp_step=pressureAltitude.stepPressureAltitude,
                m_init=mass_current,
                wS=meteo.wS,
                deltaTemp=meteo.deltaTemp,
                expedite=expedite,
                speedBrakes=speedBrakes,
                calculationType=calculationType,
            )
            CAS_current, Hp_current, mass_current, config_current = (
                append_and_extract(
                    trajectory,
                    AC,
                    seg,
                    calculationType,
                    final_alt,
                    ["CAS", "Hp", "mass", "config"],
                )
            )
            if Hp_current is None or Hp_current > Hp_next:
                break

            if abs(CAS_current - CAS_final) > 0.3 and Hp_next != final_alt:
                dec_phase = (
                    "Cruise"
                    if speed.accelerationLevelKind == AccelerationLevelKind.AT
                    else "Descent"
                )
                seg = trajectorySegments.accDec(
                    AC=AC,
                    speedType="CAS",
                    v_init=CAS_current,
                    v_final=CAS_final,
                    speed_step=speed.stepSpeed,
                    Hp_init=Hp_current,
                    controlTarget=controlTarget,
                    phase=dec_phase,
                    m_init=mass_current,
                    wS=meteo.wS,
                    deltaTemp=meteo.deltaTemp,
                    config=config_current,
                    speedBrakes=speedBrakes,
                    calculationType=calculationType,
                )
                CAS_current, Hp_current, mass_current, config_current = (
                    append_and_extract(
                        trajectory,
                        AC,
                        seg,
                        calculationType,
                        final_alt,
                        ["CAS", "Hp", "mass", "config"],
                    )
                )
                if Hp_current is None:
                    break

        elif speed.accelerationLevelKind == AccelerationLevelKind.BEFORE:
            Hp_final = Hp_next
            if abs(CAS_current - CAS_final) > 0.3 and Hp_next != final_alt:
                Hp_final = Hp_current
                diff = Hp_next - Hp_current
                for _ in range(_MAX_CONVERGENCE_ITER):
                    if abs(diff) <= 1:
                        break
                    temp_traj = FT()
                    seg = trajectorySegments.accDec(
                        AC=AC,
                        speedType="CAS",
                        v_init=CAS_current,
                        v_final=CAS_final,
                        speed_step=speed.stepSpeed,
                        Hp_init=Hp_final,
                        controlTarget=controlTarget,
                        phase="Descent",
                        config=config_current,
                        m_init=mass_current,
                        wS=meteo.wS,
                        deltaTemp=meteo.deltaTemp,
                        speedBrakes=speedBrakes,
                        calculationType=calculationType,
                        suppressWarnings=True,
                    )
                    temp_traj.append(AC, seg)
                    _, Hp_end = temp_traj.getFinalValue(AC, ["CAS", "Hp"])
                    if Hp_end is None:
                        Hp_final = Hp_next
                        break
                    diff = Hp_next - Hp_end
                    Hp_final += diff
                Hp_final = min(Hp_current, max(Hp_final, Hp_next))

            if Hp_final < Hp_current:
                seg = trajectorySegments.constantSpeedRating(
                    AC=AC,
                    speedType="CAS",
                    v=CAS_current,
                    Hp_init=Hp_current,
                    Hp_final=Hp_final,
                    Hp_step=pressureAltitude.stepPressureAltitude,
                    m_init=mass_current,
                    wS=meteo.wS,
                    deltaTemp=meteo.deltaTemp,
                    expedite=expedite,
                    speedBrakes=speedBrakes,
                    calculationType=calculationType,
                )
                CAS_current, Hp_current, mass_current, config_current = (
                    append_and_extract(
                        trajectory,
                        AC,
                        seg,
                        calculationType,
                        final_alt,
                        ["CAS", "Hp", "mass", "config"],
                    )
                )
                if Hp_current is None or Hp_current > Hp_final:
                    break

            if abs(CAS_current - CAS_final) > 0.3 and Hp_next != final_alt:
                seg = trajectorySegments.accDec(
                    AC=AC,
                    speedType="CAS",
                    v_init=CAS_current,
                    v_final=CAS_final,
                    speed_step=speed.stepSpeed,
                    Hp_init=Hp_current,
                    controlTarget=controlTarget,
                    phase="Descent",
                    m_init=mass_current,
                    wS=meteo.wS,
                    deltaTemp=meteo.deltaTemp,
                    config=config_current,
                    speedBrakes=speedBrakes,
                    calculationType=calculationType,
                )
                trajectory.append(AC, seg)
                CAS_current, Hp_current, mass_current, config_current = (
                    trajectory.getFinalValue(
                        AC, ["CAS", "Hp", "mass", "config"]
                    )
                )
                if Hp_current is None:
                    break
                if abs(Hp_current - Hp_next) < 1:
                    trajectory.overwriteLastValue(AC, "Hp", Hp_next)
                    Hp_current = Hp_next
                if (
                    calculationType == CalculationType.POINT
                    and Hp_current != final_alt
                ):
                    trajectory.removeLines(AC, numberOfLines=1)

    return trajectory


def hpcDescentARPM(
    AC,
    calculationType: myTypes.CalculationType,
    pressureAltitude: myTypes.PressureAltitude,
    speed: myTypes.Speed,
    mass: float,
    meteo: myTypes.Meteo | None,
    controlTarget: myTypes.ControlTarget | None,
) -> FT:
    """Calculates a helicopter descent and landing trajectory using ARPM."""
    meteo = ensure_meteo(meteo)
    trajectory = FT()

    mass_current = mass
    Hp_current = pressureAltitude.initPressureAltitude
    final_alt = pressureAltitude.finalPressureAltitude

    altitudeDescentThresholdList = [final_alt]
    for threshold in (500, 150, 5):
        if final_alt < threshold < Hp_current:
            altitudeDescentThresholdList.append(threshold)
    altitudeDescentThresholdList.sort(reverse=True)

    _, _, _, tas, ROCD, _, _ = AC.ARPM.ARPMProcedure(
        phase="Descent",
        h=conv.ft2m(Hp_current),
        deltaTemp=meteo.deltaTemp,
        mass=mass_current,
        rating="ARPM",
    )
    TAS_current = conv.ms2kt(tas)
    ROCD_current = conv.m2ft(ROCD) * 60.0

    for Hp_next in altitudeDescentThresholdList:
        if Hp_next >= 500:
            seg = trajectorySegments.constantSpeedROCD(
                AC=AC,
                speedType=SpeedType.TAS,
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
            trajectory.append(AC, seg)

        elif Hp_next > 0:
            _, _, _, _, ROCD, _, _ = AC.ARPM.ARPMProcedure(
                phase="Descent",
                h=conv.ft2m(Hp_next),
                deltaTemp=meteo.deltaTemp,
                mass=mass_current,
                rating="ARPM",
            )
            seg = trajectorySegments.constantSpeedROCD(
                AC=AC,
                speedType=SpeedType.TAS,
                v=TAS_current,
                ROCDtarget=conv.m2ft(ROCD) * 60.0,
                Hp_init=Hp_current,
                Hp_final=Hp_next,
                Hp_step=pressureAltitude.stepPressureAltitude,
                m_init=mass_current,
                wS=meteo.wS,
                deltaTemp=meteo.deltaTemp,
                calculationType=calculationType,
            )
            trajectory.append(AC, seg)

        else:  # Hp_next == 0: vertical landing
            seg_dec = trajectorySegments.accDec(
                AC=AC,
                speedType=SpeedType.TAS,
                v_init=TAS_current,
                v_final=0,
                speed_step=abs(TAS_current),
                Hp_init=Hp_current,
                controlTarget=controlTarget,
                phase="Cruise",
                m_init=mass_current,
                wS=meteo.wS,
                deltaTemp=meteo.deltaTemp,
                calculationType=calculationType,
            )
            trajectory.append(AC, seg_dec)
            TAS_current, Hp_current, mass_current = trajectory.getFinalValue(
                AC, ["TAS", "Hp", "mass"]
            )

            _, _, _, _, ROCD, _, _ = AC.ARPM.ARPMProcedure(
                phase="Descent",
                h=0,
                deltaTemp=meteo.deltaTemp,
                mass=mass_current,
                rating="ARPM",
            )
            seg_land = trajectorySegments.constantSpeedROCD(
                AC=AC,
                speedType=SpeedType.TAS,
                v=0,
                ROCDtarget=conv.m2ft(ROCD) * 60.0,
                Hp_init=Hp_current,
                Hp_final=Hp_next,
                Hp_step=pressureAltitude.stepPressureAltitude,
                m_init=mass_current,
                wS=meteo.wS,
                deltaTemp=meteo.deltaTemp,
                calculationType=calculationType,
            )
            trajectory.append(AC, seg_land)

        TAS_current, Hp_current, mass_current = trajectory.getFinalValue(
            AC, ["TAS", "Hp", "mass"]
        )
        if (
            calculationType == CalculationType.POINT
            and Hp_current != final_alt
        ):
            trajectory.removeLines(AC, numberOfLines=1)

        if Hp_current is None:
            break

        Hp_speed = Hp_current + 0.1 if Hp_current == 5 else Hp_current
        _, _, _, tas, _, _, _ = AC.ARPM.ARPMProcedure(
            phase="Descent",
            h=conv.ft2m(Hp_speed),
            deltaTemp=meteo.deltaTemp,
            mass=mass_current,
            rating="ARPM",
        )
        tas_target_kt = conv.ms2kt(tas)

        if abs(TAS_current - tas_target_kt) > 3:
            seg = trajectorySegments.accDec(
                AC=AC,
                speedType=SpeedType.TAS,
                v_init=TAS_current,
                v_final=tas_target_kt,
                speed_step=abs(tas_target_kt - TAS_current),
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


def hpcDescentCalculation(
    descentType: myTypes.HDescentType,
    AC,
    calculationType: myTypes.CalculationType,
    pressureAltitude: myTypes.PressureAltitude,
    speed: myTypes.Speed,
    mass: float,
    meteo: myTypes.Meteo | None = None,
    controlTarget: myTypes.ControlTarget | None = None,
    speedBrakes: myTypes.SpeedBrakes | None = None,
    CASMACHProfileConfiguration: (
        myTypes.DescentCASMACHProfileConfiguration | None
    ) = None,
) -> FT:
    """Dispatches helicopter descent trajectory calculation."""
    match descentType:
        case HDescentType.RATE:
            return climbDescentRate(
                AC=AC,
                calculationType=calculationType,
                pressureAltitude=pressureAltitude,
                speed=speed,
                mass=mass,
                meteo=meteo,
                controlTarget=controlTarget,
            )
        case HDescentType.SLOPE:
            return climbDescentSlope(
                AC=AC,
                calculationType=calculationType,
                pressureAltitude=pressureAltitude,
                speed=speed,
                mass=mass,
                meteo=meteo,
                controlTarget=controlTarget,
            )
        case HDescentType.EMERGENCY:
            return hpcDescentEmergency(
                AC=AC,
                calculationType=calculationType,
                pressureAltitude=pressureAltitude,
                speed=speed,
                mass=mass,
                meteo=meteo,
                controlTarget=controlTarget,
            )
        case HDescentType.ACCELERATION:
            return climbDescentAccelerationDeceleration(
                AC=AC,
                calculationType=calculationType,
                pressureAltitude=pressureAltitude,
                flightPhase=FlightPhase.DESCENT,
                speed=speed,
                mass=mass,
                meteo=meteo,
                controlTarget=controlTarget,
            )
        case HDescentType.ARPM:
            return hpcDescentARPM(
                AC=AC,
                calculationType=calculationType,
                pressureAltitude=pressureAltitude,
                speed=speed,
                mass=mass,
                meteo=meteo,
                controlTarget=controlTarget,
            )
    return FT()


def apcDescentCalculation(
    descentType: myTypes.DescentType,
    AC,
    pressureAltitude: myTypes.PressureAltitude,
    speed: myTypes.Speed,
    mass: float,
    calculationType: myTypes.CalculationType = myTypes.CalculationType.INTEGRATED,
    meteo: myTypes.Meteo | None = None,
    controlTarget: myTypes.ControlTarget | None = None,
    speedBrakes: myTypes.SpeedBrakes | None = None,
    CASMACHProfileConfiguration: (
        myTypes.DescentCASMACHProfileConfiguration | None
    ) = None,
) -> FT:
    """Dispatches fixed-wing aircraft descent trajectory calculation."""
    match descentType:
        case DescentType.RATE:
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
        case DescentType.SLOPE:
            return climbDescentSlope(
                AC=AC,
                calculationType=calculationType,
                pressureAltitude=pressureAltitude,
                speed=speed,
                mass=mass,
                meteo=meteo,
                controlTarget=controlTarget,
                speedBrakes=speedBrakes,
            )
        case DescentType.EMERGENCY:
            return apcDescentEmergency(
                AC=AC,
                calculationType=calculationType,
                pressureAltitude=pressureAltitude,
                speed=speed,
                mass=mass,
                meteo=meteo,
                controlTarget=controlTarget,
                speedBrakes=speedBrakes,
            )
        case DescentType.ACCELERATION:
            return climbDescentAccelerationDeceleration(
                AC=AC,
                calculationType=calculationType,
                pressureAltitude=pressureAltitude,
                flightPhase=FlightPhase.DESCENT,
                speed=speed,
                mass=mass,
                meteo=meteo,
                controlTarget=controlTarget,
                speedBrakes=speedBrakes,
            )
        case DescentType.CASMACH:
            cfg = (
                CASMACHProfileConfiguration
                or myTypes.DescentCASMACHProfileConfiguration()
            )
            return apcDescentCasMach(
                AC=AC,
                calculationType=calculationType,
                pressureAltitude=pressureAltitude,
                speed=speed,
                mass=mass,
                meteo=meteo,
                controlTarget=controlTarget,
                speedBrakes=speedBrakes,
                casMachSpeedSchedule=cfg.casMachSpeedSchedule,
                arrivalProfile=cfg.arrivalProfile,
            )
    return FT()
