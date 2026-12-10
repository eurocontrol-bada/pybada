"""
Basic calculations for the Trajectory Prediction (TP) using BADA
"""

from math import exp

from pyBADA import atmosphere as atm


def _cruise_fuel_flow_from_atm(AC, altitude, M, deltaTemp, theta, delta, sigma, tas):
    """Internal helper to compute cruise fuel flow [kg/s] from precomputed atmosphere."""
    config = "CR"
    mass = AC.MREF

    if AC.BADAFamily.BADA3:
        CL = AC.CL(tas=tas, sigma=sigma, mass=mass)
        CD = AC.CD(CL=CL, config=config)
        Drag = AC.D(tas=tas, sigma=sigma, CD=CD)
        return AC.ff(
            h=altitude,
            v=tas,
            T=Drag,
            config=config,
            flightPhase="Cruise",
        )

    if AC.BADAFamily.BADA4:
        CL = AC.CL(M=M, delta=delta, mass=mass)
        HLid, LG = AC.flightEnvelope.getAeroConfig(config=config)
        CD = AC.CD(M=M, CL=CL, HLid=HLid, LG=LG)
        Drag = AC.D(M=M, delta=delta, CD=CD)
        CT = AC.CT(Thrust=Drag, delta=delta)
        return AC.ff(
            CT=CT, delta=delta, theta=theta, M=M, deltaTemp=deltaTemp
        )

    if AC.BADAFamily.BADAH:
        Preq = AC.Preq(sigma=sigma, tas=tas, mass=mass, phi=0)
        CP = AC.CP(Peng=Preq)
        return AC.ff(delta=delta, CP=CP)

    raise ValueError(
        f"cruiseFuelConsumption is not supported for BADA family '{AC.BADAFamilyName}'."
    )


def cruiseFuelConsumption(AC, altitude, M, deltaTemp):
    """Calculate the cruise fuel consumption [kg/s] for an aircraft during
    cruise flight using BADA.

    :param AC: Aircraft object (Bada3Aircraft, Bada4Aircraft, or BadaHAircraft).
    :param altitude: Altitude in meters.
    :param M: Mach number at cruising altitude.
    :param deltaTemp: Temperature deviation from standard atmosphere [K].
    :return: Fuel flow in kg/s.
    :rtype: float
    """
    theta, delta, sigma = atm.atmosphereProperties(
        h=altitude, deltaTemp=deltaTemp
    )
    tas = atm.mach2Tas(Mach=M, theta=theta)
    return _cruise_fuel_flow_from_atm(
        AC, altitude, M, deltaTemp, theta, delta, sigma, tas
    )


def breguetLeducInitialMass(
    AC, distance, GS, cruiseFuelFlow, payload, fuelReserve
):
    """Calculate the estimated initial mass [kg] required for the aircraft
    using the Breguet-Leduc formula.

    :param AC: Aircraft object (Bada3Aircraft, Bada4Aircraft, or BadaHAircraft).
    :param distance: Flight distance in meters.
    :param GS: Ground speed in m/s (assumed equal to TAS under no-wind conditions).
    :param cruiseFuelFlow: Fuel flow rate during cruise in kg/s.
    :param payload: Payload percentage (of the maximum payload mass).
    :param fuelReserve: Fuel reserve time in seconds.
    :return: Initial mass in kg.
    :rtype: float
    """
    if GS <= 0:
        raise ValueError(f"Ground speed GS must be positive, got {GS}.")

    fuelReserveMass = fuelReserve * cruiseFuelFlow

    mpl = getattr(AC, "MPL", None)
    if mpl is not None:
        maximumPayload = mpl
    else:
        mfl = getattr(AC, "MFL", None) or 0.0
        maximumPayload = max(0.0, AC.MTOW - AC.OEW - mfl)

    payloadMass = (payload / 100.0) * maximumPayload
    minimumLandingMass = AC.OEW + payloadMass + fuelReserveMass

    return minimumLandingMass * exp(
        (cruiseFuelFlow * distance) / (AC.MREF * GS)
    )


def _is_high_speed_aircraft(AC) -> bool:
    """Return True if aircraft exceeds standard civil speed thresholds."""
    if AC.BADAFamily.BADA3 or AC.BADAFamily.BADA4:
        return (AC.MMO is not None and AC.MMO >= 1.0) or (
            AC.VMO is not None and AC.VMO >= 400
        )
    if AC.BADAFamily.BADAH:
        vne = getattr(AC, "vne", None)
        return vne is not None and vne >= 400
    return False


def getInitialMass(
    AC,
    distance,
    altitude,
    M,
    payload=60,
    fuelReserve=3600,
    flightPlanInitialMass=None,
    deltaTemp=0,
):
    """Calculate the estimated initial aircraft mass [kg] assuming cruise phase,
    combining flight plan data, aircraft envelope constraints, and the
    Breguet-Leduc exponential fuel consumption model.

    :param AC: Aircraft object (Bada3Aircraft, Bada4Aircraft, BadaEAircraft,
        or BadaHAircraft).
    :param distance: Distance to be flown in meters.
    :param altitude: Cruising altitude in meters.
    :param M: Mach number at cruising altitude.
    :param payload: Percentage of maximum payload mass (default 60%).
    :param fuelReserve: Fuel reserve time in seconds (default 3600 s).
    :param flightPlanInitialMass: Optional initial mass from flight plan [kg].
    :param deltaTemp: Temperature deviation from ISA [K].
    :return: Estimated initial aircraft mass in kg.
    :rtype: float
    """
    if flightPlanInitialMass is not None:
        initialMass = flightPlanInitialMass
    elif AC.BADAFamily.BADAE or _is_high_speed_aircraft(AC):
        initialMass = AC.MREF
    elif AC.BADAFamily.BADA3 or AC.BADAFamily.BADA4 or AC.BADAFamily.BADAH:
        theta, delta, sigma = atm.atmosphereProperties(
            h=altitude, deltaTemp=deltaTemp
        )
        tas = atm.mach2Tas(Mach=M, theta=theta)
        cruiseFuelFlow = _cruise_fuel_flow_from_atm(
            AC, altitude, M, deltaTemp, theta, delta, sigma, tas
        )
        initialMass = breguetLeducInitialMass(
            AC=AC,
            distance=distance,
            GS=tas,
            cruiseFuelFlow=cruiseFuelFlow,
            payload=payload,
            fuelReserve=fuelReserve,
        )
    else:
        raise ValueError(
            f"getInitialMass is not supported for BADA family '{AC.BADAFamilyName}'."
        )

    return min(max(initialMass, AC.OEW), AC.MTOW)
