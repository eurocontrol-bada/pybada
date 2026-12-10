"""Operational and certified flight envelope generation."""

import numpy as np

from pyBADA import atmosphere as atm
from pyBADA import constants as const
from pyBADA import conversions as conv
from pyBADA import myTypes

from ._common import ensure_meteo


def _speed_triple(
    val, speed_type: str, theta: float, delta: float, sigma: float
):
    """Convert a speed value (kt or Mach) to (CAS kt, TAS kt, Mach)."""
    if val is None:
        return None, None, None
    mach, cas_ms, tas_ms = atm.convertSpeed(
        v=val, speedType=speed_type, theta=theta, delta=delta, sigma=sigma
    )
    return conv.ms2kt(cas_ms), conv.ms2kt(tas_ms), mach


def _make_envelope_row(altitude, vmin_triple, vmax_triple) -> dict:
    """Build a standard envelope output dictionary row."""
    vmin_cas, vmin_tas, vmin_m = vmin_triple
    vmax_cas, vmax_tas, vmax_m = vmax_triple
    return {
        "altitude": altitude,
        "Vmin_CAS": vmin_cas,
        "Vmin_TAS": vmin_tas,
        "Vmin_M": vmin_m,
        "Vmax_CAS": vmax_cas,
        "Vmax_TAS": vmax_tas,
        "Vmax_M": vmax_m,
    }


def _build_altitude_grid(
    hmo_ft: float, altitude_step: float, special_altitudes: list[float]
) -> np.ndarray:
    """Create sorted unique altitude grid up to hmo_ft including special levels."""
    base = np.append(np.arange(0, hmo_ft, altitude_step), hmo_ft)
    extras = [alt for alt in special_altitudes if alt < hmo_ft]
    if not extras:
        return np.sort(np.unique(base))
    return np.sort(np.unique(np.concatenate((base, extras))))


def apcFlightEnvelope(
    AC,
    mass: float,
    altitudeStep: float,
    meteo: myTypes.Meteo | None = None,
) -> dict[str, list]:
    """Generates operational and certified flight envelopes for fixed-wing aircraft."""
    meteo = ensure_meteo(meteo)
    theta_top, delta_top, sigma_top = atm.atmosphereProperties(
        h=conv.ft2m(AC.hmo), deltaTemp=0
    )

    VMO = AC.VMO
    MMO = (
        AC.MMO
        if AC.MMO is not None
        else atm.cas2Mach(
            cas=conv.kt2ms(VMO),
            theta=theta_top,
            delta=delta_top,
            sigma=sigma_top,
        )
    )

    crossoverAltitude = conv.m2ft(
        atm.crossOver(cas=conv.kt2ms(VMO), Mach=MMO)
    )
    tropopauseAltitude = conv.m2ft(const.h_11)

    operationalFlightEnvelope = []
    certifiedFlightEnvelope = []
    empty_triple = (None, None, None)

    if AC.BADAFamilyName == "BADA3":
        maxAltitude = conv.m2ft(
            AC.flightEnvelope.maxAltitude(mass=mass, deltaTemp=meteo.deltaTemp)
        )
        altitudeRange = _build_altitude_grid(
            AC.hmo,
            altitudeStep,
            [crossoverAltitude, tropopauseAltitude, maxAltitude],
        )

        for Hp in altitudeRange:
            alt_m = conv.ft2m(Hp)
            theta, delta, sigma = atm.atmosphereProperties(
                h=alt_m, deltaTemp=meteo.deltaTemp
            )

            vmin_op = conv.ms2kt(
                AC.flightEnvelope.VMin(
                    h=alt_m, mass=mass, config="CR", deltaTemp=meteo.deltaTemp
                )
            )
            vmin_cert = conv.ms2kt(
                AC.flightEnvelope.VMin(
                    h=alt_m,
                    mass=mass,
                    config="CR",
                    deltaTemp=meteo.deltaTemp,
                    nz=1.0,
                    envelopeType="CERTIFIED",
                )
            )
            vmax_tl_ms = AC.flightEnvelope.Vmax_thrustLimited(
                h=alt_m,
                mass=mass,
                deltaTemp=meteo.deltaTemp,
                rating="MCRZ",
                config="CR",
            )
            vmax_tl = conv.ms2kt(vmax_tl_ms) if vmax_tl_ms is not None else None

            if Hp < crossoverAltitude:
                vmax_cert, spd_type = AC.VMO, "CAS"
            else:
                vmax_cert, spd_type = MMO, "M"

            vmin_cert_t = _speed_triple(vmin_cert, "CAS", theta, delta, sigma)
            vmax_cert_t = _speed_triple(
                vmax_cert, spd_type, theta, delta, sigma
            )

            if (
                vmin_cert_t[0] is not None
                and vmax_cert_t[0] is not None
                and vmin_cert_t[0] > vmax_cert_t[0]
            ):
                break

            if vmax_tl is None or Hp > maxAltitude or vmin_op > vmax_tl:
                op_min_t, op_max_t = empty_triple, empty_triple
            else:
                op_min_t = _speed_triple(vmin_op, "CAS", theta, delta, sigma)
                op_max_t = _speed_triple(vmax_tl, "CAS", theta, delta, sigma)

            operationalFlightEnvelope.append(
                _make_envelope_row(Hp, op_min_t, op_max_t)
            )
            certifiedFlightEnvelope.append(
                _make_envelope_row(Hp, vmin_cert_t, vmax_cert_t)
            )

    elif AC.BADAFamilyName == "BADA4":
        altitudeRange = _build_altitude_grid(
            AC.hmo, altitudeStep, [crossoverAltitude, tropopauseAltitude]
        )

        for Hp in altitudeRange:
            alt_m = conv.ft2m(Hp)
            theta, delta, sigma = atm.atmosphereProperties(
                h=alt_m, deltaTemp=meteo.deltaTemp
            )

            vmin_op_ms = AC.flightEnvelope.VMin(
                config="CR", theta=theta, delta=delta, mass=mass
            )
            vmax_cert_ms = AC.flightEnvelope.VMax(
                h=alt_m,
                HLid=0,
                LG="LGUP",
                delta=delta,
                theta=theta,
                mass=mass,
                nz=1.0,
            )
            vmin_cert_ms = AC.flightEnvelope.VStall(
                theta=theta,
                delta=delta,
                mass=mass,
                HLid=0,
                LG="LGUP",
                nz=1.0,
            )
            vmax_tl_ms = AC.flightEnvelope.Vmax_thrustLimited(
                h=alt_m,
                mass=mass,
                deltaTemp=meteo.deltaTemp,
                rating="MCRZ",
                config="CR",
            )

            if (
                vmin_cert_ms is None
                or vmax_cert_ms is None
                or vmin_cert_ms > vmax_cert_ms
            ):
                break

            vmin_cert_t = _speed_triple(
                conv.ms2kt(vmin_cert_ms), "CAS", theta, delta, sigma
            )
            vmax_cert_t = _speed_triple(
                conv.ms2kt(vmax_cert_ms), "CAS", theta, delta, sigma
            )

            if (
                vmax_tl_ms is None
                or vmin_op_ms is None
                or vmin_op_ms > vmax_tl_ms
            ):
                op_min_t, op_max_t = empty_triple, empty_triple
            else:
                op_min_t = _speed_triple(
                    conv.ms2kt(vmin_op_ms), "CAS", theta, delta, sigma
                )
                op_max_t = _speed_triple(
                    conv.ms2kt(vmax_tl_ms), "CAS", theta, delta, sigma
                )

            operationalFlightEnvelope.append(
                _make_envelope_row(Hp, op_min_t, op_max_t)
            )
            certifiedFlightEnvelope.append(
                _make_envelope_row(Hp, vmin_cert_t, vmax_cert_t)
            )

    return {
        "operationalFlightEnvelope": operationalFlightEnvelope,
        "certifiedFlightEnvelope": certifiedFlightEnvelope,
    }


def hpcFlightEnvelope(
    AC,
    mass: float,
    altitudeStep: float,
    meteo: myTypes.Meteo | None = None,
) -> dict[str, list]:
    """Generates operational and certified flight envelopes for helicopters."""
    meteo = ensure_meteo(meteo)
    theta_top, delta_top, sigma_top = atm.atmosphereProperties(
        h=conv.ft2m(AC.hmo), deltaTemp=0
    )

    VMO = AC.vne
    MMO = atm.cas2Mach(
        cas=conv.kt2ms(VMO),
        theta=theta_top,
        delta=delta_top,
        sigma=sigma_top,
    )
    crossoverAltitude = conv.m2ft(
        atm.crossOver(cas=conv.kt2ms(VMO), Mach=MMO)
    )
    tropopauseAltitude = conv.m2ft(const.h_11)

    operationalFlightEnvelope = []
    certifiedFlightEnvelope = []
    empty_triple = (None, None, None)

    if AC.BADAFamilyName not in ("BADAH", "BADAE"):
        return {
            "operationalFlightEnvelope": operationalFlightEnvelope,
            "certifiedFlightEnvelope": certifiedFlightEnvelope,
        }

    altitudeRange = _build_altitude_grid(
        AC.hmo, altitudeStep, [crossoverAltitude, tropopauseAltitude]
    )

    for Hp in altitudeRange:
        alt_m = conv.ft2m(Hp)
        theta, delta, sigma = atm.atmosphereProperties(
            h=alt_m, deltaTemp=meteo.deltaTemp
        )

        if AC.BADAFamilyName == "BADAH":
            vmin_op_ms, vmax_pl_ms = (
                AC.flightEnvelope.speedEnvelope_powerLimited(
                    h=alt_m,
                    mass=mass,
                    deltaTemp=meteo.deltaTemp,
                    rating="MCNT",
                    rateOfTurn=0,
                )
            )
        else:  # BADAE simplified fallback
            vmin_op_ms = 0.0
            vmax_pl_ms = AC.flightEnvelope.VMax()

        vmax_cert, spd_type = (
            (VMO, "CAS") if Hp < crossoverAltitude else (MMO, "M")
        )
        vmin_cert_t = _speed_triple(0, "CAS", theta, delta, sigma)
        vmax_cert_t = _speed_triple(vmax_cert, spd_type, theta, delta, sigma)

        if (
            AC.BADAFamilyName == "BADAH"
            and vmin_cert_t[0] > vmax_cert_t[0]
        ):
            break

        if (
            vmax_pl_ms is None
            or Hp > AC.hmo
            or vmin_op_ms is None
            or vmin_op_ms > vmax_pl_ms
        ):
            op_min_t, op_max_t = empty_triple, empty_triple
        else:
            op_min_t = _speed_triple(
                conv.ms2kt(vmin_op_ms), "CAS", theta, delta, sigma
            )
            op_max_t = _speed_triple(
                conv.ms2kt(vmax_pl_ms), "CAS", theta, delta, sigma
            )

        operationalFlightEnvelope.append(
            _make_envelope_row(Hp, op_min_t, op_max_t)
        )
        certifiedFlightEnvelope.append(
            _make_envelope_row(Hp, vmin_cert_t, vmax_cert_t)
        )

    return {
        "operationalFlightEnvelope": operationalFlightEnvelope,
        "certifiedFlightEnvelope": certifiedFlightEnvelope,
    }


def flightEnvelope(
    AC,
    mass: float,
    altitudeStep: float,
    meteo: myTypes.Meteo | None = None,
) -> dict[str, list]:
    """Dispatches flight envelope calculation to aircraft or helicopter model."""
    match AC.BADAFamilyName:
        case "BADA3" | "BADA4":
            return apcFlightEnvelope(
                AC=AC, mass=mass, meteo=meteo, altitudeStep=altitudeStep
            )
        case "BADAH" | "BADAE":
            return hpcFlightEnvelope(
                AC=AC, mass=mass, meteo=meteo, altitudeStep=altitudeStep
            )
        case _:
            raise ValueError(
                f"Unsupported BADA family for flightEnvelope: {AC.BADAFamilyName}"
            )
