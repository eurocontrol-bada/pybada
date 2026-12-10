"""Constant-speed, constant-rating trajectory segments (altitude- and time-based)."""

import itertools
import warnings

from pyBADA import atmosphere as atm
from pyBADA import constants as const
from pyBADA import conversions as conv
from pyBADA import myTypes

from ._common import (
    default_rocd_min,
    get_speed_bounds,
    integrate_fuel_or_soc,
    is_within_speed_envelope,
    resolve_config,
    resolve_turn_and_heading,
    update_turn_rates,
    validate_default_config,
)
from .rocd import (
    _advance_altitude,
    _advance_time_loop,
    _check_climb_ceiling,
    _init_vertical_buffer,
    _record_vertical_step,
)


def _resolve_rating(AC, phase: str, v: float, init_rating: str | None) -> str:
    """Resolve default engine rating for climb/descent when not provided."""
    if init_rating is not None:
        return init_rating

    if phase == "Climb":
        if AC.BADAFamily.BADAH or AC.BADAFamily.BADAE:
            return "MTKF" if v == 0 else "MCNT"
        return "MCMB"
    if phase == "Descent":
        if AC.BADAFamily.BADAH or AC.BADAFamily.BADAE:
            return "UNKNOWN"
        return "LIDL"

    raise Exception(
        "Phase definition is wrong! It should be Climb or Descent"
    )


def _eval_rating_propulsion(
    AC,
    phase: str,
    rating: str,
    h_m: float,
    theta: float,
    delta: float,
    m_i_mach: float,
    cas_i: float,
    tas_i: float,
    mass_i: float,
    delta_temp: float,
    config_default: str | None,
    previous_config: str | None,
    prev_soc: float | None,
) -> dict:
    """Compute rating-driven thrust/power and fuel/SOC rate."""
    prop = {
        "thr_i": None,
        "fuel_i": None,
        "peng_i": None,
        "pav_i": None,
        "pbat_i": None,
        "socr_i": None,
        "pelc_i": None,
        "ibat_i": None,
        "vbat_i": None,
        "vgbat_i": None,
    }

    if AC.BADAFamily.BADAH:
        peng_i = (
            0.1 * AC.P0
            if rating == "UNKNOWN"
            else AC.Pav(rating=rating, theta=theta, delta=delta)
        )
        pav_i = AC.Pav(rating="MTKF", theta=theta, delta=delta)
        cp = AC.CP(Peng=peng_i)
        prop.update(
            peng_i=peng_i, pav_i=pav_i, fuel_i=AC.ff(delta=delta, CP=cp)
        )
    elif AC.BADAFamily.BADAE:
        if rating == "UNKNOWN":
            peng_i = 0.1 * AC.P0
            pav_i = AC.Pav(rating="MTKF", SOC=prev_soc)
        else:
            peng_i = AC.Pav(rating=rating, SOC=prev_soc)
            pav_i = peng_i

        pbat_i = AC.Pbat(Preq=peng_i, SOC=prev_soc)
        socr_i = AC.SOCrate(Preq=peng_i, SOC=prev_soc)
        pelc_i = peng_i / AC.eta
        ibat_i = AC.Ibat(P=pelc_i, SOC=prev_soc)
        vbat_i = AC.Vbat(I=ibat_i, SOC=prev_soc)
        vgbat_i = AC.Vocbat(SOC=prev_soc) - AC.R0bat(SOC=prev_soc) * ibat_i
        prop.update(
            peng_i=peng_i,
            pav_i=pav_i,
            pbat_i=pbat_i,
            socr_i=socr_i,
            pelc_i=pelc_i,
            ibat_i=ibat_i,
            vbat_i=vbat_i,
            vgbat_i=vgbat_i,
        )
    elif AC.BADAFamily.BADA4:
        prop["thr_i"] = AC.Thrust(
            rating=rating,
            delta=delta,
            theta=theta,
            M=m_i_mach,
            deltaTemp=delta_temp,
        )
        prop["fuel_i"] = AC.ff(
            rating=rating,
            delta=delta,
            theta=theta,
            M=m_i_mach,
            deltaTemp=delta_temp,
        )
    elif AC.BADAFamily.BADA3:
        cfg = resolve_config(
            AC,
            phase=phase,
            h_m=h_m,
            cas_ms=cas_i,
            mass_kg=mass_i,
            delta_temp=delta_temp,
            config_default=config_default,
            previous_config=previous_config,
        )
        thr_i = AC.Thrust(
            rating=rating, v=tas_i, h=h_m, config=cfg, deltaTemp=delta_temp
        )
        prop["thr_i"] = thr_i
        prop["fuel_i"] = AC.ff(
            flightPhase=phase, v=tas_i, h=h_m, T=thr_i, config=cfg
        )

    return prop


def _eval_rating_aero_and_rocd(
    AC,
    prop: dict,
    phase: str,
    h_m: float,
    theta: float,
    delta: float,
    sigma: float,
    temp_const: float,
    m_i_mach: float,
    cas_i: float,
    tas_i: float,
    mass_i: float,
    nz: float,
    bank_angle: float,
    esf_i: float,
    delta_temp: float,
    config_default: str | None,
    previous_config: str | None,
    expedite: bool,
    reduced_power,
    speed_brakes: myTypes.SpeedBrakes | None,
) -> dict:
    """Compute drag/Preq and resulting ROCD for a given rating propulsion state."""
    info = dict(prop)
    info.update(
        rocd_i=0.0,
        drag=None,
        config_i=None,
        hlid_i=None,
        lg_i=None,
        preq_i=None,
    )

    if AC.BADAFamily.BADAH or AC.BADAFamily.BADAE:
        preq_i = AC.Preq(sigma=sigma, tas=tas_i, mass=mass_i, phi=bank_angle)
        rocd_i = (
            conv.m2ft(
                AC.ROCD(
                    Peng=prop["peng_i"],
                    Preq=preq_i,
                    mass=mass_i,
                    ESF=esf_i,
                    theta=theta,
                    deltaTemp=delta_temp,
                )
            )
            * 60.0
        )
        info.update(preq_i=preq_i, rocd_i=rocd_i)
        return info

    cfg = resolve_config(
        AC,
        phase=phase,
        h_m=h_m,
        cas_ms=cas_i,
        mass_kg=mass_i,
        delta_temp=delta_temp,
        config_default=config_default,
        previous_config=previous_config,
    )
    info["config_i"] = cfg

    if AC.BADAFamily.BADA4:
        hlid_i, lg_i = AC.flightEnvelope.getAeroConfig(config=cfg)
        cl = AC.CL(M=m_i_mach, delta=delta, mass=mass_i, nz=nz)
        cd = AC.CD(
            M=m_i_mach,
            CL=cl,
            HLid=hlid_i,
            LG=lg_i,
            speedBrakes=speed_brakes,
            expedite=expedite,
        )
        drag = AC.D(M=m_i_mach, delta=delta, CD=cd)
        rocd_i = (
            conv.m2ft(
                (1.0 / temp_const)
                * (prop["thr_i"] - drag)
                * tas_i
                * esf_i
                / (mass_i * const.g)
            )
            * 60.0
        )
        info.update(hlid_i=hlid_i, lg_i=lg_i, drag=drag, rocd_i=rocd_i)
    elif AC.BADAFamily.BADA3:
        cl = AC.CL(tas=tas_i, sigma=sigma, mass=mass_i, nz=nz)
        cd = AC.CD(
            CL=cl, config=cfg, expedite=expedite, speedBrakes=speed_brakes
        )
        drag = AC.D(tas=tas_i, sigma=sigma, CD=cd)
        rocd_i = (
            conv.m2ft(
                AC.ROCD(
                    T=prop["thr_i"],
                    D=drag,
                    v=tas_i,
                    mass=mass_i,
                    ESF=esf_i,
                    h=h_m,
                    deltaTemp=delta_temp,
                    reducedPower=reduced_power,
                )
            )
            * 60.0
        )
        info.update(drag=drag, rocd_i=rocd_i)

    return info


def constantSpeedRating(
    AC,
    speedType,
    v,
    Hp_init,
    Hp_final,
    m_init,
    deltaTemp,
    wS=0.0,
    turnMetrics=None,
    Lat=None,
    Lon=None,
    initialHeading=None,
    reducedPower=None,
    directionOfTurn=None,
    expedite=False,
    magneticDeclinationGrid=None,
    speedBrakes: myTypes.SpeedBrakes | None = None,
    initRating=None,
    applyFlightEnvelope=True,
    **kwargs,
):
    """Computes a climb or descent trajectory between Hp_init and Hp_final
    at constant speed and engine rating."""
    state = resolve_turn_and_heading(
        turnMetrics, initialHeading, Lat, Lon, magneticDeclinationGrid
    )

    calculationType = kwargs.get("calculationType", "INTEGRATED")
    mass_const = calculationType == "POINT"
    soc_init = kwargs.get("SOC_init", 100) if AC.BADAFamily.BADAE else None
    hp_step = kwargs.get(
        "Hp_step", 500 if (AC.BADAFamily.BADAH or AC.BADAFamily.BADAE) else 1000
    )
    rocd_min = default_rocd_min(AC, kwargs)
    m_iter = kwargs.get("m_iter", 5)

    if Hp_init < Hp_final:
        phase = "Climb"
    else:
        phase = "Descent"
        hp_step = -hp_step

    rating = _resolve_rating(AC, phase, v, initRating)

    turn_str = "_turn" if state.turn_flight else ""
    const_hdg_str = "_const_Heading" if state.constant_heading else ""
    comment = (
        f"{phase}{turn_str}_const_{speedType}_{rating}{const_hdg_str}"
    )
    if state.has_gps:
        comment = f"{comment}_{state.heading_to_fly}_Heading"
    if expedite:
        comment = f"{comment}_expedite"

    config_default = kwargs.get("config", None)
    validate_default_config(AC, config_default)

    buf = _init_vertical_buffer(AC, m_init, soc_init, state, Lat, Lon)
    hp_i = Hp_init
    go_on = True

    while go_on:
        h_m = conv.ft2m(hp_i)
        theta, delta, sigma = atm.atmosphereProperties(
            h=h_m, deltaTemp=deltaTemp
        )
        temp_const = (theta * const.temp_0) / (
            theta * const.temp_0 - deltaTemp
        )
        mass_i = buf.mass[-1]

        if calculationType == "POINT" and AC.BADAFamily.BADAH:
            _, _, _, tas_point, _, _, _ = AC.ARPM.ARPMProcedure(
                phase=phase,
                h=h_m,
                deltaTemp=deltaTemp,
                mass=mass_i,
                rating=rating,
            )
            v = conv.ms2kt(tas_point)
            speedType = "TAS"

        m_i_mach, cas_i, tas_i = atm.convertSpeed(
            v=v, speedType=speedType, theta=theta, delta=delta, sigma=sigma
        )

        if applyFlightEnvelope:
            env_cfg = resolve_config(
                AC, phase, h_m, cas_i, mass_i, deltaTemp, config_default, None
            )
            min_speed, max_speed = get_speed_bounds(
                AC, env_cfg, h_m, mass_i, theta, delta, deltaTemp
            )
            if min_speed is None or max_speed is None:
                warnings.warn(
                    f"Aircraft out of speed flight envelope at {hp_i} ft - "
                    "unable to calculate min/max speed"
                )
                break
            if (phase == "Climb" and hp_i < Hp_final) or (
                phase == "Descent" and hp_i > Hp_final
            ):
                if not is_within_speed_envelope(
                    hp_i, cas_i, min_speed, max_speed
                ):
                    break

        nz = update_turn_rates(AC, state, tas_i)
        esf_i = AC.esf(
            h=h_m,
            M=m_i_mach,
            deltaTemp=deltaTemp,
            flightEvolution=f"const{speedType}",
        )

        prev_cfg = buf.config[-1] if buf.config else None
        prev_soc = buf.SOC[-1] if AC.BADAFamily.BADAE else None
        prop = _eval_rating_propulsion(
            AC=AC,
            phase=phase,
            rating=rating,
            h_m=h_m,
            theta=theta,
            delta=delta,
            m_i_mach=m_i_mach,
            cas_i=cas_i,
            tas_i=tas_i,
            mass_i=mass_i,
            delta_temp=deltaTemp,
            config_default=config_default,
            previous_config=prev_cfg,
            prev_soc=prev_soc,
        )

        step_time = 0.0
        fuel_consumed_i = 0.0
        soc_i = prev_soc
        info = {}

        for _ in itertools.repeat(None, m_iter):
            info = _eval_rating_aero_and_rocd(
                AC=AC,
                prop=prop,
                phase=phase,
                h_m=h_m,
                theta=theta,
                delta=delta,
                sigma=sigma,
                temp_const=temp_const,
                m_i_mach=m_i_mach,
                cas_i=cas_i,
                tas_i=tas_i,
                mass_i=mass_i,
                nz=nz,
                bank_angle=state.bank_angle,
                esf_i=esf_i,
                delta_temp=deltaTemp,
                config_default=config_default,
                previous_config=prev_cfg,
                expedite=expedite,
                reduced_power=reducedPower,
                speed_brakes=speedBrakes,
            )

            if hp_i == Hp_init:
                break

            step_rocd = (buf.ROCD[-1] + info["rocd_i"]) / 2.0
            step_time = 60.0 * (hp_i - buf.Hp[-1]) / step_rocd
            mass_i, fuel_consumed_i, soc_i = integrate_fuel_or_soc(
                AC=AC,
                step_time_s=step_time,
                mass_const=mass_const,
                prev_mass=buf.mass[-1],
                prev_fuel_consumed=buf.FUELCONSUMED[-1]
                if not AC.BADAFamily.BADAE
                else 0.0,
                prev_fuel=buf.FUEL[-1] if not AC.BADAFamily.BADAE else None,
                curr_fuel=info["fuel_i"],
                prev_soc=prev_soc,
                prev_socr=buf.SOCr[-1] if AC.BADAFamily.BADAE else None,
                curr_socr=info["socr_i"],
            )

        go_on, write_output = _check_climb_ceiling(
            phase, info["rocd_i"], rocd_min, hp_i
        )
        if write_output:
            _record_vertical_step(
                AC=AC,
                buf=buf,
                state=state,
                info=info,
                hp_i=hp_i,
                tas_i=tas_i,
                cas_i=cas_i,
                m_i_mach=m_i_mach,
                esf_i=esf_i,
                temp_const=temp_const,
                ws_kt=wS,
                comment=comment,
                is_integrated_step=(hp_i != Hp_init),
                append_hp_with_point=True,
                mass_i=mass_i,
                step_time=step_time,
                fuel_consumed_i=fuel_consumed_i,
                soc_i=soc_i,
                magnetic_declination_grid=magneticDeclinationGrid,
            )
            if go_on:
                hp_i, go_on = _advance_altitude(phase, hp_i, hp_step, Hp_final)

    return buf.to_dataframe()


def constantSpeedRating_time(
    AC,
    length,
    speedType,
    v,
    Hp_init,
    phase,
    m_init,
    deltaTemp,
    wS=0.0,
    turnMetrics=None,
    Lat=None,
    Lon=None,
    initialHeading=None,
    reducedPower=None,
    directionOfTurn=None,
    expedite=False,
    magneticDeclinationGrid=None,
    speedBrakes: myTypes.SpeedBrakes | None = None,
    initRating=None,
    **kwargs,
):
    """Computes a climb or descent trajectory over a fixed duration [s]
    at constant speed and engine rating."""
    state = resolve_turn_and_heading(
        turnMetrics, initialHeading, Lat, Lon, magneticDeclinationGrid
    )

    calculationType = kwargs.get("calculationType", "INTEGRATED")
    mass_const = calculationType == "POINT"
    soc_init = kwargs.get("SOC_init", 100) if AC.BADAFamily.BADAE else None
    step_length = kwargs.get("step_length", 1)
    rocd_min = default_rocd_min(AC, kwargs)
    m_iter = kwargs.get("m_iter", 5)

    rating = _resolve_rating(AC, phase, v, initRating)

    turn_str = "_turn" if state.turn_flight else ""
    const_hdg_str = "_const_Heading" if state.constant_heading else ""
    comment = (
        f"{phase}{turn_str}_const_{speedType}_{rating}{const_hdg_str}"
    )
    if state.has_gps:
        comment = f"{comment}_{state.heading_to_fly}_Heading"
    if expedite:
        comment = f"{comment}_expedite"

    config_default = kwargs.get("config", None)
    validate_default_config(AC, config_default)

    buf = _init_vertical_buffer(
        AC, m_init, soc_init, state, Lat, Lon, hp_init=Hp_init
    )
    length_loop = 0.0
    go_on = True

    while go_on:
        mass_i = buf.mass[-1]
        hp_i = buf.Hp[-1]
        prev_cfg = buf.config[-1] if buf.config else None
        prev_soc = buf.SOC[-1] if AC.BADAFamily.BADAE else None

        out_of_envelope = False
        step_time = 0.0
        fuel_consumed_i = 0.0
        soc_i = prev_soc
        info = {}
        tas_i = cas_i = m_i_mach = esf_i = temp_const = 0.0

        for _ in itertools.repeat(None, m_iter):
            h_m = conv.ft2m(hp_i)
            theta, delta, sigma = atm.atmosphereProperties(
                h=h_m, deltaTemp=deltaTemp
            )
            temp_const = (theta * const.temp_0) / (
                theta * const.temp_0 - deltaTemp
            )

            if calculationType == "POINT" and AC.BADAFamily.BADAH:
                _, _, _, tas_point, _, _, _ = AC.ARPM.ARPMProcedure(
                    phase=phase,
                    h=h_m,
                    deltaTemp=deltaTemp,
                    mass=buf.mass[-1],
                    rating=rating,
                )
                v = conv.ms2kt(tas_point)
                speedType = "TAS"

            m_i_mach, cas_i, tas_i = atm.convertSpeed(
                v=v, speedType=speedType, theta=theta, delta=delta, sigma=sigma
            )

            env_cfg = resolve_config(
                AC, phase, h_m, cas_i, mass_i, deltaTemp, config_default, None
            )
            min_speed, max_speed = get_speed_bounds(
                AC, env_cfg, h_m, mass_i, theta, delta, deltaTemp
            )
            if not is_within_speed_envelope(hp_i, cas_i, min_speed, max_speed):
                out_of_envelope = True
                break

            nz = update_turn_rates(AC, state, tas_i)
            esf_i = AC.esf(
                h=h_m,
                M=m_i_mach,
                deltaTemp=deltaTemp,
                flightEvolution=f"const{speedType}",
            )
            step_time = length_loop - buf.time[-1]

            prop = _eval_rating_propulsion(
                AC=AC,
                phase=phase,
                rating=rating,
                h_m=h_m,
                theta=theta,
                delta=delta,
                m_i_mach=m_i_mach,
                cas_i=cas_i,
                tas_i=tas_i,
                mass_i=mass_i,
                delta_temp=deltaTemp,
                config_default=config_default,
                previous_config=prev_cfg,
                prev_soc=prev_soc,
            )
            info = _eval_rating_aero_and_rocd(
                AC=AC,
                prop=prop,
                phase=phase,
                h_m=h_m,
                theta=theta,
                delta=delta,
                sigma=sigma,
                temp_const=temp_const,
                m_i_mach=m_i_mach,
                cas_i=cas_i,
                tas_i=tas_i,
                mass_i=mass_i,
                nz=nz,
                bank_angle=state.bank_angle,
                esf_i=esf_i,
                delta_temp=deltaTemp,
                config_default=config_default,
                previous_config=prev_cfg,
                expedite=expedite,
                reduced_power=reducedPower,
                speed_brakes=speedBrakes,
            )

            if length_loop == 0.0:
                break

            step_rocd = (buf.ROCD[-1] + info["rocd_i"]) / 2.0
            hp_i = buf.Hp[-1] + step_rocd * step_time / 60.0
            mass_i, fuel_consumed_i, soc_i = integrate_fuel_or_soc(
                AC=AC,
                step_time_s=step_time,
                mass_const=mass_const,
                prev_mass=buf.mass[-1],
                prev_fuel_consumed=buf.FUELCONSUMED[-1]
                if not AC.BADAFamily.BADAE
                else 0.0,
                prev_fuel=buf.FUEL[-1] if not AC.BADAFamily.BADAE else None,
                curr_fuel=info["fuel_i"],
                prev_soc=prev_soc,
                prev_socr=buf.SOCr[-1] if AC.BADAFamily.BADAE else None,
                curr_socr=info["socr_i"],
            )

        if out_of_envelope:
            break

        go_on, write_output = _check_climb_ceiling(
            phase, info["rocd_i"], rocd_min, hp_i
        )
        if write_output:
            theta_end = atm.theta(h=conv.ft2m(hp_i), deltaTemp=deltaTemp)
            temp_const_end = (theta_end * const.temp_0) / (
                theta_end * const.temp_0 - deltaTemp
            )
            _record_vertical_step(
                AC=AC,
                buf=buf,
                state=state,
                info=info,
                hp_i=hp_i,
                tas_i=tas_i,
                cas_i=cas_i,
                m_i_mach=m_i_mach,
                esf_i=esf_i,
                temp_const=temp_const_end,
                ws_kt=wS,
                comment=comment,
                is_integrated_step=(length_loop != 0.0),
                append_hp_with_point=False,
                mass_i=mass_i,
                step_time=step_time,
                fuel_consumed_i=fuel_consumed_i,
                soc_i=soc_i,
                magnetic_declination_grid=magneticDeclinationGrid,
            )
            if go_on:
                length_loop, go_on = _advance_time_loop(
                    length_loop, step_length, length
                )

    return buf.to_dataframe()
