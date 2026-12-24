"""Constant-speed, constant-slope trajectory segments (altitude- and time-based)."""

import itertools
import warnings
from math import sin, tan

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
    _eval_target_rocd_step,
    _init_vertical_buffer,
    _record_vertical_step,
)


def _slope_to_rocd_isu(
    AC, slope_deg: float, tas_ms: float, temp_const: float
) -> float:
    """Convert target flight-path slope [deg] to target ROCD [m/s]."""
    slope_rad = conv.deg2rad(slope_deg)
    trig = tan(slope_rad) if AC.BADAFamily.BADAE else sin(slope_rad)
    return trig * tas_ms / temp_const


def constantSpeedSlope(
    AC,
    speedType,
    v,
    Hp_init,
    Hp_final,
    slopetarget,
    m_init,
    deltaTemp,
    wS=0.0,
    turnMetrics=None,
    Lat=None,
    Lon=None,
    initialHeading=None,
    reducedPower=None,
    directionOfTurn=None,
    magneticDeclinationGrid=None,
    speedBrakes: myTypes.SpeedBrakes | None = None,
    **kwargs,
):
    """Computes a climb or descent trajectory between Hp_init and Hp_final
    at constant speed and target flight-path slope [deg]."""
    state = resolve_turn_and_heading(
        turnMetrics, initialHeading, Lat, Lon, magneticDeclinationGrid
    )

    calculationType = kwargs.get("calculationType", "INTEGRATED")
    mass_const = calculationType == "POINT"
    soc_init = kwargs.get("SOC_init", 100) if AC.BADAFamily.BADAE else None
    hp_step = kwargs.get(
        "Hp_step",
        500 if (AC.BADAFamily.BADAH or AC.BADAFamily.BADAE) else 1000,
    )
    rocd_min = default_rocd_min(AC, kwargs)
    m_iter = kwargs.get("m_iter", 5)

    if Hp_init < Hp_final:
        phase = "Climb"
    else:
        phase = "Descent"
        hp_step = -hp_step

    if phase == "Climb" and slopetarget < 0:
        slopetarget = abs(slopetarget)
        print("Slopetarget for Climb should be positive")
    elif phase == "Descent" and slopetarget > 0:
        slopetarget = -slopetarget
        print("Slopetarget for Descent should be negative")

    turn_str = "_turn" if state.turn_flight else ""
    const_hdg_str = "_const_Heading" if state.constant_heading else ""
    comment = f"{phase}{turn_str}_const_Slope_{speedType}{const_hdg_str}"
    if state.has_gps:
        comment = f"{comment}_{state.heading_to_fly}_Heading"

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
                rating="ARPM",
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
        if min_speed is None or max_speed is None:
            warnings.warn(
                f"Aircraft out of speed flight envelope at {hp_i} ft - "
                "unable to calculate min/max speed"
            )
            break
        if (phase == "Climb" and hp_i < Hp_final) or (
            phase == "Descent" and hp_i > Hp_final
        ):
            if not is_within_speed_envelope(hp_i, cas_i, min_speed, max_speed):
                break

        nz = update_turn_rates(AC, state, tas_i)
        esf_i = AC.esf(
            h=h_m,
            M=m_i_mach,
            deltaTemp=deltaTemp,
            flightEvolution=f"const{speedType}",
        )
        rocd_isu = _slope_to_rocd_isu(AC, slopetarget, tas_i, temp_const)
        rocd_target_fpm = conv.m2ft(rocd_isu) * 60.0

        prev_cfg = buf.config[-1] if buf.config else None
        prev_soc = buf.SOC[-1] if AC.BADAFamily.BADAE else None
        step_time = 0.0
        fuel_consumed_i = 0.0
        soc_i = prev_soc
        info = {}

        for _ in itertools.repeat(None, m_iter):
            info = _eval_target_rocd_step(
                AC=AC,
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
                rocd_target_isu=rocd_isu,
                rocd_target_fpm=rocd_target_fpm,
                delta_temp=deltaTemp,
                config_default=config_default,
                previous_config=prev_cfg,
                speed_brakes=speedBrakes,
                prev_soc=prev_soc,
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


def constantSpeedSlope_time(
    AC,
    length,
    speedType,
    v,
    Hp_init,
    slopetarget,
    m_init,
    deltaTemp,
    wS=0.0,
    turnMetrics=None,
    Lat=None,
    Lon=None,
    initialHeading=None,
    reducedPower=None,
    directionOfTurn=None,
    magneticDeclinationGrid=None,
    speedBrakes: myTypes.SpeedBrakes | None = None,
    **kwargs,
):
    """Computes a climb or descent trajectory over a fixed duration [s]
    at constant speed and target flight-path slope [deg]."""
    state = resolve_turn_and_heading(
        turnMetrics, initialHeading, Lat, Lon, magneticDeclinationGrid
    )

    calculationType = kwargs.get("calculationType", "INTEGRATED")
    mass_const = calculationType == "POINT"
    soc_init = kwargs.get("SOC_init", 100) if AC.BADAFamily.BADAE else None
    step_length = kwargs.get("step_length", 1)
    rocd_min = default_rocd_min(AC, kwargs)
    m_iter = kwargs.get("m_iter", 5)

    if slopetarget < 0:
        phase = "Descent"
    elif slopetarget > 0:
        phase = "Climb"
    else:
        print("Slopetarget should be different from 0")
        phase = "Climb"

    turn_str = "_turn" if state.turn_flight else ""
    const_hdg_str = "_const_Heading" if state.constant_heading else ""
    comment = f"{phase}{turn_str}_const_Slope_{speedType}{const_hdg_str}"
    if state.has_gps:
        comment = f"{comment}_{state.heading_to_fly}_Heading"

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
                    rating="ARPM",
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
            rocd_isu = _slope_to_rocd_isu(AC, slopetarget, tas_i, temp_const)
            rocd_target_fpm = conv.m2ft(rocd_isu) * 60.0

            info = _eval_target_rocd_step(
                AC=AC,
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
                rocd_target_isu=rocd_isu,
                rocd_target_fpm=rocd_target_fpm,
                delta_temp=deltaTemp,
                config_default=config_default,
                previous_config=prev_cfg,
                speed_brakes=speedBrakes,
                prev_soc=prev_soc,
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
