"""Constant-speed, constant-ROCD trajectory segments (altitude- and time-based)."""

import itertools
import warnings
from math import cos, radians

from pyBADA import atmosphere as atm
from pyBADA import constants as const
from pyBADA import conversions as conv
from pyBADA import myTypes

from ._common import (
    TrajectoryBuffer,
    compute_slope_and_gs,
    default_rocd_min,
    get_speed_bounds,
    integrate_fuel_or_soc,
    is_within_speed_envelope,
    propagate_geodesic,
    resolve_config,
    resolve_turn_and_heading,
    step_arc_distance_nm,
    update_turn_rates,
    validate_default_config,
)


def _init_vertical_buffer(AC, m_init, soc_init, state, lat, lon, hp_init=None):
    """Initialize a TrajectoryBuffer for vertical climb/descent segments."""
    buf = TrajectoryBuffer()
    if hp_init is not None:
        buf.Hp.append(hp_init)
    buf.time.append(0.0)
    buf.dist.append(0.0)
    buf.mass.append(m_init)
    if not AC.BADAFamily.BADAE:
        buf.FUELCONSUMED.append(0.0)
    else:
        buf.SOC.append(soc_init)
    if state.has_gps:
        buf.LAT.append(lat)
        buf.LON.append(lon)
        buf.HDGMagnetic.append(state.magnetic_heading)
        buf.HDGTrue.append(state.true_heading)
    return buf


def _eval_target_rocd_step(
    AC,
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
    rocd_target_isu: float,
    rocd_target_fpm: float,
    delta_temp: float,
    config_default: str | None,
    previous_config: str | None,
    speed_brakes: myTypes.SpeedBrakes | None,
    prev_soc: float | None,
) -> dict:
    """Compute required thrust/power for a target ROCD, clamp to envelope,
    and return step performance quantities."""
    info = {
        "rocd_i": rocd_target_fpm,
        "fuel_i": None,
        "thr_i": None,
        "drag": None,
        "config_i": None,
        "hlid_i": None,
        "lg_i": None,
        "preq_i": None,
        "peng_i": None,
        "pav_i": None,
        "pbat_i": None,
        "socr_i": None,
        "pelc_i": None,
        "ibat_i": None,
        "vbat_i": None,
        "vgbat_i": None,
    }

    if AC.BADAFamily.BADAH or AC.BADAFamily.BADAE:
        preq_i = AC.Preq(sigma=sigma, tas=tas_i, mass=mass_i, phi=bank_angle)
        peng_i = AC.Peng_target(
            temp=theta * const.temp_0,
            deltaTemp=delta_temp,
            ROCD=rocd_target_isu,
            mass=mass_i,
            Preq=preq_i,
            ESF=esf_i,
        )
        p_min = 0.1 * AC.P0
        pav_i = (
            AC.Pav(rating="MTKF", theta=theta, delta=delta)
            if AC.BADAFamily.BADAH
            else AC.Pav(rating="MTKF", SOC=prev_soc)
        )

        if peng_i < p_min or peng_i > pav_i:
            peng_i = p_min if peng_i < p_min else pav_i
            rocd_i = (
                conv.m2ft(
                    AC.ROCD(
                        Peng=peng_i,
                        Preq=preq_i,
                        mass=mass_i,
                        ESF=esf_i,
                        theta=theta,
                        deltaTemp=delta_temp,
                    )
                )
                * 60.0
            )
        else:
            rocd_i = rocd_target_fpm

        info.update(rocd_i=rocd_i, preq_i=preq_i, peng_i=peng_i, pav_i=pav_i)

        if AC.BADAFamily.BADAH:
            cp = AC.CP(Peng=peng_i)
            info["fuel_i"] = AC.ff(delta=delta, CP=cp)
        else:
            pbat_i = AC.Pbat(Preq=peng_i, SOC=prev_soc)
            socr_i = AC.SOCrate(Preq=peng_i, SOC=prev_soc)
            pelc_i = peng_i / AC.eta
            ibat_i = AC.Ibat(P=pelc_i, SOC=prev_soc)
            vbat_i = AC.Vbat(I=ibat_i, SOC=prev_soc)
            vgbat_i = AC.Vocbat(SOC=prev_soc) - AC.R0bat(SOC=prev_soc) * ibat_i
            info.update(
                pbat_i=pbat_i,
                socr_i=socr_i,
                pelc_i=pelc_i,
                ibat_i=ibat_i,
                vbat_i=vbat_i,
                vgbat_i=vgbat_i,
            )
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
            M=m_i_mach, CL=cl, HLid=hlid_i, LG=lg_i, speedBrakes=speed_brakes
        )
        drag = AC.D(M=m_i_mach, delta=delta, CD=cd)
        thr_i = (
            rocd_target_isu * mass_i * const.g * temp_const / (tas_i * esf_i)
            + drag
        )

        thr_min = AC.Thrust(
            rating="LIDL",
            delta=delta,
            theta=theta,
            M=m_i_mach,
            deltaTemp=delta_temp,
        )
        thr_max = AC.Thrust(
            rating="MCMB",
            delta=delta,
            theta=theta,
            M=m_i_mach,
            deltaTemp=delta_temp,
        )

        if thr_i < thr_min:
            thr_i = thr_min
            fuel_i = AC.ff(
                rating="LIDL",
                delta=delta,
                theta=theta,
                M=m_i_mach,
                deltaTemp=delta_temp,
            )
            rocd_i = (
                conv.m2ft(
                    (1.0 / temp_const)
                    * (thr_i - drag)
                    * tas_i
                    * esf_i
                    / (mass_i * const.g)
                )
                * 60.0
            )
        elif thr_i > thr_max:
            thr_i = thr_max
            fuel_i = AC.ff(
                rating="MCMB",
                delta=delta,
                theta=theta,
                M=m_i_mach,
                deltaTemp=delta_temp,
            )
            rocd_i = (
                conv.m2ft(
                    (1.0 / temp_const)
                    * (thr_i - drag)
                    * tas_i
                    * esf_i
                    / (mass_i * const.g)
                )
                * 60.0
            )
        else:
            ct = AC.CT(Thrust=thr_i, delta=delta)
            fuel_i = AC.ff(
                CT=ct,
                delta=delta,
                theta=theta,
                M=m_i_mach,
                deltaTemp=delta_temp,
            )
            rocd_i = rocd_target_fpm

        info.update(
            rocd_i=rocd_i,
            fuel_i=fuel_i,
            thr_i=thr_i,
            drag=drag,
            hlid_i=hlid_i,
            lg_i=lg_i,
        )
        return info

    if AC.BADAFamily.BADA3:
        cl = AC.CL(tas=tas_i, sigma=sigma, mass=mass_i, nz=nz)
        cd = AC.CD(CL=cl, config=cfg, speedBrakes=speed_brakes)
        drag = AC.D(tas=tas_i, sigma=sigma, CD=cd)
        thr_i = (
            rocd_target_isu * mass_i * const.g * temp_const / (tas_i * esf_i)
            + drag
        )

        thr_min = AC.Thrust(
            rating="LIDL", v=tas_i, h=h_m, config="CR", deltaTemp=delta_temp
        )
        thr_max = AC.Thrust(
            rating="MCMB", v=tas_i, h=h_m, deltaTemp=delta_temp, config="CR"
        )

        if thr_i < thr_min:
            thr_i = thr_min
            fuel_i = AC.ff(
                flightPhase="Descent",
                v=tas_i,
                h=h_m,
                T=thr_min,
                config="CR",
                adapted=False,
            )
            rocd_i = (
                conv.m2ft(
                    (1.0 / temp_const)
                    * (thr_i - drag)
                    * tas_i
                    * esf_i
                    / (mass_i * const.g)
                )
                * 60.0
            )
        elif thr_i > thr_max:
            thr_i = thr_max
            fuel_i = AC.ff(
                flightPhase="Climb",
                v=tas_i,
                h=h_m,
                T=thr_max,
                config="CR",
                adapted=False,
            )
            rocd_i = (
                conv.m2ft(
                    (1.0 / temp_const)
                    * (thr_i - drag)
                    * tas_i
                    * esf_i
                    / (mass_i * const.g)
                )
                * 60.0
            )
        else:
            fuel_i = AC.ff(
                v=tas_i, h=h_m, T=thr_i, config=cfg, adapted=True
            )
            rocd_i = rocd_target_fpm

        info.update(rocd_i=rocd_i, fuel_i=fuel_i, thr_i=thr_i, drag=drag)

    return info


def _check_climb_ceiling(
    phase: str, rocd_i: float, rocd_min: float, hp_i: float
) -> tuple[bool, bool]:
    """Return (go_on, write_output) after checking climb ceiling limits."""
    if phase == "Climb" and rocd_i < 0:
        warnings.warn(
            f"Value ROCD = {rocd_i} [ft/min] is negative at the altitude {hp_i} [ft].",
            UserWarning,
        )
        return False, False
    if phase == "Climb" and rocd_i < rocd_min:
        warnings.warn(
            f"Value ROCD = {rocd_i} [ft/min] exceeds the service ceiling limit "
            f"defined by minimum ROCD = {rocd_min} [ft/min] at the altitude {hp_i} [ft].",
            UserWarning,
        )
        return False, True
    return True, True


def _record_vertical_step(
    AC,
    buf: TrajectoryBuffer,
    state,
    info: dict,
    hp_i: float,
    tas_i: float,
    cas_i: float,
    m_i_mach: float,
    esf_i: float,
    temp_const: float,
    ws_kt: float,
    comment: str,
    is_integrated_step: bool,
    append_hp_with_point: bool,
    mass_i: float,
    step_time: float,
    fuel_consumed_i: float,
    soc_i: float | None,
    magnetic_declination_grid=None,
) -> None:
    """Append point and integrated quantities for one vertical segment step."""
    rocd_i = info["rocd_i"]
    if append_hp_with_point:
        buf.Hp.append(hp_i)

    buf.TAS.append(conv.ms2kt(tas_i))
    buf.CAS.append(conv.ms2kt(cas_i))
    buf.M.append(m_i_mach)
    buf.ROCD.append(rocd_i)
    buf.esf.append(esf_i)
    buf.Comment.append(comment)

    if not AC.BADAFamily.BADAE:
        buf.FUEL.append(info["fuel_i"])

    if AC.BADAFamily.BADAH:
        buf.Peng.append(info["peng_i"])
        buf.Preq.append(info["preq_i"])
        buf.Pav.append(info["pav_i"])
    elif AC.BADAFamily.BADAE:
        buf.Pmec.append(info["peng_i"])
        buf.Pbat.append(info["pbat_i"])
        buf.SOCr.append(info["socr_i"])
        buf.Pelc.append(info["pelc_i"])
        buf.Ibat.append(info["ibat_i"])
        buf.Vbat.append(info["vbat_i"])
        buf.Vgbat.append(info["vgbat_i"])
    elif AC.BADAFamily.BADA3 or AC.BADAFamily.BADA4:
        buf.THR.append(info["thr_i"])
        buf.DRAG.append(info["drag"])
        buf.config.append(info["config_i"])

    if AC.BADAFamily.BADA4:
        buf.HLid.append(info["hlid_i"])
        buf.LG.append(info["lg_i"])

    gamma_i, gs_kt = compute_slope_and_gs(
        AC=AC,
        rocd_fpm=rocd_i,
        tas_ms=tas_i,
        temp_const=temp_const,
        ws_kt=ws_kt,
    )
    buf.GS.append(gs_kt)
    buf.Slope.append(gamma_i)
    buf.acc.append(0.0)
    buf.BankAngle.append(state.bank_angle)
    buf.ROT.append(state.rate_of_turn)

    if is_integrated_step:
        if not append_hp_with_point:
            buf.Hp.append(hp_i)
        if AC.BADAFamily.BADAE:
            buf.SOC.append(soc_i)
        else:
            buf.FUELCONSUMED.append(fuel_consumed_i)

        buf.mass.append(mass_i)
        buf.time.append(buf.time[-1] + step_time)

        step_tas = (buf.TAS[-2] + buf.TAS[-1]) / 2.0
        step_gamma = radians((buf.Slope[-2] + buf.Slope[-1]) / 2.0)
        step_gs = cos(step_gamma) * step_tas - ws_kt
        step_distance = step_arc_distance_nm(state, tas_i, step_time, step_gs)
        buf.dist.append(buf.dist[-1] + step_distance)

        if state.has_gps:
            lat_i, lon_i, true_hdg_i, mag_hdg_i = propagate_geodesic(
                state=state,
                prev_lat=buf.LAT[-1],
                prev_lon=buf.LON[-1],
                prev_true_hdg=buf.HDGTrue[-1],
                prev_mag_hdg=buf.HDGMagnetic[-1],
                step_distance_nm=step_distance,
                step_time_s=step_time,
                tas_ms=tas_i,
                magnetic_declination_grid=magnetic_declination_grid,
            )
            buf.LAT.append(lat_i)
            buf.LON.append(lon_i)
            buf.HDGMagnetic.append(mag_hdg_i)
            buf.HDGTrue.append(true_hdg_i)


def _advance_altitude(
    phase: str, hp_i: float, hp_step: float, hp_final: float
) -> tuple[float, bool]:
    """Compute next altitude step and whether iteration should continue."""
    hp_next = hp_i + hp_step
    if phase == "Climb":
        if hp_next < hp_final:
            return hp_next - (hp_i % hp_step), True
        if hp_i < hp_final:
            return hp_final, True
        return hp_i, False

    if hp_next > hp_final:
        return hp_next - (hp_i % hp_step), True
    if hp_i > hp_final:
        return hp_final, True
    return hp_i, False


def _advance_time_loop(
    length_loop: float, step_length: float, length: float
) -> tuple[float, bool]:
    """Advance elapsed target time for time-based segment loops."""
    if length_loop + step_length < length:
        return length_loop + step_length, True
    if length_loop < length:
        return length, True
    return length_loop, False


def constantSpeedROCD(
    AC,
    speedType,
    v,
    Hp_init,
    Hp_final,
    ROCDtarget,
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
    at constant speed and target ROCD [ft/min]."""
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

    if phase == "Climb" and ROCDtarget < 0:
        ROCDtarget = abs(ROCDtarget)
        print("ROCDtarget for Climb should be positive")
    elif phase == "Descent" and ROCDtarget > 0:
        ROCDtarget = -ROCDtarget
        print("ROCDtarget for Descent should be negative")

    turn_str = "_turn" if state.turn_flight else ""
    const_hdg_str = "_const_Heading" if state.constant_heading else ""
    comment = f"{phase}{turn_str}_const_ROCD_{speedType}{const_hdg_str}"
    if state.has_gps:
        comment = f"{comment}_{state.heading_to_fly}_Heading"

    config_default = kwargs.get("config", None)
    validate_default_config(AC, config_default)

    rocd_isu = conv.ft2m(ROCDtarget) / 60.0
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

        esf_i = AC.esf(
            h=h_m,
            M=m_i_mach,
            deltaTemp=deltaTemp,
            flightEvolution=f"const{speedType}",
        )
        nz = update_turn_rates(AC, state, tas_i)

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
                rocd_target_fpm=ROCDtarget,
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


def constantSpeedROCD_time(
    AC,
    length,
    speedType,
    v,
    Hp_init,
    ROCDtarget,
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
    at constant speed and target ROCD [ft/min]."""
    state = resolve_turn_and_heading(
        turnMetrics, initialHeading, Lat, Lon, magneticDeclinationGrid
    )

    calculationType = kwargs.get("calculationType", "INTEGRATED")
    mass_const = calculationType == "POINT"
    soc_init = kwargs.get("SOC_init", 100) if AC.BADAFamily.BADAE else None
    step_length = kwargs.get("step_length", 1)
    rocd_min = default_rocd_min(AC, kwargs)
    m_iter = kwargs.get("m_iter", 5)

    if ROCDtarget < 0:
        phase = "Descent"
    elif ROCDtarget > 0:
        phase = "Climb"
    else:
        print("ROCDtarget should be different from 0")
        phase = "Climb"

    turn_str = "_turn" if state.turn_flight else ""
    const_hdg_str = "_const_Heading" if state.constant_heading else ""
    comment = f"{phase}{turn_str}_const_ROCD_{speedType}{const_hdg_str}"
    if state.has_gps:
        comment = f"{comment}_{state.heading_to_fly}_Heading"

    config_default = kwargs.get("config", None)
    validate_default_config(AC, config_default)

    rocd_isu = conv.ft2m(ROCDtarget) / 60.0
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

            esf_i = AC.esf(
                h=h_m,
                M=m_i_mach,
                deltaTemp=deltaTemp,
                flightEvolution=f"const{speedType}",
            )
            nz = update_turn_rates(AC, state, tas_i)
            step_time = length_loop - buf.time[-1]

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
                rocd_target_fpm=ROCDtarget,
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
