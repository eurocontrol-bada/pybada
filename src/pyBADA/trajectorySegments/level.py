"""Constant-speed level flight trajectory segment."""

import itertools
import warnings

from pyBADA import atmosphere as atm
from pyBADA import constants as const
from pyBADA import conversions as conv
from pyBADA import myTypes

from ._common import (
    TrajectoryBuffer,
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


def _eval_level_forces_and_fuel(
    AC,
    flight_phase: str,
    h_m: float,
    theta: float,
    delta: float,
    sigma: float,
    m_i: float,
    cas_i: float,
    tas_i: float,
    nz: float,
    bank_angle: float,
    delta_temp: float,
    config_default: str | None,
    previous_config: str | None,
    speed_brakes: myTypes.SpeedBrakes | None,
    soc_i: float | None,
):
    """Evaluate aircraft forces, power/thrust, and fuel/SOC rate at a step."""
    info = {
        "config_i": None,
        "hlid_i": None,
        "lg_i": None,
        "thr_i": None,
        "drag": None,
        "fuel_i": None,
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
        preq_i = AC.Preq(sigma=sigma, tas=tas_i, mass=m_i, phi=bank_angle)
        if AC.BADAFamily.BADAH:
            pav_i = AC.Pav(rating="MCNT", theta=theta, delta=delta)
            cp = AC.CP(Peng=preq_i)
            fuel_i = AC.ff(delta=delta, CP=cp)
            info.update(
                preq_i=preq_i, peng_i=preq_i, pav_i=pav_i, fuel_i=fuel_i
            )
        else:
            pav_i = AC.Pav(rating="MCNT", SOC=soc_i)
            pbat_i = AC.Pbat(Preq=preq_i, SOC=soc_i)
            socr_i = AC.SOCrate(Preq=preq_i, SOC=soc_i)
            pelc_i = preq_i / AC.eta
            ibat_i = AC.Ibat(P=pelc_i, SOC=soc_i)
            vbat_i = AC.Vbat(I=ibat_i, SOC=soc_i)
            vgbat_i = AC.Vocbat(SOC=soc_i) - AC.R0bat(SOC=soc_i) * ibat_i
            info.update(
                preq_i=preq_i,
                peng_i=preq_i,
                pav_i=pav_i,
                pbat_i=pbat_i,
                socr_i=socr_i,
                pelc_i=pelc_i,
                ibat_i=ibat_i,
                vbat_i=vbat_i,
                vgbat_i=vgbat_i,
            )

        if pav_i < preq_i:
            warnings.warn(
                "Power Available is lower than Power Required", UserWarning
            )
        return info

    cfg = resolve_config(
        AC,
        phase=flight_phase,
        h_m=h_m,
        cas_ms=cas_i,
        mass_kg=m_i,
        delta_temp=delta_temp,
        config_default=config_default,
        previous_config=previous_config,
    )
    info["config_i"] = cfg

    if AC.BADAFamily.BADA4:
        m_i_mach = atm.tas2Mach(v=tas_i, theta=theta)
        hlid_i, lg_i = AC.flightEnvelope.getAeroConfig(config=cfg)
        cl = AC.CL(M=m_i_mach, delta=delta, mass=m_i, nz=nz)
        cd = AC.CD(
            M=m_i_mach, CL=cl, HLid=hlid_i, LG=lg_i, speedBrakes=speed_brakes
        )
        drag = AC.D(M=m_i_mach, delta=delta, CD=cd)
        ct = AC.CT(Thrust=drag, delta=delta)
        fuel_i = AC.ff(
            CT=ct,
            delta=delta,
            theta=theta,
            M=m_i_mach,
            deltaTemp=delta_temp,
        )
        info.update(
            hlid_i=hlid_i, lg_i=lg_i, thr_i=drag, drag=drag, fuel_i=fuel_i
        )
    elif AC.BADAFamily.BADA3:
        cl = AC.CL(tas=tas_i, sigma=sigma, mass=m_i, nz=nz)
        cd = AC.CD(CL=cl, config=cfg, speedBrakes=speed_brakes)
        drag = AC.D(tas=tas_i, sigma=sigma, CD=cd)
        adapted = flight_phase == "Descent"
        fuel_i = AC.ff(
            flightPhase=flight_phase,
            v=tas_i,
            h=h_m,
            T=drag,
            config=cfg,
            adapted=adapted,
        )
        info.update(thr_i=drag, drag=drag, fuel_i=fuel_i)

    return info


def constantSpeedLevel(
    AC,
    lengthType,
    length,
    speedType,
    v,
    Hp_init,
    m_init,
    deltaTemp,
    maxRFL=float("Inf"),
    wS=0.0,
    turnMetrics=None,
    stepClimb=False,
    Lat=None,
    Lon=None,
    initialHeading=None,
    flightPhase="Cruise",
    magneticDeclinationGrid=None,
    speedBrakes: myTypes.SpeedBrakes | None = None,
    **kwargs,
):
    """Calculates time, fuel consumption, and trajectory parameters for a
    level flight segment at constant speed, with optional turns, constant
    heading, and step climb."""
    from .rating import constantSpeedRating

    state = resolve_turn_and_heading(
        turnMetrics, initialHeading, Lat, Lon, magneticDeclinationGrid
    )

    calculationType = kwargs.get("calculationType", "INTEGRATED")
    mass_const = calculationType == "POINT"

    soc_init = kwargs.get("SOC_init", 100) if AC.BADAFamily.BADAE else None
    step_length = kwargs.get(
        "step_length",
        10 if (AC.BADAFamily.BADAH or AC.BADAFamily.BADAE) else 100,
    )
    m_iter = kwargs.get("m_iter", 1 if AC.BADAFamily.BADAE else 2)
    hp_step = kwargs.get("HpStep", 2000)
    rocd_min = default_rocd_min(AC, kwargs)

    config_default = kwargs.get("config", None)
    validate_default_config(AC, config_default)

    level_off_str = "_levelOff" if flightPhase != "Cruise" else ""
    turn_str = "_turn" if state.turn_flight else ""
    if state.constant_heading:
        const_hdg_str = "_const_Heading"
    elif state.constant_heading is False or state.constant_heading is None:
        const_hdg_str = ""
    else:
        const_hdg_str = ""

    comment = f"{flightPhase}{level_off_str}{turn_str}_const_{speedType}{const_hdg_str}"
    if state.has_gps:
        comment = f"{comment}_{state.heading_to_fly}_Heading"

    buf = TrajectoryBuffer()
    soc_i = soc_init
    total_length = 0.0
    hp_i = Hp_init
    mass_i = m_init
    time_i = 0.0
    dist_i = 0.0
    fuel_consumed_i = 0.0

    lat_i = Lat
    lon_i = Lon
    mag_hdg_i = state.magnetic_heading
    true_hdg_i = state.true_heading

    while True:
        h_m = conv.ft2m(hp_i)
        theta, delta, sigma = atm.atmosphereProperties(
            h=h_m, deltaTemp=deltaTemp
        )
        m_i_spd, cas_i, tas_i = atm.convertSpeed(
            v=v, speedType=speedType, theta=theta, delta=delta, sigma=sigma
        )
        gs_i = conv.ms2kt(tas_i) - wS

        env_cfg = resolve_config(
            AC,
            phase="Cruise",
            h_m=h_m,
            cas_ms=cas_i,
            mass_kg=mass_i,
            delta_temp=deltaTemp,
            config_default=config_default,
            previous_config=None,
        )
        min_speed, max_speed = get_speed_bounds(
            AC, env_cfg, h_m, mass_i, theta, delta, deltaTemp
        )
        if not is_within_speed_envelope(hp_i, cas_i, min_speed, max_speed):
            break

        nz = update_turn_rates(AC, state, tas_i)

        if lengthType == "DISTANCE":
            step_distance = total_length - dist_i
            step_time = 3600.0 * step_distance / gs_i
        elif lengthType == "TIME":
            step_time = total_length - time_i
            step_distance = step_arc_distance_nm(state, tas_i, step_time, gs_i)
        else:
            raise ValueError(f"Unknown lengthType: {lengthType}")

        prev_cfg = buf.config[-1] if buf.config else None
        info = {}
        for _ in itertools.repeat(None, m_iter):
            info = _eval_level_forces_and_fuel(
                AC=AC,
                flight_phase=flightPhase,
                h_m=h_m,
                theta=theta,
                delta=delta,
                sigma=sigma,
                m_i=mass_i,
                cas_i=cas_i,
                tas_i=tas_i,
                nz=nz,
                bank_angle=state.bank_angle,
                delta_temp=deltaTemp,
                config_default=config_default,
                previous_config=prev_cfg,
                speed_brakes=speedBrakes,
                soc_i=soc_i,
            )

            if buf.time:
                time_i = buf.time[-1] + step_time
                dist_i = buf.dist[-1] + step_distance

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
                        magnetic_declination_grid=magneticDeclinationGrid,
                    )

                mass_i, fuel_consumed_i, soc_i = integrate_fuel_or_soc(
                    AC=AC,
                    step_time_s=step_time,
                    mass_const=mass_const,
                    prev_mass=buf.mass[-1],
                    prev_fuel_consumed=buf.FUELCONSUMED[-1]
                    if not AC.BADAFamily.BADAE
                    else 0.0,
                    prev_fuel=buf.FUEL[-1]
                    if not AC.BADAFamily.BADAE
                    else None,
                    curr_fuel=info["fuel_i"],
                    prev_soc=buf.SOC[-1] if AC.BADAFamily.BADAE else None,
                    prev_socr=buf.SOCr[-1] if AC.BADAFamily.BADAE else None,
                    curr_socr=info["socr_i"],
                )

        # Store end-of-step point
        buf.Hp.append(hp_i)
        buf.TAS.append(conv.ms2kt(tas_i))
        buf.CAS.append(conv.ms2kt(cas_i))
        buf.GS.append(gs_i)
        buf.M.append(m_i_spd)
        buf.ROCD.append(0.0)
        buf.Comment.append(comment)
        buf.mass.append(mass_i)
        buf.esf.append(0.0)
        buf.Slope.append(0.0)
        buf.acc.append(0.0)
        buf.BankAngle.append(state.bank_angle)
        buf.ROT.append(state.rate_of_turn)
        buf.time.append(time_i)
        buf.dist.append(dist_i)

        if state.has_gps:
            buf.LAT.append(lat_i)
            buf.LON.append(lon_i)
            buf.HDGMagnetic.append(mag_hdg_i)
            buf.HDGTrue.append(true_hdg_i)

        if not AC.BADAFamily.BADAE:
            buf.FUEL.append(info["fuel_i"])
            buf.FUELCONSUMED.append(fuel_consumed_i)

        if AC.BADAFamily.BADAH:
            buf.Preq.append(info["preq_i"])
            buf.Peng.append(info["peng_i"])
            buf.Pav.append(info["pav_i"])
        elif AC.BADAFamily.BADAE:
            buf.Pmec.append(info["peng_i"])
            buf.Pbat.append(info["pbat_i"])
            buf.SOCr.append(info["socr_i"])
            buf.SOC.append(soc_i)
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

        # Optional step climb for BADA3 and BADA4
        if (
            stepClimb
            and total_length != 0
            and (AC.BADAFamily.BADA4 or AC.BADAFamily.BADA3)
        ):
            next_hp = min(hp_i + hp_step, maxRFL)
            h_up_m = conv.ft2m(next_hp)
            th_up, del_up, sig_up = atm.atmosphereProperties(
                h=h_up_m, deltaTemp=deltaTemp
            )
            m_up, cas_up, tas_up = atm.convertSpeed(
                v=v,
                speedType=speedType,
                theta=th_up,
                delta=del_up,
                sigma=sig_up,
            )

            up_info = _eval_level_forces_and_fuel(
                AC=AC,
                flight_phase=flightPhase,
                h_m=h_up_m,
                theta=th_up,
                delta=del_up,
                sigma=sig_up,
                m_i=mass_i,
                cas_i=cas_up,
                tas_i=tas_up,
                nz=nz,
                bank_angle=state.bank_angle,
                delta_temp=deltaTemp,
                config_default=config_default,
                previous_config=buf.config[-1] if buf.config else None,
                speed_brakes=speedBrakes,
                soc_i=None,
            )
            fuel_up = up_info["fuel_i"]
            drag_up = up_info["drag"]
            cfg_up = up_info["config_i"]

            if (tas_up / fuel_up) > (tas_i / info["fuel_i"]):
                if AC.BADAFamily.BADA4:
                    thr_cl = AC.Thrust(
                        rating="MCMB",
                        delta=del_up,
                        theta=th_up,
                        M=m_up,
                        deltaTemp=deltaTemp,
                    )
                else:
                    thr_cl = AC.Thrust(
                        rating="MCMB",
                        v=tas_up,
                        h=h_up_m,
                        deltaTemp=deltaTemp,
                        config=cfg_up,
                    )

                esf_up = AC.esf(
                    h=h_up_m,
                    flightEvolution=f"const{speedType}",
                    M=m_up,
                    deltaTemp=deltaTemp,
                )
                temp_const_up = (th_up * const.temp_0) / (
                    th_up * const.temp_0 - deltaTemp
                )
                rocd_up = (
                    conv.m2ft(
                        (1.0 / temp_const_up)
                        * (thr_cl - drag_up)
                        * tas_up
                        * esf_up
                        / (mass_i * const.g)
                    )
                    * 60.0
                )

                if rocd_up >= rocd_min:
                    if speedType == "M":
                        speed_arg = m_up
                    elif speedType == "TAS":
                        speed_arg = conv.ms2kt(tas_up)
                    else:
                        speed_arg = conv.ms2kt(cas_up)

                    if state.has_gps:
                        ft_cl = constantSpeedRating(
                            AC=AC,
                            speedType=speedType,
                            v=speed_arg,
                            Hp_init=hp_i,
                            Hp_final=next_hp,
                            Hp_step=hp_step,
                            m_init=mass_i,
                            wS=wS,
                            deltaTemp=deltaTemp,
                            Lat=buf.LAT[-1],
                            Lon=buf.LON[-1],
                            initialHeading={
                                "magnetic": (
                                    buf.HDGMagnetic[-1]
                                    if state.heading_to_fly == "MAGNETIC"
                                    else None
                                ),
                                "true": (
                                    buf.HDGTrue[-1]
                                    if state.heading_to_fly == "TRUE"
                                    else None
                                ),
                                "constantHeading": state.constant_heading,
                            },
                            turnMetrics=turnMetrics,
                            magneticDeclinationGrid=magneticDeclinationGrid,
                        )
                    else:
                        ft_cl = constantSpeedRating(
                            AC=AC,
                            speedType=speedType,
                            v=speed_arg,
                            Hp_init=hp_i,
                            Hp_final=next_hp,
                            Hp_step=hp_step,
                            m_init=mass_i,
                            wS=wS,
                            deltaTemp=deltaTemp,
                            turnMetrics=turnMetrics,
                        )

                    length_cl = (
                        ft_cl["dist"].iloc[-1]
                        if lengthType == "DISTANCE"
                        else ft_cl["time"].iloc[-1]
                    )

                    if (total_length + length_cl) < length - step_length:
                        buf.Hp.extend(ft_cl["Hp"])
                        buf.TAS.extend(ft_cl["TAS"])
                        buf.CAS.extend(ft_cl["CAS"])
                        buf.GS.extend(ft_cl["GS"])
                        buf.M.extend(ft_cl["M"])
                        buf.esf.extend(ft_cl["ESF"])
                        buf.ROCD.extend(ft_cl["ROCD"])
                        buf.Slope.extend(ft_cl["slope"])
                        buf.acc.extend(ft_cl["acc"])
                        buf.THR.extend(ft_cl["THR"])
                        buf.DRAG.extend(ft_cl["DRAG"])
                        buf.config.extend(ft_cl["config"])
                        buf.FUEL.extend(ft_cl["FUEL"])
                        buf.mass.extend(ft_cl["mass"])
                        buf.BankAngle.extend(ft_cl["BankAngle"])
                        buf.ROT.extend(ft_cl["ROT"])
                        buf.Comment.extend(
                            f"{c}_stepClimb" for c in ft_cl["comment"]
                        )

                        if AC.BADAFamily.BADA4:
                            buf.HLid.extend(ft_cl["HLid"])
                            buf.LG.extend(ft_cl["LG"])

                        t_base = buf.time[-1]
                        buf.time.extend(t_base + val for val in ft_cl["time"])

                        d_base = buf.dist[-1]
                        buf.dist.extend(d_base + val for val in ft_cl["dist"])

                        f_base = buf.FUELCONSUMED[-1]
                        buf.FUELCONSUMED.extend(
                            f_base + val for val in ft_cl["FUELCONSUMED"]
                        )

                        if state.has_gps:
                            buf.LAT.extend(ft_cl["LAT"])
                            buf.LON.extend(ft_cl["LON"])
                            buf.HDGMagnetic.extend(ft_cl["HDGMagnetic"])
                            buf.HDGTrue.extend(ft_cl["HDGTrue"])

                        upper_info = _eval_level_forces_and_fuel(
                            AC=AC,
                            flight_phase=flightPhase,
                            h_m=h_up_m,
                            theta=th_up,
                            delta=del_up,
                            sigma=sig_up,
                            m_i=buf.mass[-1],
                            cas_i=cas_up,
                            tas_i=tas_up,
                            nz=nz,
                            bank_angle=state.bank_angle,
                            delta_temp=deltaTemp,
                            config_default=config_default,
                            previous_config=buf.config[-1]
                            if buf.config
                            else None,
                            speed_brakes=speedBrakes,
                            soc_i=None,
                        )

                        buf.Hp.append(buf.Hp[-1])
                        buf.TAS.append(buf.TAS[-1])
                        buf.CAS.append(buf.CAS[-1])
                        buf.GS.append(buf.GS[-1])
                        buf.esf.append(buf.esf[-1])
                        buf.M.append(buf.M[-1])
                        buf.ROCD.append(0)
                        buf.Comment.append(comment)
                        buf.Slope.append(0)
                        buf.acc.append(0)
                        buf.THR.append(upper_info["thr_i"])
                        buf.DRAG.append(upper_info["drag"])
                        buf.config.append(upper_info["config_i"])
                        buf.FUEL.append(upper_info["fuel_i"])
                        buf.FUELCONSUMED.append(buf.FUELCONSUMED[-1])
                        buf.mass.append(buf.mass[-1])
                        buf.BankAngle.append(buf.BankAngle[-1])
                        buf.ROT.append(buf.ROT[-1])
                        buf.time.append(buf.time[-1])
                        buf.dist.append(buf.dist[-1])

                        if state.has_gps:
                            buf.LAT.append(buf.LAT[-1])
                            buf.LON.append(buf.LON[-1])
                            buf.HDGMagnetic.append(buf.HDGMagnetic[-1])
                            buf.HDGTrue.append(buf.HDGTrue[-1])

                        if AC.BADAFamily.BADA4:
                            buf.HLid.append(upper_info["hlid_i"])
                            buf.LG.append(upper_info["lg_i"])

                        hp_i = buf.Hp[-1]
                        if lengthType == "DISTANCE":
                            total_length = buf.dist[-1]
                        elif lengthType == "TIME":
                            total_length = buf.time[-1]

        if total_length + step_length < length:
            total_length += step_length
        elif total_length < length:
            total_length = length
        else:
            break

    return buf.to_dataframe()
