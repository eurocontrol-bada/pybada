"""Acceleration and deceleration trajectory segments (speed- and time-based)."""

import itertools
import warnings
from math import cos, radians, sin, tan

from pyBADA import atmosphere as atm
from pyBADA import constants as const
from pyBADA import conversions as conv
from pyBADA import myTypes, utils

from ._common import (
    TrajectoryBuffer,
    compute_slope_and_gs,
    integrate_fuel_or_soc,
    propagate_geodesic,
    resolve_config,
    resolve_turn_and_heading,
    step_arc_distance_nm,
    target,
    update_turn_rates,
    validate_default_config,
)
from .rocd import _advance_time_loop, _init_vertical_buffer


def _normalize_control_target(
    control_target: target | None,
    phase: str,
    speed_evol: str,
    warn_esf: bool = True,
) -> target:
    """Clone and normalize controlTarget signs/consistency without mutating input."""
    if control_target is None:
        ct = target()
    else:
        ct = target(
            ROCDtarget=control_target.ROCDtarget,
            slopetarget=control_target.slopetarget,
            acctarget=control_target.acctarget,
            ESFtarget=control_target.ESFtarget,
        )

    if phase == "Climb":
        if ct.slopetarget is not None and ct.slopetarget < 0:
            ct.slopetarget = abs(ct.slopetarget)
            print("Slopetarget for Climb should be positive")
        if ct.ROCDtarget is not None and ct.ROCDtarget < 0:
            ct.ROCDtarget = abs(ct.ROCDtarget)
            print("ROCDtarget for Climb should be positive")
    elif phase == "Descent":
        if ct.slopetarget is not None and ct.slopetarget > 0:
            ct.slopetarget = -ct.slopetarget
            print("Slopetarget for Descent should be negative")
        if ct.ROCDtarget is not None and ct.ROCDtarget > 0:
            ct.ROCDtarget = -ct.ROCDtarget
            print("ROCDtarget for Descent should be negative")

    def _emit_esf_msg(msg: str) -> None:
        if warn_esf:
            warnings.warn(msg)
        else:
            print(msg)

    if phase == "Cruise":
        if ct.ESFtarget is not None and ct.ESFtarget != 0:
            ct.ESFtarget = 0
    elif phase == "Climb" and ct.ESFtarget is not None:
        if speed_evol == "acc" and ct.ESFtarget > 1:
            _emit_esf_msg("ESFtarget for acceleration in Climb should be < 1")
        if speed_evol == "dec" and ct.ESFtarget < 1:
            _emit_esf_msg("ESFtarget for deceleration in Climb should be > 1")
    elif phase == "Descent" and ct.ESFtarget is not None:
        if speed_evol == "acc" and ct.ESFtarget < 1:
            _emit_esf_msg(
                "ESFtarget for acceleration in Descent should be > 1"
            )
        if speed_evol == "dec" and ct.ESFtarget > 1:
            _emit_esf_msg(
                "ESFtarget for deceleration in Descent should be < 1"
            )

    if speed_evol == "acc" and ct.acctarget is not None and ct.acctarget < 0:
        ct.acctarget = abs(ct.acctarget)
        print("Acctarget in acceleration should be > 1")
    elif speed_evol == "dec" and ct.acctarget is not None and ct.acctarget > 0:
        ct.acctarget = -ct.acctarget
        print("Acctarget in deceleration should be < 1")

    if ct.ROCDtarget is not None and ct.slopetarget is not None:
        print("Both ROCD and SLOPE target provided, priority given to SLOPE")

    return ct


def _resolve_acc_dec_law(
    AC, ct: target, phase: str, speed_evol: str, kwargs: dict
) -> tuple[float | None, str | None, str]:
    """Determine (ESFc, rating, maxRating) from controlTarget and phase."""
    if ct.ESFtarget is not None:
        esfc = ct.ESFtarget
    elif ct.ROCDtarget is not None or ct.slopetarget is not None:
        esfc = None
    elif ct.acctarget is not None:
        esfc = None
        if phase == "Cruise":
            ct.ROCDtarget = 0
    else:
        if (phase == "Climb" and speed_evol == "acc") or (
            phase == "Descent" and speed_evol == "dec"
        ):
            esfc = 0.3
        elif (phase == "Climb" and speed_evol == "dec") or (
            phase == "Descent" and speed_evol == "acc"
        ):
            esfc = 1.7
        elif phase == "Cruise":
            esfc = 0
        else:
            esfc = None

    if "maxRating" not in kwargs:
        max_rating = (
            "MTKF" if (AC.BADAFamily.BADAH or AC.BADAFamily.BADAE) else "MCMB"
        )
    else:
        max_rating = utils.checkArgument("maxRating", **kwargs)

    if (ct.ROCDtarget is not None or ct.slopetarget is not None) and (
        ct.ESFtarget is not None or ct.acctarget is not None
    ):
        rating = None
    elif phase == "Climb" or (phase == "Cruise" and speed_evol == "acc"):
        rating = max_rating
    elif phase == "Descent" or (phase == "Cruise" and speed_evol == "dec"):
        rating = (
            "UNKNOWN"
            if (AC.BADAFamily.BADAH or AC.BADAFamily.BADAE)
            else "LIDL"
        )
    else:
        rating = None

    return esfc, rating, max_rating


def _build_acc_dec_comment(
    phase: str, speed_evol: str, speed_type: str, ct: target, state
) -> str:
    """Build descriptive comment string for acc/dec segments."""
    target_comment = ""
    if ct.ROCDtarget is not None:
        target_comment += "_ROCDtarget"
    if ct.slopetarget is not None:
        target_comment += "_slopetarget"
    if ct.acctarget is not None:
        target_comment += "_acctarget"
    if ct.ESFtarget is not None:
        target_comment += "_ESFtarget"

    turn_str = "_turn" if state.turn_flight else ""
    const_hdg_str = "_const_Heading" if state.constant_heading else ""
    comment = (
        f"{phase}{turn_str}_{speed_evol}_{speed_type}"
        f"{target_comment}{const_hdg_str}"
    )
    if state.has_gps:
        comment = f"{comment}_{state.heading_to_fly}_Heading"
    return comment


def _eval_acc_dec_step(
    AC,
    phase: str,
    ct: target,
    esfc: float | None,
    rating: str | None,
    max_rating: str,
    rocd_target_isu: float | None,
    slope_target_rad: float | None,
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
    delta_temp: float,
    config_default: str | None,
    previous_config: str | None,
    speed_brakes: myTypes.SpeedBrakes | None,
    prev_soc: float | None,
) -> dict:
    """Evaluate propulsion, drag/Preq, ROCD, ESF, and acceleration for one step."""
    info = {
        "rocd_i": 0.0,
        "esf_i": 0.0,
        "dvdt_i": 0.0,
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

    dh_dt_i = 0.0
    if ct.slopetarget is not None:
        dh_dt_i = (
            tas_i * tan(slope_target_rad)
            if AC.BADAFamily.BADAE
            else tas_i * sin(slope_target_rad)
        )
    elif ct.ROCDtarget is not None:
        dh_dt_i = rocd_target_isu * temp_const

    pe_i = 0.0

    if AC.BADAFamily.BADAH or AC.BADAFamily.BADAE:
        preq_i = AC.Preq(sigma=sigma, tas=tas_i, mass=mass_i, phi=bank_angle)
        p_min = 0.1 * AC.P0
        pav_max = (
            AC.Pav(rating=max_rating, theta=theta, delta=delta)
            if AC.BADAFamily.BADAH
            else AC.Pav(rating=max_rating, SOC=prev_soc)
        )

        if rating is None:
            if esfc is not None:
                p_i = dh_dt_i * mass_i * const.g / esfc + preq_i
            elif ct.acctarget is not None:
                p_i = (
                    dh_dt_i * mass_i * const.g
                    + mass_i * tas_i * ct.acctarget
                    + preq_i
                )
            else:
                print("Error: neither ESF nor acc target provided")
                p_i = preq_i

            p_i = max(p_min, min(pav_max, p_i))
            pav_i = pav_max
        elif rating == "UNKNOWN":
            p_i = p_min
            pav_i = pav_max
        else:
            p_i = (
                AC.Pav(rating=rating, theta=theta, delta=delta)
                if AC.BADAFamily.BADAH
                else AC.Pav(rating=rating, SOC=prev_soc)
            )
            pav_i = p_i

        pe_i = p_i - preq_i
        info.update(preq_i=preq_i, peng_i=p_i, pav_i=pav_i)

        if AC.BADAFamily.BADAH:
            cp = AC.CP(Peng=p_i)
            info["fuel_i"] = AC.ff(delta=delta, CP=cp)
        else:
            pbat_i = AC.Pbat(Preq=p_i, SOC=prev_soc)
            socr_i = AC.SOCrate(Preq=p_i, SOC=prev_soc)
            pelc_i = p_i / AC.eta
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

    elif AC.BADAFamily.BADA4:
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
        hlid_i, lg_i = AC.flightEnvelope.getAeroConfig(config=cfg)
        cl = AC.CL(M=m_i_mach, delta=delta, mass=mass_i, nz=nz)
        cd = AC.CD(
            M=m_i_mach, CL=cl, HLid=hlid_i, LG=lg_i, speedBrakes=speed_brakes
        )
        drag = AC.D(M=m_i_mach, delta=delta, CD=cd)

        if rating is None:
            if esfc is not None:
                thr_i = dh_dt_i * mass_i * const.g / (tas_i * esfc) + drag
            elif ct.acctarget is not None:
                thr_i = (
                    dh_dt_i * mass_i * const.g / tas_i
                    + mass_i * ct.acctarget
                    + drag
                )
            else:
                print("Error: neither ESF nor acc target provided")
                thr_i = drag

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
            elif thr_i > thr_max:
                thr_i = thr_max
                fuel_i = AC.ff(
                    rating="MCMB",
                    delta=delta,
                    theta=theta,
                    M=m_i_mach,
                    deltaTemp=delta_temp,
                )
            else:
                ct_val = AC.CT(Thrust=thr_i, delta=delta)
                fuel_i = AC.ff(
                    CT=ct_val,
                    delta=delta,
                    theta=theta,
                    M=m_i_mach,
                    deltaTemp=delta_temp,
                )
        else:
            thr_i = AC.Thrust(
                rating=rating,
                delta=delta,
                theta=theta,
                M=m_i_mach,
                deltaTemp=delta_temp,
            )
            ct_val = AC.CT(Thrust=thr_i, delta=delta)
            fuel_i = AC.ff(
                CT=ct_val,
                delta=delta,
                theta=theta,
                M=m_i_mach,
                deltaTemp=delta_temp,
            )

        pe_i = (thr_i - drag) * tas_i
        info.update(
            config_i=cfg,
            hlid_i=hlid_i,
            lg_i=lg_i,
            thr_i=thr_i,
            drag=drag,
            fuel_i=fuel_i,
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
        cl = AC.CL(tas=tas_i, sigma=sigma, mass=mass_i, nz=nz)
        cd = AC.CD(CL=cl, config=cfg, speedBrakes=speed_brakes)
        drag = AC.D(tas=tas_i, sigma=sigma, CD=cd)

        if rating is None:
            if esfc is not None:
                thr_i = dh_dt_i * mass_i * const.g / (tas_i * esfc) + drag
            elif ct.acctarget is not None:
                thr_i = (
                    dh_dt_i * mass_i * const.g / tas_i
                    + mass_i * ct.acctarget
                    + drag
                )
            else:
                print("Error: neither ESF nor acc target provided")
                thr_i = drag

            thr_min = AC.Thrust(
                rating="LIDL",
                v=tas_i,
                h=h_m,
                config="CR",
                deltaTemp=delta_temp,
            )
            thr_max = AC.Thrust(
                rating="MCMB",
                v=tas_i,
                h=h_m,
                config="CR",
                deltaTemp=delta_temp,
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
            else:
                fuel_i = AC.ff(
                    v=tas_i, h=h_m, T=thr_i, config=cfg, adapted=True
                )
        else:
            thr_i = AC.Thrust(
                rating=rating,
                v=tas_i,
                h=h_m,
                config=cfg,
                deltaTemp=delta_temp,
            )
            if rating in ("MCMB", "MTKF"):
                ff_phase = "Climb"
            elif rating == "MCRZ":
                ff_phase = "Cruise"
            else:
                ff_phase = "Descent"
            fuel_i = AC.ff(
                flightPhase=ff_phase, v=tas_i, h=h_m, T=thr_i, config=cfg
            )

        pe_i = (thr_i - drag) * tas_i
        info.update(config_i=cfg, thr_i=thr_i, drag=drag, fuel_i=fuel_i)

    # Split excess power into climb power (PC_i) and acceleration (dVdtisu_i)
    if esfc is not None:
        esf_i = esfc
        pc_i = pe_i * esf_i
        dhdtisu = pc_i / (mass_i * const.g)
        rocd_i = conv.m2ft(dhdtisu / temp_const) * 60.0
    elif ct.acctarget is not None:
        pa_i = mass_i * tas_i * ct.acctarget
        if abs(pa_i) > abs(pe_i):
            pa_i = pe_i
        pc_i = pe_i - pa_i
        esf_i = pc_i / pe_i if pe_i != 0 else 0.0
        dhdtisu = pc_i / (mass_i * const.g)
        rocd_i = conv.m2ft(dhdtisu / temp_const) * 60.0
    elif ct.slopetarget is not None or ct.ROCDtarget is not None:
        dhdtisu = dh_dt_i
        rocd_i = conv.m2ft(dhdtisu / temp_const) * 60.0
        pc_i = dh_dt_i * mass_i * const.g
        esf_i = pc_i / pe_i if pe_i != 0 else float("inf")
    else:
        print("Error: unexpected combination of targets")
        pc_i = 0.0
        esf_i = 0.0
        rocd_i = 0.0

    denom = mass_i * (tas_i + 0.5) if tas_i == 0 else mass_i * tas_i
    dvdt_i = (pe_i - pc_i) / denom

    info.update(rocd_i=rocd_i, esf_i=esf_i, dvdt_i=dvdt_i)
    return info


def _record_acc_dec_step(
    AC,
    buf: TrajectoryBuffer,
    state,
    info: dict,
    hp_i: float,
    tas_i: float,
    cas_i: float,
    m_i_mach: float,
    delta_temp: float,
    ws_kt: float,
    comment: str,
    is_integrated_step: bool,
    mass_i: float,
    step_time: float,
    fuel_consumed_i: float,
    soc_i: float | None,
    magnetic_declination_grid=None,
) -> None:
    """Append point and integrated quantities for one acc/dec step."""
    buf.TAS.append(conv.ms2kt(tas_i))
    buf.CAS.append(conv.ms2kt(cas_i))
    buf.M.append(m_i_mach)
    buf.acc.append(info["dvdt_i"])
    buf.ROCD.append(info["rocd_i"])
    buf.esf.append(info["esf_i"])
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

    theta_end = atm.theta(h=conv.ft2m(hp_i), deltaTemp=delta_temp)
    temp_const_end = (theta_end * const.temp_0) / (
        theta_end * const.temp_0 - delta_temp
    )
    gamma_i, gs_kt = compute_slope_and_gs(
        AC=AC,
        rocd_fpm=info["rocd_i"],
        tas_ms=tas_i,
        temp_const=temp_const_end,
        ws_kt=ws_kt,
    )
    buf.GS.append(gs_kt)
    buf.Slope.append(gamma_i)
    buf.BankAngle.append(state.bank_angle)
    buf.ROT.append(state.rate_of_turn)

    if is_integrated_step:
        if AC.BADAFamily.BADAE:
            buf.SOC.append(soc_i)
        else:
            buf.FUELCONSUMED.append(fuel_consumed_i)

        buf.Hp.append(hp_i)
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


def accDec(
    AC,
    speedType,
    v_init,
    v_final,
    phase,
    Hp_init,
    m_init,
    deltaTemp,
    wS=0.0,
    turnMetrics=None,
    controlTarget=None,
    Lat=None,
    Lon=None,
    initialHeading=None,
    reducedPower=None,
    magneticDeclinationGrid=None,
    speedBrakes: myTypes.SpeedBrakes | None = None,
    suppressWarnings=False,
    **kwargs,
):
    """Calculates trajectory parameters for an acceleration or deceleration
    from v_init to v_final during climb, cruise, or descent."""
    with warnings.catch_warnings():
        if suppressWarnings:
            warnings.simplefilter("ignore")

        state = resolve_turn_and_heading(
            turnMetrics, initialHeading, Lat, Lon, magneticDeclinationGrid
        )

        calculationType = kwargs.get("calculationType", "INTEGRATED")
        mass_const = calculationType == "POINT"
        soc_init = kwargs.get("SOC_init", 100) if AC.BADAFamily.BADAE else None
        speed_step = kwargs.get(
            "speed_step", 0.01 if speedType == "M" else 5.0
        )
        m_iter = kwargs.get("m_iter", 5 if AC.BADAFamily.BADAE else 10)

        if v_init < v_final:
            speed_evol = "acc"
        else:
            speed_evol = "dec"
            speed_step = -speed_step

        ct = _normalize_control_target(
            controlTarget, phase, speed_evol, warn_esf=True
        )
        esfc, rating, max_rating = _resolve_acc_dec_law(
            AC, ct, phase, speed_evol, kwargs
        )
        comment = _build_acc_dec_comment(
            phase, speed_evol, speedType, ct, state
        )

        rocd_target_isu = (
            conv.ft2m(ct.ROCDtarget) / 60.0
            if ct.ROCDtarget is not None
            else None
        )
        slope_target_rad = (
            conv.deg2rad(ct.slopetarget)
            if ct.slopetarget is not None
            else None
        )

        config_default = kwargs.get("config", None)
        validate_default_config(AC, config_default)

        buf = _init_vertical_buffer(
            AC, m_init, soc_init, state, Lat, Lon, hp_init=Hp_init
        )

        v_i = v_init
        go_on = True

        while go_on:
            mass_i = buf.mass[-1]
            hp_i = buf.Hp[-1]
            prev_cfg = buf.config[-1] if buf.config else None
            prev_soc = buf.SOC[-1] if AC.BADAFamily.BADAE else None

            step_time = 0.0
            fuel_consumed_i = 0.0
            soc_i = prev_soc
            info = {}
            tas_i = cas_i = m_i_mach = 0.0
            zero_accel = False

            for _ in itertools.repeat(None, m_iter):
                h_m = conv.ft2m(hp_i)
                theta, delta, sigma = atm.atmosphereProperties(
                    h=h_m, deltaTemp=deltaTemp
                )
                temp_const = (theta * const.temp_0) / (
                    theta * const.temp_0 - deltaTemp
                )
                m_i_mach, cas_i, tas_i = atm.convertSpeed(
                    v=v_i,
                    speedType=speedType,
                    theta=theta,
                    delta=delta,
                    sigma=sigma,
                )
                nz = update_turn_rates(AC, state, tas_i)

                info = _eval_acc_dec_step(
                    AC=AC,
                    phase=phase,
                    ct=ct,
                    esfc=esfc,
                    rating=rating,
                    max_rating=max_rating,
                    rocd_target_isu=rocd_target_isu,
                    slope_target_rad=slope_target_rad,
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
                    delta_temp=deltaTemp,
                    config_default=config_default,
                    previous_config=prev_cfg,
                    speed_brakes=speedBrakes,
                    prev_soc=prev_soc,
                )

                if v_i == v_init:
                    break

                step_dvdt = (buf.acc[-1] + info["dvdt_i"]) / 2.0
                if step_dvdt == 0.0:
                    warnings.warn(
                        f"Zero average acceleration at speed {v_i}; "
                        "stopping accDec segment.",
                        UserWarning,
                    )
                    zero_accel = True
                    break

                step_time = (tas_i - conv.kt2ms(buf.TAS[-1])) / step_dvdt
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
                    prev_fuel=buf.FUEL[-1]
                    if not AC.BADAFamily.BADAE
                    else None,
                    curr_fuel=info["fuel_i"],
                    prev_soc=prev_soc,
                    prev_socr=buf.SOCr[-1] if AC.BADAFamily.BADAE else None,
                    curr_socr=info["socr_i"],
                )

            if zero_accel:
                break

            _record_acc_dec_step(
                AC=AC,
                buf=buf,
                state=state,
                info=info,
                hp_i=hp_i,
                tas_i=tas_i,
                cas_i=cas_i,
                m_i_mach=m_i_mach,
                delta_temp=deltaTemp,
                ws_kt=wS,
                comment=comment,
                is_integrated_step=(v_i != v_init),
                mass_i=mass_i,
                step_time=step_time,
                fuel_consumed_i=fuel_consumed_i,
                soc_i=soc_i,
                magnetic_declination_grid=magneticDeclinationGrid,
            )

            v_next = v_i + speed_step
            if speed_evol == "acc":
                if v_next < v_final:
                    v_i = v_next
                elif v_i < v_final:
                    v_i = v_final
                else:
                    go_on = False
            else:
                if v_next > v_final:
                    v_i = v_next
                elif v_i > v_final:
                    v_i = v_final
                else:
                    go_on = False

        return buf.to_dataframe()


def accDec_time(
    AC,
    length,
    speedType,
    v_init,
    speedEvol,
    phase,
    Hp_init,
    m_init,
    deltaTemp,
    wS=0.0,
    turnMetrics=None,
    controlTarget=None,
    Lat=None,
    Lon=None,
    initialHeading=None,
    reducedPower=None,
    magneticDeclinationGrid=None,
    speedBrakes: myTypes.SpeedBrakes | None = None,
    **kwargs,
):
    """Calculates trajectory parameters for an acceleration or deceleration
    from v_init over a fixed duration [s] during climb, cruise, or descent."""
    state = resolve_turn_and_heading(
        turnMetrics, initialHeading, Lat, Lon, magneticDeclinationGrid
    )

    calculationType = kwargs.get("calculationType", "INTEGRATED")
    mass_const = calculationType == "POINT"
    soc_init = kwargs.get("SOC_init", 100) if AC.BADAFamily.BADAE else None
    step_length = kwargs.get("step_length", 1)
    m_iter = kwargs.get("m_iter", 5 if AC.BADAFamily.BADAE else 10)

    ct = _normalize_control_target(
        controlTarget, phase, speedEvol, warn_esf=False
    )
    esfc, rating, max_rating = _resolve_acc_dec_law(
        AC, ct, phase, speedEvol, kwargs
    )
    comment = _build_acc_dec_comment(phase, speedEvol, speedType, ct, state)

    rocd_target_isu = (
        conv.ft2m(ct.ROCDtarget) / 60.0 if ct.ROCDtarget is not None else None
    )
    slope_target_rad = (
        conv.deg2rad(ct.slopetarget) if ct.slopetarget is not None else None
    )

    config_default = kwargs.get("config", None)
    validate_default_config(AC, config_default)

    theta_init, delta_init, sigma_init = atm.atmosphereProperties(
        h=conv.ft2m(Hp_init), deltaTemp=deltaTemp
    )
    _, _, tas_init = atm.convertSpeed(
        v=v_init,
        speedType=speedType,
        theta=theta_init,
        delta=delta_init,
        sigma=sigma_init,
    )

    buf = _init_vertical_buffer(
        AC, m_init, soc_init, state, Lat, Lon, hp_init=Hp_init
    )

    length_loop = 0.0
    v_start_kt = conv.ms2kt(tas_init)
    go_on = True

    while go_on:
        mass_i = buf.mass[-1]
        hp_i = buf.Hp[-1]
        v_i = buf.TAS[-1] if buf.TAS else v_start_kt
        prev_cfg = buf.config[-1] if buf.config else None
        prev_soc = buf.SOC[-1] if AC.BADAFamily.BADAE else None

        step_time = 0.0
        fuel_consumed_i = 0.0
        soc_i = prev_soc
        info = {}
        tas_i = cas_i = m_i_mach = 0.0

        for _ in itertools.repeat(None, m_iter):
            h_m = conv.ft2m(hp_i)
            theta, delta, sigma = atm.atmosphereProperties(
                h=h_m, deltaTemp=deltaTemp
            )
            temp_const = (theta * const.temp_0) / (
                theta * const.temp_0 - deltaTemp
            )
            step_time = length_loop - buf.time[-1]

            m_i_mach, cas_i, tas_i = atm.convertSpeed(
                v=v_i,
                speedType="TAS",
                theta=theta,
                delta=delta,
                sigma=sigma,
            )
            nz = update_turn_rates(AC, state, tas_i)

            info = _eval_acc_dec_step(
                AC=AC,
                phase=phase,
                ct=ct,
                esfc=esfc,
                rating=rating,
                max_rating=max_rating,
                rocd_target_isu=rocd_target_isu,
                slope_target_rad=slope_target_rad,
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
                delta_temp=deltaTemp,
                config_default=config_default,
                previous_config=prev_cfg,
                speed_brakes=speedBrakes,
                prev_soc=prev_soc,
            )

            if length_loop == 0.0:
                break

            step_dvdt = (buf.acc[-1] + info["dvdt_i"]) / 2.0
            v_i = buf.TAS[-1] + conv.ms2kt(step_dvdt * step_time)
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

        _record_acc_dec_step(
            AC=AC,
            buf=buf,
            state=state,
            info=info,
            hp_i=hp_i,
            tas_i=tas_i,
            cas_i=cas_i,
            m_i_mach=m_i_mach,
            delta_temp=deltaTemp,
            ws_kt=wS,
            comment=comment,
            is_integrated_step=(length_loop != 0.0),
            mass_i=mass_i,
            step_time=step_time,
            fuel_consumed_i=fuel_consumed_i,
            soc_i=soc_i,
            magnetic_declination_grid=magneticDeclinationGrid,
        )

        length_loop, go_on = _advance_time_loop(
            length_loop, step_length, length
        )

    return buf.to_dataframe()
