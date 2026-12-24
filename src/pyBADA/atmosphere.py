"""Atmosphere module."""

from math import exp, log, sqrt

import numpy as np

from pyBADA import constants as const
from pyBADA import conversions as conv
from pyBADA import utils

# Precomputed atmospheric constants
_TEMP_H_OVER_TEMP_0 = const.temp_h / const.temp_0
_INV_TEMP_0 = 1.0 / const.temp_0
_DELTA_EXP = const.g / (const.temp_h * const.R)
_STRATO_COEFF = -const.g / (const.R * const.temp_11)
_SIGMA_SCALE = const.p_0 / (const.temp_0 * const.R * const.rho_0)
_ASOUND_COEFF = const.Agamma * const.R * const.temp_0
_INV_AMU = 1.0 / const.Amu
_GAMMA_M1_HALF = (const.Agamma - 1.0) / 2.0
_P_ALT_EXP = const.R * const.temp_h / const.g
_P_ALT_STRATO = const.R * const.temp_11 / const.g
_TEMP_0_OVER_TEMP_H = const.temp_0 / const.temp_h


def _is_scalar(x) -> bool:
    return type(x) in (float, int)


def _theta_scalar(h: float, dT: float) -> float:
    if h < const.h_11:
        return 1.0 - _TEMP_H_OVER_TEMP_0 * h + dT * _INV_TEMP_0
    return (const.temp_11 + dT) * _INV_TEMP_0


def _delta_scalar(h: float, dT: float, t: float) -> float:
    p = (t - dT * _INV_TEMP_0) ** _DELTA_EXP
    if h <= const.h_11:
        return p
    return p * exp(_STRATO_COEFF * (h - const.h_11))


def _tas2Cas_scalar(tas: float, d: float, s: float) -> float:
    rho = s * const.rho_0
    p = d * const.p_0
    A = (1.0 + const.Amu * rho * tas * tas / (2.0 * p)) ** _INV_AMU - 1.0
    B = (1.0 + d * A) ** const.Amu - 1.0
    return sqrt(2.0 * const.p_0 * B / (const.Amu * const.rho_0))


def _cas2Tas_scalar(cas: float, d: float, s: float) -> float:
    rho = s * const.rho_0
    p = d * const.p_0
    A = (
        1.0 + const.Amu * const.rho_0 * cas * cas / (2.0 * const.p_0)
    ) ** _INV_AMU - 1.0
    B = (1.0 + A / d) ** const.Amu - 1.0
    return sqrt(2.0 * p * B / (const.Amu * rho))


def _theta_core(arr_h, arr_dT):
    """Core formula only — both h and dT are already broadcasted arrays."""
    return np.where(
        arr_h < const.h_11,
        1 - const.temp_h * arr_h / const.temp_0 + arr_dT / const.temp_0,
        (const.temp_11 + arr_dT) / const.temp_0,
    )


def theta(h, deltaTemp):
    """Normalized temperature according to the ISA model, vectorized for
    xarray.DataArray, pandas Series/DataFrame, and numpy arrays/scalars."""
    if _is_scalar(h) and _is_scalar(deltaTemp):
        return float(_theta_scalar(h, deltaTemp))

    arr_h = utils._extract(h)
    arr_dT = utils._extract(deltaTemp)
    arr_h_b, arr_dT_b = utils._broadcast(arr_h, arr_dT)

    core = _theta_core(arr_h_b, arr_dT_b)
    return utils._wrap(core, original=h)


def _delta_core(arr_h, arr_dT, arr_theta=None):
    """Core normalized pressure computation using numpy arrays."""
    if arr_theta is None:
        arr_theta = _theta_core(arr_h, arr_dT)

    base = arr_theta - (arr_dT * _INV_TEMP_0)
    p = np.power(base, _DELTA_EXP)
    strato_factor = np.exp(_STRATO_COEFF * (arr_h - const.h_11))
    return np.where(arr_h <= const.h_11, p, p * strato_factor)


def delta(h, deltaTemp):
    """Normalized pressure according to the ISA model, vectorized for
    xarray.DataArray, pandas Series/DataFrame, and numpy arrays/scalars."""
    if _is_scalar(h) and _is_scalar(deltaTemp):
        t = _theta_scalar(h, deltaTemp)
        return float(_delta_scalar(h, deltaTemp, t))

    arr_h = utils._extract(h)
    arr_dT = utils._extract(deltaTemp)
    arr_h_b, arr_dT_b = utils._broadcast(arr_h, arr_dT)

    core = _delta_core(arr_h_b, arr_dT_b)
    return utils._wrap(core, original=h)


def _sigma_core(arr_theta, arr_delta):
    """Core normalized density computation from precomputed arrays."""
    return (arr_delta / arr_theta) * _SIGMA_SCALE


def sigma(h=None, deltaTemp=None, theta=None, delta=None):
    """Normalized density according to ISA, vectorized for
    xarray.DataArray, pandas Series/DataFrame, and numpy arrays/scalars."""
    if theta is not None and delta is not None:
        if _is_scalar(theta) and _is_scalar(delta):
            return float((delta / theta) * _SIGMA_SCALE)

        arr_t = utils._extract(theta)
        arr_d = utils._extract(delta)
        arr_t_b, arr_d_b = utils._broadcast(arr_t, arr_d)
        core = _sigma_core(arr_t_b, arr_d_b)
        return utils._wrap(core, original=theta)

    if h is not None or deltaTemp is not None:
        if _is_scalar(h) and _is_scalar(deltaTemp):
            t = _theta_scalar(h, deltaTemp)
            d = _delta_scalar(h, deltaTemp, t)
            return float((d / t) * _SIGMA_SCALE)

        arr_h = utils._extract(h)
        arr_dT = utils._extract(deltaTemp)
        arr_h_b, arr_dT_b = utils._broadcast(arr_h, arr_dT)
        arr_t = _theta_core(arr_h_b, arr_dT_b)
        arr_d = _delta_core(arr_h_b, arr_dT_b, arr_theta=arr_t)
        core = _sigma_core(arr_t, arr_d)
        return utils._wrap(core, original=h)

    raise ValueError("Either provide both h & deltaTemp, or theta & delta.")


def _aSound_core(arr_theta):
    """Core speed-of-sound computation from normalized temperature arrays."""
    return np.sqrt(_ASOUND_COEFF * arr_theta)


def aSound(theta):
    """Calculates the speed of sound [m/s] based on normalized temperature."""
    if _is_scalar(theta):
        return sqrt(_ASOUND_COEFF * theta)

    arr = utils._extract(theta)
    core = _aSound_core(arr)
    return utils._wrap(core, original=theta)


def _mach2Tas_core(arr_mach, arr_theta):
    """Core true airspeed computation."""
    return arr_mach * _aSound_core(arr_theta)


def _tas2Mach_core(arr_v, arr_theta):
    """Core Mach number computation from true airspeed and normalized temperature."""
    return arr_v / _aSound_core(arr_theta)


def mach2Tas(Mach, theta):
    """Converts Mach number to true airspeed (TAS) [m/s]."""
    if _is_scalar(Mach) and _is_scalar(theta):
        return float(Mach * sqrt(_ASOUND_COEFF * theta))

    Mach_b, theta_b = utils._broadcast(Mach, theta)
    return utils._vectorized_wrapper(_mach2Tas_core, Mach_b, theta_b)


def tas2Mach(v, theta):
    """Converts true airspeed (TAS) [m/s] to Mach number."""
    if _is_scalar(v) and _is_scalar(theta):
        return float(v / sqrt(_ASOUND_COEFF * theta))

    v_b, theta_b = utils._broadcast(v, theta)
    return utils._vectorized_wrapper(_tas2Mach_core, v_b, theta_b)


def _tas2Cas_core(arr_tas, arr_delta, arr_sigma):
    """Core calibrated airspeed computation."""
    rho = arr_sigma * const.rho_0
    p = arr_delta * const.p_0
    A = np.power(1 + const.Amu * rho * arr_tas**2 / (2 * p), _INV_AMU) - 1
    B = np.power(1 + arr_delta * A, const.Amu) - 1
    return np.sqrt(2 * const.p_0 * B / (const.Amu * const.rho_0))


def _cas2Tas_core(arr_cas, arr_delta, arr_sigma):
    """Core true airspeed from calibrated airspeed."""
    rho = arr_sigma * const.rho_0
    p = arr_delta * const.p_0
    A = (
        np.power(
            1 + const.Amu * const.rho_0 * arr_cas**2 / (2 * const.p_0),
            _INV_AMU,
        )
        - 1
    )
    B = np.power(1 + (1 / arr_delta) * A, const.Amu) - 1
    return np.sqrt(2 * p * B / (const.Amu * rho))


def tas2Cas(tas, delta, sigma):
    """Converts true airspeed (TAS) to calibrated airspeed (CAS) [m/s]."""
    if _is_scalar(tas) and _is_scalar(delta) and _is_scalar(sigma):
        return _tas2Cas_scalar(tas, delta, sigma)

    tas_b, delta_b, sigma_b = utils._broadcast(tas, delta, sigma)
    return utils._vectorized_wrapper(_tas2Cas_core, tas_b, delta_b, sigma_b)


def cas2Tas(cas, delta, sigma):
    """Converts calibrated airspeed (CAS) to true airspeed (TAS) [m/s]."""
    if _is_scalar(cas) and _is_scalar(delta) and _is_scalar(sigma):
        return _cas2Tas_scalar(cas, delta, sigma)

    cas_b, delta_b, sigma_b = utils._broadcast(cas, delta, sigma)
    return utils._vectorized_wrapper(_cas2Tas_core, cas_b, delta_b, sigma_b)


def _mach2Cas_core(arr_mach, arr_theta, arr_delta, arr_sigma):
    """Core conversion from Mach to calibrated airspeed."""
    tas = _mach2Tas_core(arr_mach, arr_theta)
    return _tas2Cas_core(tas, arr_delta, arr_sigma)


def _cas2Mach_core(arr_cas, arr_theta, arr_delta, arr_sigma):
    """Core conversion from calibrated airspeed to Mach."""
    tas = _cas2Tas_core(arr_cas, arr_delta, arr_sigma)
    return _tas2Mach_core(tas, arr_theta)


def mach2Cas(Mach, theta, delta, sigma):
    """Converts Mach number to calibrated airspeed (CAS) [m/s]."""
    if (
        _is_scalar(Mach)
        and _is_scalar(theta)
        and _is_scalar(delta)
        and _is_scalar(sigma)
    ):
        tas = Mach * sqrt(_ASOUND_COEFF * theta)
        return _tas2Cas_scalar(tas, delta, sigma)

    Mach_b, theta_b, delta_b, sigma_b = utils._broadcast(
        Mach, theta, delta, sigma
    )
    return utils._vectorized_wrapper(
        _mach2Cas_core, Mach_b, theta_b, delta_b, sigma_b
    )


def cas2Mach(cas, theta, delta, sigma):
    """Converts calibrated airspeed (CAS) [m/s] to Mach number."""
    if (
        _is_scalar(cas)
        and _is_scalar(theta)
        and _is_scalar(delta)
        and _is_scalar(sigma)
    ):
        tas = _cas2Tas_scalar(cas, delta, sigma)
        return tas / sqrt(_ASOUND_COEFF * theta)

    cas_b, theta_b, delta_b, sigma_b = utils._broadcast(
        cas, theta, delta, sigma
    )
    return utils._vectorized_wrapper(
        _cas2Mach_core, cas_b, theta_b, delta_b, sigma_b
    )


def _pressureAltitude_core(arr_p, QNH):
    """Core pressure altitude computation using ISA."""
    part1 = _TEMP_0_OVER_TEMP_H * (1 - np.power(arr_p / QNH, _P_ALT_EXP))
    part2 = const.h_11 + _P_ALT_STRATO * np.log(const.p_11 / arr_p)
    return np.where(arr_p > const.p_11, part1, part2)


def pressureAltitude(pressure, QNH=101325.0):
    """Calculates pressure altitude [m] from air pressure and QNH [Pa]."""
    if _is_scalar(pressure) and _is_scalar(QNH):
        if pressure > const.p_11:
            return float(
                _TEMP_0_OVER_TEMP_H * (1.0 - (pressure / QNH) ** _P_ALT_EXP)
            )
        return float(const.h_11 + _P_ALT_STRATO * log(const.p_11 / pressure))

    arr_pressure = utils._extract(pressure)
    arr_QNH = utils._extract(QNH)
    arr_pressure_b, arr_QNH_b = utils._broadcast(arr_pressure, arr_QNH)

    core = _pressureAltitude_core(arr_pressure_b, arr_QNH_b)
    return utils._wrap(core, original=pressure)


def _isaTempDev_core(arr_temp, arr_h):
    """Core ISA temperature deviation computation."""
    return arr_temp - _theta_core(arr_h, np.zeros_like(arr_h)) * const.temp_0


def ISATemperatureDeviation(temperature, pressureAltitude):
    """Calculates ISA temperature deviation [K] at a given pressure altitude [m]."""
    if _is_scalar(temperature) and _is_scalar(pressureAltitude):
        return float(
            temperature - _theta_scalar(pressureAltitude, 0.0) * const.temp_0
        )

    h = utils._extract(pressureAltitude)
    T = utils._extract(temperature)
    h_b, T_b = utils._broadcast(h, T)

    core = _isaTempDev_core(T_b, h_b)
    return utils._wrap(core, original=temperature)


def _crossOver_core(arr_cas, arr_mach):
    """Core cross-over altitude computation."""
    p_trans = const.p_0 * (
        (
            np.power(
                1 + _GAMMA_M1_HALF * ((arr_cas / const.a_0) ** 2),
                _INV_AMU,
            )
            - 1.0
        )
        / (np.power(1 + _GAMMA_M1_HALF * (arr_mach**2), _INV_AMU) - 1.0)
    )
    theta_trans = np.power(p_trans / const.p_0, _P_ALT_EXP)
    return np.where(
        p_trans < const.p_11,
        const.h_11 - _P_ALT_STRATO * np.log(p_trans / const.p_11),
        (const.temp_0 / -const.temp_h) * (theta_trans - 1),
    )


def crossOver(cas, Mach):
    """Calculates the cross-over altitude [m] where CAS and Mach intersect."""
    if _is_scalar(cas) and _is_scalar(Mach):
        p_trans = const.p_0 * (
            (
                (1.0 + _GAMMA_M1_HALF * ((cas / const.a_0) ** 2)) ** _INV_AMU
                - 1.0
            )
            / ((1.0 + _GAMMA_M1_HALF * (Mach * Mach)) ** _INV_AMU - 1.0)
        )
        if p_trans < const.p_11:
            return float(
                const.h_11 - _P_ALT_STRATO * log(p_trans / const.p_11)
            )
        theta_trans = (p_trans / const.p_0) ** _P_ALT_EXP
        return float((const.temp_0 / -const.temp_h) * (theta_trans - 1.0))

    cas_b, Mach_b = utils._broadcast(cas, Mach)
    return utils._vectorized_wrapper(_crossOver_core, cas_b, Mach_b)


def atmosphereProperties(h, deltaTemp):
    """Calculates normalized atmospheric properties [theta, delta, sigma]."""
    if _is_scalar(h) and _is_scalar(deltaTemp):
        t = _theta_scalar(h, deltaTemp)
        d = _delta_scalar(h, deltaTemp, t)
        s = (d / t) * _SIGMA_SCALE
        return [float(t), float(d), float(s)]

    arr_h = utils._extract(h)
    arr_dT = utils._extract(deltaTemp)
    arr_h_b, arr_dT_b = utils._broadcast(arr_h, arr_dT)

    arr_theta = _theta_core(arr_h_b, arr_dT_b)
    arr_delta = _delta_core(arr_h_b, arr_dT_b, arr_theta=arr_theta)
    arr_sigma = _sigma_core(arr_theta, arr_delta)

    return [
        utils._wrap(arr_theta, original=h),
        utils._wrap(arr_delta, original=h),
        utils._wrap(arr_sigma, original=h),
    ]


def convertSpeed(v, speedType, theta, delta, sigma):
    """Calculates [Mach, CAS (m/s), TAS (m/s)] from input speed (M, CAS kt, or TAS kt)."""
    st = speedType.upper()
    if (
        _is_scalar(v)
        and _is_scalar(theta)
        and _is_scalar(delta)
        and _is_scalar(sigma)
    ):
        a = sqrt(_ASOUND_COEFF * theta)
        if st == "TAS":
            tas = conv.kt2ms(v)
            cas = _tas2Cas_scalar(tas, delta, sigma)
            M = tas / a
            return [float(M), float(cas), float(tas)]
        if st == "CAS":
            cas = conv.kt2ms(v)
            tas = _cas2Tas_scalar(cas, delta, sigma)
            M = tas / a
            return [float(M), float(cas), float(tas)]
        if st in ("M", "MACH"):
            M = float(v)
            tas = M * a
            cas = _tas2Cas_scalar(tas, delta, sigma)
            return [M, float(cas), float(tas)]
        raise ValueError(
            f"Expected speedType 'TAS', 'CAS' or 'M', got: {speedType!r}"
        )

    arr_v = utils._extract(v)
    arr_theta = utils._extract(theta)
    arr_delta = utils._extract(delta)
    arr_sigma = utils._extract(sigma)

    arr_v_b, arr_theta_b, arr_delta_b, arr_sigma_b = utils._broadcast(
        arr_v, arr_theta, arr_delta, arr_sigma
    )

    if st == "TAS":
        arr_TAS = conv.kt2ms(arr_v_b)
        arr_CAS = _tas2Cas_core(arr_TAS, arr_delta_b, arr_sigma_b)
        arr_M = _tas2Mach_core(arr_TAS, arr_theta_b)
    elif st == "CAS":
        arr_CAS = conv.kt2ms(arr_v_b)
        arr_TAS = _cas2Tas_core(arr_CAS, arr_delta_b, arr_sigma_b)
        arr_M = _tas2Mach_core(arr_TAS, arr_theta_b)
    elif st in ("M", "MACH"):
        arr_M = arr_v_b
        arr_TAS = _mach2Tas_core(arr_M, arr_theta_b)
        arr_CAS = _tas2Cas_core(arr_TAS, arr_delta_b, arr_sigma_b)
    else:
        raise ValueError(
            f"Expected speedType 'TAS', 'CAS' or 'M', got: {speedType!r}"
        )

    return [
        utils._wrap(arr_M, original=v),
        utils._wrap(arr_CAS, original=v),
        utils._wrap(arr_TAS, original=v),
    ]
