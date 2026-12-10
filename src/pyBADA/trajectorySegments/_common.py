"""Shared helpers and trajectory data buffer for trajectory segments."""

import warnings
from dataclasses import dataclass, field
from math import asin, atan, cos, degrees, radians

import numpy as np

from pyBADA import conversions as conv
from pyBADA.flightTrajectory import FlightTrajectory as FT
from pyBADA.geodesic import RhumbLine as rhumb
from pyBADA.geodesic import Turn as turn
from pyBADA.geodesic import Vincenty as vincenty

_VALID_CONFIGS = frozenset({"TO", "IC", "CR", "AP", "LD"})


@dataclass
class target:
    ROCDtarget: float = None
    slopetarget: float = None
    acctarget: float = None
    ESFtarget: float = None


@dataclass
class HeadingState:
    """Tracks turn and heading configuration across trajectory steps."""

    rate_of_turn: float = 0.0
    bank_angle: float = 0.0
    direction_of_turn: str | None = None
    turn_flight: bool = False
    has_gps: bool = False
    heading_to_fly: str | None = None
    constant_heading: bool | None = None
    magnetic_declination: float = 0.0
    magnetic_heading: float | None = None
    true_heading: float | None = None


def resolve_turn_and_heading(
    turn_metrics: dict | None,
    initial_heading: dict | None,
    lat: float | None,
    lon: float | None,
    magnetic_declination_grid=None,
) -> HeadingState:
    """Normalize turn metrics and initial magnetic/true heading settings."""
    tm = turn_metrics or {}
    ih = initial_heading or {}

    rate_of_turn = float(tm.get("rateOfTurn", 0.0) or 0.0)
    bank_angle = float(tm.get("bankAngle", 0.0) or 0.0)
    direction_of_turn = tm.get("directionOfTurn")
    turn_flight = not (rate_of_turn == 0.0 and bank_angle == 0.0)

    mag_decl = 0.0
    if magnetic_declination_grid is not None and lat is not None and lon is not None:
        mag_decl = float(
            magnetic_declination_grid.getMagneticDeclination(
                LAT_target=lat, LON_target=lon
            )
            or 0.0
        )

    mag_hdg = ih.get("magnetic")
    true_hdg = ih.get("true")
    const_hdg = ih.get("constantHeading")
    heading_to_fly = None
    has_gps = False

    if lat is not None and lon is not None and (mag_hdg is not None or true_hdg is not None):
        has_gps = True
        if true_hdg is not None and mag_hdg is None:
            heading_to_fly = "TRUE"
            mag_hdg = true_hdg - mag_decl
        elif mag_hdg is not None and true_hdg is None:
            if const_hdg is True:
                heading_to_fly = "MAGNETIC"
                true_hdg = mag_hdg + mag_decl
            else:
                raise Exception("Cannot fly non-constant magnetic heading")
        else:
            raise Exception("Undefined Heading value combination")

    return HeadingState(
        rate_of_turn=rate_of_turn,
        bank_angle=bank_angle,
        direction_of_turn=direction_of_turn,
        turn_flight=turn_flight,
        has_gps=has_gps,
        heading_to_fly=heading_to_fly,
        constant_heading=const_hdg,
        magnetic_declination=mag_decl,
        magnetic_heading=mag_hdg,
        true_heading=true_hdg,
    )


def update_turn_rates(AC, state: HeadingState, tas_ms: float) -> float:
    """Update turn rate / bank angle for current TAS and return load factor nz."""
    if state.turn_flight:
        if state.bank_angle != 0.0:
            state.rate_of_turn = AC.rateOfTurn_bankAngle(
                TAS=tas_ms, bankAngle=state.bank_angle
            )
        else:
            state.bank_angle = AC.bankAngle(
                rateOfTurn=state.rate_of_turn, v=tas_ms
            )
    return 1.0 / cos(radians(state.bank_angle))


def propagate_geodesic(
    state: HeadingState,
    prev_lat: float,
    prev_lon: float,
    prev_true_hdg: float,
    prev_mag_hdg: float,
    step_distance_nm: float,
    step_time_s: float,
    tas_ms: float,
    magnetic_declination_grid=None,
) -> tuple[float, float, float, float]:
    """Propagate (LAT, LON, HDGTrue, HDGMagnetic) over one step."""
    lat_next = prev_lat
    lon_next = prev_lon
    true_next = prev_true_hdg
    mag_next = prev_mag_hdg

    if state.heading_to_fly == "TRUE":
        if not state.turn_flight:
            if not state.constant_heading:
                lat_next, lon_next, true_next = (
                    vincenty.destinationPoint_finalBearing(
                        LAT_init=prev_lat,
                        LON_init=prev_lon,
                        distance=conv.nm2m(step_distance_nm),
                        bearing=prev_true_hdg,
                    )
                )
            else:
                lat_next, lon_next = rhumb.destinationPoint(
                    LAT_init=prev_lat,
                    LON_init=prev_lon,
                    bearing=prev_true_hdg,
                    distance=conv.nm2m(step_distance_nm),
                )
                true_next = prev_true_hdg

            if magnetic_declination_grid is not None:
                mag_next = (
                    true_next
                    - magnetic_declination_grid.getMagneticDeclination(
                        LAT_target=lat_next, LON_target=lon_next
                    )
                )
            else:
                mag_next = true_next
        else:
            lat_next, lon_next, true_next = (
                turn.destinationPoint_finalBearing(
                    LAT_init=prev_lat,
                    LON_init=prev_lon,
                    bearingInit=prev_true_hdg,
                    TAS=tas_ms,
                    rateOfTurn=state.rate_of_turn,
                    timeOfTurn=step_time_s,
                    directionOfTurn=state.direction_of_turn,
                )
            )
            if magnetic_declination_grid is not None:
                mag_next = (
                    true_next
                    - magnetic_declination_grid.getMagneticDeclination(
                        LAT_target=lat_next, LON_target=lon_next
                    )
                )
            else:
                mag_next = true_next

    elif state.heading_to_fly == "MAGNETIC":
        if not state.turn_flight:
            if state.constant_heading:
                lat_next, lon_next = rhumb.destinationPoint(
                    LAT_init=prev_lat,
                    LON_init=prev_lon,
                    bearing=prev_true_hdg,
                    distance=conv.nm2m(step_distance_nm),
                )
                mag_next = prev_mag_hdg
                if magnetic_declination_grid is not None:
                    true_next = (
                        mag_next
                        + magnetic_declination_grid.getMagneticDeclination(
                            LAT_target=lat_next, LON_target=lon_next
                        )
                    )
                else:
                    true_next = mag_next
        else:
            lat_next, lon_next, true_next = (
                turn.destinationPoint_finalBearing(
                    LAT_init=prev_lat,
                    LON_init=prev_lon,
                    bearingInit=prev_true_hdg,
                    TAS=tas_ms,
                    rateOfTurn=state.rate_of_turn,
                    timeOfTurn=step_time_s,
                    directionOfTurn=state.direction_of_turn,
                )
            )
            if magnetic_declination_grid is not None:
                mag_next = (
                    true_next
                    - magnetic_declination_grid.getMagneticDeclination(
                        LAT_target=lat_next, LON_target=lon_next
                    )
                )
            else:
                mag_next = true_next

    return lat_next, lon_next, true_next, mag_next


def default_rocd_min(AC, kwargs: dict) -> float:
    """Resolve minimum ROCD threshold [ft/min] for ceiling detection."""
    if AC.BADAFamily.BADAH or AC.BADAFamily.BADAE:
        return kwargs.get("ROCD_min", 50)
    if AC.engineType in ("PISTON", "ELECTRIC"):
        return kwargs.get("ROCD_min", 100)
    return kwargs.get("ROCD_min", 300)


def validate_default_config(AC, config_default: str | None) -> None:
    """Warn if an invalid default aerodynamic configuration was supplied."""
    if config_default is not None and (
        AC.BADAFamily.BADA3 or AC.BADAFamily.BADA4
    ):
        if config_default not in _VALID_CONFIGS:
            print(
                "WRONG default configuration set. Available values are: "
                "TO/IC/CR/AP/LD. Configuration will be calculated automatically"
            )


def resolve_config(
    AC,
    phase: str,
    h_m: float,
    cas_ms: float,
    mass_kg: float,
    delta_temp: float,
    config_default: str | None,
    previous_config: str | None,
) -> str | None:
    """Determine aerodynamic configuration and enforce phase continuity."""
    if not (AC.BADAFamily.BADA3 or AC.BADAFamily.BADA4):
        return None

    if config_default is None:
        cfg = AC.flightEnvelope.getConfig(
            h=h_m,
            phase=phase,
            v=cas_ms,
            mass=mass_kg,
            deltaTemp=delta_temp,
        )
    else:
        cfg = config_default

    if previous_config is not None:
        cfg = AC.flightEnvelope.checkConfigurationContinuity(
            phase=phase,
            previousConfig=previous_config,
            currentConfig=cfg,
        )
    return cfg


def get_speed_bounds(
    AC,
    config_i: str | None,
    h_m: float,
    mass_kg: float,
    theta: float,
    delta: float,
    delta_temp: float,
):
    """Return (minSpeed, maxSpeed) [m/s] for the aircraft's flight envelope."""
    if AC.BADAFamily.BADA4:
        min_spd = AC.flightEnvelope.VMin(
            config=config_i, mass=mass_kg, theta=theta, delta=delta
        )
        hlid, lg = AC.flightEnvelope.getAeroConfig(config=config_i)
        max_spd = AC.flightEnvelope.VMax(
            h=h_m,
            HLid=hlid,
            LG=lg,
            theta=theta,
            delta=delta,
            mass=mass_kg,
            nz=1.2,
        )
        return min_spd, max_spd

    if AC.BADAFamily.BADA3:
        min_spd = AC.flightEnvelope.VMin(
            h=h_m, mass=mass_kg, config=config_i, deltaTemp=delta_temp
        )
        max_spd = AC.flightEnvelope.VMax(h=h_m, deltaTemp=delta_temp)
        return min_spd, max_spd

    if AC.BADAFamily.BADAH:
        return AC.flightEnvelope.speedEnvelope_powerLimited(
            h=h_m, mass=mass_kg, deltaTemp=delta_temp
        )

    return None, None


def is_within_speed_envelope(
    hp_ft: float, cas_ms: float, min_speed: float | None, max_speed: float | None
) -> bool:
    """Check speed envelope bounds, emitting warnings and returning False on breach."""
    if min_speed is None or max_speed is None:
        warnings.warn(
            f"Aircraft out of speed flight envelope at {hp_ft} ft - "
            "unable to calculate min/max speed"
        )
        return False

    epsilon = 3.0
    if cas_ms < (min_speed - epsilon):
        warnings.warn(
            f"Aircraft out of speed flight envelope at {hp_ft} ft; "
            f"CAS_min = {conv.ms2kt(min_speed)} kt"
        )
        return False
    if cas_ms > (max_speed + epsilon):
        warnings.warn(
            f"Aircraft out of speed flight envelope at {hp_ft} ft; "
            f"CAS_max = {conv.ms2kt(max_speed)} kt"
        )
        return False

    return True


def integrate_fuel_or_soc(
    AC,
    step_time_s: float,
    mass_const: bool,
    prev_mass: float,
    prev_fuel_consumed: float,
    prev_fuel: float | None = None,
    curr_fuel: float | None = None,
    prev_soc: float | None = None,
    prev_socr: float | None = None,
    curr_socr: float | None = None,
) -> tuple[float, float, float | None]:
    """Advance mass, cumulative fuel consumed, and battery SOC over a step."""
    if AC.BADAFamily.BADAE:
        step_socr = (prev_socr + curr_socr) / 2.0
        step_soc = step_socr * step_time_s / 3600.0
        soc_next = prev_soc - step_soc
        return prev_mass, prev_fuel_consumed, soc_next

    step_fuel = (prev_fuel + curr_fuel) / 2.0
    step_mass = step_fuel * step_time_s
    mass_next = prev_mass if mass_const else (prev_mass - step_mass)
    fuel_consumed_next = prev_fuel_consumed + step_mass
    return mass_next, fuel_consumed_next, None


def compute_slope_and_gs(
    AC,
    rocd_fpm: float,
    tas_ms: float,
    temp_const: float,
    ws_kt: float,
) -> tuple[float, float]:
    """Compute flight-path slope [deg] and ground speed [kt] from ROCD [ft/min]."""
    if tas_ms == 0:
        gamma_deg = float(90 * np.sign(rocd_fpm))
    else:
        ratio = conv.ft2m(rocd_fpm) * temp_const / 60.0 / tas_ms
        if AC.BADAFamily.BADAE:
            gamma_deg = degrees(atan(ratio))
        else:
            clamped = max(-1.0, min(1.0, ratio))
            gamma_deg = degrees(asin(clamped))

    gs_ms = cos(radians(gamma_deg)) * tas_ms - conv.kt2ms(ws_kt)
    return gamma_deg, conv.ms2kt(gs_ms)


def step_arc_distance_nm(
    state: HeadingState,
    tas_ms: float,
    step_time_s: float,
    avg_gs_kt: float,
) -> float:
    """Compute horizontal distance traveled [NM] over a step."""
    if state.turn_flight:
        return conv.m2nm(
            turn.distance(
                rateOfTurn=state.rate_of_turn,
                TAS=tas_ms,
                timeOfTurn=step_time_s,
            )
        )
    return avg_gs_kt * step_time_s / 3600.0


@dataclass
class TrajectoryBuffer:
    """Accumulates trajectory column lists and builds the final DataFrame."""

    Hp: list = field(default_factory=list)
    TAS: list = field(default_factory=list)
    CAS: list = field(default_factory=list)
    GS: list = field(default_factory=list)
    M: list = field(default_factory=list)
    acc: list = field(default_factory=list)
    ROCD: list = field(default_factory=list)
    esf: list = field(default_factory=list)
    Pmec: list = field(default_factory=list)
    Pelc: list = field(default_factory=list)
    Pbat: list = field(default_factory=list)
    SOCr: list = field(default_factory=list)
    SOC: list = field(default_factory=list)
    Ibat: list = field(default_factory=list)
    Vbat: list = field(default_factory=list)
    Vgbat: list = field(default_factory=list)
    FUEL: list = field(default_factory=list)
    FUELCONSUMED: list = field(default_factory=list)
    Preq: list = field(default_factory=list)
    Peng: list = field(default_factory=list)
    Pav: list = field(default_factory=list)
    THR: list = field(default_factory=list)
    DRAG: list = field(default_factory=list)
    time: list = field(default_factory=list)
    dist: list = field(default_factory=list)
    Slope: list = field(default_factory=list)
    mass: list = field(default_factory=list)
    config: list = field(default_factory=list)
    HLid: list = field(default_factory=list)
    LG: list = field(default_factory=list)
    LAT: list = field(default_factory=list)
    LON: list = field(default_factory=list)
    HDGTrue: list = field(default_factory=list)
    HDGMagnetic: list = field(default_factory=list)
    BankAngle: list = field(default_factory=list)
    ROT: list = field(default_factory=list)
    Comment: list = field(default_factory=list)

    def to_dataframe(self):
        return FT.createFlightTrajectoryDataframe(
            {
                "Hp": self.Hp,
                "TAS": self.TAS,
                "CAS": self.CAS,
                "GS": self.GS,
                "M": self.M,
                "acc": self.acc,
                "ROCD": self.ROCD,
                "ESF": self.esf,
                "Pmec": self.Pmec,
                "Pelc": self.Pelc,
                "Pbat": self.Pbat,
                "SOCr": self.SOCr,
                "SOC": self.SOC,
                "Ibat": self.Ibat,
                "Vbat": self.Vbat,
                "Vgbat": self.Vgbat,
                "FUEL": self.FUEL,
                "FUELCONSUMED": self.FUELCONSUMED,
                "Preq": self.Preq,
                "Peng": self.Peng,
                "Pav": self.Pav,
                "THR": self.THR,
                "DRAG": self.DRAG,
                "time": self.time,
                "dist": self.dist,
                "slope": self.Slope,
                "mass": self.mass,
                "config": self.config,
                "HLid": self.HLid,
                "LG": self.LG,
                "LAT": self.LAT,
                "LON": self.LON,
                "HDGTrue": self.HDGTrue,
                "HDGMagnetic": self.HDGMagnetic,
                "BankAngle": self.BankAngle,
                "ROT": self.ROT,
                "comment": self.Comment,
            }
        )
