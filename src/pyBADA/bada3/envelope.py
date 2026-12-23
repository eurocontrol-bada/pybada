"""BADA3 flight envelope calculations."""

from math import isnan, sqrt

import numpy as np

from pyBADA import atmosphere as atm
from pyBADA import constants as const
from pyBADA import conversions as conv
from pyBADA import utils

from .model import BADA3

_GROUND_SPEED_PARAMS = {
    "backtrack": "V_backtrack",
    "taxi": "V_taxi",
    "apron": "V_apron",
    "gate": "V_gate",
}

_PHASE_KEY_MAP = {
    "Climb": "cl",
    "Cruise": "cr",
    "Descent": "des",
}


class FlightEnvelope(BADA3):
    """This class is a BADA3 aircraft subclass and implements the flight
    envelope calculations following the BADA3 manual.

    :param AC: Aircraft object {BADA3}.
    :type AC: Bada3Aircraft.
    """

    def __init__(self, AC):
        super().__init__(AC)

    def maxAltitude(self, mass, deltaTemp):
        """Computes the maximum altitude [m] for a given mass and ISA deviation."""
        Gt = min(0.0, self.AC.tempGrad)
        Gw = max(0.0, self.AC.mass["mass grad"])
        Ctc4 = self.AC.Ct[3]
        mMax = self.AC.mass["maximum"]

        var = max(0.0, deltaTemp - Ctc4)
        if self.AC.Hmax == 0:
            hMax = self.AC.hmo
        else:
            hMax = min(
                self.AC.hmo, self.AC.Hmax + Gt * var + Gw * (mMax - mass)
            )
        return conv.ft2m(hMax)

    def VStall(self, mass, config):
        """Computes the stall speed [m/s] for the given configuration and mass."""
        if self.AC.xmlFiles:
            HLid, LG = self.getAeroConfig(config=config)
            vs_kt = self.AC.Vstall[HLid][LG]
        else:
            vs_kt = self.AC.Vstall[config]
        return conv.kt2ms(vs_kt) * sqrt(mass / self.AC.mass["reference"])

    def VMin(
        self, h, mass, config, deltaTemp, nz=1.2, envelopeType="OPERATIONAL"
    ):
        """Computes the minimum speed (CAS) [m/s]."""
        if envelopeType == "OPERATIONAL":
            if config == "TO":
                coeff = self._get_gpf("C_v_min_to", phase="to")
            else:
                coeff = self._get_gpf("C_v_min")
            VminStall = coeff * self.VStall(mass=mass, config=config)
        elif envelopeType == "CERTIFIED":
            VminStall = self.VStall(mass=mass, config=config)
        else:
            raise ValueError(f"Unknown envelopeType: {envelopeType}")

        if (
            (self.AC.Clbo == 0.0 and self.AC.k == 0.0)
            or h < conv.ft2m(15000)
            or self.AC.engineType not in ("JET", "TURBOPROP")
        ):
            return VminStall

        theta, delta, sigma = atm.atmosphereProperties(
            h=h, deltaTemp=deltaTemp
        )
        buffetLimit = self.lowSpeedBuffetLimit(
            h=h, mass=mass, deltaTemp=deltaTemp, nz=nz
        )
        if isnan(buffetLimit):
            return VminStall

        return max(
            VminStall,
            atm.mach2Cas(buffetLimit, theta=theta, delta=delta, sigma=sigma),
        )

    def Vmax_thrustLimited(self, h, mass, deltaTemp, rating, config):
        """Computes the maximum thrust-limited CAS [m/s] within the certified
        flight envelope."""
        _, delta, sigma = atm.atmosphereProperties(h=h, deltaTemp=deltaTemp)

        VmaxCertified = self.VMax(h=h, deltaTemp=deltaTemp)
        VminCertified = self.VMin(
            h=h,
            mass=mass,
            config=config,
            deltaTemp=deltaTemp,
            nz=1.0,
            envelopeType="CERTIFIED",
        )

        maxCAS = None
        for CAS in np.linspace(
            VminCertified, VmaxCertified, num=200, endpoint=True
        ):
            cas_f = float(CAS)
            TAS = atm.cas2Tas(cas=cas_f, delta=delta, sigma=sigma)
            maxThrust = self.Thrust(
                h=h, deltaTemp=deltaTemp, rating=rating, v=TAS, config=config
            )
            CL = self.CL(sigma=sigma, mass=mass, tas=TAS, nz=1.0)
            CD = self.CD(CL=CL, config=config)
            Drag = self.D(sigma=sigma, tas=TAS, CD=CD)

            if maxThrust >= Drag:
                maxCAS = cas_f

        return maxCAS

    def Vx(self, h, mass, deltaTemp, rating, config):
        """Computes the best angle of climb (Vx) speed (CAS) [m/s]."""
        _, delta, sigma = atm.atmosphereProperties(h=h, deltaTemp=deltaTemp)

        VmaxCertified = self.VMax(h=h, deltaTemp=deltaTemp)
        VminCertified = self.VMin(
            h=h,
            mass=mass,
            config=config,
            deltaTemp=deltaTemp,
            nz=1.0,
            envelopeType="CERTIFIED",
        )

        best_excess = float("-inf")
        best_cas = VminCertified
        for CAS in np.linspace(
            VminCertified, VmaxCertified, num=200, endpoint=True
        ):
            cas_f = float(CAS)
            TAS = atm.cas2Tas(cas=cas_f, delta=delta, sigma=sigma)
            maxThrust = self.Thrust(
                h=h, deltaTemp=deltaTemp, rating=rating, v=TAS, config=config
            )
            CL = self.CL(sigma=sigma, mass=mass, tas=TAS, nz=1.0)
            CD = self.CD(CL=CL, config=config)
            Drag = self.D(sigma=sigma, tas=TAS, CD=CD)

            excess = maxThrust - Drag
            if excess > best_excess:
                best_excess = excess
                best_cas = cas_f

        return best_cas

    def VMax(self, h, deltaTemp):
        """Computes the maximum speed (CAS) [m/s]."""
        crossoverAlt = atm.crossOver(
            cas=conv.kt2ms(self.AC.VMO), Mach=self.AC.MMO
        )
        if h >= crossoverAlt:
            theta, delta, sigma = atm.atmosphereProperties(
                h=h, deltaTemp=deltaTemp
            )
            return atm.mach2Cas(
                Mach=self.AC.MMO, theta=theta, delta=delta, sigma=sigma
            )
        return conv.kt2ms(self.AC.VMO)

    def lowSpeedBuffetLimit(self, h, mass, deltaTemp, nz=1.2):
        """Computes the low-speed buffet limit as a Mach number [-]."""
        p = atm.delta(h, deltaTemp) * const.p_0
        if not np.isfinite(p) or p <= 0.0 or self.AC.S <= 0.0:
            return float("nan")

        a1 = self.AC.k
        a2 = -self.AC.Clbo
        a3 = (mass * const.g) / (self.AC.S * p * (0.7 / nz))

        coeffs = [a1, a2, 0.0, a3]
        if not np.all(np.isfinite(coeffs)):
            return float("nan")

        roots = np.roots(coeffs)
        real_pos = [
            float(np.real(r))
            for r in roots
            if np.isreal(r) and float(np.real(r)) > 0
        ]
        if not real_pos:
            return float("nan")
        return min(real_pos)

    def getConfig(self, phase, h, mass, v, deltaTemp, hRWY=0.0, nz=1.2):
        """Returns the aerodynamic configuration [TO/IC/CR/AP/LD]."""
        h_AGL = h - hRWY

        HmaxTO_AGL = conv.ft2m(self._get_gpf("H_max_to", phase="to")) - hRWY
        HmaxIC_AGL = conv.ft2m(self._get_gpf("H_max_ic", phase="ic")) - hRWY
        HmaxAPP_AGL = (
            conv.ft2m(self._get_gpf("H_max_app", phase="app")) - hRWY
        )
        HmaxLD_AGL = conv.ft2m(self._get_gpf("H_max_ld", phase="lnd")) - hRWY

        if phase == "Climb" and h_AGL <= HmaxTO_AGL:
            return "TO"
        if phase == "Climb" and HmaxTO_AGL < h_AGL < HmaxIC_AGL:
            return "IC"

        vMinCR = self.VMin(
            h=h, mass=mass, config="CR", deltaTemp=deltaTemp, nz=nz
        )
        vMinAPP = self.VMin(
            h=h, mass=mass, config="AP", deltaTemp=deltaTemp, nz=nz
        )
        v_margin = conv.kt2ms(10)
        ep = 1e-6

        if (
            phase == "Descent"
            and (h_AGL + ep) < HmaxLD_AGL
            and (v + ep) < (vMinAPP + v_margin)
        ):
            return "LD"

        if (
            phase == "Descent"
            and h_AGL >= HmaxLD_AGL
            and (h_AGL + ep) < HmaxAPP_AGL
            and (v - ep) < (vMinCR + v_margin)
        ) or (
            phase == "Descent"
            and (h_AGL + ep) < HmaxLD_AGL
            and (v - ep) < (vMinCR + v_margin)
            and v >= (vMinAPP + v_margin)
        ):
            return "AP"

        if (
            (phase == "Climb" and h_AGL >= HmaxIC_AGL)
            or phase == "Cruise"
            or (phase == "Descent" and h_AGL >= HmaxAPP_AGL)
            or (
                phase == "Descent"
                and (h_AGL + ep) < HmaxAPP_AGL
                and v >= (vMinCR + v_margin)
            )
        ):
            return "CR"

        raise TypeError("Unable to determine aircraft configuration")

    def getAeroConfig(self, config):
        """Returns [HLid, LG] for the given configuration (XML models)."""
        cfg = self.AC.aeroConfig[config]
        return [cfg["HLid"], cfg["LG"]]

    def getHoldSpeed(self, h, theta, delta, sigma, deltaTemp):
        """Computes the aircraft's holding speed (CAS) [m/s]."""
        if h <= conv.ft2m(14000):
            return conv.kt2ms(self._get_gpf("V_hold_1", phase="hold"))
        if h <= conv.ft2m(20000):
            return conv.kt2ms(self._get_gpf("V_hold_2", phase="hold"))
        if h <= conv.ft2m(34000):
            return conv.kt2ms(self._get_gpf("V_hold_3", phase="hold"))

        MHold = self._get_gpf("V_hold_4", phase="hold")
        return atm.mach2Cas(Mach=MHold, theta=theta, delta=delta, sigma=sigma)

    def getGroundMovementSpeed(self, pos):
        """Returns the ground movement speed [m/s] for the airport position."""
        param_name = _GROUND_SPEED_PARAMS.get(pos)
        if param_name is None:
            raise ValueError(f"Unknown ground movement position: {pos}")
        return conv.kt2ms(self._get_gpf(param_name, phase="gnd"))

    def getBankAngle(self, phase, flightUnit, value):
        """Returns nominal or maximum bank angle [deg]."""
        if value == "nom":
            return self._get_gpf(
                "ang_bank_nom", flight=flightUnit, phase=phase
            )
        if value == "max":
            return self._get_gpf(
                "ang_bank_max", flight=flightUnit, phase=phase
            )
        raise ValueError(f"Unknown bank angle value type: {value}")

    def isAccOK(self, v1, v2, type="long", flightUnit="civ", deltaTime=1.0):
        """Checks whether acceleration between two time steps is within limits."""
        if flightUnit == "mil":
            return True

        if flightUnit == "civ":
            if type == "long":
                max_acc = conv.ft2m(self._get_gpf("acc_long_max"))
                return abs(v2 - v1) <= max_acc * deltaTime
            if type == "norm":
                max_acc = conv.ft2m(self._get_gpf("acc_norm_max"))
                return abs(v2 - v1) <= max_acc * deltaTime

        return False

    def getSpeedSchedule(self, phase):
        """Returns [CAS1, CAS2, M] in [m/s, m/s, -] for the flight phase."""
        key = _PHASE_KEY_MAP.get(phase, phase)
        return [self.AC.V1[key], self.AC.V2[key], self.AC.M[key]]

    def checkConfigurationContinuity(
        self, phase, previousConfig, currentConfig
    ):
        """Ensures aerodynamic configuration transitions remain monotonic."""
        return utils.check_configuration_continuity(
            phase, previousConfig, currentConfig
        )
