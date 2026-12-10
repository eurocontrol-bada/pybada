"""BADA4 flight envelope calculations."""

from math import sqrt

import numpy as np
from scipy.optimize import fminbound

from pyBADA import atmosphere as atm
from pyBADA import constants as const
from pyBADA import conversions as conv
from pyBADA import utils

from .model import BADA4


class FlightEnvelope(BADA4):
    """This class is a BADA4 aircraft subclass and implements the flight
    envelope calculations following the BADA4 manual.

    :param AC: Aircraft object {BADA4}.
    :type AC: Bada4Aircraft.
    """

    def __init__(self, AC):
        super().__init__(AC)

    def maxM(self, LG):
        """Computes the maximum allowable Mach speed (Mmax)."""
        if LG == "LGUP":
            return self.AC.MMO
        return self.AC.MLE if self.AC.MLE is not None else self.AC.MMO

    def maxCAS(self, HLid, LG):
        """Computes the maximum allowable Calibrated Airspeed (CASmax) [m/s]."""
        if HLid == 0 and LG == "LGUP":
            return conv.kt2ms(self.AC.VMO)

        if HLid > 0 and LG == "LGUP":
            vfe = self.AC.VFE.get(HLid)
            return conv.kt2ms(vfe if vfe is not None else self.AC.VMO)

        if HLid == 0 and LG == "LGDN":
            return conv.kt2ms(
                self.AC.VLE if self.AC.VLE is not None else self.AC.VMO
            )

        if HLid > 0 and LG == "LGDN":
            if self.AC.VLE is not None:
                return conv.kt2ms(min(self.AC.VFE[HLid], self.AC.VLE))
            return conv.kt2ms(self.AC.VMO)

        return conv.kt2ms(self.AC.VMO)

    def VMax(self, h, HLid, LG, delta, theta, mass, nz=1.0):
        """Computes the maximum speed (CAS) [m/s]."""
        if self.AC.MMO is None:
            return self.maxCAS(HLid=HLid, LG=LG)

        crossoverAlt = atm.crossOver(
            cas=self.maxCAS(HLid=HLid, LG=LG), Mach=self.maxM(LG=LG)
        )
        if h < crossoverAlt:
            return self.maxCAS(HLid=HLid, LG=LG)

        M = self.maxM(LG=LG)
        M_buffet = self.maxMbuffet(
            HLid=HLid, LG=LG, delta=delta, mass=mass, nz=nz
        )
        if M_buffet is None:
            return None

        sigma = atm.sigma(theta=theta, delta=delta)
        return atm.mach2Cas(
            Mach=min(M, M_buffet), theta=theta, delta=delta, sigma=sigma
        )

    def Vmax_thrustLimited(self, h, mass, deltaTemp, rating, config):
        """Computes the maximum thrust-limited CAS within the certified flight
        envelope [m/s]."""
        HLid, LG = self.getAeroConfig(config=config)
        theta, delta, sigma = atm.atmosphereProperties(
            h=h, deltaTemp=deltaTemp
        )

        VmaxCertified = self.VMax(
            h=h, HLid=HLid, LG=LG, delta=delta, theta=theta, mass=mass, nz=1.0
        )
        VminCertified = self.VStall(
            theta=theta, delta=delta, mass=mass, HLid=HLid, LG=LG, nz=1.0
        )
        if VminCertified is None or VmaxCertified is None:
            return None

        maxCAS = None
        for CAS in np.linspace(
            VminCertified, VmaxCertified, num=200, endpoint=True
        ):
            cas_f = float(CAS)
            M = atm.cas2Mach(cas=cas_f, theta=theta, delta=delta, sigma=sigma)
            maxThrust = self.Thrust(
                delta=delta,
                theta=theta,
                M=M,
                rating=rating,
                deltaTemp=deltaTemp,
            )
            CL = self.CL(delta=delta, mass=mass, M=M, nz=1.0)
            CD = self.CD(HLid=HLid, LG=LG, CL=CL, M=M)
            Drag = self.D(delta=delta, M=M, CD=CD)

            if maxThrust >= Drag:
                maxCAS = cas_f

        return maxCAS

    def maxMbuffet(self, HLid, LG, delta, mass, nz=1.0):
        """Computes the maximum allowable Mach number under buffet limitations."""
        if self.AC.CL_clean is None:
            return self.AC.MMO

        M_list = np.arange(0.01, self.AC.MMO + 0.001, 0.001)
        for M in reversed(M_list):
            CL = self.CL(delta=delta, mass=mass, M=M, nz=nz)
            CL_max = self.CLmax(M=M, HLid=HLid, LG=LG)
            if CL_max - CL > 0:
                return M
        return None

    def minMbuffet(self, HLid, LG, theta, delta, mass, nz=1.0):
        """Computes the minimum allowable Mach number under buffet limitations."""
        if HLid in self.AC.CL_max and LG in self.AC.CL_max[HLid]:
            CLmax = self.AC.CL_max[HLid][LG]
            return sqrt(
                2
                * mass
                * const.g
                * nz
                / (delta * const.p_0 * const.Agamma * CLmax * self.AC.S)
            )

        if self.AC.MMO is not None:
            MMO_max = self.AC.MMO
        else:
            sigma = atm.sigma(theta=theta, delta=delta)
            MMO_max = atm.cas2Mach(
                cas=conv.kt2ms(self.AC.VMO),
                theta=theta,
                delta=delta,
                sigma=sigma,
            )

        M_list = np.arange(0.01, MMO_max + 0.001, 0.001)
        for M in M_list:
            CL = self.CL(delta=delta, mass=mass, M=M, nz=nz)
            CL_max = self.CLmax(M=M, HLid=HLid, LG=LG)
            if CL_max - CL > 0:
                return M
        return None

    def VMin(self, config, theta, delta, mass):
        """Computes the minimum operational speed (CAS) [m/s]."""
        HLid, LG = self.getAeroConfig(config=config)

        if (HLid == 0 and LG == "LGUP") and self.AC.CL_clean is not None:
            return self.VStall(
                theta=theta, delta=delta, mass=mass, HLid=HLid, LG=LG, nz=1.2
            )

        factor = self.AC.CVminTO if config == "TO" else self.AC.CVmin
        return factor * self.VStall(
            theta=theta, delta=delta, mass=mass, HLid=HLid, LG=LG, nz=1.0
        )

    def VStall(self, mass, HLid, LG, nz=1.0, **kwargs):
        """Calculates the stall speed (CAS) [m/s]."""
        if "h" in kwargs:
            h = kwargs["h"]
            deltaTemp = utils.checkArgument("deltaTemp", **kwargs)
            theta, delta, sigma = atm.atmosphereProperties(
                h=h, deltaTemp=deltaTemp
            )
        else:
            theta = utils.checkArgument("theta", **kwargs)
            delta = utils.checkArgument("delta", **kwargs)
            sigma = atm.sigma(theta=theta, delta=delta)

        minM = self.minMbuffet(
            theta=theta, delta=delta, mass=mass, HLid=HLid, LG=LG, nz=nz
        )
        if minM is None:
            return None

        return atm.mach2Cas(Mach=minM, theta=theta, delta=delta, sigma=sigma)

    def Vx(self, h, mass, deltaTemp, rating, HLid, LG):
        """Computes the best angle of climb (Vx) speed (CAS) [m/s]."""
        theta, delta, sigma = atm.atmosphereProperties(
            h=h, deltaTemp=deltaTemp
        )

        VmaxCertified = self.VMax(
            h=h, delta=delta, theta=theta, HLid=HLid, LG=LG, mass=mass, nz=1.0
        )
        VminCertified = self.VStall(
            delta=delta, theta=theta, mass=mass, HLid=HLid, LG=LG, nz=1.0
        )
        if VminCertified is None or VmaxCertified is None:
            return None

        best_excess = float("-inf")
        best_cas = VminCertified
        for CAS in np.linspace(
            VminCertified, VmaxCertified, num=200, endpoint=True
        ):
            cas_f = float(CAS)
            M = atm.cas2Mach(cas=cas_f, theta=theta, delta=delta, sigma=sigma)
            maxThrust = self.Thrust(
                rating=rating,
                delta=delta,
                theta=theta,
                M=M,
                deltaTemp=deltaTemp,
            )
            CL = self.CL(M=M, delta=delta, mass=mass, nz=1.0)
            CD = self.CD(M=M, CL=CL, HLid=HLid, LG=LG)
            Drag = self.D(M=M, delta=delta, CD=CD)

            excess = maxThrust - Drag
            if excess > best_excess:
                best_excess = excess
                best_cas = cas_f

        return best_cas

    def maxAltitude(self, HLid, LG, M, deltaTemp, mass, nz=1.0):
        """Computes the maximum altitude taking into account buffet
        limitations [m]."""
        if HLid > 0 and self.AC.mfa is not None:
            hMax = self.AC.mfa
        else:
            hMax = self.AC.hmo

        if self.AC.CL_clean is not None:
            CL_max = self.CLmax(M=M, HLid=HLid, LG=LG)

            def f(H):
                delta = atm.delta(h=H[0], deltaTemp=deltaTemp)
                CL = self.CL(delta=delta, mass=mass, M=M, nz=nz)
                return -CL - CL_max

            hMax = float(
                fminbound(
                    f,
                    x1=np.array([0]),
                    x2=np.array([conv.ft2m(hMax)]),
                    disp=False,
                ).item()
            )

        return hMax

    def getConfig(self, phase, h, mass, v, deltaTemp=0.0, hRWY=0.0):
        """Returns the aircraft's aerodynamic configuration [TO/IC/CR/AP/LD]."""
        theta, delta, _ = atm.atmosphereProperties(h=h, deltaTemp=deltaTemp)
        h_AGL = h - hRWY

        HmaxTO_AGL = conv.ft2m(self.AC.HmaxPhase["TO"]) - hRWY
        HmaxIC_AGL = conv.ft2m(self.AC.HmaxPhase["IC"]) - hRWY
        HmaxAPP_AGL = conv.ft2m(self.AC.HmaxPhase["AP"]) - hRWY
        HmaxLD_AGL = conv.ft2m(self.AC.HmaxPhase["LD"]) - hRWY

        if phase == "Climb" and h_AGL <= HmaxTO_AGL:
            return "TO"
        if phase == "Climb" and HmaxTO_AGL < h_AGL <= HmaxIC_AGL:
            return "IC"
        if (
            phase == "Cruise"
            or (phase == "Climb" and h_AGL >= HmaxIC_AGL)
            or (phase == "Descent" and h_AGL >= HmaxAPP_AGL)
        ):
            return "CR"

        vMinCR = self.VMin(config="CR", mass=mass, theta=theta, delta=delta)
        vMinAPP = self.VMin(config="AP", mass=mass, theta=theta, delta=delta)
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
            and v < (vMinCR + v_margin)
        ) or (
            phase == "Descent"
            and (h_AGL + ep) < HmaxLD_AGL
            and (v + ep) < (vMinCR + v_margin)
            and v >= (vMinAPP + v_margin)
        ):
            return "AP"

        if (
            phase == "Descent"
            and (h_AGL + ep) < HmaxAPP_AGL
            and v >= (vMinCR + v_margin)
        ):
            return "CR"

        raise TypeError("Unable to determine aircraft configuration")

    def getAeroConfig(self, config):
        """Returns [HLid, LG] for the given aerodynamic configuration name."""
        configDict = self.AC.aeroConfig.get(config)
        return [configDict["HLid"], configDict["LG"]]

    def getSpeedSchedule(self, phase):
        """Returns [CAS1, CAS2, M] in [m/s, m/s, -] for the flight phase."""
        speedScheduleDict = self.AC.speedSchedule[phase]
        return [
            conv.kt2ms(speedScheduleDict["CAS1"]),
            conv.kt2ms(speedScheduleDict["CAS2"]),
            speedScheduleDict["M"],
        ]

    def checkConfigurationContinuity(
        self, phase, previousConfig, currentConfig
    ):
        """Ensures aerodynamic configuration transitions remain monotonic."""
        return utils.check_configuration_continuity(
            phase, previousConfig, currentConfig
        )
