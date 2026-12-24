"""BADA4 Airline Procedure Model (ARPM)."""

from pyBADA import atmosphere as atm
from pyBADA import conversions as conv

from .envelope import FlightEnvelope
from .model import BADA4


class ARPM(BADA4):
    """This class is a BADA4 aircraft subclass and implements the Airline
    Procedure Model (ARPM) following the BADA4 user manual.

    :param AC: Aircraft object {BADA4}.
    :type AC: Bada4Aircraft.
    """

    def __init__(self, AC):
        super().__init__(AC)
        self.flightEnvelope = FlightEnvelope(AC)

    @staticmethod
    def _clamp_non_increasing(speeds):
        """Ensure each speed entry does not exceed the preceding entry."""
        for i in range(1, len(speeds)):
            if speeds[i] > speeds[i - 1]:
                speeds[i] = speeds[i - 1]
        return speeds

    def _apply_speed_limits(
        self, cas, phase, h, mass, theta, delta, deltaTemp, hRWY, config
    ):
        """Check CAS against flight envelope limits and clamp when valid."""
        if config is None:
            config = self.flightEnvelope.getConfig(
                h=h,
                phase=phase,
                v=cas,
                mass=mass,
                deltaTemp=deltaTemp,
                hRWY=hRWY,
            )

        minSpeed = self.flightEnvelope.VMin(
            config=config, mass=mass, theta=theta, delta=delta
        )
        HLid, LG = self.flightEnvelope.getAeroConfig(config=config)
        maxSpeed = self.flightEnvelope.VMax(
            h=h,
            HLid=HLid,
            LG=LG,
            theta=theta,
            delta=delta,
            mass=mass,
            nz=1.2,
        )

        if minSpeed is None or maxSpeed is None:
            return [cas, "vV"]

        eps = 1e-6
        if maxSpeed < minSpeed:
            if (cas - eps) > maxSpeed and (cas - eps) > minSpeed:
                return [cas, "V"]
            if (cas + eps) < minSpeed and (cas + eps) < maxSpeed:
                return [cas, "v"]
            return [cas, "vV"]

        if minSpeed > (cas + eps):
            return [minSpeed, "C"]
        if maxSpeed < (cas - eps):
            return [maxSpeed, "C"]

        return [cas, ""]

    def climbSpeed(
        self,
        theta,
        delta,
        mass,
        h,
        hRWY=0.0,
        speedSchedule_default=None,
        applyLimits=True,
        procedure="BADA",
        config=None,
        NADP1_ALT=3000,
        NADP2_ALT=(1000, 3000),
        deltaTemp=0.0,
    ):
        """Computes the climb speed schedule (CAS) [m/s] and constraint flag."""
        h_AGL = h - hRWY
        phase = "Climb"
        acModel = self.AC.engineType

        HLidTO, LGTO = self.flightEnvelope.getAeroConfig(config="TO")
        VstallTO = self.flightEnvelope.VStall(
            h=h_AGL,
            mass=mass,
            HLid=HLidTO,
            LG=LGTO,
            nz=1.0,
            deltaTemp=deltaTemp,
        )

        HLidCR, LGCR = self.flightEnvelope.getAeroConfig(config="CR")
        VstallCR = self.flightEnvelope.VStall(
            h=h_AGL,
            mass=mass,
            HLid=HLidCR,
            LG=LGCR,
            nz=1.0,
            deltaTemp=deltaTemp,
        )

        Vcl1, Vcl2, Mcl = (
            speedSchedule_default
            if speedSchedule_default is not None
            else self.flightEnvelope.getSpeedSchedule(phase=phase)
        )
        crossOverAlt = atm.crossOver(cas=Vcl2, Mach=Mcl)

        if h >= crossOverAlt:
            sigma = atm.sigma(theta=theta, delta=delta)
            cas = atm.mach2Cas(Mach=Mcl, theta=theta, delta=delta, sigma=sigma)
        elif h >= conv.ft2m(10000):
            cas = Vcl2
        elif procedure == "BADA":
            if acModel == "JET":
                speed = self._clamp_non_increasing(
                    [
                        min(Vcl1, conv.kt2ms(250)),
                        *(
                            self.AC.CVmin * VstallTO
                            + conv.kt2ms(self.AC.V_cl[k])
                            for k in (5, 4, 3, 2, 1)
                        ),
                    ]
                )
                if h < conv.ft2m(1500):
                    cas = speed[5]
                elif h < conv.ft2m(3000):
                    cas = speed[4]
                elif h < conv.ft2m(4000):
                    cas = speed[3]
                elif h < conv.ft2m(5000):
                    cas = speed[2]
                elif h < conv.ft2m(6000):
                    cas = speed[1]
                else:
                    cas = speed[0]
            elif acModel in ("TURBOPROP", "PISTON"):
                speed = self._clamp_non_increasing(
                    [
                        min(Vcl1, conv.kt2ms(250)),
                        *(
                            self.AC.CVmin * VstallTO
                            + conv.kt2ms(self.AC.V_cl[k])
                            for k in (8, 7, 6)
                        ),
                    ]
                )
                if h < conv.ft2m(500):
                    cas = speed[3]
                elif h < conv.ft2m(1000):
                    cas = speed[2]
                elif h < conv.ft2m(1500):
                    cas = speed[1]
                else:
                    cas = speed[0]
        elif procedure == "NADP1":
            idx = 2 if acModel == "JET" else 1
            speed = self._clamp_non_increasing(
                [
                    min(Vcl1, conv.kt2ms(250)),
                    self.AC.CVminTO * VstallTO + conv.kt2ms(self.AC.V_cl[idx]),
                ]
            )
            cas = speed[1] if h < conv.ft2m(NADP1_ALT) else speed[0]
        elif procedure == "NADP2":
            idx = 2 if acModel == "JET" else 1
            speed = self._clamp_non_increasing(
                [
                    min(Vcl1, conv.kt2ms(250)),
                    self.AC.CVmin * VstallCR + conv.kt2ms(self.AC.V_cl[2]),
                    self.AC.CVminTO * VstallTO + conv.kt2ms(self.AC.V_cl[idx]),
                ]
            )
            if h < conv.ft2m(NADP2_ALT[0]):
                cas = speed[2]
            elif h < conv.ft2m(NADP2_ALT[1]):
                cas = speed[1]
            else:
                cas = speed[0]

        if applyLimits:
            return self._apply_speed_limits(
                cas, phase, h, mass, theta, delta, deltaTemp, hRWY, config
            )
        return [cas, ""]

    def cruiseSpeed(
        self,
        theta,
        delta,
        mass,
        h,
        hRWY=0.0,
        speedSchedule_default=None,
        applyLimits=True,
        config=None,
        deltaTemp=0.0,
    ):
        """Computes the cruise speed schedule (CAS) [m/s] and constraint flag."""
        phase = "Cruise"
        acModel = self.AC.engineType
        Vcr1, Vcr2, Mcr = (
            speedSchedule_default
            if speedSchedule_default is not None
            else self.flightEnvelope.getSpeedSchedule(phase=phase)
        )
        crossOverAlt = atm.crossOver(cas=Vcr2, Mach=Mcr)

        if h >= crossOverAlt:
            sigma = atm.sigma(theta=theta, delta=delta)
            cas = atm.mach2Cas(Mach=Mcr, theta=theta, delta=delta, sigma=sigma)
        elif acModel == "JET":
            if h < conv.ft2m(3000):
                cas = min(Vcr1, conv.kt2ms(170))
            elif h < conv.ft2m(6000):
                cas = min(Vcr1, conv.kt2ms(220))
            elif h < conv.ft2m(14000):
                cas = min(Vcr1, conv.kt2ms(250))
            else:
                cas = Vcr2
        elif acModel in ("TURBOPROP", "PISTON"):
            if h < conv.ft2m(3000):
                cas = min(Vcr1, conv.kt2ms(150))
            elif h < conv.ft2m(6000):
                cas = min(Vcr1, conv.kt2ms(180))
            elif h < conv.ft2m(10000):
                cas = min(Vcr1, conv.kt2ms(250))
            else:
                cas = Vcr2

        if applyLimits:
            return self._apply_speed_limits(
                cas, phase, h, mass, theta, delta, deltaTemp, hRWY, config
            )
        return [cas, ""]

    def descentSpeed(
        self,
        theta,
        delta,
        mass,
        h,
        hRWY=0.0,
        speedSchedule_default=None,
        applyLimits=True,
        config=None,
        deltaTemp=0.0,
    ):
        """Computes the descent speed schedule (CAS) [m/s] and constraint flag."""
        h_AGL = h - hRWY
        phase = "Descent"
        acModel = self.AC.engineType

        HLid, LG = self.flightEnvelope.getAeroConfig(config="LD")
        VstallDES = self.flightEnvelope.VStall(
            h=h_AGL, mass=mass, HLid=HLid, LG=LG, nz=1.0, deltaTemp=deltaTemp
        )
        Vdes1, Vdes2, Mdes = (
            speedSchedule_default
            if speedSchedule_default is not None
            else self.flightEnvelope.getSpeedSchedule(phase=phase)
        )
        crossOverAlt = atm.crossOver(cas=Vdes2, Mach=Mdes)

        if h >= crossOverAlt:
            sigma = atm.sigma(theta=theta, delta=delta)
            cas = atm.mach2Cas(
                Mach=Mdes, theta=theta, delta=delta, sigma=sigma
            )
        elif h >= conv.ft2m(10000):
            cas = Vdes2
        elif acModel in ("JET", "TURBOPROP"):
            speed = self._clamp_non_increasing(
                [
                    min(Vdes1, conv.kt2ms(220)),
                    *(
                        self.AC.CVmin * VstallDES
                        + conv.kt2ms(self.AC.V_des[k])
                        for k in (4, 3, 2, 1)
                    ),
                ]
            )
            if h < conv.ft2m(1000):
                cas = speed[4]
            elif h < conv.ft2m(1500):
                cas = speed[3]
            elif h < conv.ft2m(2000):
                cas = speed[2]
            elif h < conv.ft2m(3000):
                cas = speed[1]
            elif h < conv.ft2m(6000):
                cas = speed[0]
            else:
                cas = min(Vdes1, conv.kt2ms(250))
        elif acModel == "PISTON":
            speed = self._clamp_non_increasing(
                [
                    Vdes1,
                    *(
                        self.AC.CVmin * VstallDES
                        + conv.kt2ms(self.AC.V_des[k])
                        for k in (7, 6, 5)
                    ),
                ]
            )
            if h < conv.ft2m(500):
                cas = speed[3]
            elif h < conv.ft2m(1000):
                cas = speed[2]
            elif h < conv.ft2m(1500):
                cas = speed[1]
            else:
                cas = speed[0]

        if applyLimits:
            return self._apply_speed_limits(
                cas, phase, h, mass, theta, delta, deltaTemp, hRWY, config
            )
        return [cas, ""]
