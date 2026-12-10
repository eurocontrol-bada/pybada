"""BADA3 Airline Procedure Model (ARPM)."""

from pyBADA import atmosphere as atm
from pyBADA import conversions as conv

from .envelope import FlightEnvelope


class ARPM:
    """This class is a BADA3 aircraft subclass and implements the Airline
    Procedure Model (ARPM) following the BADA3 user manual.

    :param AC: Aircraft object {BADA3}.
    :type AC: Bada3Aircraft.
    """

    def __init__(self, AC):
        self.AC = AC
        self.flightEnvelope = FlightEnvelope(AC)

    @staticmethod
    def _clamp_non_increasing(speeds):
        """Ensure each speed entry does not exceed the preceding entry."""
        for i in range(1, len(speeds)):
            if speeds[i] > speeds[i - 1]:
                speeds[i] = speeds[i - 1]
        return speeds

    def _apply_speed_limits(self, cas, phase_name, h, mass, deltaTemp, config):
        """Check CAS against flight envelope limits and clamp when valid."""
        if config is None:
            config = self.flightEnvelope.getConfig(
                h=h, phase=phase_name, v=cas, mass=mass, deltaTemp=deltaTemp
            )
        minSpeed = self.flightEnvelope.VMin(
            h=h, mass=mass, config=config, deltaTemp=deltaTemp
        )
        maxSpeed = self.flightEnvelope.VMax(h=h, deltaTemp=deltaTemp)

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
        deltaTemp,
        speedSchedule_default=None,
        applyLimits=True,
        config=None,
        procedure="BADA",
        NADP1_ALT=3000,
        NADP2_ALT=(1000, 3000),
    ):
        """Computes the climb speed schedule (CAS) [m/s] and constraint flag."""
        phase = "cl"
        acModel = self.AC.engineType
        gpf = self.flightEnvelope._get_gpf

        Cvmin = gpf("C_v_min", phase=phase)
        CvminTO = gpf("C_v_min_to", phase="to")
        VstallTO = self.flightEnvelope.VStall(config="TO", mass=mass)
        VstallCR = self.flightEnvelope.VStall(config="CR", mass=mass)

        Vcl1, Vcl2, Mcl = (
            speedSchedule_default
            if speedSchedule_default is not None
            else self.flightEnvelope.getSpeedSchedule(phase=phase)
        )
        crossOverAlt = atm.crossOver(cas=Vcl2, Mach=Mcl)
        sigma = atm.sigma(theta=theta, delta=delta)

        if h >= crossOverAlt:
            cas = atm.mach2Cas(Mach=Mcl, theta=theta, delta=delta, sigma=sigma)
        elif h >= conv.ft2m(10000):
            cas = Vcl2
        elif procedure == "BADA":
            if acModel == "JET":
                speed = self._clamp_non_increasing(
                    [
                        min(Vcl1, conv.kt2ms(250)),
                        *(
                            Cvmin * VstallTO
                            + conv.kt2ms(gpf(f"V_cl_{k}", phase=phase))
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
            elif acModel in ("TURBOPROP", "PISTON", "ELECTRIC"):
                speed = self._clamp_non_increasing(
                    [
                        min(Vcl1, conv.kt2ms(250)),
                        *(
                            Cvmin * VstallTO
                            + conv.kt2ms(
                                gpf(
                                    f"V_cl_{k}",
                                    engine="TURBOPROP",
                                    phase=phase,
                                )
                            )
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
                    CvminTO * VstallTO
                    + conv.kt2ms(gpf(f"V_cl_{idx}", phase=phase)),
                ]
            )
            cas = speed[1] if h < conv.ft2m(NADP1_ALT) else speed[0]
        elif procedure == "NADP2":
            idx = 2 if acModel == "JET" else 1
            speed = self._clamp_non_increasing(
                [
                    min(Vcl1, conv.kt2ms(250)),
                    Cvmin * VstallCR + conv.kt2ms(gpf("V_cl_2", phase=phase)),
                    CvminTO * VstallTO
                    + conv.kt2ms(gpf(f"V_cl_{idx}", phase=phase)),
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
                cas, "Climb", h, mass, deltaTemp, config
            )
        return [cas, ""]

    def cruiseSpeed(
        self,
        theta,
        delta,
        mass,
        h,
        deltaTemp,
        speedSchedule_default=None,
        applyLimits=True,
        config=None,
    ):
        """Computes the cruise speed schedule (CAS) [m/s] and constraint flag."""
        phase = "cr"
        acModel = self.AC.engineType

        Vcr1, Vcr2, Mcr = (
            speedSchedule_default
            if speedSchedule_default is not None
            else self.flightEnvelope.getSpeedSchedule(phase=phase)
        )
        crossOverAlt = atm.crossOver(cas=Vcr2, Mach=Mcr)
        sigma = atm.sigma(theta=theta, delta=delta)

        if h >= crossOverAlt:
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
        elif acModel in ("TURBOPROP", "PISTON", "ELECTRIC"):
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
                cas, "Cruise", h, mass, deltaTemp, config
            )
        return [cas, ""]

    def descentSpeed(
        self,
        theta,
        delta,
        mass,
        h,
        deltaTemp,
        speedSchedule_default=None,
        applyLimits=True,
        config=None,
    ):
        """Computes the descent speed schedule (CAS) [m/s] and constraint flag."""
        phase = "des"
        acModel = self.AC.engineType
        gpf = self.flightEnvelope._get_gpf

        Cvmin = gpf("C_v_min", phase=phase)
        VstallDES = self.flightEnvelope.VStall(config="LD", mass=mass)

        Vdes1, Vdes2, Mdes = (
            speedSchedule_default
            if speedSchedule_default is not None
            else self.flightEnvelope.getSpeedSchedule(phase=phase)
        )
        crossOverAlt = atm.crossOver(cas=Vdes2, Mach=Mdes)
        sigma = atm.sigma(theta=theta, delta=delta)

        if h >= crossOverAlt:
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
                        Cvmin * VstallDES
                        + conv.kt2ms(gpf(f"V_des_{k}", phase=phase))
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
        elif acModel in ("PISTON", "ELECTRIC"):
            speed = self._clamp_non_increasing(
                [
                    Vdes1,
                    *(
                        Cvmin * VstallDES
                        + conv.kt2ms(
                            gpf(f"V_des_{k}", engine="PISTON", phase=phase)
                        )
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
                cas, "Descent", h, mass, deltaTemp, config
            )
        return [cas, ""]
