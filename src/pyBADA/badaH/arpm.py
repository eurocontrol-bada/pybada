"""BADAH Airline Procedure Model (ARPM)."""

from math import isnan

from pyBADA import atmosphere as atm
from pyBADA import constants as const
from pyBADA import conversions as conv

from .envelope import FlightEnvelope
from .model import BADAH
from .optimization import Optimization


class ARPM(BADAH):
    """This class is a BADAH aircraft subclass and implements the Airline
    Procedure Model (ARPM) following the BADAH user manual.

    :param AC: Aircraft object {BADAH}.
    :type AC: BadaHAircraft.
    """

    def __init__(self, AC):
        super().__init__(AC)
        self.flightEnvelope = FlightEnvelope(AC)
        self.OPT = Optimization(AC)

    def _apply_speed_limits(self, tas, delta, sigma, speedLimit):
        """Check TAS against the speed envelope and optionally clamp it."""
        eps = 1e-6
        maxSpeed = atm.cas2Tas(
            cas=self.flightEnvelope.VMax(), delta=delta, sigma=sigma
        )
        minSpeed = 0.0
        limitation = ""

        if maxSpeed < minSpeed:
            if (tas - eps) > maxSpeed and (tas - eps) > minSpeed:
                limitation = "V"
            elif (tas + eps) < minSpeed and (tas + eps) < maxSpeed:
                limitation = "v"
            else:
                limitation = "vV"
        elif minSpeed > (tas + eps):
            if speedLimit == "applyLimit":
                tas = minSpeed
                limitation = "C"
            else:
                limitation = "v"
        elif maxSpeed < (tas - eps):
            if speedLimit == "applyLimit":
                tas = maxSpeed
                limitation = "C"
            else:
                limitation = "V"

        return tas, limitation

    def _compute_climb_power(
        self, rating, temp, deltaTemp, theta, delta, ROCD, mass, Preq, ESF
    ):
        """Compute available power, engine power, and resulting ROCD for climb/takeoff."""
        if rating == "ARPM":
            Peng_target = self.Peng_target(
                temp=temp,
                deltaTemp=deltaTemp,
                ROCD=ROCD,
                mass=mass,
                Preq=Preq,
                ESF=ESF,
            )
            Pav = self.Pav(rating="MTKF", theta=theta, delta=delta)
            Peng = min(Peng_target, Pav)
            ROCD_TEM = self.ROCD(
                Peng=Peng,
                Preq=Preq,
                mass=mass,
                ESF=ESF,
                theta=theta,
                deltaTemp=deltaTemp,
            )
            if ROCD_TEM < ROCD:
                ROCD = ROCD_TEM
            return Pav, Peng, ROCD

        if rating in ("MTKF", "MCNT"):
            Pav = self.Pav(rating=rating, theta=theta, delta=delta)
            Peng = Pav
            ROCD = self.ROCD(
                Peng=Peng,
                Preq=Preq,
                mass=mass,
                ESF=ESF,
                theta=theta,
                deltaTemp=deltaTemp,
            )
            return Pav, Peng, ROCD

        raise ValueError(f"Unknown engine rating {rating}")

    def _opt_lrc_or_mec(self, h, mass, deltaTemp):
        """Return LRC speed in m/s, falling back to MEC if LRC is NaN."""
        h_ft = conv.m2ft(h)
        LRC = conv.kt2ms(self.OPT.getOPTParam("LRC", h_ft, mass, deltaTemp))
        if isnan(LRC):
            return conv.kt2ms(
                self.OPT.getOPTParam("MEC", h_ft, mass, deltaTemp)
            )
        return LRC

    def takeoff(
        self,
        h,
        mass,
        deltaTemp,
        rating="ARPM",
        speedLimit=None,
        ROCDDefault=None,
    ):
        """Computes parameters for the aircraft takeoff phase using ARPM."""
        theta, delta, sigma = atm.atmosphereProperties(
            h=h, deltaTemp=deltaTemp
        )
        temp = theta * const.temp_0

        tas = 0.0
        ROCD = conv.ft2m(100) / 60 if ROCDDefault is None else ROCDDefault
        tas, limitation = self._apply_speed_limits(
            tas, delta, sigma, speedLimit
        )

        ESF = self.esf(flightEvolution="constTAS")
        Preq = self.Preq(sigma=sigma, tas=tas, mass=mass)
        Pav, Peng, ROCD = self._compute_climb_power(
            rating, temp, deltaTemp, theta, delta, ROCD, mass, Preq, ESF
        )

        if Pav < Peng:
            limitation += "P"

        return [Pav, Peng, Preq, tas, ROCD, ESF, limitation]

    def accelerationToClimb(self):
        pass

    def climb(
        self,
        h,
        mass,
        deltaTemp,
        rating="ARPM",
        speedLimit=None,
        ROCDDefault=None,
        tasDefault=None,
    ):
        """Computes parameters for the aircraft climb phase using ARPM."""
        theta, delta, sigma = atm.atmosphereProperties(
            h=h, deltaTemp=deltaTemp
        )
        temp = theta * const.temp_0

        if tasDefault is None:
            tas = conv.kt2ms(
                self.OPT.getOPTParam("MEC", conv.m2ft(h), mass, deltaTemp)
            )
        else:
            tas = tasDefault

        ROCD = conv.ft2m(1000) / 60 if ROCDDefault is None else ROCDDefault
        tas, limitation = self._apply_speed_limits(
            tas, delta, sigma, speedLimit
        )

        ESF = self.esf(flightEvolution="constTAS")
        Preq = self.Preq(sigma=sigma, tas=tas, mass=mass)
        Pav, Peng, ROCD = self._compute_climb_power(
            rating, temp, deltaTemp, theta, delta, ROCD, mass, Preq, ESF
        )

        if Pav < Peng:
            limitation += "P"

        return [Pav, Peng, Preq, tas, ROCD, ESF, limitation]

    def accelerationToCruise(self):
        pass

    def cruise(self, h, mass, deltaTemp, speedLimit=None, tasDefault=None):
        """Computes parameters for the aircraft cruise phase using ARPM."""
        theta, delta, sigma = atm.atmosphereProperties(
            h=h, deltaTemp=deltaTemp
        )

        tas = (
            self._opt_lrc_or_mec(h, mass, deltaTemp)
            if tasDefault is None
            else tasDefault
        )
        ROCD = 0
        tas, limitation = self._apply_speed_limits(
            tas, delta, sigma, speedLimit
        )

        ESF = 0
        Preq = self.Preq(sigma=sigma, tas=tas, mass=mass)
        Pav = self.Pav(rating="MCNT", theta=theta, delta=delta)
        Peng = min(Preq, Pav)

        if Pav < Peng:
            limitation += "P"

        return [Pav, Peng, Preq, tas, ROCD, ESF, limitation]

    def descent(
        self,
        h,
        mass,
        deltaTemp,
        speedLimit=None,
        ROCDDefault=None,
        tasDefault=None,
    ):
        """Computes parameters for the aircraft descent phase using ARPM."""
        theta, delta, sigma = atm.atmosphereProperties(
            h=h, deltaTemp=deltaTemp
        )
        temp = theta * const.temp_0

        tas = (
            self._opt_lrc_or_mec(h, mass, deltaTemp)
            if tasDefault is None
            else tasDefault
        )
        ROCD = conv.ft2m(-500) / 60 if ROCDDefault is None else ROCDDefault
        tas, limitation = self._apply_speed_limits(
            tas, delta, sigma, speedLimit
        )

        ESF = self.esf(flightEvolution="constTAS")
        Pav = self.Pav(rating="MTKF", theta=theta, delta=delta)
        Preq = self.Preq(sigma=sigma, tas=tas, mass=mass)
        Peng = self.Peng_target(
            temp=temp,
            deltaTemp=deltaTemp,
            ROCD=ROCD,
            mass=mass,
            Preq=Preq,
            ESF=ESF,
        )

        if Pav < Peng:
            limitation += "P"

        return [Pav, Peng, Preq, tas, ROCD, ESF, limitation]

    def decelerationToApproach(self):
        pass

    def approach(
        self,
        h,
        mass,
        deltaTemp,
        speedLimit=None,
        ROCDDefault=None,
        tasDefault=None,
    ):
        """Computes parameters for the aircraft approach phase using ARPM."""
        theta, delta, sigma = atm.atmosphereProperties(
            h=h, deltaTemp=deltaTemp
        )
        temp = theta * const.temp_0

        if tasDefault is None:
            tas = conv.kt2ms(
                self.OPT.getOPTParam("MEC", conv.m2ft(h), mass, deltaTemp)
            )
        else:
            tas = tasDefault

        ROCD = conv.ft2m(-300) / 60 if ROCDDefault is None else ROCDDefault
        tas, limitation = self._apply_speed_limits(
            tas, delta, sigma, speedLimit
        )

        ESF = self.esf(flightEvolution="constTAS")
        Pav = self.Pav(rating="MTKF", theta=theta, delta=delta)
        Preq = self.Preq(sigma=sigma, tas=tas, mass=mass)
        Peng = self.Peng_target(
            temp=temp,
            deltaTemp=deltaTemp,
            ROCD=ROCD,
            mass=mass,
            Preq=Preq,
            ESF=ESF,
        )

        if Pav < Peng:
            limitation += "P"

        return [Pav, Peng, Preq, tas, ROCD, ESF, limitation]

    def decelerationToFinalApproach(self):
        pass

    def finalApproach(
        self,
        h,
        mass,
        deltaTemp,
        speedLimit=None,
        ROCDDefault=None,
        tasDefault=None,
    ):
        """Computes parameters for the final approach phase using ARPM."""
        theta, delta, sigma = atm.atmosphereProperties(
            h=h, deltaTemp=deltaTemp
        )
        temp = theta * const.temp_0

        tas = conv.kt2ms(30) if tasDefault is None else tasDefault
        ROCD = conv.ft2m(-200) / 60 if ROCDDefault is None else ROCDDefault
        tas, limitation = self._apply_speed_limits(
            tas, delta, sigma, speedLimit
        )

        ESF = self.esf(flightEvolution="constTAS")
        Pav = self.Pav(rating="MTKF", theta=theta, delta=delta)
        Preq = self.Preq(sigma=sigma, tas=tas, mass=mass)
        Peng = self.Peng_target(
            temp=temp,
            deltaTemp=deltaTemp,
            ROCD=ROCD,
            mass=mass,
            Preq=Preq,
            ESF=ESF,
        )

        if Pav < Peng:
            limitation += "P"

        return [Pav, Peng, Preq, tas, ROCD, ESF, limitation]

    def decelerationToLanding(self):
        pass

    def landing(self, h, mass, deltaTemp, ROCDDefault=None):
        """Computes parameters for the landing phase using ARPM."""
        theta, delta, sigma = atm.atmosphereProperties(
            h=h, deltaTemp=deltaTemp
        )
        temp = theta * const.temp_0

        ROCD = conv.ft2m(-100) / 60 if ROCDDefault is None else ROCDDefault
        tas = 0.0
        limitation = ""

        ESF = self.esf(flightEvolution="constTAS")
        Pav = self.Pav(rating="MTKF", theta=theta, delta=delta)
        Preq = self.Preq(sigma=sigma, tas=tas, mass=mass)
        Peng = self.Peng_target(
            temp=temp,
            deltaTemp=deltaTemp,
            ROCD=ROCD,
            mass=mass,
            Preq=Preq,
            ESF=ESF,
        )

        if Pav < Peng:
            limitation += "P"

        return [Pav, Peng, Preq, tas, ROCD, ESF, limitation]

    def hover(self, h, mass, deltaTemp):
        """Computes parameters for the hover phase using ARPM."""
        theta, delta, sigma = atm.atmosphereProperties(
            h=h, deltaTemp=deltaTemp
        )

        tas = 0.0
        ROCD = 0
        limitation = ""
        ESF = 0

        Pav = self.Pav(rating="MTKF", theta=theta, delta=delta)
        Preq = self.Preq(sigma=sigma, tas=tas, mass=mass)
        Peng = Preq

        if Pav < Peng:
            limitation += "P"

        return [Pav, Peng, Preq, tas, ROCD, ESF, limitation]

    def ARPMProcedure(
        self,
        h,
        mass,
        phase,
        deltaTemp,
        rating="ARPM",
        speedLimit=None,
        ROCDDefault=None,
        tasDefault=None,
    ):
        """Dispatches ARPM calculation for Climb, Cruise, Descent, or Hover."""
        if phase == "Climb":
            if h <= conv.ft2m(5):
                return self.takeoff(
                    h=h,
                    mass=mass,
                    deltaTemp=deltaTemp,
                    rating=rating,
                    speedLimit=speedLimit,
                    ROCDDefault=ROCDDefault,
                )
            return self.climb(
                h=h,
                mass=mass,
                deltaTemp=deltaTemp,
                rating=rating,
                speedLimit=speedLimit,
                ROCDDefault=ROCDDefault,
                tasDefault=tasDefault,
            )

        if phase == "Cruise":
            return self.cruise(
                h=h,
                mass=mass,
                deltaTemp=deltaTemp,
                speedLimit=speedLimit,
                tasDefault=tasDefault,
            )

        if phase == "Descent":
            if h >= conv.ft2m(500):
                return self.descent(
                    h=h,
                    mass=mass,
                    deltaTemp=deltaTemp,
                    speedLimit=speedLimit,
                    ROCDDefault=ROCDDefault,
                    tasDefault=tasDefault,
                )
            if h >= conv.ft2m(150):
                return self.approach(
                    h=h,
                    mass=mass,
                    deltaTemp=deltaTemp,
                    speedLimit=speedLimit,
                    ROCDDefault=ROCDDefault,
                    tasDefault=tasDefault,
                )
            if h >= conv.ft2m(5):
                return self.finalApproach(
                    h=h,
                    mass=mass,
                    deltaTemp=deltaTemp,
                    speedLimit=speedLimit,
                    ROCDDefault=ROCDDefault,
                    tasDefault=tasDefault,
                )
            return self.landing(
                h=h,
                mass=mass,
                deltaTemp=deltaTemp,
                ROCDDefault=ROCDDefault,
            )

        if phase == "Hover":
            return self.hover(h=h, mass=mass, deltaTemp=deltaTemp)

        raise ValueError(f"Unknown flight phase: {phase}")
