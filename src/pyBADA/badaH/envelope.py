"""BADAH flight envelope calculations."""

import numpy as np

from pyBADA import atmosphere as atm
from pyBADA import constants as const
from pyBADA import conversions as conv

from .model import BADAH


class FlightEnvelope(BADAH):
    """This class is a BADAH aircraft subclass and implements the flight
    envelope calculations following the BADAH manual.

    :param AC: Aircraft object {BADAH}.
    :type AC: BadaHAircraft.
    """

    def __init__(self, AC):
        super().__init__(AC)

    def maxAltitude(self):
        """Computes the maximum operational altitude for the aircraft.

        :return: Maximum altitude in meters [m].
        :rtype: float
        """
        return conv.ft2m(self.AC.hmo)

    def VMax(self):
        """Computes the maximum speed in Calibrated Airspeed (CAS) as limited
        by the flight envelope.

        :return: Maximum CAS speed in meters per second [m/s].
        :rtype: float
        """
        return conv.kt2ms(self.AC.vne)

    def speedEnvelope_powerLimited(
        self, h, mass, deltaTemp, rating="MCNT", rateOfTurn=0
    ):
        """Computes the maximum and minimum speeds (CAS) within the certified
        flight envelope, taking into account engine power limitations.

        :param h: Altitude in meters [m].
        :param mass: Aircraft mass in kilograms [kg].
        :param deltaTemp: Deviation from ISA temperature [K].
        :param rating: Engine rating (e.g., "MTKF", "MCNT") [-].
        :param rateOfTurn: Rate of turn in degrees per second [°/s].
        :type h: float
        :type mass: float
        :type deltaTemp: float
        :type rating: str
        :type rateOfTurn: float
        :return: A tuple containing the minimum and maximum power-limited
            CAS speeds [m/s].
        :rtype: tuple(float, float)
        """
        theta, delta, sigma = atm.atmosphereProperties(
            h=h, deltaTemp=deltaTemp
        )
        Pmax = self.Pav(rating=rating, theta=theta, delta=delta)

        VminCertified = 0.0
        VmaxCertified = self.VMax()

        CASlist = []
        for CAS in np.linspace(
            VminCertified, VmaxCertified, num=200, endpoint=True
        ):
            TAS = atm.cas2Tas(cas=float(CAS), delta=delta, sigma=sigma)
            bankAngle = self.bankAngle(rateOfTurn=rateOfTurn, v=TAS)
            Preq = self.Preq(sigma=sigma, tas=TAS, mass=mass, phi=bankAngle)

            if Pmax >= Preq:
                CASlist.append(float(CAS))

        if not CASlist:
            return (None, None)

        return (min(CASlist), max(CASlist))

    def Vx(self, h, mass, deltaTemp, rating="MTKF", rateOfTurn=0):
        """Computes the best angle climb speed (TAS) by finding the speed that
        maximizes the excess power per unit speed within the helicopter's
        performance envelope.

        :param h: Altitude in meters [m].
        :param mass: Aircraft mass in kilograms [kg].
        :param deltaTemp: Deviation from ISA temperature [K].
        :param rating: Engine rating (e.g., "MTKF", "MCNT") [-].
        :param rateOfTurn: Rate of turn in degrees per second [°/s].
        :type h: float
        :type mass: float
        :type deltaTemp: float
        :type rating: str
        :type rateOfTurn: float
        :return: The true airspeed (TAS) corresponding to the best angle climb
            speed [m/s].
        :rtype: float
        """
        theta, delta, sigma = atm.atmosphereProperties(
            h=h, deltaTemp=deltaTemp
        )
        Pav = self.Pav(rating=rating, theta=theta, delta=delta)
        tempConst = (theta * const.temp_0 - deltaTemp) / (
            theta * const.temp_0
        )

        VminCertified = 5.0  # margin to avoid starting at 0 speed
        VmaxCertified = self.VMax()

        best_excess = float("-inf")
        best_tas = VminCertified

        for CAS in np.linspace(
            VminCertified, VmaxCertified, num=200, endpoint=True
        ):
            TAS = atm.cas2Tas(cas=float(CAS), delta=delta, sigma=sigma)
            bankAngle = self.bankAngle(rateOfTurn=rateOfTurn, v=TAS)
            Preq = self.Preq(sigma=sigma, tas=TAS, mass=mass, phi=bankAngle)
            excess = (Pav - Preq) * tempConst / TAS

            if excess > best_excess:
                best_excess = excess
                best_tas = TAS

        return best_tas
