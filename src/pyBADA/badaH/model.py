"""Core BADAH helicopter performance model."""

from math import cos, pi, pow, radians, sqrt

from pyBADA import atmosphere as atm
from pyBADA import constants as const
from pyBADA.aircraft import Bada, Helicopter


class BADAH(Helicopter, Bada):
    """This class implements the part of BADAH performance model that will be
    used in other classes following the BADAH manual.

    :param AC: Aircraft object {BADAH}.
    :type AC: BadaHAircraft.
    """

    def __init__(self, AC):
        super().__init__()
        self.AC = AC

    def mu(self, tas):
        """Computes the advance ratio (mu) for the aircraft based on true
        airspeed (TAS) and rotor speed.

        :param tas: True airspeed (TAS) in meters per second [m/s].
        :type tas: float
        :return: Advance ratio (mu) [-].
        :rtype: float
        """
        return tas / (self.AC.MR_Speed * self.AC.MR_radius)

    def CT(self, mass, rho, phi):
        """Computes the thrust coefficient (CT) for the aircraft.

        :param mass: Aircraft mass in kilograms [kg].
        :param rho: Air density in kilograms per cubic meter [kg/m³].
        :param phi: Bank angle in degrees [deg].
        :type mass: float
        :type rho: float
        :type phi: float
        :return: Thrust coefficient (CT) [-].
        :rtype: float
        """
        v_tip = self.AC.MR_Speed * self.AC.MR_radius
        return (mass * const.g) / (
            rho
            * pi
            * (self.AC.MR_radius**2)
            * (v_tip**2)
            * cos(radians(phi))
        )

    def CPreq(self, mu, CT):
        """Computes the power required coefficient (CPreq) based on the
        advance ratio (mu) and thrust coefficient (CT).

        :param mu: Advance ratio [-].
        :param CT: Thrust coefficient [-].
        :type mu: float
        :type CT: float
        :return: Power required coefficient (CPreq) [-].
        :rtype: float
        """
        mu2 = mu * mu
        mu3 = mu2 * mu
        cpr = self.AC.cpr
        return (
            cpr[0]
            + cpr[1] * mu2
            + cpr[2] * CT * sqrt(sqrt(mu2 * mu2 + CT * CT) - mu2)
            + cpr[3] * mu3
            + cpr[4] * (CT * CT) * mu3
        )

    def Preq(self, sigma, tas, mass, phi=0.0):
        """Computes the power required for the aircraft to maintain flight
        based on air density, true airspeed (TAS), aircraft mass, and bank
        angle.

        :param sigma: Normalized air density [-].
        :param tas: True airspeed (TAS) in meters per second [m/s].
        :param mass: Aircraft mass in kilograms [kg].
        :param phi: Bank angle in degrees [deg], default is 0.0.
        :type sigma: float
        :type tas: float
        :type mass: float
        :type phi: float
        :returns: Power required for the aircraft in watts [W].
        :rtype: float
        """
        rho = sigma * const.rho_0
        mu = self.mu(tas=tas)
        CT = self.CT(mass=mass, rho=rho, phi=phi)
        CPreq = self.CPreq(mu=mu, CT=CT)
        v_tip = self.AC.MR_Speed * self.AC.MR_radius
        return rho * pi * (self.AC.MR_radius**2) * (v_tip**3) * CPreq

    def Peng_target(self, ROCD, mass, Preq, ESF, temp, deltaTemp):
        """Computes the target engine power required to achieve a specific
        rate of climb or descent.

        :param ROCD: Rate of climb or descent in meters per second [m/s].
        :param mass: Aircraft mass in kilograms [kg].
        :param Preq: Power required in watts [W].
        :param ESF: Energy share factor [-].
        :param temp: Atmospheric temperature in kelvins [K].
        :param deltaTemp: Deviation from ISA temperature in kelvins [K].
        :type ROCD: float
        :type mass: float
        :type Preq: float
        :type ESF: float
        :type temp: float
        :type deltaTemp: float
        :returns: Target engine power in watts [W].
        :rtype: float
        """
        temp_const = temp / (temp - deltaTemp)
        return (ROCD / ESF) * mass * const.g * temp_const + Preq

    def CPav(self, rating, delta, theta):
        """Computes the power available coefficient (CPav) based on engine
        type, throttle rating, normalized air pressure (delta), and normalized
        temperature (theta).

        :param rating: Engine throttle setting, e.g., {MTKF, MCNT}.
        :param delta: Normalized air pressure [-].
        :param theta: Normalized air temperature [-].
        :type rating: str
        :type delta: float
        :type theta: float
        :return: Power available coefficient [-].
        :rtype: float
        :raises ValueError: If the engine rating or type is unknown.
        """
        if self.AC.engineType not in ("TURBOPROP", "PISTON"):
            raise ValueError(f"Unknown engine type: {self.AC.engineType}")

        if rating not in self.AC.Pmax_:
            raise ValueError(f"Unknown engine rating {rating}")

        sigma = atm.sigma(delta=delta, theta=theta)
        cpa = self.AC.cpa[rating]
        return (
            cpa[0]
            + cpa[1] * pow(delta, 0.5)
            + cpa[2] * delta
            + cpa[3] * pow(delta, 2)
            + cpa[4] * pow(delta, 3)
            + cpa[5] * pow(theta, 0.5)
            + cpa[6] * theta
            + cpa[7] * pow(theta, 2)
            + cpa[8] * pow(theta, 3)
            + cpa[9] * pow(sigma, -1)
            + cpa[10] * pow(sigma, -0.5)
            + cpa[11] * pow(sigma, 0.5)
            + cpa[12] * sigma
        )

    def Pmax(self, rating):
        """Computes the maximum power available for all engines at a given
        throttle setting.

        :param rating: Throttle setting, e.g., {MTKF, MCNT}.
        :type rating: str
        :return: Maximum all-engine power in watts [W].
        :rtype: float
        :raises ValueError: If the specified throttle setting is not
            recognized.
        """
        if rating not in self.AC.Pmax_:
            raise ValueError(f"Unknown engine rating {rating}")
        return self.AC.Pmax_[rating]

    def Pav(self, rating, delta, theta):
        """Computes the power available at the given throttle setting, based
        on normalized pressure and temperature.

        :param rating: Throttle setting, e.g., {MTKF, MCNT}.
        :param delta: Normalized pressure [-].
        :param theta: Normalized temperature [-].
        :type rating: str
        :type delta: float
        :type theta: float
        :return: Available power in watts [W].
        :rtype: float
        :raises ValueError: If the specified throttle setting is not
            recognized.
        """
        Pmax = self.Pmax(rating=rating)
        CPav = self.CPav(rating=rating, delta=delta, theta=theta)
        v_tip = self.AC.MR_Speed * self.AC.MR_radius
        return min(
            Pmax,
            const.rho_0 * pi * (self.AC.MR_radius**2) * (v_tip**3) * CPav,
        )

    def Q(self, Peng):
        """Computes the torque value as a percentage of the reference torque
        (P0).

        :param Peng: All-engine power in watts [W].
        :type Peng: float
        :return: Torque value relative to reference torque [-].
        :rtype: float
        """
        return Peng / self.AC.P0

    def CP(self, Peng):
        """Computes the engine power coefficient (CP) based on the given all-
        engine power.

        :param Peng: All-engine power in watts [W].
        :type Peng: float
        :return: Engine power coefficient [-].
        :rtype: float
        """
        v_tip = self.AC.MR_Speed * self.AC.MR_radius
        return Peng / (const.rho_0 * pi * (self.AC.MR_radius**2) * (v_tip**3))

    def ff(self, delta, CP):
        """Computes the fuel flow rate based on normalized pressure and power
        coefficient.

        :param delta: Normalized pressure [-].
        :param CP: Power coefficient [-].
        :type delta: float
        :type CP: float
        :return: Fuel flow rate in kilograms per second [kg/s].
        :rtype: float
        :raises ValueError: If the engine type is unknown.
        """
        if self.AC.engineType in ("TURBOPROP", "PISTON"):
            cf = self.AC.cf
            ff = cf[0] + cf[1] * delta + cf[2] * CP + cf[3] * delta * CP
        elif self.AC.engineType == "ELECTRIC":
            ff = 0.0
        else:
            raise ValueError(f"Unknown engine type: {self.AC.engineType}")

        return ff / 3600

    def ROCD(self, Peng, Preq, mass, ESF, theta, deltaTemp):
        """Computes the Rate of Climb or Descent (ROCD) for an aircraft.

        :param Peng: All-engine power available [W].
        :param Preq: Power required for steady flight [W].
        :param mass: Aircraft's current mass [kg].
        :param ESF: Energy share factor [-].
        :param theta: Normalized temperature [-].
        :param deltaTemp: Deviation from ISA temperature [K].
        :type Peng: float
        :type Preq: float
        :type mass: float
        :type ESF: float
        :type theta: float
        :type deltaTemp: float
        :return: Rate of Climb or Descent (ROCD) in meters per second [m/s].
        :rtype: float
        """
        temp = theta * const.temp_0
        return (
            ((temp - deltaTemp) / temp)
            * (Peng - Preq)
            * ESF
            / (mass * const.g)
        )
