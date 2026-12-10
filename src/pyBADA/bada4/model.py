"""Core BADA4 fixed-wing aircraft performance model."""

from math import pi, pow, sqrt

import numpy as np

from pyBADA import atmosphere as atm
from pyBADA import constants as const
from pyBADA import conversions as conv
from pyBADA import myTypes, utils
from pyBADA.aircraft import Airplane, Bada


def _eval_poly2d(coeffs, x, y, nx, ny):
    """Evaluate sum_{i=0..nx-1} sum_{j=0..ny-1} coeffs[i*ny + j] * y**j * x**i."""
    total = 0.0
    x_pow = 1.0
    for i in range(nx):
        row_offset = i * ny
        y_pow = 1.0
        row_sum = 0.0
        for j in range(ny):
            row_sum += coeffs[row_offset + j] * y_pow
            y_pow *= y
        total += row_sum * x_pow
        x_pow *= x
    return total


class BADA4(Airplane, Bada):
    """This class implements the part of BADA4 performance model that will be
    used in other classes following the BADA4 manual.

    :param AC: Aircraft object {BADA4}.
    :type AC: Bada4Aircraft.
    """

    def __init__(self, AC):
        super().__init__()
        self.AC = AC

    def CL(self, delta, mass, M, nz=1.0):
        """Computes the aircraft's lift coefficient based on Mach number (M),
        normalized air pressure (delta), aircraft mass, and load factor (nz).

        :param delta: Normalized air pressure [-].
        :param mass: Aircraft mass [kg].
        :param M: Mach number [-].
        :param nz: Load factor [-]. Default is 1.0.
        :return: Lift coefficient (CL) [-].
        :rtype: float
        """
        return (
            2
            * mass
            * const.g
            * nz
            / (delta * const.p_0 * const.Agamma * (M * M) * self.AC.S)
        )

    def CLPoly(self, M):
        """Computes the lift coefficient polynomial for the given Mach number (M).

        :param M: Mach number [-].
        :return: Lift coefficient (polynomial approximation) [-].
        :rtype: float
        """
        bf = self.AC.bf
        return (
            bf[0]
            + M * (bf[1] + M * (bf[2] + M * (bf[3] + M * bf[4])))
        )

    def CLder(self, M):
        """Computes the derivative of the lift coefficient polynomial for M.

        :param M: Mach number [-].
        :return: Lift coefficient derivative [-].
        :rtype: float
        """
        bf = self.AC.bf
        return (
            bf[1]
            + 2 * bf[2] * M
            + 3 * bf[3] * (M * M)
            + 4 * bf[4] * (M * M * M)
        )

    def CLmax(self, M, HLid, LG):
        """Computes the maximum lift coefficient (CLmax) for the given Mach
        number (M), high-lift device (HLid), and landing gear (LG).

        :param M: Mach number [-].
        :param HLid: High-lift device position [-].
        :param LG: Landing gear position [LGUP/LGDN] [-].
        :return: Maximum lift coefficient (CLmax) [-].
        :rtype: float
        """
        if HLid in self.AC.CL_max and LG in self.AC.CL_max[HLid]:
            return self.AC.CL_max[HLid][LG]

        if HLid == 0 and LG == "LGUP":
            if self.AC.CL_clean is not None:
                if M < self.AC.Mmin:
                    return self.AC.CL_Mach0 + (M / self.AC.Mmin) * (
                        self.CLPoly(self.AC.Mmin) - self.AC.CL_Mach0
                    )
                if M > self.AC.Mmax:
                    return self.CLPoly(self.AC.Mmax) + (
                        M - self.AC.Mmax
                    ) * self.CLder(self.AC.Mmax)
                return self.CLPoly(M)
            return self.AC.CL_max[0]["LGUP"]

        return 0.0

    def CF_idle(self, delta, theta, M):
        """Computes the fuel flow coefficient at idle throttle for JET and
        TURBOPROP engines.

        :param delta: Normalized pressure [-].
        :param theta: Normalized temperature [-].
        :param M: Mach speed [-].
        :return: Idle fuel flow coefficient [-].
        :rtype: float
        """
        if self.AC.engineType == "JET":
            CF_idle = _eval_poly2d(self.AC.fi, M, delta, 3, 3)
        elif self.AC.engineType == "TURBOPROP":
            fi = self.AC.fi
            CF_idle = _eval_poly2d(fi, M, delta, 3, 3)
            CF_idle += (
                fi[9] * theta
                + fi[10] * (theta * theta)
                + fi[11] * M * theta
                + fi[12] * M * delta * sqrt(theta)
                + fi[13] * M * delta * theta
            )
        else:
            raise ValueError(
                f"CF_idle not implemented for engine type {self.AC.engineType}"
            )

        if self.AC.BADAVersion == "4.2":
            return CF_idle * pow(delta, -1) * pow(theta, -0.5)
        if self.AC.BADAVersion in ("4.3", "DUMMY"):
            return CF_idle * pow(delta, -1)

        return CF_idle

    def CF(self, delta, theta, deltaTemp, **kwargs):
        """Computes the fuel flow coefficient (CF) for JET, TURBOPROP, and
        PISTON engines.

        :param delta: Normalized pressure [-].
        :param theta: Normalized temperature [-].
        :param deltaTemp: Temperature deviation from ISA [K].
        :param kwargs: Optional parameters including 'rating', 'deltaT', 'CT',
            or 'M'.
        :return: Fuel flow coefficient [-].
        :rtype: float
        """
        if self.AC.engineType == "JET":
            M = utils.checkArgument("M", **kwargs)
            CF_idle = self.CF_idle(delta=delta, theta=theta, M=M)

            if "CT" in kwargs:
                CT = kwargs["CT"]
                CF_gen = _eval_poly2d(self.AC.f, M, CT, 5, 5)
                return max(CF_gen, CF_idle)

            if "rating" in kwargs:
                rating = utils.checkArgument("rating", **kwargs)
                if rating == "MCRZ" and rating not in self.AC.kink:
                    rating = "MCMB"
                if rating not in self.AC.kink and rating != "LIDL":
                    raise ValueError(f"Unknown engine rating {rating}")

                if rating == "LIDL":
                    return CF_idle

                CT_rating = self.CT(
                    rating=rating,
                    theta=theta,
                    delta=delta,
                    M=M,
                    deltaTemp=deltaTemp,
                )
                CF_gen = _eval_poly2d(self.AC.f, M, CT_rating, 5, 5)
                return max(CF_gen, CF_idle)

            if "deltaT" in kwargs:
                deltaT = utils.checkArgument("deltaT", **kwargs)
                CT_deltaT = self.CT(
                    deltaT=deltaT,
                    theta=theta,
                    delta=delta,
                    M=M,
                    deltaTemp=deltaTemp,
                )
                CF_gen = _eval_poly2d(self.AC.f, M, CT_deltaT, 5, 5)
                return max(CF_gen, CF_idle)

        elif self.AC.engineType == "TURBOPROP":
            M = utils.checkArgument("M", **kwargs)
            CF_idle = self.CF_idle(delta=delta, theta=theta, M=M)

            if "CT" in kwargs:
                CT = kwargs["CT"]
                CP = self.CP(CT=CT, M=M)
                CF_gen = _eval_poly2d(self.AC.f, M, CP, 5, 5)
                return max(CF_gen, CF_idle)

            if "rating" in kwargs:
                rating = utils.checkArgument("rating", **kwargs)
                if rating == "MCRZ" and rating not in self.AC.max_power:
                    rating = "MCMB"
                if rating not in self.AC.max_power and rating != "LIDL":
                    raise ValueError(f"Unknown engine rating {rating}")

                if rating == "LIDL":
                    return CF_idle

                CP_rating = self.CP(
                    rating=rating, theta=theta, delta=delta, M=M
                )
                CF_gen = _eval_poly2d(self.AC.f, M, CP_rating, 5, 5)
                return max(CF_gen, CF_idle)

            if "deltaT" in kwargs:
                deltaT = utils.checkArgument("deltaT", **kwargs)
                CP_deltaT = self.CP(deltaT=deltaT, M=M)
                CF_gen = _eval_poly2d(self.AC.f, M, CP_deltaT, 5, 5)
                return max(CF_gen, CF_idle)

        elif self.AC.engineType == "PISTON":
            sigma = atm.sigma(theta=theta, delta=delta)

            if "CT" in kwargs:
                CT = kwargs["CT"]
                M = utils.checkArgument("M", **kwargs)
                deltaT_vec = np.arange(0.01, 1.01, 0.01)

                best_dt = float(deltaT_vec[0])
                best_diff = float("inf")
                for dt in deltaT_vec:
                    ct_k = self.CT(
                        theta=theta,
                        delta=delta,
                        deltaT=float(dt),
                        M=M,
                        deltaTemp=deltaTemp,
                    )
                    diff = abs(ct_k - CT)
                    if diff < best_diff:
                        best_diff = diff
                        best_dt = float(dt)

                CP = self.CP(
                    theta=theta,
                    delta=delta,
                    sigma=sigma,
                    deltaT=best_dt,
                    deltaTemp=deltaTemp,
                )

            elif "rating" in kwargs:
                rating = utils.checkArgument("rating", **kwargs)
                CP = self.CP(
                    rating=rating,
                    theta=theta,
                    delta=delta,
                    sigma=sigma,
                    deltaTemp=deltaTemp,
                )
            else:
                raise TypeError("Missing CT or rating argument")

            return self.AC.CPSFC * CP / (delta * sqrt(theta))

        raise ValueError(f"Unable to compute CF for {self.AC.engineType}")

    def CT(self, delta, **kwargs):
        """Computes the thrust coefficient (CT) based on engine type, throttle
        setting, or engine rating.

        :param delta: Normalized pressure [-].
        :param kwargs: Optional parameters: 'rating', 'deltaT', 'Thrust',
            'M', 'theta', 'deltaTemp'.
        :return: Thrust coefficient (CT) [-].
        :rtype: float
        """
        if "Thrust" in kwargs:
            return kwargs["Thrust"] / (delta * self.AC.WREF)

        theta = utils.checkArgument("theta", **kwargs)
        deltaTemp = utils.checkArgument("deltaTemp", **kwargs)
        M = utils.checkArgument("M", **kwargs)

        if self.AC.engineType == "JET":
            if "rating" in kwargs:
                rating = utils.checkArgument("rating", **kwargs)
                if rating in ("MCRZ", "MTKF") and rating not in self.AC.kink:
                    rating = "MCMB"
                if rating not in self.AC.kink and rating != "LIDL":
                    raise ValueError(f"Unknown engine rating {rating}")

                if rating == "LIDL":
                    return self.CT_LIDL(delta=delta, M=M)
                return self.CT_nonLIDL(
                    rating=rating,
                    theta=theta,
                    delta=delta,
                    M=M,
                    deltaTemp=deltaTemp,
                )

            if "deltaT" in kwargs:
                deltaT = utils.checkArgument("deltaT", **kwargs)
                CT = _eval_poly2d(self.AC.a, deltaT, M, 6, 6)

                if CT > self.CT_nonLIDL(
                    rating="MCMB",
                    theta=theta,
                    delta=delta,
                    M=M,
                    deltaTemp=deltaTemp,
                ):
                    raise ValueError(
                        f"Throttle parameter value results in CT > CT_MCMB: {deltaT}"
                    )
                if CT < self.CT_LIDL(delta=delta, M=M):
                    raise ValueError(
                        f"Throttle parameter value results in CT < CT_LIDL: {deltaT}"
                    )
                return CT

        elif self.AC.engineType == "TURBOPROP":
            if "rating" in kwargs:
                rating = utils.checkArgument("rating", **kwargs)
                if (
                    rating in ("MCRZ", "MTKF")
                    and rating not in self.AC.max_power
                ):
                    rating = "MCMB"
                if rating not in self.AC.max_power and rating != "LIDL":
                    raise ValueError(f"Unknown engine rating {rating}")

                if rating == "LIDL":
                    return self.CT_LIDL(theta=theta, delta=delta, M=M)
                return self.CT_nonLIDL(
                    rating=rating, theta=theta, delta=delta, M=M
                )

            if "deltaT" in kwargs:
                deltaT = utils.checkArgument("deltaT", **kwargs)
                CP = self.CP(deltaT=deltaT, M=M)
                CT = CP / M

                if CT > self.CT_nonLIDL(
                    rating="MCMB", theta=theta, delta=delta, M=M
                ):
                    raise ValueError(
                        f"Throttle parameter value results in CT > CT_MCMB: {deltaT}"
                    )
                if CT < self.CT_LIDL(theta=theta, delta=delta, M=M):
                    raise ValueError(
                        f"Throttle parameter value results in CT < CT_LIDL: {deltaT}"
                    )
                return CT

        elif self.AC.engineType == "PISTON":
            sigma = atm.sigma(theta=theta, delta=delta)

            if "rating" in kwargs:
                rating = utils.checkArgument("rating", **kwargs)
                if rating not in ("MCMB", "MCRZ", "LIDL"):
                    raise ValueError(f"Unknown engine rating {rating}")
                CP = self.CP(
                    rating=rating,
                    theta=theta,
                    delta=delta,
                    sigma=sigma,
                    deltaTemp=deltaTemp,
                )
            elif "deltaT" in kwargs:
                deltaT = utils.checkArgument("deltaT", **kwargs)
                CP = self.CP(
                    theta=theta,
                    delta=delta,
                    sigma=sigma,
                    deltaT=deltaT,
                    deltaTemp=deltaTemp,
                )
            else:
                raise TypeError("Missing rating or deltaT argument")

            return self.CT_nonLIDL(theta=theta, delta=delta, M=M, CP=CP)

        raise ValueError(f"Unable to compute CT for {self.AC.engineType}")

    def CT_LIDL(self, **kwargs):
        """Computes the thrust coefficient (CT) for the LIDL (idle) rating."""
        if self.AC.engineType == "JET":
            delta = utils.checkArgument("delta", **kwargs)
            M = utils.checkArgument("M", **kwargs)
            return _eval_poly2d(self.AC.ti, M, delta, 3, 4) / delta

        if self.AC.engineType == "TURBOPROP":
            theta = utils.checkArgument("theta", **kwargs)
            delta = utils.checkArgument("delta", **kwargs)
            M = utils.checkArgument("M", **kwargs)
            ti = self.AC.ti
            sqrt_theta = sqrt(theta)

            CT = _eval_poly2d(ti, M, delta, 3, 4) / delta
            CT += (
                ti[12] * sqrt_theta
                + ti[13] * theta
                + ti[14] / sqrt_theta
                + ti[15] * (theta * theta)
            )
            CT += (
                ti[16] / delta
                + ti[17] * delta
                + ti[18] * (delta * delta)
                + ti[19] * M
                + ti[20] * (M * M)
            ) / sqrt_theta
            CT += ti[21] / M + ti[22] * delta / M + ti[23] * (M**3)
            CT += (
                ti[24] * M
                + ti[25] * (M * M)
                + ti[26]
                + ti[27] * M / delta
            ) / theta
            CT += (
                ti[28] * M / (delta * theta * theta)
                + ti[29] * (M * M) / (delta * theta * theta)
                + ti[30] * (M * M) / (delta * sqrt_theta)
                + ti[31] * delta / theta
            )
            return CT

        if self.AC.engineType == "PISTON":
            theta = utils.checkArgument("theta", **kwargs)
            delta = utils.checkArgument("delta", **kwargs)
            CP = utils.checkArgument("CP", **kwargs)
            M = utils.checkArgument("M", **kwargs)
            return self.CT_nonLIDL(theta=theta, delta=delta, M=M, CP=CP)

        raise ValueError(f"Unknown engine type: {self.AC.engineType}")

    def CT_nonLIDL(self, theta, delta, M, **kwargs):
        """Computes the thrust coefficient (CT) for non-LIDL ratings {MCMB,
        MCRZ, MTKF}."""
        if self.AC.engineType == "JET":
            rating = utils.checkArgument("rating", **kwargs)
            deltaTemp = utils.checkArgument("deltaTemp", **kwargs)

            if deltaTemp <= self.AC.kink[rating]:
                deltaT = _eval_poly2d(self.AC.b[rating], delta, M, 6, 6)
            else:
                thetaT = theta * (1 + (M * M) * (const.Agamma - 1.0) / 2.0)
                c_rating = self.AC.c[rating]
                deltaT = _eval_poly2d(c_rating, thetaT, M, 5, 5)
                deltaT += delta * _eval_poly2d(
                    c_rating[25:], delta, M, 4, 5
                )

            return _eval_poly2d(self.AC.a, deltaT, M, 6, 6)

        if self.AC.engineType == "TURBOPROP":
            rating = utils.checkArgument("rating", **kwargs)
            CP = self.CP(rating=rating, theta=theta, delta=delta, M=M)
            return CP / M

        if self.AC.engineType == "PISTON":
            CP = utils.checkArgument("CP", **kwargs)
            sigma = atm.sigma(theta=theta, delta=delta)
            Wp = self.AC.WREF * const.a_0 * CP
            TAS = atm.mach2Tas(Mach=M, theta=theta)
            propEff = self.propEfficiency(
                Wp=Wp * self.AC.n_eng, sigma=sigma, tas=TAS
            )
            return propEff * const.a_0 * CP / (delta * TAS)

        raise ValueError(f"Unknown engine type: {self.AC.engineType}")

    def CPmax(self, rating, delta, theta, M):
        """Computes the maximum engine power coefficient (CPmax) for TURBOPROP
        engines."""
        if self.AC.engineType != "TURBOPROP":
            raise ValueError("CPmax implemented only for turboprop")

        if rating not in self.AC.max_power:
            raise ValueError(f"Unknown engine rating {rating}")

        Wpmax = self.AC.max_power[rating]
        aSound = atm.aSound(theta=theta)
        tas = atm.mach2Tas(Mach=M, theta=theta)
        sigma = atm.sigma(theta=theta, delta=delta)
        propEff = self.propEfficiency(Wp=Wpmax, sigma=sigma, tas=tas)
        if propEff is None:
            return None
        return Wpmax * propEff / (delta * self.AC.WREF * aSound)

    def CP(self, **kwargs):
        """Computes the power coefficient (CP) for TURBOPROP and PISTON
        engines."""
        if self.AC.engineType == "TURBOPROP":
            M = utils.checkArgument("M", **kwargs)

            if "CT" in kwargs:
                return kwargs["CT"] * M

            if "rating" in kwargs:
                rating = utils.checkArgument("rating", **kwargs)
                if rating == "MCRZ" and rating not in self.AC.max_power:
                    rating = "MCMB"

                delta = utils.checkArgument("delta", **kwargs)
                theta = utils.checkArgument("theta", **kwargs)

                deltaT = _eval_poly2d(self.AC.p[rating], theta, M, 6, 6)
                CP = _eval_poly2d(self.AC.a, deltaT, M, 6, 6)
                CPmax = self.CPmax(
                    rating=rating, theta=theta, delta=delta, M=M
                )
                return min(CP, CPmax)

            if "deltaT" in kwargs:
                deltaT = utils.checkArgument("deltaT", **kwargs)
                return _eval_poly2d(self.AC.a, deltaT, M, 6, 6)

        elif self.AC.engineType == "PISTON":
            delta = utils.checkArgument("delta", **kwargs)
            theta = utils.checkArgument("theta", **kwargs)
            sigma = utils.checkArgument("sigma", **kwargs)
            deltaTemp = utils.checkArgument("deltaTemp", **kwargs)

            h_turbo = conv.ft2m(self.AC.Hd_turbo)
            theta_turbo = atm.theta(h_turbo, deltaTemp=deltaTemp)
            delta_turbo = atm.delta(h_turbo, deltaTemp=deltaTemp)

            if self.AC.Hd_turbo <= 0:
                sigma_turbo = float("inf")
            else:
                sigma_turbo = atm.sigma(theta=theta_turbo, delta=delta_turbo)

            CPmaxStdMSL = (
                conv.hp2W(self.AC.P)
                * self.AC.n_eng
                / (self.AC.WREF * const.a_0)
            )

            if "deltaT" in kwargs:
                deltaT = utils.checkArgument("deltaT", **kwargs)
            elif "rating" in kwargs:
                rating = utils.checkArgument("rating", **kwargs)
                if rating == "LIDL":
                    deltaT = 0.0 if self.AC.BADAVersion == "4.2" else 0.1
                elif rating in ("MCMB", "MCRZ"):
                    deltaT = 1.0
                else:
                    raise ValueError(f"Unknown engine rating {rating}")
            else:
                raise TypeError("Missing rating or deltaT argument")

            CPstdMSL = CPmaxStdMSL * deltaT
            if sigma >= sigma_turbo:
                return CPstdMSL
            return min(
                CPstdMSL,
                CPmaxStdMSL
                * delta
                * sqrt(theta_turbo)
                / (delta_turbo * sqrt(theta)),
            )

        raise ValueError(f"Unable to compute CP for {self.AC.engineType}")

    def CDClean(self, CL, M):
        """Computes the drag coefficient (CD) in a clean configuration."""
        param = 1.0 - M * M
        sqrt_p = sqrt(param)
        d = self.AC.d[0]["LGUP"]

        C0 = (
            d[0]
            + d[1] / sqrt_p
            + d[2] / param
            + d[3] / (param * sqrt_p)
            + d[4] / (param * param)
        )
        C2 = (
            d[5]
            + d[6] / pow(param, 1.5)
            + d[7] / pow(param, 3.0)
            + d[8] / pow(param, 4.5)
            + d[9] / pow(param, 6.0)
        )
        C6 = (
            d[10]
            + d[11] / pow(param, 7.0)
            + d[12] / pow(param, 7.5)
            + d[13] / pow(param, 8.0)
            + d[14] / pow(param, 8.5)
        )

        cl2 = CL * CL
        return self.AC.scalar * (C0 + C2 * cl2 + C6 * (cl2 * cl2 * cl2))

    def _cd_for_config(self, HLid, LG, CL, M):
        """Evaluate drag coefficient for a specific (HLid, LG) pair."""
        if HLid == 0 and LG == "LGUP":
            return self.CDClean(M=M, CL=CL)
        coeffs = self.AC.d[HLid][LG]
        return coeffs[0] + coeffs[1] * CL + coeffs[2] * CL * CL

    def CD(
        self,
        HLid,
        LG,
        CL,
        M,
        expedite=False,
        speedBrakes: myTypes.SpeedBrakes | None = None,
        **kwargs,
    ):
        """Computes the drag coefficient (CD) for clean and non-clean
        configurations, with optional speed brakes, expedite descent, or
        configuration transitions."""
        if HLid == 0 and LG == "LGUP":
            if M <= self.AC.M_max:
                CD = self.CDClean(M=M, CL=CL)
            else:
                cd_low = self.CDClean(M=self.AC.M_max - 0.01, CL=CL)
                cd_high = self.CDClean(M=self.AC.M_max, CL=CL)
                CD = cd_low + pow(
                    (M - (self.AC.M_max - 0.01)) / 0.01, 1.5
                ) * (cd_high - cd_low)
        else:
            CD = self._cd_for_config(HLid, LG, CL, M)

        if speedBrakes is not None and speedBrakes.coefficient > 0.0:
            return CD + speedBrakes.coefficient

        if expedite:
            return CD + 0.03

        if "HLid_init" in kwargs and "HLid_final" in kwargs:
            HLid_init = utils.checkArgument("HLid_init", **kwargs)
            HLid_final = utils.checkArgument("HLid_final", **kwargs)
            CD_init = self._cd_for_config(HLid_init, LG, CL, M)
            CD_final = self._cd_for_config(HLid_final, LG, CL, M)
            CD = float(np.interp(HLid, [HLid_init, HLid_final], [CD_init, CD_final]))

        if "LG_init" in kwargs and "LG_final" in kwargs:
            LG_init = utils.checkArgument("LG_init", **kwargs)
            LG_final = utils.checkArgument("LG_final", **kwargs)
            CD_init = self._cd_for_config(HLid, LG_init, CL, M)
            CD_final = self._cd_for_config(HLid, LG_final, CL, M)
            CD = float(np.interp(HLid, [HLid, HLid], [CD_init, CD_final]))

        return CD

    def L(self, delta, M, CL):
        """Computes the aerodynamic lift [N]."""
        return 0.5 * delta * const.p_0 * const.Agamma * M * M * self.AC.S * CL

    def D(self, delta, M, CD):
        """Computes the aerodynamic drag force [N].

        :param delta: Normalized air pressure [-].
        :param M: Mach number [-].
        :param CD: Drag coefficient [-].
        :returns: Aerodynamic drag [N].
        :rtype: float
        """
        return 0.5 * delta * const.p_0 * const.Agamma * M * M * self.AC.S * CD

    def Thrust(self, delta, **kwargs):
        """Computes the thrust produced by the aircraft [N]."""
        CT = self.CT(delta=delta, **kwargs)
        return delta * self.AC.WREF * CT

    def ff(self, delta, theta, deltaTemp, **kwargs):
        """Computes the fuel flow (FF) in kilograms per second [kg/s]."""
        if "rating" in kwargs:
            rating = utils.checkArgument("rating", **kwargs)
            if rating == "TAXI":
                return self.AC.TFA / 60 if self.AC.TFA is not None else None

        CF = self.CF(delta=delta, theta=theta, deltaTemp=deltaTemp, **kwargs)

        if self.AC.BADAVersion == "4.2":
            return (
                delta
                * sqrt(theta)
                * self.AC.WREF
                * const.a_0
                * CF
                / self.AC.LHV
            )

        if self.AC.BADAVersion in ("4.3", "DUMMY"):
            return (
                pow(delta, self.AC.p_delta)
                * pow(theta, self.AC.p_theta)
                * self.AC.WREF
                * const.a_0
                * CF
                / self.AC.LHV
            )

        return None

    def ROCD(self, T, D, v, mass, ESF, h, deltaTemp):
        """Computes the Rate of Climb or Descent (ROCD) [m/s]."""
        theta = atm.theta(h=h, deltaTemp=deltaTemp)
        temp = theta * const.temp_0
        return ((temp - deltaTemp) / temp) * (T - D) * v * ESF / (mass * const.g)

    def controlLawThrust(self, ROCD, D, v, mass, ESF, h, deltaTemp):
        """Computes the required thrust based on the TEM control law [N]."""
        theta = atm.theta(h=h, deltaTemp=deltaTemp)
        temp = theta * const.temp_0

        if ROCD == 0.0 or ESF == 0.0:
            return (temp / (temp - deltaTemp)) * (ROCD * mass * const.g) / v + D
        return (
            (temp / (temp - deltaTemp)) * (ROCD * mass * const.g) / (ESF * v)
            + D
        )

    def propEfficiency(self, Wp, sigma, tas):
        """Computes propeller efficiency using momentum theory [-]."""
        if self.AC.engineType not in ("TURBOPROP", "PISTON"):
            return None

        a1 = (
            2
            * (Wp / self.AC.n_eng)
            / (
                sigma
                * const.rho_0
                * (self.AC.prop_dia**2)
                * pi
                * (tas**3)
                * self.AC.max_eff
            )
        )
        coef = np.array([a1, 0.0, 1.0, -self.AC.max_eff])
        roots = np.roots(coef)

        eff = None
        for root in roots:
            if not np.iscomplex(root):
                eff = float(np.real(root))
        return eff
