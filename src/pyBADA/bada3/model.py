"""Core BADA3 fixed-wing aircraft performance model."""

from pyBADA import atmosphere as atm
from pyBADA import constants as const
from pyBADA import conversions as conv
from pyBADA import myTypes, utils
from pyBADA.aircraft import Airplane, Bada

from .parser import Parser

_CRED_PARAM_BY_ENGINE = {
    "JET": ("C_red_jet", "JET"),
    "TURBOPROP": ("C_red_turbo", "TURBOPROP"),
    "PISTON": ("C_red_piston", "PISTON"),
    "ELECTRIC": ("C_red_elec", "ELECTRIC"),
}


class BADA3(Airplane, Bada):
    """This class implements the part of BADA3 performance model that will be
    used in other classes following the BADA3 manual.

    :param AC: Aircraft object {BADA3}.
    :type AC: Bada3Aircraft.
    """

    def __init__(self, AC):
        super().__init__()
        self.AC = AC

    def _get_gpf(self, name, engine="JET", phase="cr", flight="civ"):
        """Cached O(1) lookup wrapper around Parser.getGPFValue."""
        cache = getattr(self.AC, "_gpf_cache", None)
        key = (name, engine, phase, flight)
        if cache is not None and key in cache:
            return cache[key]

        val = Parser.getGPFValue(
            self.AC.GPFdata, name, engine=engine, phase=phase, flight=flight
        )
        if cache is not None:
            cache[key] = val
        return val

    def CL(self, sigma, mass, tas, nz=1.0):
        """Computes the lift coefficient [-]."""
        return (
            2
            * mass
            * const.g
            * nz
            / (sigma * const.rho_0 * tas * tas * self.AC.S)
        )

    def CLmax(self, config):
        """Computes the maximum lift coefficient for the given configuration."""
        VStall = self.flightEnvelope.VStall(mass=self.AC.MREF, config=config)
        return (2 * self.AC.MREF * const.g) / (
            const.rho_0 * VStall * VStall * self.AC.S
        )

    def CD(
        self,
        CL,
        config,
        expedite=False,
        speedBrakes: myTypes.SpeedBrakes | None = None,
    ):
        """Computes the drag coefficient [-]."""
        cl2 = CL * CL
        if self.AC.xmlFiles:
            HLid_CR = self.AC.aeroConfig["CR"]["HLid"]
            LG_CR = self.AC.aeroConfig["CR"]["LG"]
            HLid_AP = self.AC.aeroConfig["AP"]["HLid"]
            LG_AP = self.AC.aeroConfig["AP"]["LG"]
            HLid_LD = self.AC.aeroConfig["LD"]["HLid"]
            LG_LD = self.AC.aeroConfig["LD"]["LG"]

            if (
                self.AC.CD0[HLid_AP][LG_AP] == 0.0
                and self.AC.CD0[HLid_LD][LG_LD] == 0.0
                and self.AC.CD2[HLid_AP][LG_AP] == 0.0
                and self.AC.CD2[HLid_LD][LG_LD] == 0.0
                and self.AC.DeltaCD == 0.0
            ):
                CD = (
                    self.AC.CD0[HLid_CR][LG_CR]
                    + self.AC.CD2[HLid_CR][LG_CR] * cl2
                )
            elif config in ("CR", "IC", "TO"):
                CD = (
                    self.AC.CD0[HLid_CR][LG_CR]
                    + self.AC.CD2[HLid_CR][LG_CR] * cl2
                )
            elif config == "AP":
                CD = (
                    self.AC.CD0[HLid_AP][LG_AP]
                    + self.AC.CD2[HLid_AP][LG_AP] * cl2
                )
            elif config == "LD":
                CD = (
                    self.AC.CD0[HLid_LD][LG_LD]
                    + self.AC.DeltaCD
                    + self.AC.CD2[HLid_LD][LG_LD] * cl2
                )
            else:
                return float("nan")
        else:
            if (
                self.AC.CD0["AP"] == 0.0
                and self.AC.CD0["LD"] == 0.0
                and self.AC.CD2["AP"] == 0.0
                and self.AC.CD2["LD"] == 0.0
                and self.AC.CD0["GEAR_DOWN"] == 0.0
            ):
                CD = self.AC.CD0["CR"] + self.AC.CD2["CR"] * cl2
            elif config in ("CR", "IC", "TO"):
                CD = self.AC.CD0["CR"] + self.AC.CD2["CR"] * cl2
            elif config == "AP":
                CD = self.AC.CD0[config] + self.AC.CD2[config] * cl2
            elif config == "LD":
                CD = (
                    self.AC.CD0[config]
                    + self.AC.CD0["GEAR_DOWN"]
                    + self.AC.CD2[config] * cl2
                )
            else:
                return float("nan")

        if speedBrakes is not None and speedBrakes.coefficient > 0.0:
            return CD + speedBrakes.coefficient

        if expedite:
            C_des_exp = self._get_gpf("C_des_exp", phase="des")
            CD = CD * C_des_exp

        return CD

    def D(self, sigma, tas, CD):
        """Computes the aerodynamic drag force [N]."""
        return 0.5 * sigma * const.rho_0 * tas * tas * self.AC.S * CD

    def L(self, sigma, tas, CL):
        """Computes the aerodynamic lift force [N]."""
        return 0.5 * sigma * const.rho_0 * tas * tas * self.AC.S * CL

    def Thrust(self, h, deltaTemp, rating, v, config, **kwargs):
        """Computes the aircraft thrust [N] based on engine rating."""
        if rating in ("MCMB", "MTKF", "MCRZ"):
            return self.TMax(h=h, deltaTemp=deltaTemp, rating=rating, v=v)

        if rating == "LIDL":
            return self.TDes(h=h, deltaTemp=deltaTemp, v=v, config=config)

        if rating == "ADAPTED":
            return self.TAdapted(
                h=h,
                deltaTemp=deltaTemp,
                ROCD=utils.checkArgument("ROCD", **kwargs),
                mass=utils.checkArgument("mass", **kwargs),
                v=v,
                acc=utils.checkArgument("acc", **kwargs),
                Drag=utils.checkArgument("Drag", **kwargs),
            )

        return float("nan")

    def TAdapted(self, h, deltaTemp, ROCD, mass, v, acc, Drag):
        """Computes adapted thrust [N] for non-standard flight conditions."""
        theta = atm.theta(h=h, deltaTemp=deltaTemp)
        tau_const = (theta * const.temp_0) / (theta * const.temp_0 - deltaTemp)
        return ROCD * mass * const.g * tau_const / v + mass * acc + Drag

    def TMax(self, h, deltaTemp, rating, v):
        """Computes the maximum thrust [N]."""
        acModel = self.AC.engineType
        h_ft = conv.m2ft(h)
        ct = self.AC.Ct

        if acModel == "JET":
            TMaxISA = ct[0] * (1 - h_ft / ct[1] + ct[2] * h_ft * h_ft)
        elif acModel == "TURBOPROP":
            TMaxISA = (ct[0] / conv.ms2kt(v)) * (1 - h_ft / ct[1]) + ct[2]
        elif acModel in ("PISTON", "ELECTRIC"):
            TMaxISA = ct[0] * (1 - h_ft / ct[1]) + (ct[2] / conv.ms2kt(v))
        else:
            return float("nan")

        DeltaTempEff = deltaTemp - ct[3]
        Ctc5 = max(0.0, ct[4])
        DeltaTemp_ = min(0.4, max(0.0, Ctc5 * DeltaTempEff))

        TMax = TMaxISA * (1 - DeltaTemp_)

        if rating in ("MCMB", "MTKF"):
            return TMax
        if rating == "MCRZ":
            return TMax * self._get_gpf("C_th_cr", phase="cr")
        return float("nan")

    def TDes(self, h, deltaTemp, v, config):
        """Computes descent thrust [N]."""
        H_max_app = self._get_gpf("H_max_app", phase="app")
        TMaxClimb = self.TMax(rating="MCMB", h=h, deltaTemp=deltaTemp, v=v)

        HpDes_ = self.AC.HpDes
        if self.AC.xmlFiles:
            HLid_AP, LG_AP = self.flightEnvelope.getAeroConfig(config="AP")
            HLid_LD, LG_LD = self.flightEnvelope.getAeroConfig(config="LD")
            has_nonclean = (
                self.AC.CD0[HLid_AP][LG_AP] != 0.0
                and self.AC.CD0[HLid_LD][LG_LD] != 0.0
                and self.AC.CD2[HLid_AP][LG_AP] != 0.0
                and self.AC.CD2[HLid_LD][LG_LD] != 0.0
                and self.AC.DeltaCD != 0.0
            )
        else:
            has_nonclean = (
                self.AC.CD0["AP"] != 0.0
                and self.AC.CD0["LD"] != 0.0
                and self.AC.CD2["AP"] != 0.0
                and self.AC.CD2["LD"] != 0.0
                and self.AC.CD0["GEAR_DOWN"] != 0.0
            )

        if has_nonclean and HpDes_ < H_max_app:
            HpDes_ = H_max_app

        if h > conv.ft2m(HpDes_):
            return self.AC.CTdeshigh * TMaxClimb

        if config == "CR":
            return self.AC.CTdeslow * TMaxClimb
        if config == "AP":
            return self.AC.CTdesapp * TMaxClimb
        if config == "LD":
            return self.AC.CTdesld * TMaxClimb
        return float("nan")

    def ffnom(self, v, T):
        """Computes nominal fuel flow [kg/s]."""
        if self.AC.engineType == "JET":
            eta = (
                self.AC.Cf[0]
                * (1 + conv.ms2kt(v) / self.AC.Cf[1])
                / (1000 * 60)
            )
            return eta * T

        if self.AC.engineType == "TURBOPROP":
            v_kt = conv.ms2kt(v)
            eta = (
                self.AC.Cf[0]
                * (1 - v_kt / self.AC.Cf[1])
                * (v_kt / 1000)
                / (1000 * 60)
            )
            return eta * T

        if self.AC.engineType in ("PISTON", "ELECTRIC"):
            return self.AC.Cf[0] / 60

        return float("nan")

    def ffMin(self, h):
        """Computes minimum fuel flow [kg/s]."""
        if self.AC.engineType in ("JET", "TURBOPROP"):
            return (
                self.AC.CfDes[0] * (1 - conv.m2ft(h) / self.AC.CfDes[1]) / 60
            )
        if self.AC.engineType in ("PISTON", "ELECTRIC"):
            return self.AC.CfDes[0] / 60
        return float("nan")

    def ff(self, h, v, T, config=None, flightPhase=None, adapted=False):
        """Computes fuel flow [kg/s] based on flight phase and conditions."""
        if adapted or flightPhase == "Climb":
            return max(self.ffnom(v=v, T=T), self.ffMin(h=h))

        if flightPhase == "Cruise":
            return self.ffnom(v=v, T=T) * self.AC.CfCrz

        if flightPhase == "Descent":
            if config == "CR":
                return self.ffMin(h=h)
            if config in ("AP", "LD"):
                return max(self.ffnom(v=v, T=T), self.ffMin(h=h))

        return float("nan")

    def reducedPower(self, h, mass, deltaTemp):
        """Computes the reduced climb power coefficient [-]."""
        hMax = self.flightEnvelope.maxAltitude(mass=mass, deltaTemp=deltaTemp)
        mMax = self.AC.mass["maximum"]
        mMin = self.AC.mass["minimum"]

        ep = 1e-6
        if (
            h + ep
        ) < 0.8 * hMax and self.AC.engineType in _CRED_PARAM_BY_ENGINE:
            param_name, eng = _CRED_PARAM_BY_ENGINE[self.AC.engineType]
            CRed = self._get_gpf(param_name, engine=eng, phase="cl")
        else:
            CRed = 0.0

        return 1 - CRed * (mMax - mass) / (mMax - mMin)

    def ROCD(self, T, D, v, mass, ESF, h, deltaTemp, reducedPower=False):
        """Computes the rate of climb or descent (ROCD) [m/s]."""
        theta = atm.theta(h=h, deltaTemp=deltaTemp)
        temp = theta * const.temp_0

        CPowRed = (
            self.reducedPower(h=h, mass=mass, deltaTemp=deltaTemp)
            if reducedPower
            else 1.0
        )

        return (
            ((temp - deltaTemp) / temp)
            * (T - D)
            * v
            * ESF
            * CPowRed
            / (mass * const.g)
        )
