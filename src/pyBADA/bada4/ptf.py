"""BADA4 Performance Table File (PTF) generator."""

from datetime import date
from math import isnan, sin

from pyBADA import atmosphere as atm
from pyBADA import constants as const
from pyBADA import conversions as conv
from pyBADA import utils

from .arpm import ARPM
from .envelope import FlightEnvelope
from .model import BADA4
from .ptd import _build_altitude_list


class PTF(BADA4):
    """This class implements the PTF file creator for BADA4 aircraft following
    BADA4 manual.

    :param AC: Aircraft object {BADA4}.
    :type AC: Bada4Aircraft.
    """

    def __init__(self, AC):
        super().__init__(AC)
        self.flightEnvelope = FlightEnvelope(AC)
        self.ARPM = ARPM(AC)

    def create(self, deltaTemp, saveToPath):
        """Creates the BADA4 PTF and saves it to the specified directory."""
        massList = [
            1.2 * self.AC.OEW,
            self.AC.OEW + 0.7 * (self.AC.MTOW - self.AC.OEW),
            self.AC.MTOW,
        ]
        altitudeList = _build_altitude_list(self.AC.hmo)

        CRList = self.PTF_cruise(
            massList=massList, altitudeList=altitudeList, deltaTemp=deltaTemp
        )
        CLList = self.PTF_climb(
            massList=massList, altitudeList=altitudeList, deltaTemp=deltaTemp
        )
        DESList = self.PTF_descent(
            massList=massList, altitudeList=altitudeList, deltaTemp=deltaTemp
        )

        self.save2PTF(
            saveToPath=saveToPath,
            altitudeList=altitudeList,
            massList=massList,
            CRList=CRList,
            CLList=CLList,
            DESList=DESList,
            deltaTemp=deltaTemp,
        )

    def save2PTF(
        self,
        saveToPath,
        CLList,
        CRList,
        DESList,
        deltaTemp,
        massList,
        altitudeList,
    ):
        """Saves the BADA4 performance data to a PTF file."""
        ISA = utils.format_isa_suffix(deltaTemp)
        filename = utils.ensure_output_path(
            saveToPath, f"{self.AC.acName}_ISA{ISA}.PTF"
        )

        Vcl1, Vcl2, Mcl = self.flightEnvelope.getSpeedSchedule(phase="Climb")
        Vcr1, Vcr2, Mcr = self.flightEnvelope.getSpeedSchedule(phase="Cruise")
        Vdes1, Vdes2, Mdes = self.flightEnvelope.getSpeedSchedule(
            phase="Descent"
        )

        V1cl = min(250, conv.ms2kt(Vcl1))
        V2cl = conv.ms2kt(Vcl2)
        V1des = min(250, conv.ms2kt(Vdes1))
        V2des = conv.ms2kt(Vdes2)
        V1cr = min(250, conv.ms2kt(Vcr1))
        V2cr = conv.ms2kt(Vcr2)

        d3 = date.today().strftime("%b %d %Y")
        sep = "=" * 102 + "\n"

        CLList = utils.nan_to_zero(CLList)
        DESList = utils.nan_to_zero(DESList)

        with open(filename, "w") as file:
            file.write(
                f"BADA PERFORMANCE FILE                                        {d3}\n\n"
            )
            file.write(f"AC/Type: {self.AC.model}\n\n")
            file.write(
                f" Speeds:   CAS(LO/HI)  Mach   Mass Levels [kg]         Temperature: ISA{ISA}\n"
            )
            file.write(
                " climb   - %3d/%3d     %4.3f  low     -  %.0f\n"
                % (V1cl, V2cl, Mcl, massList[0])
            )
            file.write(
                " cruise  - %3d/%3d     %4.3f  nominal -  %-5.0f        Max Alt. [ft]:%7d\n"
                % (V1cr, V2cr, Mcr, massList[1], altitudeList[-1])
            )
            file.write(
                " descent - %3d/%3d     %4.3f  high    -  %0.f\n"
                % (V1des, V2des, Mdes, massList[2])
            )
            file.write(sep)
            file.write(
                " FL |          CRUISE           |               CLIMB               |             DESCENT             \n"
                "    |  TAS          fuel        |  TAS          ROCD         fuel   |  TAS          ROCD        fuel  \n"
                "    | [kts]       [kg/min]      | [kts]        [fpm]       [kg/min] | [kts]        [fpm]      [kg/min]\n"
                "    |          lo   nom    hi   |         lo    nom    hi    nom    |         lo    nom    hi    nom  \n"
            )
            file.write(sep)

            for k, alt_ft in enumerate(altitudeList):
                FL = utils.proper_round(alt_ft / 100)
                file.write(
                    "%3.0f |  %s   %s %s %s  |  %3.0f   %5.0f %5.0f %5.0f   %5.1f  |  %3.0f   %5.0f %5.0f %5.0f   %5.1f\n"
                    % (
                        FL,
                        CRList[0][k],
                        CRList[1][k],
                        CRList[2][k],
                        CRList[3][k],
                        CLList[0][k],
                        CLList[1][k],
                        CLList[2][k],
                        CLList[3][k],
                        CLList[4][k],
                        DESList[0][k],
                        DESList[1][k],
                        DESList[2][k],
                        DESList[3][k],
                        DESList[4][k],
                    )
                )
                file.write(
                    "    |                           |                                   | \n"
                )

            file.write(sep)

    def PTF_cruise(self, massList, altitudeList, deltaTemp):
        """Calculates the BADA4 PTF for the CRUISE phase."""
        TAS_CR_complet = []
        FF_CR_LO_complet = []
        FF_CR_NOM_complet = []
        FF_CR_HI_complet = []

        Vcr1, Vcr2, Mcr = self.flightEnvelope.getSpeedSchedule(phase="Cruise")
        Vcr1 = min(Vcr1, conv.kt2ms(250))
        schedule = [Vcr1, Vcr2, Mcr]

        for h in altitudeList:
            H_m = conv.ft2m(h)
            theta, delta, sigma = atm.atmosphereProperties(
                h=H_m, deltaTemp=deltaTemp
            )

            ff = []
            tas_nominal = 0.0
            for idx, mass in enumerate(massList):
                cas, _ = self.ARPM.cruiseSpeed(
                    h=H_m,
                    mass=mass,
                    theta=theta,
                    delta=delta,
                    speedSchedule_default=schedule,
                    deltaTemp=deltaTemp,
                )
                tas = atm.cas2Tas(cas=cas, delta=delta, sigma=sigma)
                if idx == 1:
                    tas_nominal = tas
                M = atm.tas2Mach(v=tas, theta=theta)

                HLid = 0
                LG = "LGUP"
                CL = self.CL(M=M, delta=delta, mass=mass)
                CD = self.CD(M=M, CL=CL, HLid=HLid, LG=LG)
                Drag = self.D(M=M, delta=delta, CD=CD)
                ThrustMax = self.Thrust(
                    rating="MCRZ",
                    delta=delta,
                    theta=theta,
                    M=M,
                    deltaTemp=deltaTemp,
                )

                CL_buffet = self.flightEnvelope.CL(
                    delta=delta, mass=mass, M=M, nz=1.2
                )
                CL_max = self.flightEnvelope.CLmax(M=M, HLid=HLid, LG=LG)

                if Drag > ThrustMax:
                    ff.append("(T)")
                elif CL_buffet > (CL_max + 0.01):
                    ff.append("(B)")
                else:
                    CT = self.CT(Thrust=Drag, delta=delta)
                    ff.append(
                        self.ff(
                            CT=CT,
                            delta=delta,
                            theta=theta,
                            M=M,
                            deltaTemp=deltaTemp,
                        )
                        * 60
                    )

            TAS_CR_complet.append(f"{conv.ms2kt(tas_nominal):3.0f}")
            for dest, val in zip(
                (FF_CR_LO_complet, FF_CR_NOM_complet, FF_CR_HI_complet), ff
            ):
                if isinstance(val, str):
                    dest.append(f" {val} ")
                else:
                    dest.append(f"{utils.proper_round(val, 1):5.1f}")

        return [
            TAS_CR_complet,
            FF_CR_LO_complet,
            FF_CR_NOM_complet,
            FF_CR_HI_complet,
        ]

    def PTF_climb(self, massList, altitudeList, deltaTemp):
        """Calculates the BADA4 PTF for the CLIMB phase."""
        TAS_CL_complet = []
        ROCD_CL_LO_complet = []
        ROCD_CL_NOM_complet = []
        ROCD_CL_HI_complet = []
        FF_CL_NOM_complet = []

        prev_conf = [None] * len(massList)
        Vcl1, Vcl2, Mcl = self.flightEnvelope.getSpeedSchedule(phase="Climb")
        Vcl1 = min(Vcl1, conv.kt2ms(250))
        schedule = [Vcl1, Vcl2, Mcl]
        crossAlt = atm.crossOver(cas=Vcl2, Mach=Mcl)

        for h in altitudeList:
            H_m = conv.ft2m(h)
            theta, delta, sigma = atm.atmosphereProperties(
                h=H_m, deltaTemp=deltaTemp
            )
            evolution = "constCAS" if H_m < crossAlt else "constM"

            ROC = []
            tas_nominal = 0.0
            ff_nominal = 0.0
            for idx, mass in enumerate(massList):
                cas, _ = self.ARPM.climbSpeed(
                    h=H_m,
                    mass=mass,
                    theta=theta,
                    delta=delta,
                    deltaTemp=deltaTemp,
                    speedSchedule_default=schedule,
                )
                tas = atm.cas2Tas(cas=cas, delta=delta, sigma=sigma)
                M = atm.tas2Mach(v=tas, theta=theta)

                if idx == 1:
                    tas_nominal = tas
                    ff_nominal = (
                        self.ff(
                            rating="MCMB",
                            delta=delta,
                            theta=theta,
                            M=M,
                            deltaTemp=deltaTemp,
                        )
                        * 60
                    )

                Thrust = self.Thrust(
                    rating="MCMB",
                    delta=delta,
                    theta=theta,
                    M=M,
                    deltaTemp=deltaTemp,
                )
                config = self.flightEnvelope.getConfig(
                    h=H_m, phase="Climb", v=cas, mass=mass, deltaTemp=deltaTemp
                )
                config = self.flightEnvelope.checkConfigurationContinuity(
                    "Climb", prev_conf[idx], config
                )
                prev_conf[idx] = config

                HLid, LG = self.flightEnvelope.getAeroConfig(config=config)
                CL = self.CL(M=M, delta=delta, mass=mass)
                CD = self.CD(M=M, CL=CL, HLid=HLid, LG=LG)
                Drag = self.D(M=M, delta=delta, CD=CD)

                ESF = self.esf(
                    h=H_m, flightEvolution=evolution, M=M, deltaTemp=deltaTemp
                )
                ROC_val = (
                    conv.m2ft(
                        self.ROCD(
                            h=H_m,
                            T=Thrust,
                            D=Drag,
                            v=tas,
                            mass=mass,
                            ESF=ESF,
                            deltaTemp=deltaTemp,
                        )
                    )
                    * 60
                )
                ROC.append(float("nan") if ROC_val < 0 else ROC_val)

            TAS_CL_complet.append(conv.ms2kt(tas_nominal))
            ROCD_CL_LO_complet.append(utils.proper_round(ROC[0]))
            ROCD_CL_NOM_complet.append(utils.proper_round(ROC[1]))
            ROCD_CL_HI_complet.append(utils.proper_round(ROC[2]))
            FF_CL_NOM_complet.append(utils.proper_round(ff_nominal, 1))

        return [
            TAS_CL_complet,
            ROCD_CL_LO_complet,
            ROCD_CL_NOM_complet,
            ROCD_CL_HI_complet,
            FF_CL_NOM_complet,
        ]

    def PTF_descent(self, massList, altitudeList, deltaTemp):
        """Calculates the BADA4 PTF for the DESCENT phase."""
        TAS_DES_complet = []
        ROCD_DES_LO_complet = []
        ROCD_DES_NOM_complet = []
        ROCD_DES_HI_complet = []
        FF_DES_NOM_complet = []

        prev_conf = [None] * len(massList)
        Vdes1, Vdes2, Mdes = self.flightEnvelope.getSpeedSchedule(
            phase="Descent"
        )
        Vdes1 = min(Vdes1, conv.kt2ms(250))
        schedule = [Vdes1, Vdes2, Mdes]
        crossAlt = atm.crossOver(cas=Vdes2, Mach=Mdes)

        for h in reversed(altitudeList):
            H_m = conv.ft2m(h)
            theta, delta, sigma = atm.atmosphereProperties(
                h=H_m, deltaTemp=deltaTemp
            )
            evolution = "constCAS" if H_m < crossAlt else "constM"

            ROD = []
            tas_nominal = 0.0
            ff_nominal = 0.0
            ff_gamma_nominal = float("nan")

            for idx, mass in enumerate(massList):
                cas, _ = self.ARPM.descentSpeed(
                    h=H_m,
                    mass=mass,
                    theta=theta,
                    delta=delta,
                    deltaTemp=deltaTemp,
                    speedSchedule_default=schedule,
                )
                tas = atm.cas2Tas(cas=cas, delta=delta, sigma=sigma)
                M = atm.tas2Mach(v=tas, theta=theta)

                if idx == 1:
                    tas_nominal = tas
                    ff_nominal = (
                        self.ff(
                            rating="LIDL",
                            delta=delta,
                            theta=theta,
                            M=M,
                            deltaTemp=deltaTemp,
                        )
                        * 60
                    )

                Thrust = self.Thrust(
                    rating="LIDL",
                    delta=delta,
                    theta=theta,
                    M=M,
                    deltaTemp=deltaTemp,
                )
                config = self.flightEnvelope.getConfig(
                    h=H_m,
                    phase="Descent",
                    v=cas,
                    mass=mass,
                    deltaTemp=deltaTemp,
                )
                config = self.flightEnvelope.checkConfigurationContinuity(
                    "Descent", prev_conf[idx], config
                )
                prev_conf[idx] = config

                HLid, LG = self.flightEnvelope.getAeroConfig(config=config)
                CL = self.CL(M=M, delta=delta, mass=mass)
                CD = self.CD(M=M, CL=CL, HLid=HLid, LG=LG)
                Drag = self.D(M=M, delta=delta, CD=CD)

                ESF = self.esf(
                    h=H_m, flightEvolution=evolution, M=M, deltaTemp=deltaTemp
                )
                ROCD = (
                    conv.m2ft(
                        self.ROCD(
                            h=H_m,
                            T=Thrust,
                            D=Drag,
                            v=tas,
                            mass=mass,
                            ESF=ESF,
                            deltaTemp=deltaTemp,
                        )
                    )
                    * 60
                )

                if config in ("AP", "LD"):
                    gamma = -3.0
                    temp_const = (theta * const.temp_0) / (
                        theta * const.temp_0 - deltaTemp
                    )
                    ROCD_gamma = sin(conv.deg2rad(gamma)) * tas / temp_const
                    ROCD = conv.m2ft(ROCD_gamma) * 60
                    CL = self.CL(M=M, delta=delta, mass=mass, nz=1.0)
                    CD = self.CD(M=M, CL=CL, HLid=HLid, LG=LG)
                    Drag = self.D(M=M, delta=delta, CD=CD)
                    Thrust = (
                        (ROCD_gamma * mass * const.g)
                        * temp_const
                        / (ESF * tas)
                        + Drag
                    )
                    CT = self.CT(Thrust=Thrust, delta=delta)
                    if idx == 1:
                        ff_gamma_nominal = (
                            self.ff(
                                CT=CT,
                                delta=delta,
                                theta=theta,
                                M=M,
                                deltaTemp=deltaTemp,
                            )
                            * 60
                        )

                ROD.append(ROCD)

            if not isnan(ff_gamma_nominal):
                ff_nominal = ff_gamma_nominal

            TAS_DES_complet.append(utils.proper_round(conv.ms2kt(tas_nominal)))
            ROCD_DES_LO_complet.append(utils.proper_round(-ROD[0]))
            ROCD_DES_NOM_complet.append(utils.proper_round(-ROD[1]))
            ROCD_DES_HI_complet.append(utils.proper_round(-ROD[2]))
            FF_DES_NOM_complet.append(utils.proper_round(ff_nominal, 1))

        DESList = [
            TAS_DES_complet,
            ROCD_DES_LO_complet,
            ROCD_DES_NOM_complet,
            ROCD_DES_HI_complet,
            FF_DES_NOM_complet,
        ]
        for col in DESList:
            col.reverse()

        return DESList
