"""BADA3 Performance Table File (PTF) generator."""

from datetime import date

from pyBADA import atmosphere as atm
from pyBADA import conversions as conv
from pyBADA import utils

from .arpm import ARPM
from .envelope import FlightEnvelope
from .model import BADA3
from .ptd import _build_altitude_list, _build_mass_list


class PTF(BADA3):
    """This class implements the PTF file creator for BADA3 aircraft following
    BADA3 manual.

    :param AC: Aircraft object {BADA3}.
    :type AC: Bada3Aircraft.
    """

    def __init__(self, AC):
        super().__init__(AC)
        self.flightEnvelope = FlightEnvelope(AC)
        self.ARPM = ARPM(AC)

    def create(self, deltaTemp, saveToPath):
        """Creates a BADA3 PTF file for low, nominal, and high mass levels."""
        massList = _build_mass_list(self.AC.mass)
        altitudeList = _build_altitude_list(self.AC.hmo, cast_final_int=False)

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
        CRList,
        CLList,
        DESList,
        altitudeList,
        massList,
        deltaTemp,
    ):
        """Saves BADA3 performance data to a PTF file."""
        ISA = utils.format_isa_suffix(deltaTemp)
        acName = self.AC.acName.ljust(6, "_")
        filename = utils.ensure_output_path(
            saveToPath, f"{acName}_ISA{ISA}.PTF"
        )

        V1cl = min(250, conv.ms2kt(self.AC.V1["cl"]))
        V2cl = conv.ms2kt(self.AC.V2["cl"])
        Mcl = self.AC.M["cl"]
        V1des = min(250, conv.ms2kt(self.AC.V1["des"]))
        V2des = conv.ms2kt(self.AC.V2["des"])
        Mdes = self.AC.M["des"]
        V1cr = min(250, conv.ms2kt(self.AC.V1["cr"]))
        V2cr = conv.ms2kt(self.AC.V2["cr"])
        Mcr = self.AC.M["cr"]

        d3 = date.today().strftime("%b %d %Y")
        sep = "=" * 90 + "\n"

        CLList = utils.nan_to_zero(CLList)
        DESList = utils.nan_to_zero(DESList)

        with open(filename, "w") as file:
            file.write(
                f"BADA PERFORMANCE FILE                                        {d3}\n\n"
            )
            file.write(f"AC/Type: {acName}\n")
            file.write(
                f"                              Source OPF File:               {self.AC.modificationDateOPF}\n"
            )
            file.write(
                f"                              Source APF file:               {self.AC.modificationDateAPF}\n\n"
            )
            file.write(
                f" Speeds:   CAS(LO/HI)  Mach   Mass Levels [kg]         Temperature:  ISA{ISA}\n"
            )
            file.write(
                " climb   - %3d/%3d     %4.2f   low     -  %.0f\n"
                % (V1cl, V2cl, Mcl, massList[0])
            )
            file.write(
                " cruise  - %3d/%3d     %4.2f   nominal -  %-6.0f        Max Alt. [ft]:%7d\n"
                % (V1cr, V2cr, Mcr, massList[1], altitudeList[-1])
            )
            file.write(
                " descent - %3d/%3d     %4.2f   high    -  %0.f\n"
                % (V1des, V2des, Mdes, massList[2])
            )
            file.write(sep)
            file.write(
                " FL |          CRUISE           |               CLIMB               |       DESCENT       \n"
                "    |  TAS          fuel        |  TAS          ROCD         fuel   |  TAS  ROCD    fuel  \n"
                "    | [kts]       [kg/min]      | [kts]        [fpm]       [kg/min] | [kts] [fpm] [kg/min]\n"
                "    |          lo   nom    hi   |         lo    nom    hi    nom    |        nom    nom   \n"
            )
            file.write(sep)

            for k, alt_ft in enumerate(altitudeList):
                FL = utils.proper_round(alt_ft / 100)
                if FL < 30:
                    file.write(
                        "%3.0f |                           |  %3.0f   %5.0f %5.0f %5.0f   %5.1f  |  %3.0f  %5.0f  %5.1f  \n"
                        % (
                            FL,
                            CLList[0][k],
                            CLList[1][k],
                            CLList[2][k],
                            CLList[3][k],
                            CLList[4][k],
                            DESList[0][k],
                            DESList[1][k],
                            DESList[2][k],
                        )
                    )
                else:
                    file.write(
                        "%3.0f |  %3.0f   %5.1f %5.1f %5.1f  |  %3.0f   %5.0f %5.0f %5.0f   %5.1f  |  %3.0f  %5.0f  %5.1f  \n"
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
                        )
                    )
                file.write(
                    "    |                           |                                   | \n"
                )

            file.write(sep)

    def PTF_cruise(self, massList, altitudeList, deltaTemp):
        """Calculates BADA3 PTF data for the cruise phase."""
        TAS_CR_complet = []
        FF_CR_LO_complet = []
        FF_CR_NOM_complet = []
        FF_CR_HI_complet = []

        phase = "cr"
        Vcr1 = min(self.AC.V1[phase], conv.kt2ms(250))
        Vcr2 = self.AC.V2[phase]
        Mcr = self.AC.M[phase]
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
                    theta=theta,
                    delta=delta,
                    h=H_m,
                    mass=mass,
                    deltaTemp=deltaTemp,
                    speedSchedule_default=schedule,
                    applyLimits=False,
                )
                tas = atm.cas2Tas(cas=cas, delta=delta, sigma=sigma)
                if idx == 1:
                    tas_nominal = tas
                CL = self.CL(tas=tas, sigma=sigma, mass=mass)
                CD = self.CD(CL=CL, config="CR")
                Drag = self.D(tas=tas, sigma=sigma, CD=CD)
                ff.append(
                    self.ff(flightPhase="Cruise", v=tas, h=H_m, T=Drag) * 60
                )

            TAS_CR_complet.append(utils.proper_round(conv.ms2kt(tas_nominal)))
            FF_CR_LO_complet.append(utils.proper_round(ff[0], 1))
            FF_CR_NOM_complet.append(utils.proper_round(ff[1], 1))
            FF_CR_HI_complet.append(utils.proper_round(ff[2], 1))

        return [
            TAS_CR_complet,
            FF_CR_LO_complet,
            FF_CR_NOM_complet,
            FF_CR_HI_complet,
        ]

    def PTF_climb(self, massList, altitudeList, deltaTemp):
        """Calculates BADA3 PTF data for the climb phase."""
        TAS_CL_complet = []
        ROCD_CL_LO_complet = []
        ROCD_CL_NOM_complet = []
        ROCD_CL_HI_complet = []
        FF_CL_NOM_complet = []

        phase = "cl"
        massNominal = massList[1]

        Vcl1 = min(self.AC.V1[phase], conv.kt2ms(250))
        Vcl2 = self.AC.V2[phase]
        Mcl = self.AC.M[phase]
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
                    theta=theta,
                    delta=delta,
                    h=H_m,
                    mass=mass,
                    deltaTemp=deltaTemp,
                    speedSchedule_default=schedule,
                    applyLimits=False,
                )
                tas = atm.cas2Tas(cas=cas, delta=delta, sigma=sigma)
                M = atm.tas2Mach(v=tas, theta=theta)
                CL = self.CL(tas=tas, sigma=sigma, mass=mass)
                config = self.flightEnvelope.getConfig(
                    h=H_m,
                    phase="Climb",
                    v=cas,
                    mass=massNominal,
                    deltaTemp=deltaTemp,
                )
                CD = self.CD(CL=CL, config=config)
                Drag = self.D(tas=tas, sigma=sigma, CD=CD)
                Thrust = self.Thrust(
                    rating="MCMB",
                    v=tas,
                    h=H_m,
                    config=config,
                    deltaTemp=deltaTemp,
                )
                if idx == 1:
                    tas_nominal = tas
                    ff_nominal = (
                        self.ff(flightPhase="Climb", v=tas, h=H_m, T=Thrust)
                        * 60
                    )

                ESF = self.esf(
                    h=H_m,
                    flightEvolution=evolution,
                    M=M,
                    deltaTemp=deltaTemp,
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
                            reducedPower=True,
                        )
                    )
                    * 60
                )
                ROC.append(float("nan") if ROC_val < 0 else ROC_val)

            TAS_CL_complet.append(utils.proper_round(conv.ms2kt(tas_nominal)))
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
        """Calculates BADA3 PTF data for the descent phase."""
        TAS_DES_complet = []
        ROCD_DES_NOM_complet = []
        FF_DES_NOM_complet = []

        phase = "des"
        massNominal = massList[1]

        Vdes1 = min(self.AC.V1[phase], conv.kt2ms(250))
        Vdes2 = self.AC.V2[phase]
        Mdes = self.AC.M[phase]
        schedule = [Vdes1, Vdes2, Mdes]
        crossAlt = atm.crossOver(cas=Vdes2, Mach=Mdes)

        for h in altitudeList:
            H_m = conv.ft2m(h)
            theta, delta, sigma = atm.atmosphereProperties(
                h=H_m, deltaTemp=deltaTemp
            )
            cas, _ = self.ARPM.descentSpeed(
                theta=theta,
                delta=delta,
                h=H_m,
                mass=massNominal,
                deltaTemp=deltaTemp,
                speedSchedule_default=schedule,
                applyLimits=False,
            )
            tas_nominal = atm.cas2Tas(cas=cas, delta=delta, sigma=sigma)
            M = atm.tas2Mach(v=tas_nominal, theta=theta)

            config = self.flightEnvelope.getConfig(
                h=H_m,
                phase="Descent",
                v=cas,
                mass=massNominal,
                deltaTemp=deltaTemp,
            )
            CL = self.CL(tas=tas_nominal, sigma=sigma, mass=massNominal)
            CD = self.CD(CL=CL, config=config)
            Drag = self.D(tas=tas_nominal, sigma=sigma, CD=CD)

            eff_config = (
                "CR"
                if self.AC.engineType in ("PISTON", "ELECTRIC")
                else config
            )
            Thrust_nominal = self.Thrust(
                rating="LIDL",
                v=tas_nominal,
                h=H_m,
                config=eff_config,
                deltaTemp=deltaTemp,
            )
            ff_nominal = (
                self.ff(
                    flightPhase="Descent",
                    v=tas_nominal,
                    h=H_m,
                    T=Thrust_nominal,
                    config=eff_config,
                    adapted=False,
                )
                * 60
            )

            evolution = "constCAS" if H_m < crossAlt else "constM"
            ESF = self.esf(
                h=H_m, flightEvolution=evolution, M=M, deltaTemp=deltaTemp
            )
            ROCD = -1 * (
                conv.m2ft(
                    self.ROCD(
                        h=H_m,
                        T=Thrust_nominal,
                        D=Drag,
                        v=tas_nominal,
                        mass=massNominal,
                        ESF=ESF,
                        deltaTemp=deltaTemp,
                    )
                )
                * 60
            )

            TAS_DES_complet.append(utils.proper_round(conv.ms2kt(tas_nominal)))
            ROCD_DES_NOM_complet.append(utils.proper_round(ROCD))
            FF_DES_NOM_complet.append(utils.proper_round(ff_nominal, 1))

        return [TAS_DES_complet, ROCD_DES_NOM_complet, FF_DES_NOM_complet]
