"""BADAH Performance Table File (PTF) generator."""

from datetime import date
from math import isnan

from pyBADA import atmosphere as atm
from pyBADA import conversions as conv
from pyBADA import utils

from .arpm import ARPM
from .envelope import FlightEnvelope
from .model import BADAH


class PTF(BADAH):
    """This class implements the PTF file creator for BADAH aircraft following
    BADAH manual.

    :param AC: Aircraft object {BADAH}.
    :type AC: BadaHAircraft.
    """

    def __init__(self, AC):
        super().__init__(AC)
        self.flightEnvelope = FlightEnvelope(AC)
        self.ARPM = ARPM(AC)

    def create(self, saveToPath, deltaTemp):
        """Creates the BADAH PTF and saves it to the specified directory."""
        massList = [
            1.2 * self.AC.OEW,
            self.AC.OEW + 0.7 * (self.AC.MTOW - self.AC.OEW),
            self.AC.MTOW,
        ]
        max_alt_ft = self.AC.hmo

        altitudeList = list(range(0, 500, 100))
        altitudeList.extend(range(500, 3000, 500))
        altitudeList.extend(range(3000, int(max_alt_ft), 1000))
        altitudeList.append(max_alt_ft)

        CRList = self.PTF_cruise(
            massList=massList, altitudeList=altitudeList, deltaTemp=deltaTemp
        )
        CLList = self.PTF_climb(
            massList=massList,
            altitudeList=altitudeList,
            deltaTemp=deltaTemp,
            rating="ARPM",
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
        altitudeList,
        CLList,
        CRList,
        DESList,
        deltaTemp,
        massList,
    ):
        """Saves the BADAH performance data to a PTF format."""
        ISA = utils.format_isa_suffix(deltaTemp)
        filename = utils.ensure_output_path(
            saveToPath, f"{self.AC.acName}_ISA{ISA}.PTF"
        )

        d3 = date.today().strftime("%b %d %Y")
        acICAO = self.AC.ICAO
        sep = "=" * 102 + "\n"

        with open(filename, "w") as file:
            file.write(
                f"BADA PERFORMANCE FILE                                        {d3}\n\n"
            )
            file.write(f"AC/Type: {acICAO}\n\n")
            file.write(
                f" Speeds:                      Masses [kg]:             Temperature: ISA{ISA}\n"
            )
            file.write(
                " climb   - MEC                low     -    %.0f\n"
                % utils.proper_round(massList[0])
            )
            file.write(
                " cruise  - LRC                nominal -    %-4.0f        Max Alt. [ft]:%7d\n"
                % (utils.proper_round(massList[1]), altitudeList[-1])
            )
            file.write(
                " descent - LRC                high    -    %0.f\n"
                % utils.proper_round(massList[2])
            )
            file.write(sep)
            file.write(
                " FL |          CRUISE           |               CLIMB               |             DESCENT             \n"
                "    |  TAS          fuel        |  TAS          ROCD         fuel   |  TAS          ROCD        fuel  \n"
                "    | [kts]       [kg/min]      | [kts]        [fpm]       [kg/min] | [kts]        [fpm]      [kg/min]\n"
                "    |  nom     lo   nom    hi   |  nom     lo   nom    hi    nom    |  nom     lo   nom    hi    nom  \n"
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
        """Calculates the BADAH PTF for the CRUISE phase of flight."""
        TAS_CR_complet = []
        FF_CR_LO_complet = []
        FF_CR_NOM_complet = []
        FF_CR_HI_complet = []

        for h in altitudeList:
            H_m = conv.ft2m(h)
            delta = atm.delta(H_m, deltaTemp)

            ff = []
            tas_nominal = 0.0
            for idx, mass in enumerate(massList):
                _, Peng, _, tas, _, _, _ = self.ARPM.ARPMProcedure(
                    phase="Cruise", h=H_m, deltaTemp=deltaTemp, mass=mass
                )
                if idx == 1:
                    tas_nominal = tas

                if isnan(tas):
                    ff.append("(P)")
                else:
                    CP = self.CP(Peng=Peng)
                    ff.append(self.ff(delta=delta, CP=CP) * 60)

            TAS_CR_complet.append(f"{conv.ms2kt(tas_nominal):3.0f}")
            for dest, val in zip(
                (FF_CR_LO_complet, FF_CR_NOM_complet, FF_CR_HI_complet), ff
            ):
                dest.append(
                    f" {val} " if isinstance(val, str) else f"{val:5.1f}"
                )

        return [
            TAS_CR_complet,
            FF_CR_LO_complet,
            FF_CR_NOM_complet,
            FF_CR_HI_complet,
        ]

    def PTF_climb(self, massList, altitudeList, deltaTemp, rating):
        """Calculates the BADAH PTF for the CLIMB phase of flight."""
        TAS_CL_complet = []
        ROCD_CL_LO_complet = []
        ROCD_CL_NOM_complet = []
        ROCD_CL_HI_complet = []
        FF_CL_NOM_complet = []

        for h in altitudeList:
            H_m = conv.ft2m(h)
            delta = atm.delta(H_m, deltaTemp)

            ROC = []
            tas_nominal = 0.0
            ff_nominal = 0.0
            for idx, mass in enumerate(massList):
                _, Peng, _, tas, ROCD, _, _ = self.ARPM.ARPMProcedure(
                    phase="Climb",
                    h=H_m,
                    deltaTemp=deltaTemp,
                    mass=mass,
                    rating=rating,
                )
                if idx == 1:
                    tas_nominal = tas
                    ff_nominal = (
                        self.ff(delta=delta, CP=self.CP(Peng=Peng)) * 60
                    )
                ROC.append(conv.m2ft(ROCD) * 60)

            TAS_CL_complet.append(conv.ms2kt(tas_nominal))
            ROCD_CL_LO_complet.append(ROC[0])
            ROCD_CL_NOM_complet.append(ROC[1])
            ROCD_CL_HI_complet.append(ROC[2])
            FF_CL_NOM_complet.append(ff_nominal)

        return [
            TAS_CL_complet,
            ROCD_CL_LO_complet,
            ROCD_CL_NOM_complet,
            ROCD_CL_HI_complet,
            FF_CL_NOM_complet,
        ]

    def PTF_descent(self, massList, altitudeList, deltaTemp):
        """Calculates the BADAH PTF for the DESCENT phase of flight."""
        TAS_DES_complet = []
        ROCD_DES_LO_complet = []
        ROCD_DES_NOM_complet = []
        ROCD_DES_HI_complet = []
        FF_DES_NOM_complet = []

        for h in altitudeList:
            H_m = conv.ft2m(h)
            delta = atm.delta(H_m, deltaTemp)

            ROD = []
            tas_nominal = 0.0
            ff_nominal = 0.0
            for idx, mass in enumerate(massList):
                _, Peng, _, tas, ROCD, _, _ = self.ARPM.ARPMProcedure(
                    phase="Descent", h=H_m, deltaTemp=deltaTemp, mass=mass
                )
                if idx == 1:
                    tas_nominal = tas
                    ff_nominal = (
                        self.ff(delta=delta, CP=self.CP(Peng=Peng)) * 60
                    )
                ROD.append(-conv.m2ft(ROCD) * 60)

            TAS_DES_complet.append(conv.ms2kt(tas_nominal))
            ROCD_DES_LO_complet.append(ROD[0])
            ROCD_DES_NOM_complet.append(ROD[1])
            ROCD_DES_HI_complet.append(ROD[2])
            FF_DES_NOM_complet.append(ff_nominal)

        return [
            TAS_DES_complet,
            ROCD_DES_LO_complet,
            ROCD_DES_NOM_complet,
            ROCD_DES_HI_complet,
            FF_DES_NOM_complet,
        ]
