"""BADAH Performance Table Data (PTD) generator."""

from math import asin

from pyBADA import atmosphere as atm
from pyBADA import constants as const
from pyBADA import conversions as conv
from pyBADA import utils

from .arpm import ARPM
from .envelope import FlightEnvelope
from .model import BADAH

_PTD_HEADER = [
    " FL    T       p      rho     a      TAS     CAS     M     mass    Peng     Preq      Fuel   ESF    ROCD   gamma  Lim\n",
    "[-]   [K]     [Pa]  [kg/m3] [m/s]   [kt]    [kt]    [-]    [kg]     [W]      [W]     [kgm]   [-]   [fpm]   [deg]     \n",
]
_PTD_ROW_FMT = (
    "%3d %7.2f %7.0f %6.3f %6.1f %7.2f %7.2f %6.3f "
    "%7.0f %8.0f %8.0f %7.2f %6.3f %6.0f %7.2f  %s\n"
)


class PTD(BADAH):
    """This class implements the PTD file creator for BADAH aircraft following
    BADAH manual.

    :param AC: Aircraft object {BADAH}.
    :type AC: BadaHAircraft.
    """

    def __init__(self, AC):
        super().__init__(AC)
        self.flightEnvelope = FlightEnvelope(AC)
        self.ARPM = ARPM(AC)

    def create(self, saveToPath, deltaTemp):
        """Creates a BADAH PTD file across mass levels, altitudes, and phases."""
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

        CLList_ARPM = []
        CLList_MTKF = []
        CLList_MCNT = []
        DESList = []
        CRList = []
        HOVERList = []

        for mass in massList:
            CLList_ARPM.append(
                self.PTD_climb(
                    mass=mass,
                    altitudeList=altitudeList,
                    deltaTemp=deltaTemp,
                    rating="ARPM",
                )
            )
            CLList_MTKF.append(
                self.PTD_climb(
                    mass=mass,
                    altitudeList=altitudeList,
                    deltaTemp=deltaTemp,
                    rating="MTKF",
                )
            )
            CLList_MCNT.append(
                self.PTD_climb(
                    mass=mass,
                    altitudeList=altitudeList,
                    deltaTemp=deltaTemp,
                    rating="MCNT",
                )
            )
            CRList.append(
                self.PTD_cruise(
                    mass=mass, altitudeList=altitudeList, deltaTemp=deltaTemp
                )
            )
            DESList.append(
                self.PTD_descent(
                    mass=mass, altitudeList=altitudeList, deltaTemp=deltaTemp
                )
            )
            HOVERList.append(
                self.PTD_hover(
                    mass=mass, altitudeList=altitudeList, deltaTemp=deltaTemp
                )
            )

        self.save2PTD(
            saveToPath=saveToPath,
            CLList_ARPM=CLList_ARPM,
            CLList_MTKF=CLList_MTKF,
            CLList_MCNT=CLList_MCNT,
            CRList=CRList,
            DESList=DESList,
            HOVERList=HOVERList,
            deltaTemp=deltaTemp,
        )

    def save2PTD(
        self,
        saveToPath,
        CLList_ARPM,
        CLList_MTKF,
        CLList_MCNT,
        CRList,
        DESList,
        HOVERList,
        deltaTemp,
    ):
        """Saves the computed performance data to a BADAH PTD file."""
        ISA = utils.format_isa_suffix(deltaTemp)
        filename = utils.ensure_output_path(
            saveToPath, f"{self.AC.acName}_ISA{ISA}.PTD"
        )

        sections = [
            ("Low mass CLIMB (MTKF)", CLList_MTKF[0]),
            ("Medium mass CLIMB (MTKF)", CLList_MTKF[1]),
            ("High mass CLIMB (MTKF)", CLList_MTKF[2]),
            ("Low mass CLIMB (MCNT)", CLList_MCNT[0]),
            ("Medium mass CLIMB (MCNT)", CLList_MCNT[1]),
            ("High mass CLIMB (MCNT)", CLList_MCNT[2]),
            ("Low mass CLIMB (ARPM)", CLList_ARPM[0]),
            ("Medium mass CLIMB (ARPM)", CLList_ARPM[1]),
            ("High mass CLIMB (ARPM)", CLList_ARPM[2]),
            ("Low mass DESCENT", DESList[0]),
            ("Medium mass DESCENT", DESList[1]),
            ("High mass DESCENT", DESList[2]),
            ("Low mass CRUISE", CRList[0]),
            ("Medium mass CRUISE", CRList[1]),
            ("High mass CRUISE", CRList[2]),
            ("Low mass HOVER", HOVERList[0]),
            ("Medium mass HOVER", HOVERList[1]),
            ("High mass HOVER", HOVERList[2]),
        ]

        with open(filename, "w") as file:
            file.write(
                "BADA PERFORMANCE FILE RESULTS\n"
                "=============================\n"
                "=============================\n\n"
            )
            for idx, (title, columns) in enumerate(sections):
                utils.write_ptd_section(
                    file=file,
                    title=title,
                    header_lines=_PTD_HEADER,
                    row_fmt=_PTD_ROW_FMT,
                    columns=columns,
                    leading_newlines="" if idx == 0 else "\n\n",
                )

    def _compute_phase_ptd(
        self, phase, mass, altitudeList, deltaTemp, rating="ARPM"
    ):
        """Shared altitude sweep for BADAH PTD phases."""
        cols = [[] for _ in range(16)]
        rounded_mass = utils.proper_round(mass)

        for h in altitudeList:
            H_m = conv.ft2m(h)
            theta, delta, sigma = atm.atmosphereProperties(
                h=H_m, deltaTemp=deltaTemp
            )

            kwargs = {"phase": phase, "h": H_m, "deltaTemp": deltaTemp, "mass": mass}
            if phase == "Climb":
                kwargs["rating"] = rating

            _, Peng, Preq, tas, ROCD, ESF, limitation = (
                self.ARPM.ARPMProcedure(**kwargs)
            )

            cas = atm.tas2Cas(tas=tas, delta=delta, sigma=sigma)
            M = atm.tas2Mach(v=tas, theta=theta)
            a = atm.aSound(theta=theta)
            FL = h / 100

            CP = self.CP(Peng=Peng)
            ff = self.ff(delta=delta, CP=CP) * 60  # [kg/min]
            temp = theta * const.temp_0

            if phase in ("Cruise", "Hover"):
                gamma = 0
            else:
                temp_const = temp / (temp - deltaTemp)
                dhdt = ROCD * temp_const
                if tas == 0:
                    gamma = (
                        90
                        if (phase == "Climb" and ROCD >= 0)
                        else -90
                    )
                else:
                    ratio = max(-1.0, min(1.0, dhdt / tas))
                    gamma = conv.rad2deg(asin(ratio))

            rocd_fpm = conv.m2ft(ROCD) * 60
            if phase == "Descent":
                rocd_fpm = -rocd_fpm

            row = (
                utils.proper_round(FL),
                temp,
                delta * const.p_0,
                sigma * const.rho_0,
                a,
                conv.ms2kt(tas),
                conv.ms2kt(cas),
                M,
                rounded_mass,
                Peng,
                Preq,
                ff,
                ESF,
                rocd_fpm,
                gamma,
                limitation,
            )
            for col, val in zip(cols, row):
                col.append(val)

        return cols

    def PTD_climb(self, mass, altitudeList, deltaTemp, rating):
        """Calculates the BADAH PTD for the climb phase."""
        return self._compute_phase_ptd(
            phase="Climb",
            mass=mass,
            altitudeList=altitudeList,
            deltaTemp=deltaTemp,
            rating=rating,
        )

    def PTD_descent(self, mass, altitudeList, deltaTemp):
        """Calculates the BADAH PTD for the descent phase."""
        return self._compute_phase_ptd(
            phase="Descent",
            mass=mass,
            altitudeList=altitudeList,
            deltaTemp=deltaTemp,
        )

    def PTD_cruise(self, mass, altitudeList, deltaTemp):
        """Calculates the BADAH PTD for the cruise phase."""
        return self._compute_phase_ptd(
            phase="Cruise",
            mass=mass,
            altitudeList=altitudeList,
            deltaTemp=deltaTemp,
        )

    def PTD_hover(self, mass, altitudeList, deltaTemp):
        """Calculates the BADAH PTD for the hover phase."""
        return self._compute_phase_ptd(
            phase="Hover",
            mass=mass,
            altitudeList=altitudeList,
            deltaTemp=deltaTemp,
        )
