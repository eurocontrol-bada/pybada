"""BADA4 Performance Table Data (PTD) generator."""

from math import asin, sin

from pyBADA import atmosphere as atm
from pyBADA import constants as const
from pyBADA import conversions as conv
from pyBADA import utils

from .arpm import ARPM
from .envelope import FlightEnvelope
from .model import BADA4

_PTD_HEADER = [
    " FL    T       p      rho     a      TAS     CAS     M     mass   Thrust    Drag     Fuel    ESF    ROCD   gamma Conf  Lim\n",
    "[-]   [K]     [Pa]  [kg/m3] [m/s]   [kt]    [kt]    [-]    [kg]     [N]     [N]     [kgm]    [-]   [fpm]   [deg]  [-]     \n",
]
_PTD_ROW_FMT = (
    "%3d %7.2f %7.0f %6.3f %6.1f %7.2f %7.2f %6.3f "
    "%7.0f %7.0f %7.0f %9.2f %6.3f %6.0f %7.2f  %s   %s\n"
)


def _build_altitude_list(max_alt_ft):
    """Build standard BADA4 PTD/PTF altitude grid [ft]."""
    max_alt = min(max_alt_ft, 51000)
    altitudes = list(range(0, 2000, 500))
    altitudes.extend(range(2000, 4000, 1000))
    if int(max_alt) < 30000:
        altitudes.extend(range(4000, int(max_alt), 2000))
    else:
        altitudes.extend(range(4000, 30000, 2000))
        altitudes.extend(range(29000, int(max_alt), 2000))
    altitudes.append(max_alt)
    return altitudes


class PTD(BADA4):
    """This class implements the PTD file creator for BADA4 aircraft following
    BADA4 manual.

    :param AC: Aircraft object {BADA4}.
    :type AC: Bada4Aircraft.
    """

    def __init__(self, AC):
        super().__init__(AC)
        self.flightEnvelope = FlightEnvelope(AC)
        self.ARPM = ARPM(AC)

    def create(self, deltaTemp, saveToPath):
        """Creates the BADA4 PTD file for low, nominal, and high mass levels."""
        massList = [
            1.2 * self.AC.OEW,
            self.AC.OEW + 0.7 * (self.AC.MTOW - self.AC.OEW),
            self.AC.MTOW,
        ]
        altitudeList = _build_altitude_list(self.AC.hmo)

        CLList = []
        CRList = []
        DESList = []
        for mass in massList:
            CLList.append(
                self.PTD_climb(
                    mass=mass, altitudeList=altitudeList, deltaTemp=deltaTemp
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

        self.save2PTD(
            saveToPath=saveToPath,
            CLList=CLList,
            CRList=CRList,
            DESList=DESList,
            deltaTemp=deltaTemp,
        )

    def save2PTD(self, saveToPath, CLList, CRList, DESList, deltaTemp):
        """Saves climb, cruise, and descent performance data into a PTD file."""
        ISA = utils.format_isa_suffix(deltaTemp)
        filename = utils.ensure_output_path(
            saveToPath, f"{self.AC.acName}_ISA{ISA}.PTD"
        )

        CLList = utils.nan_to_zero(CLList)
        CRList = utils.nan_to_zero(CRList)
        DESList = utils.nan_to_zero(DESList)

        sections = [
            ("Low mass CLIMB", CLList[0]),
            ("Medium mass CLIMB", CLList[1]),
            ("High mass CLIMB", CLList[2]),
            ("Low mass DESCENT", DESList[0]),
            ("Medium mass DESCENT", DESList[1]),
            ("High mass DESCENT", DESList[2]),
            ("Low mass CRUISE", CRList[0]),
            ("Medium mass CRUISE", CRList[1]),
            ("High mass CRUISE", CRList[2]),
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

    def PTD_climb(self, mass, altitudeList, deltaTemp):
        """Calculates the BADA4 PTD for the CLIMB phase."""
        cols = [[] for _ in range(17)]
        phase = "Climb"

        Vcl1, Vcl2, Mcl = self.flightEnvelope.getSpeedSchedule(phase=phase)
        Vcl1 = min(Vcl1, conv.kt2ms(250))
        crossAlt = atm.crossOver(cas=Vcl2, Mach=Mcl)
        rounded_mass = utils.proper_round(mass)
        prev_conf = None

        for h in altitudeList:
            H_m = conv.ft2m(h)
            theta, delta, sigma = atm.atmosphereProperties(
                h=H_m, deltaTemp=deltaTemp
            )
            cas, limitation = self.ARPM.climbSpeed(
                h=H_m,
                mass=mass,
                theta=theta,
                delta=delta,
                deltaTemp=deltaTemp,
                speedSchedule_default=[Vcl1, Vcl2, Mcl],
            )
            tas = atm.cas2Tas(cas=cas, delta=delta, sigma=sigma)
            M = atm.tas2Mach(v=tas, theta=theta)
            a = atm.aSound(theta=theta)

            ff = (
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
                h=H_m, phase=phase, v=cas, mass=mass, deltaTemp=deltaTemp
            )
            config = self.flightEnvelope.checkConfigurationContinuity(
                phase, prev_conf, config
            )
            prev_conf = config

            HLid, LG = self.flightEnvelope.getAeroConfig(config=config)
            CL = self.CL(M=M, delta=delta, mass=mass)
            CD = self.CD(M=M, CL=CL, HLid=HLid, LG=LG)
            Drag = self.D(M=M, delta=delta, CD=CD)

            evolution = "constCAS" if H_m < crossAlt else "constM"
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

            temp_const = (theta * const.temp_0) / (
                theta * const.temp_0 - deltaTemp
            )
            dhdt = conv.ft2m(ROCD / 60) * temp_const
            gamma = conv.rad2deg(asin(dhdt / tas))

            row = (
                utils.proper_round(h / 100),
                utils.proper_round(theta * const.temp_0, 2),
                utils.proper_round(delta * const.p_0),
                utils.proper_round(sigma * const.rho_0, 3),
                utils.proper_round(a, 1),
                utils.proper_round(conv.ms2kt(tas), 2),
                utils.proper_round(conv.ms2kt(cas), 2),
                utils.proper_round(M, 3),
                rounded_mass,
                utils.proper_round(Thrust),
                utils.proper_round(Drag),
                utils.proper_round(ff, 2),
                utils.proper_round(ESF, 3),
                utils.proper_round(ROCD),
                utils.proper_round(gamma, 2),
                config,
                limitation,
            )
            for col, val in zip(cols, row):
                col.append(val)

        return cols

    def PTD_descent(self, mass, altitudeList, deltaTemp):
        """Calculates the BADA4 PTD for the DESCENT phase."""
        cols = [[] for _ in range(17)]
        phase = "Descent"

        Vdes1, Vdes2, Mdes = self.flightEnvelope.getSpeedSchedule(phase=phase)
        Vdes1 = min(Vdes1, conv.kt2ms(250))
        crossAlt = atm.crossOver(cas=Vdes2, Mach=Mdes)
        rounded_mass = utils.proper_round(mass)
        prev_conf = None

        for h in reversed(altitudeList):
            H_m = conv.ft2m(h)
            theta, delta, sigma = atm.atmosphereProperties(
                h=H_m, deltaTemp=deltaTemp
            )
            cas, limitation = self.ARPM.descentSpeed(
                h=H_m,
                mass=mass,
                theta=theta,
                delta=delta,
                deltaTemp=deltaTemp,
                speedSchedule_default=[Vdes1, Vdes2, Mdes],
            )
            tas = atm.cas2Tas(cas=cas, delta=delta, sigma=sigma)
            M = atm.tas2Mach(v=tas, theta=theta)
            a = atm.aSound(theta=theta)

            Thrust = self.Thrust(
                rating="LIDL",
                delta=delta,
                theta=theta,
                M=M,
                deltaTemp=deltaTemp,
            )
            config = self.flightEnvelope.getConfig(
                h=H_m, phase=phase, v=cas, mass=mass, deltaTemp=deltaTemp
            )
            config = self.flightEnvelope.checkConfigurationContinuity(
                phase, prev_conf, config
            )
            prev_conf = config

            HLid, LG = self.flightEnvelope.getAeroConfig(config=config)
            CL = self.CL(M=M, delta=delta, mass=mass)
            CD = self.CD(M=M, CL=CL, HLid=HLid, LG=LG)
            Drag = self.D(M=M, delta=delta, CD=CD)

            ff = (
                self.ff(
                    rating="LIDL",
                    delta=delta,
                    theta=theta,
                    M=M,
                    deltaTemp=deltaTemp,
                )
                * 60
            )

            evolution = "constCAS" if H_m < crossAlt else "constM"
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
            temp_const = (theta * const.temp_0) / (
                theta * const.temp_0 - deltaTemp
            )
            dhdt = conv.ft2m(ROCD / 60) * temp_const
            gamma = conv.rad2deg(asin(dhdt / tas))

            # In AP & LD thrust is computed to fly a -3 deg slope
            if config in ("AP", "LD"):
                gamma = -3.0
                ROCD_gamma = sin(conv.deg2rad(gamma)) * tas / temp_const
                ROCD = conv.m2ft(ROCD_gamma) * 60
                CL = self.CL(M=M, delta=delta, mass=mass, nz=1.0)
                CD = self.CD(M=M, CL=CL, HLid=HLid, LG=LG)
                Drag = self.D(M=M, delta=delta, CD=CD)
                Thrust = (
                    (ROCD_gamma * mass * const.g) * temp_const / (ESF * tas)
                    + Drag
                )
                CT = self.CT(Thrust=Thrust, delta=delta)
                ff = (
                    self.ff(
                        CT=CT,
                        delta=delta,
                        theta=theta,
                        M=M,
                        deltaTemp=deltaTemp,
                    )
                    * 60
                )

            row = (
                utils.proper_round(h / 100),
                utils.proper_round(theta * const.temp_0, 2),
                utils.proper_round(delta * const.p_0),
                utils.proper_round(sigma * const.rho_0, 3),
                utils.proper_round(a, 1),
                utils.proper_round(conv.ms2kt(tas), 2),
                utils.proper_round(conv.ms2kt(cas), 2),
                utils.proper_round(M, 3),
                rounded_mass,
                utils.proper_round(Thrust),
                utils.proper_round(Drag),
                utils.proper_round(ff, 2),
                utils.proper_round(ESF, 3),
                utils.proper_round(-ROCD),
                utils.proper_round(gamma, 2),
                config,
                limitation,
            )
            for col, val in zip(cols, row):
                col.append(val)

        for col in cols:
            col.reverse()

        return cols

    def PTD_cruise(self, mass, altitudeList, deltaTemp):
        """Calculates the BADA4 PTD for the CRUISE phase."""
        cols = [[] for _ in range(17)]
        phase = "Cruise"

        Vcr1, Vcr2, Mcr = self.flightEnvelope.getSpeedSchedule(phase=phase)
        Vcr1 = min(Vcr1, conv.kt2ms(250))
        rounded_mass = utils.proper_round(mass)

        for h in altitudeList:
            H_m = conv.ft2m(h)
            theta, delta, sigma = atm.atmosphereProperties(
                h=H_m, deltaTemp=deltaTemp
            )
            cas, speedUpdated = self.ARPM.cruiseSpeed(
                h=H_m,
                mass=mass,
                theta=theta,
                delta=delta,
                speedSchedule_default=[Vcr1, Vcr2, Mcr],
            )
            tas = atm.cas2Tas(cas=cas, delta=delta, sigma=sigma)
            M = atm.tas2Mach(v=tas, theta=theta)
            a = atm.aSound(theta=theta)

            config = "CR"
            HLid = 0
            LG = "LGUP"
            CL = self.CL(M=M, delta=delta, mass=mass)
            CD = self.CD(M=M, CL=CL, HLid=HLid, LG=LG)
            Drag = self.D(M=M, delta=delta, CD=CD)
            Thrust = Drag
            ThrustMax = self.Thrust(
                rating="MCRZ",
                delta=delta,
                theta=theta,
                M=M,
                deltaTemp=deltaTemp,
            )
            CT = self.CT(Thrust=Thrust, delta=delta)
            ff = (
                self.ff(
                    CT=CT, delta=delta, theta=theta, M=M, deltaTemp=deltaTemp
                )
                * 60
            )

            limitation = ("T" if Thrust > ThrustMax else "") + speedUpdated

            row = (
                utils.proper_round(h / 100),
                utils.proper_round(theta * const.temp_0, 2),
                utils.proper_round(delta * const.p_0),
                utils.proper_round(sigma * const.rho_0, 3),
                utils.proper_round(a, 1),
                utils.proper_round(conv.ms2kt(tas), 2),
                utils.proper_round(conv.ms2kt(cas), 2),
                utils.proper_round(M, 3),
                rounded_mass,
                utils.proper_round(Thrust),
                utils.proper_round(Drag),
                utils.proper_round(ff, 2),
                utils.proper_round(0.0, 3),
                utils.proper_round(0.0),
                utils.proper_round(0.0, 2),
                config,
                limitation,
            )
            for col, val in zip(cols, row):
                col.append(val)

        return cols
