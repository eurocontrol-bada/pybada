"""BADA3 Performance Table Data (PTD) generator."""

from math import asin, atan

from pyBADA import atmosphere as atm
from pyBADA import constants as const
from pyBADA import conversions as conv
from pyBADA import utils

from .arpm import ARPM
from .envelope import FlightEnvelope
from .model import BADA3

_CLIMB_HEADER = [
    " FL[-] T[K] p[Pa] rho[kg/m3] a[m/s] TAS[kt] CAS[kt]    M[-] mass[kg] Thrust[N] Drag[N] Fuel[kgm] ESF[-] ROC[fpm] TDC[N]  PWC[-]\n"
]
_CLIMB_ROW_FMT = (
    "%6d %3.0f %6.0f %7.3f %7.0f %8.2f %8.2f %7.2f "
    "%6.0f %9.0f %9.0f %7.1f %7.2f %7.0f %8.0f %7.2f \n"
)

_DESCENT_HEADER = [
    " FL[-] T[K] p[Pa] rho[kg/m3] a[m/s] TAS[kt] CAS[kt]    M[-] mass[kg] Thrust[N] Drag[N] Fuel[kgm] ESF[-] ROD[fpm] TDC[N] gammaTAS[deg]\n"
]
_DESCENT_ROW_FMT = (
    "%6d %3.0f %6.0f %7.3f %7.0f %8.2f %8.2f %7.2f "
    "%6.0f %9.0f %9.0f %7.1f %7.2f %7.0f %8.0f %8.2f \n"
)


def _build_mass_list(mass_dict):
    """Build standard BADA3 low/nominal/high mass list [kg]."""
    massLow = (
        mass_dict["minimum"]
        if 1.2 * mass_dict["minimum"] > mass_dict["reference"]
        else 1.2 * mass_dict["minimum"]
    )
    return [massLow, mass_dict["reference"], mass_dict["maximum"]]


def _build_altitude_list(max_alt_ft, cast_final_int=True):
    """Build standard BADA3 PTD/PTF altitude grid [ft]."""
    altitudes = list(range(0, 2000, 500))
    altitudes.extend(range(2000, 4000, 1000))
    if int(max_alt_ft) < 30000:
        altitudes.extend(range(4000, int(max_alt_ft), 2000))
    else:
        altitudes.extend(range(4000, 30000, 2000))
        altitudes.extend(range(29000, int(max_alt_ft), 2000))
    altitudes.append(int(max_alt_ft) if cast_final_int else max_alt_ft)
    return altitudes


class PTD(BADA3):
    """This class implements the PTD file creator for BADA3 aircraft following
    BADA3 manual.

    :param AC: Aircraft object {BADA3}.
    :type AC: Bada3Aircraft.
    """

    def __init__(self, AC):
        super().__init__(AC)
        self.flightEnvelope = FlightEnvelope(AC)
        self.ARPM = ARPM(AC)

    def create(self, deltaTemp, saveToPath):
        """Creates a BADA3 PTD file for low, medium, and high mass levels."""
        massList = _build_mass_list(self.AC.mass)
        altitudeList = _build_altitude_list(self.AC.hmo, cast_final_int=True)

        CLList = [
            self.PTD_climb(
                mass=mass, altitudeList=altitudeList, deltaTemp=deltaTemp
            )
            for mass in massList
        ]
        DESList_med = self.PTD_descent(
            mass=self.AC.mass["reference"],
            altitudeList=altitudeList,
            deltaTemp=deltaTemp,
        )

        self.save2PTD(
            saveToPath=saveToPath,
            CLList_low=CLList[0],
            CLList_med=CLList[1],
            CLList_high=CLList[2],
            DESList_med=DESList_med,
            deltaTemp=deltaTemp,
        )

    def save2PTD(
        self,
        saveToPath,
        CLList_low,
        CLList_med,
        CLList_high,
        DESList_med,
        deltaTemp,
    ):
        """Saves BADA3 PTD data to file."""
        ISA = utils.format_isa_suffix(deltaTemp)
        acName = self.AC.acName.ljust(6, "_")
        filename = utils.ensure_output_path(
            saveToPath, f"{acName}_ISA{ISA}.PTD"
        )

        CLList_low = utils.nan_to_zero(CLList_low)
        CLList_med = utils.nan_to_zero(CLList_med)
        CLList_high = utils.nan_to_zero(CLList_high)
        DESList_med = utils.nan_to_zero(DESList_med)

        with open(filename, "w") as file:
            file.write(
                "BADA PERFORMANCE FILE RESULTS\n"
                "=============================\n"
                "=============================\n\n"
            )
            for idx, (title, cols) in enumerate(
                (
                    ("Low mass CLIMBS", CLList_low),
                    ("Medium mass CLIMBS", CLList_med),
                    ("High mass CLIMBS", CLList_high),
                )
            ):
                utils.write_ptd_section(
                    file=file,
                    title=title,
                    header_lines=_CLIMB_HEADER,
                    row_fmt=_CLIMB_ROW_FMT,
                    columns=cols,
                    leading_newlines="" if idx == 0 else "\n\n",
                )

            utils.write_ptd_section(
                file=file,
                title="Medium mass DESCENTS",
                header_lines=_DESCENT_HEADER,
                row_fmt=_DESCENT_ROW_FMT,
                columns=DESList_med,
                leading_newlines="\n",
            )
            file.write("\nTDC stands for (Thrust - Drag) * Cred\n")

    def PTD_climb(self, mass, altitudeList, deltaTemp):
        """Calculates the BADA3 PTD data for the climb phase."""
        cols = [[] for _ in range(16)]
        phase = "cl"

        Vcl1 = min(self.AC.V1[phase], conv.kt2ms(250))
        Vcl2 = self.AC.V2[phase]
        Mcl = self.AC.M[phase]
        schedule = [Vcl1, Vcl2, Mcl]
        crossAlt = atm.crossOver(cas=Vcl2, Mach=Mcl)
        rounded_mass = utils.proper_round(mass)

        for h in altitudeList:
            H_m = conv.ft2m(h)
            theta, delta, sigma = atm.atmosphereProperties(
                h=H_m, deltaTemp=deltaTemp
            )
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
            a = atm.aSound(theta=theta)

            config = self.flightEnvelope.getConfig(
                h=H_m, phase="Climb", v=cas, mass=mass, deltaTemp=deltaTemp
            )
            Thrust = self.Thrust(
                rating="MCMB", v=tas, h=H_m, config=config, deltaTemp=deltaTemp
            )
            ff = self.ff(flightPhase="Climb", v=tas, h=H_m, T=Thrust) * 60
            CL = self.CL(tas=tas, sigma=sigma, mass=mass)
            CD = self.CD(CL=CL, config=config)
            Drag = self.D(tas=tas, sigma=sigma, CD=CD)

            CPowRed = self.reducedPower(h=H_m, mass=mass, deltaTemp=deltaTemp)
            TDC = (Thrust - Drag) * CPowRed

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
                        reducedPower=True,
                    )
                )
                * 60
            )

            row = (
                utils.proper_round(h / 100),
                utils.proper_round(theta * const.temp_0),
                utils.proper_round(delta * const.p_0),
                utils.proper_round(sigma * const.rho_0, 3),
                utils.proper_round(a),
                utils.proper_round(conv.ms2kt(tas), 2),
                utils.proper_round(conv.ms2kt(cas), 2),
                utils.proper_round(M, 2),
                rounded_mass,
                utils.proper_round(Thrust),
                utils.proper_round(Drag),
                utils.proper_round(ff, 1),
                utils.proper_round(ESF, 2),
                utils.proper_round(ROCD),
                utils.proper_round(TDC),
                utils.proper_round(CPowRed, 2),
            )
            for col, val in zip(cols, row):
                col.append(val)

        return cols

    def PTD_descent(self, mass, altitudeList, deltaTemp):
        """Calculates the BADA3 PTD data for the descent phase."""
        cols = [[] for _ in range(16)]
        phase = "des"

        Vdes1 = min(self.AC.V1[phase], conv.kt2ms(250))
        Vdes2 = self.AC.V2[phase]
        Mdes = self.AC.M[phase]
        schedule = [Vdes1, Vdes2, Mdes]
        crossAlt = atm.crossOver(cas=Vdes2, Mach=Mdes)
        rounded_mass = utils.proper_round(mass)

        for h in altitudeList:
            H_m = conv.ft2m(h)
            theta, delta, sigma = atm.atmosphereProperties(
                h=H_m, deltaTemp=deltaTemp
            )
            cas, _ = self.ARPM.descentSpeed(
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
            a = atm.aSound(theta=theta)

            CL = self.CL(tas=tas, sigma=sigma, mass=mass)
            config = self.flightEnvelope.getConfig(
                h=H_m, phase="Descent", v=cas, mass=mass, deltaTemp=deltaTemp
            )
            CD = self.CD(CL=CL, config=config)
            Drag = self.D(tas=tas, sigma=sigma, CD=CD)

            eff_config = (
                "CR"
                if self.AC.engineType in ("PISTON", "ELECTRIC")
                else config
            )
            Thrust = self.Thrust(
                rating="LIDL",
                v=tas,
                h=H_m,
                config=eff_config,
                deltaTemp=deltaTemp,
            )
            ff = (
                self.ff(
                    flightPhase="Descent",
                    v=tas,
                    h=H_m,
                    T=Thrust,
                    config=eff_config,
                    adapted=False,
                )
                * 60
            )
            TDC = Thrust - Drag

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

            tau_const = (theta * const.temp_0) / (
                theta * const.temp_0 - deltaTemp
            )
            dhdt = conv.ft2m(ROCD / 60) * tau_const
            gamma = conv.rad2deg(
                atan(dhdt / tas) if self.AC.drone else asin(dhdt / tas)
            )

            row = (
                utils.proper_round(h / 100),
                utils.proper_round(theta * const.temp_0),
                utils.proper_round(delta * const.p_0),
                utils.proper_round(sigma * const.rho_0, 3),
                utils.proper_round(a),
                utils.proper_round(conv.ms2kt(tas), 2),
                utils.proper_round(conv.ms2kt(cas), 2),
                utils.proper_round(M, 2),
                rounded_mass,
                utils.proper_round(Thrust),
                utils.proper_round(Drag),
                utils.proper_round(ff, 1),
                utils.proper_round(ESF, 2),
                utils.proper_round(-ROCD),
                utils.proper_round(TDC),
                utils.proper_round(gamma, 2),
            )
            for col, val in zip(cols, row):
                col.append(val)

        return cols
