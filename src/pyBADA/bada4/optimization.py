"""BADA4 cruise optimization and OPT table interpolation."""

import os
from math import isnan, pow, sqrt

import numpy as np

from pyBADA import atmosphere as atm
from pyBADA import constants as const
from pyBADA import conversions as conv
from pyBADA import utils

from .envelope import FlightEnvelope
from .model import BADA4


class Optimization(BADA4):
    """This class implements the BADA4 optimization following the BADA4
    manual.

    :param AC: Aircraft object {BADA4}.
    :type AC: Bada4Aircraft.
    """

    def __init__(self, AC):
        super().__init__(AC)
        self.flightEnvelope = FlightEnvelope(AC)
        self._opt_cache: dict[str, dict] = {}

    def CCI(self, theta, delta, cI):
        """Computes the cost index coefficient [-]."""
        if self.AC.BADAVersion == "4.2":
            return (
                (cI / 60.0)
                * self.AC.LHV
                / (self.AC.MTOW * delta * const.g * const.a_0 * sqrt(theta))
            )
        if self.AC.BADAVersion in ("4.3", "DUMMY"):
            return (
                (cI / 60.0)
                * self.AC.LHV
                / (
                    self.AC.MTOW
                    * pow(delta, self.AC.p_delta)
                    * const.g
                    * const.a_0
                    * pow(theta, self.AC.p_theta)
                )
            )
        return float("nan")

    def CW(self, mass, delta):
        """Computes the weight coefficient [-]."""
        return mass / (self.AC.MTOW * delta)

    def SR(self, M, CF):
        """Computes the specific range (SR) [-]."""
        return M / CF

    def econMach(self, theta, delta, mass, deltaTemp, cI, wS):
        """Computes the economic Mach number for a given cost index."""
        HLid = 0
        LG = "LGUP"

        ccI = self.CCI(cI=cI, delta=delta, theta=theta)
        Mws = atm.tas2Mach(v=wS, theta=theta)

        Mmin = self.flightEnvelope.minMbuffet(
            theta=theta, delta=delta, mass=mass, HLid=HLid, LG=LG
        )
        Mmax = self.flightEnvelope.maxMbuffet(
            delta=delta, mass=mass, HLid=HLid, LG=LG
        )
        if Mmin is None or Mmax is None:
            return float("nan")

        epsilon = 0.001
        M_list = np.arange(Mmin, Mmax + epsilon, epsilon)

        M_econ = []
        cost_econ = []
        for M in M_list:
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
            if Drag > ThrustMax:
                continue

            CT = self.CT(Thrust=Drag, delta=delta)
            CF = self.CF(
                CT=CT, delta=delta, theta=theta, M=M, deltaTemp=deltaTemp
            )
            M_econ.append(M)
            cost_econ.append(self.SR(M=M + Mws, CF=ccI + CF))

        if not cost_econ:
            return float("nan")

        econM = M_econ[cost_econ.index(max(cost_econ))]
        return utils.proper_round(econM, 10)

    def MRC(self, theta, delta, mass, deltaTemp, wS):
        """Computes the Maximum Range Cruise (MRC) Mach number."""
        mrcM = self.econMach(
            cI=0.0,
            theta=theta,
            delta=delta,
            mass=mass,
            deltaTemp=deltaTemp,
            wS=wS,
        )
        return float("nan") if isnan(mrcM) else mrcM

    def LRC(self, theta, delta, mass, deltaTemp, wS):
        """Computes the Long Range Cruise (LRC) Mach number."""
        Mws = atm.tas2Mach(v=wS, theta=theta)
        MRC = self.MRC(
            theta=theta, delta=delta, mass=mass, deltaTemp=deltaTemp, wS=wS
        )
        if isnan(MRC):
            return float("nan")

        HLid = 0
        LG = "LGUP"

        CL = self.CL(M=MRC, delta=delta, mass=mass)
        CD = self.CD(M=MRC, CL=CL, HLid=HLid, LG=LG)
        Drag = self.D(M=MRC, delta=delta, CD=CD)
        CT = self.CT(Thrust=Drag, delta=delta)
        CF = self.CF(
            CT=CT, delta=delta, theta=theta, M=MRC, deltaTemp=deltaTemp
        )
        SR_LRC = 0.99 * self.SR(M=MRC + Mws, CF=CF)

        Mmax = self.flightEnvelope.maxMbuffet(
            delta=delta, mass=mass, HLid=HLid, LG=LG
        )
        if Mmax is None:
            return float("nan")

        epsilon = 0.001
        M_list = np.arange(MRC, Mmax + epsilon, epsilon)

        M_LRC = []
        cost_LRC = []
        for M in M_list:
            CL = self.CL(M=M, delta=delta, mass=mass)
            CL_max = self.CLmax(M=M, HLid=HLid, LG=LG)
            if CL > CL_max:
                continue

            CD = self.CD(M=M, CL=CL, HLid=HLid, LG=LG)
            Drag = self.D(M=M, delta=delta, CD=CD)
            ThrustMax = self.Thrust(
                rating="MCRZ",
                delta=delta,
                theta=theta,
                M=M,
                deltaTemp=deltaTemp,
            )
            if Drag > ThrustMax:
                continue

            CT = self.CT(Thrust=Drag, delta=delta)
            CF = self.CF(
                CT=CT, delta=delta, theta=theta, M=M, deltaTemp=deltaTemp
            )
            SR = self.SR(M=M + Mws, CF=CF)
            cost_LRC.append(abs(SR - SR_LRC))
            M_LRC.append(M)

        if not cost_LRC:
            return float("nan")

        return M_LRC[cost_LRC.index(min(cost_LRC))]

    def MEC(self, theta, delta, mass, deltaTemp, wS):
        """Computes the Maximum Endurance Cruise (MEC) Mach number."""
        HLid = 0
        LG = "LGUP"

        Mmin = self.flightEnvelope.minMbuffet(
            theta=theta, delta=delta, mass=mass, HLid=HLid, LG=LG
        )
        Mmax = self.flightEnvelope.maxMbuffet(
            delta=delta, mass=mass, HLid=HLid, LG=LG
        )
        if Mmin is None or Mmax is None:
            return float("nan")

        epsilon = 0.001
        M_list = np.arange(Mmin, Mmax + epsilon, epsilon)

        M_mec = []
        CF_mec = []
        for M in M_list:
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
            if Drag > ThrustMax:
                continue

            CT = self.CT(Thrust=Drag, delta=delta)
            CF = self.CF(
                CT=CT, delta=delta, theta=theta, M=M, deltaTemp=deltaTemp
            )
            CF_mec.append(CF)
            M_mec.append(M)

        if not CF_mec:
            return float("nan")

        mecM = M_mec[CF_mec.index(min(CF_mec))]
        return utils.proper_round(mecM, 10)

    def optAltitude(self, M, mass, deltaTemp):
        """Computes the optimum altitude [ft] for a given Mach and mass."""
        HLid = 0
        LG = "LGUP"

        Hmax = self.flightEnvelope.maxAltitude(
            HLid=HLid, LG=LG, M=M, deltaTemp=deltaTemp, mass=mass, nz=1.0
        )

        epsilon = 100
        H_list = np.arange(0, Hmax, epsilon)

        H_opt = []
        cost_opt = []
        for H in H_list:
            theta, delta, _ = atm.atmosphereProperties(
                h=H, deltaTemp=deltaTemp
            )

            Mmin = self.flightEnvelope.minMbuffet(
                theta=theta, delta=delta, mass=mass, HLid=HLid, LG=LG
            )
            Mmax = self.flightEnvelope.maxMbuffet(
                delta=delta, mass=mass, HLid=HLid, LG=LG
            )
            if Mmin is None or Mmax is None or M < Mmin or M > Mmax:
                continue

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
            if Drag > ThrustMax:
                continue

            CT = self.CT(Thrust=Drag, delta=delta)
            ff = self.ff(
                CT=CT, delta=delta, theta=theta, M=M, deltaTemp=deltaTemp
            )
            a = atm.aSound(theta=theta)

            H_opt.append(H)
            cost_opt.append((M * a) / ff)

        if not cost_opt:
            return float("nan")

        optH = conv.m2ft(H_opt[cost_opt.index(max(cost_opt))])
        if optH < 2000.0:
            return 2000.0
        return utils.proper_round(optH, 10)

    @staticmethod
    def _find_nearest(value, array):
        """Return nearest index or two bracketing indices in a sorted array."""
        idx = int(np.searchsorted(array, value, side="left"))
        if idx == len(array):
            return idx - 1
        if idx == 0 or value == array[idx]:
            return idx
        return [idx - 1, idx]

    def _load_opt_table(self, filename):
        """Parse and cache a BADA4 1D or 2D .OPT file."""
        if filename in self._opt_cache:
            return self._opt_cache[filename]

        with open(filename, "r") as file:
            lines = file.readlines()

        table_type = lines[8].split(":")[1].strip()
        table_dim = lines[10].split(":")[1].strip()

        var_1 = []
        var_2 = []
        var_3 = []
        cols = 0
        rows = 0

        if table_type == "2D":
            cols = int(table_dim.split("x")[0])
            rows = int(table_dim.split("x")[1])
            var_2 = [float(i) for i in lines[13].split("|")[1].split()]

            for j in range(16, 16 + rows):
                left, right = lines[j].split("|")
                var_1.append(float(left.strip()))
                var_3.extend(
                    float("nan") if token == "---" else float(token)
                    for token in right.split()
                )

        elif table_type == "1D":
            rows = int(table_dim.split("x")[0])
            cols = int(table_dim.split("x")[1])
            for j in range(15, 15 + rows):
                left, right = lines[j].split("|")
                var_1.append(float(left.strip()))
                var_2.append(float(right.strip()))

        table = {
            "type": table_type,
            "dim": table_dim,
            "cols": cols,
            "rows": rows,
            "var_1": var_1,
            "var_2": var_2,
            "var_3": var_3,
        }
        self._opt_cache[filename] = table
        return table

    def getOPTParam(self, optParam, var_1, var_2=None):
        """Returns the interpolated value of an optimization (OPT) parameter
        from a BADA4 OPT file {LRC, MEC, MRC, ECON, OPTALT}."""
        filename = os.path.join(
            self.AC.filePath, self.AC.acName, f"{optParam}.OPT"
        )
        if not os.path.isfile(filename):
            searched = getattr(self.AC, "SearchedACName", None)
            if searched:
                alt = os.path.join(
                    self.AC.filePath, searched, f"{optParam}.OPT"
                )
                if os.path.isfile(alt):
                    filename = alt

        table = self._load_opt_table(filename)
        self.tableTypes = table["type"]
        self.tableDimension = table["dim"]
        self.tableDimensionColumns = table["cols"]
        self.tableDimensionRows = table["rows"]
        self.var_1 = table["var_1"]
        self.var_2 = table["var_2"]
        self.var_3 = table["var_3"]

        if table["type"] == "2D":
            if var_2 is None:
                return float("nan")

            cols = table["cols"]
            v1_list, v2_list, v3_list = (
                table["var_1"],
                table["var_2"],
                table["var_3"],
            )
            idx1 = np.array(self._find_nearest(var_1, v1_list))
            idx2 = np.array(self._find_nearest(var_2, v2_list))

            if idx1.size == 1 and idx2.size == 1:
                return v3_list[int(idx1) * cols + int(idx2)]

            if idx1.size == 1 and idx2.size == 2:
                r = int(idx1)
                c0, c1 = int(idx2[0]), int(idx2[1])
                return np.interp(
                    var_2,
                    [v2_list[c0], v2_list[c1]],
                    [v3_list[r * cols + c0], v3_list[r * cols + c1]],
                )

            if idx1.size == 2 and idx2.size == 1:
                r0, r1 = int(idx1[0]), int(idx1[1])
                c = int(idx2)
                return np.interp(
                    var_1,
                    [v1_list[r0], v1_list[r1]],
                    [v3_list[r0 * cols + c], v3_list[r1 * cols + c]],
                )

            r0, r1 = int(idx1[0]), int(idx1[1])
            c0, c1 = int(idx2[0]), int(idx2[1])
            x2 = [v2_list[c0], v2_list[c1]]
            interp1 = np.interp(
                var_2, x2, [v3_list[r0 * cols + c0], v3_list[r0 * cols + c1]]
            )
            interp2 = np.interp(
                var_2, x2, [v3_list[r1 * cols + c0], v3_list[r1 * cols + c1]]
            )
            return np.interp(
                var_1, [v1_list[r0], v1_list[r1]], [interp1, interp2]
            )

        if table["type"] == "1D":
            v1_list, v2_list = table["var_1"], table["var_2"]
            idx1 = np.array(self._find_nearest(var_1, v1_list))
            if idx1.size == 1:
                return v2_list[int(idx1)]
            r0, r1 = int(idx1[0]), int(idx1[1])
            return np.interp(
                var_1, [v1_list[r0], v1_list[r1]], [v2_list[r0], v2_list[r1]]
            )

        return float("nan")
