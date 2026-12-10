"""BADAH cruise optimization and OPT table interpolation."""

import os
from math import isnan

import numpy as np

from pyBADA import atmosphere as atm

from .envelope import FlightEnvelope
from .model import BADAH


class Optimization(BADAH):
    """This class implements the BADAH optimization following the BADAH
    manual.

    :param AC: Aircraft object {BADAH}.
    :type AC: BadaHAircraft.
    """

    def __init__(self, AC):
        super().__init__(AC)
        self.flightEnvelope = FlightEnvelope(AC)
        self._opt_cache: dict[str, tuple[dict, int]] = {}

    def MRC(self, h, mass, deltaTemp, wS):
        """Computes the True Airspeed (TAS) representing Maximum Range Cruise
        (MRC) for given flight conditions.

        :param h: Altitude in meters [m].
        :param mass: Aircraft mass in kilograms [kg].
        :param deltaTemp: Deviation from ISA temperature in Kelvin [K].
        :param wS: Longitudinal wind speed (TAS) in meters per second [m/s].
        :type h: float
        :type mass: float
        :type deltaTemp: float
        :type wS: float
        :return: Maximum Range Cruise (MRC) speed in True Airspeed (TAS) [m/s].
        :rtype: float
        """
        theta, delta, sigma = atm.atmosphereProperties(
            h=h, deltaTemp=deltaTemp
        )
        Vmax = atm.cas2Tas(
            cas=self.flightEnvelope.VMax(), delta=delta, sigma=sigma
        )
        Pav = self.Pav(rating="MCNT", theta=theta, delta=delta)

        epsilon = 0.1
        TAS_list = np.arange(0, Vmax + epsilon, epsilon)

        TAS_MRC = []
        cost_MRC = []

        for TAS in TAS_list:
            Preq = self.Preq(sigma=sigma, tas=TAS, mass=mass)
            if Preq > Pav:
                continue

            CP = self.CP(Peng=Preq)
            ff = self.ff(delta=delta, CP=CP)
            TAS_MRC.append(TAS)
            cost_MRC.append((TAS + wS) / ff)

        if not cost_MRC:
            return float("nan")

        return TAS_MRC[cost_MRC.index(max(cost_MRC))]

    def LRC(self, h, mass, deltaTemp, wS):
        """Computes the True Airspeed (TAS) representing Long Range Cruise
        (LRC) for the given flight conditions.

        :param h: Altitude in meters [m].
        :param mass: Aircraft mass in kilograms [kg].
        :param deltaTemp: Deviation from ISA temperature in Kelvin [K].
        :param wS: Longitudinal wind speed (TAS) in meters per second [m/s].
        :type h: float
        :type mass: float
        :type deltaTemp: float
        :type wS: float
        :return: Long Range Cruise (LRC) speed in True Airspeed (TAS) [m/s].
        :rtype: float
        """
        MRC = self.MRC(mass=mass, h=h, deltaTemp=deltaTemp, wS=wS)
        if isnan(MRC):
            return float("nan")

        theta, delta, sigma = atm.atmosphereProperties(
            h=h, deltaTemp=deltaTemp
        )

        Preq = self.Preq(sigma=sigma, tas=MRC, mass=mass)
        CP = self.CP(Peng=Preq)
        ff = self.ff(delta=delta, CP=CP)
        SR_LRC = 0.99 * ((MRC + wS) / ff)

        Vmax = atm.cas2Tas(
            cas=self.flightEnvelope.VMax(), delta=delta, sigma=sigma
        )
        Pav = self.Pav(rating="MCNT", theta=theta, delta=delta)

        epsilon = 0.001
        TAS_list = np.arange(MRC, Vmax + epsilon, epsilon)

        TAS_LRC = []
        cost_LRC = []

        for TAS in TAS_list:
            Preq = self.Preq(sigma=sigma, tas=TAS, mass=mass)
            if Preq > Pav:
                continue

            CP = self.CP(Peng=Preq)
            ff = self.ff(delta=delta, CP=CP)
            SR = (TAS + wS) / ff
            cost_LRC.append(abs(SR - SR_LRC))
            TAS_LRC.append(TAS)

        if not cost_LRC:
            return float("nan")

        return TAS_LRC[cost_LRC.index(min(cost_LRC))]

    def MEC(self, h, mass, deltaTemp, wS):
        """Computes the True Airspeed (TAS) representing Maximum Endurance
        Cruise (MEC) for the given flight conditions.

        :param h: Altitude in meters [m].
        :param mass: Aircraft weight in kilograms [kg].
        :param deltaTemp: Deviation from ISA temperature in Kelvin [K].
        :param wS: Longitudinal wind speed (TAS) in meters per second [m/s].
        :type h: float
        :type mass: float
        :type deltaTemp: float
        :type wS: float
        :return: Maximum Endurance Cruise (MEC) speed in True Airspeed (TAS) [m/s].
        :rtype: float
        """
        theta, delta, sigma = atm.atmosphereProperties(
            h=h, deltaTemp=deltaTemp
        )
        Vmax = atm.cas2Tas(
            cas=self.flightEnvelope.VMax(), delta=delta, sigma=sigma
        )

        epsilon = 0.01
        TAS_list = np.arange(0, Vmax + epsilon, epsilon)

        ff_mec = []
        TAS_mec = []
        for TAS in TAS_list:
            Preq = self.Preq(sigma=sigma, tas=TAS, mass=mass)
            CP = self.CP(Peng=Preq)
            ff = self.ff(delta=delta, CP=CP)
            ff_mec.append(ff)
            TAS_mec.append(TAS)

        if not ff_mec:
            return float("nan")

        return TAS_mec[ff_mec.index(min(ff_mec))]

    def parseOPT(self, filename):
        """Parses BADAH OPT ASCII formatted files and stores data for each
        available delta temperature in the file.

        :param filename: Path to the ___.OPT ASCII formatted file.
        :type filename: str
        :return: Dictionary of delta temperature values and corresponding data
            from the OPT file.
        :rtype: dict
        """
        if filename in self._opt_cache:
            cached_dict, cached_cols = self._opt_cache[filename]
            self.tableDimensionColumns = cached_cols
            return cached_dict

        with open(filename, "r") as file:
            lines = file.readlines()

        DeltaTempPos = {}
        for k, line in enumerate(lines):
            if "DeltaT:" in line:
                DeltaTempPos[int(line.split(":")[1].strip())] = k

        self.tableTypes = lines[7].split(":")[1].strip()
        self.tableDimension = lines[9].split(":")[1].strip()

        DeltaTempDict = {}

        if self.tableTypes == "3D":
            dims = self.tableDimension.split("x")
            self.DeltaTempNum = int(dims[0])
            self.tableDimensionRows = int(dims[1])
            self.tableDimensionColumns = int(dims[2])

            for deltaTemp, pos in DeltaTempPos.items():
                var_1 = []
                var_3 = []

                startIdx = pos + 1
                var_2 = [
                    float(i)
                    for i in lines[startIdx].split("|")[1].split()
                ]

                for j in range(
                    startIdx + 3, startIdx + 3 + self.tableDimensionRows
                ):
                    left, right = lines[j].split("|")
                    var_1.append(float(left.strip()))
                    var_3.extend(
                        float("nan") if token == "-" else float(token)
                        for token in right.split()
                    )

                DeltaTempDict[deltaTemp] = [var_1, var_2, var_3]

        self._opt_cache[filename] = (DeltaTempDict, self.tableDimensionColumns)
        return DeltaTempDict

    def findNearestIdx(self, value, array):
        """Finds the nearest index or indices for a given value in a sorted
        array.

        :param value: The value to find the nearest match for.
        :param array: The sorted array of values.
        :type value: float
        :type array: list[float]
        :return: Nearest index or a two-element list of bracketing indices.
        :rtype: int or list[int]
        """
        idx = int(np.searchsorted(array, value, side="left"))

        if idx == len(array):
            return idx - 1
        if idx == 0 or value == array[idx]:
            return idx
        return [idx - 1, idx]

    def calculateOPTparam(self, var_1, var_2, detaTauList):
        """Calculates the interpolated value of an OPT parameter based on two
        optimizing factors.

        :param var_1: The first optimizing factor.
        :param var_2: The second optimizing factor.
        :param detaTauList: List of values belonging to the specified delta
            temperature from the OPT file.
        :type var_1: float
        :type var_2: float
        :type detaTauList: list
        :return: Interpolated or exact OPT value based on the input factors.
        :rtype: float
        """
        var_1_list, var_2_list, var_3_list = detaTauList
        cols = self.tableDimensionColumns

        nearestIdx_1 = np.array(self.findNearestIdx(var_1, var_1_list))
        nearestIdx_2 = np.array(self.findNearestIdx(var_2, var_2_list))

        if nearestIdx_1.size == 1 and nearestIdx_2.size == 1:
            return var_3_list[int(nearestIdx_1) * cols + int(nearestIdx_2)]

        if nearestIdx_1.size == 1 and nearestIdx_2.size == 2:
            r = int(nearestIdx_1)
            c0, c1 = int(nearestIdx_2[0]), int(nearestIdx_2[1])
            return np.interp(
                var_2,
                [var_2_list[c0], var_2_list[c1]],
                [var_3_list[r * cols + c0], var_3_list[r * cols + c1]],
            )

        if nearestIdx_1.size == 2 and nearestIdx_2.size == 1:
            r0, r1 = int(nearestIdx_1[0]), int(nearestIdx_1[1])
            c = int(nearestIdx_2)
            return np.interp(
                var_1,
                [var_1_list[r0], var_1_list[r1]],
                [var_3_list[r0 * cols + c], var_3_list[r1 * cols + c]],
            )

        r0, r1 = int(nearestIdx_1[0]), int(nearestIdx_1[1])
        c0, c1 = int(nearestIdx_2[0]), int(nearestIdx_2[1])
        x2 = [var_2_list[c0], var_2_list[c1]]

        interpVar_1 = np.interp(
            var_2, x2, [var_3_list[r0 * cols + c0], var_3_list[r0 * cols + c1]]
        )
        interpVar_2 = np.interp(
            var_2, x2, [var_3_list[r1 * cols + c0], var_3_list[r1 * cols + c1]]
        )
        return np.interp(
            var_1, [var_1_list[r0], var_1_list[r1]], [interpVar_1, interpVar_2]
        )

    def getOPTParam(self, optParam, var_1, var_2, deltaTemp):
        """Retrieves the value of the specified optimization parameter (e.g.,
        LRC, MEC, MRC) from the BADAH OPT file, either directly or through
        interpolation based on the given flight conditions.

        :param optParam: Name of the optimization parameter file {LRC, MEC, MRC}.
        :param var_1: First optimizing factor (e.g., altitude [ft]).
        :param var_2: Second optimizing factor (e.g., mass [kg]).
        :param deltaTemp: Deviation from ISA temperature [K].
        :type optParam: str
        :type var_1: float
        :type var_2: float
        :type deltaTemp: float
        :return: The optimization parameter value.
        :rtype: float
        """
        filename = os.path.join(
            self.AC.filePath,
            self.AC.acName,
            f"{optParam}.OPT",
        )
        if not os.path.isfile(filename):
            searched = getattr(self.AC, "SearchedACName", None)
            if searched:
                alt = os.path.join(
                    self.AC.filePath, searched, f"{optParam}.OPT"
                )
                if os.path.isfile(alt):
                    filename = alt

        detaTauDict = self.parseOPT(filename=filename)

        if deltaTemp in detaTauDict:
            return self.calculateOPTparam(var_1, var_2, detaTauDict[deltaTemp])

        delta_keys = list(detaTauDict)
        nearestIdx = np.array(self.findNearestIdx(deltaTemp, delta_keys))

        if nearestIdx.size == 1:
            key = delta_keys[int(nearestIdx)]
            return self.calculateOPTparam(var_1, var_2, detaTauDict[key])

        key_1 = delta_keys[int(nearestIdx[0])]
        key_2 = delta_keys[int(nearestIdx[1])]
        optVal_1 = self.calculateOPTparam(var_1, var_2, detaTauDict[key_1])
        optVal_2 = self.calculateOPTparam(var_1, var_2, detaTauDict[key_2])
        return np.interp(deltaTemp, [key_1, key_2], [optVal_1, optVal_2])
