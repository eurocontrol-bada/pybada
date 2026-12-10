"""
Generic flight trajectory module
"""

import datetime
import os

import pandas as pd
import simplekml

from pyBADA import conversions as conv

_TRAJECTORY_COLUMNS = (
    "Hp",  # Pressure altitude [ft]
    "TAS",  # True Airspeed [kt]
    "CAS",  # Calibrated Airspeed [kt]
    "GS",  # Ground Speed [kt]
    "M",  # Mach number [-]
    "ROCD",  # Rate of Climb/Descent [ft/min]
    "ESF",  # Energy Share Factor [-]
    "FUEL",  # Fuel flow rate [kg/s]
    "FUELCONSUMED",  # Total fuel consumed [kg]
    "Preq",  # Required power [W]
    "Peng",  # Generated power [W]
    "Pav",  # Available power [W]
    "slope",  # Flight path slope [degrees]
    "acc",  # Acceleration [m/s^2]
    "THR",  # Thrust [N]
    "DRAG",  # Drag force [N]
    "config",  # Aircraft aerodynamic configuration
    "HLid",  # High Lift Device deployment level [-]
    "LG",  # Landing gear deployment status
    "mass",  # Aircraft mass [kg]
    "LAT",  # Geographical latitude [degrees]
    "LON",  # Geographical longitude [degrees]
    "HDGTrue",  # True heading [degrees]
    "HDGMagnetic",  # Magnetic heading [degrees]
    "time",  # Time flown [s]
    "dist",  # Distance traveled [NM]
    "comment",  # Optional comment about the flight segment
    "BankAngle",  # Bank angle during the turn [degrees]
    "ROT",  # Rate of turn [degrees/s]
)

_HEADER_PREFIX = [
    "Hp [ft]",
    "TAS [kt]",
    "CAS [kt]",
    "GS [kt]",
    "M [-]",
    "acc [m/s^2]",
    "ROCD [ft/min]",
    "ESF []",
]

_HEADER_GEO = [
    "LAT [deg]",
    "LON [deg]",
    "HDG True [deg]",
    "HDG Magnetic [deg]",
]

_HEADER_SUFFIX = [
    "bankAngle [deg]",
    " ROT [deg/s]",
    "COMMENT",
]

_HEADER_FAMILY_MIDDLE = {
    "BADA3": [
        "FUEL [kg/s]",
        "FUELCONSUMED [kg]",
        "THR [N]",
        " DRAG [N]",
        "t [s]",
        "d [NM]",
        "slope [deg]",
        "m [kg]",
        "config",
    ],
    "BADA4": [
        "FUEL [kg/s]",
        "FUELCONSUMED [kg]",
        "THR [N]",
        " DRAG [N]",
        "t [s]",
        "d [NM]",
        "slope [deg]",
        "m [kg]",
        "config",
        "HLid",
        "LG",
    ],
    "BADAH": [
        "FUEL [kg/s]",
        "FUELCONSUMED [kg]",
        "Peng [W]",
        "Preq [W]",
        "Pav [W]",
        "t [s]",
        "d [NM]",
        "slope [deg]",
        "m [kg]",
    ],
    "BADAE": [
        "Pmec [W]",
        "Pelc [W]",
        "Pbat, [W]",
        "SOCr [%/h]",
        "SOC [%]",
        "Ibat [A]",
        "Vbat [V];",
        "Vgbat [V]",
        "t [s]",
        "d [NM]",
        "slope [deg]",
        "m [kg]",
    ],
}


def _create_export_dir(saveToPath: str) -> str:
    """Create a timestamped export subdirectory and return its path."""
    timestamp = datetime.datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
    filepath = os.path.join(saveToPath, f"export_{timestamp}")
    os.makedirs(filepath, exist_ok=True)
    return filepath


def _get_custom_header(AC, columns) -> list[str]:
    """Build export column headers for the aircraft's BADA family."""
    family = AC.BADAFamily
    if family.BADA3:
        middle = _HEADER_FAMILY_MIDDLE["BADA3"]
    elif family.BADA4:
        middle = _HEADER_FAMILY_MIDDLE["BADA4"]
    elif family.BADAH:
        middle = _HEADER_FAMILY_MIDDLE["BADAH"]
    elif family.BADAE:
        middle = _HEADER_FAMILY_MIDDLE["BADAE"]
    else:
        raise ValueError("Unknown BADA family on aircraft object.")

    geo = _HEADER_GEO if ("LAT" in columns and "LON" in columns) else []
    return _HEADER_PREFIX + middle + geo + _HEADER_SUFFIX


class FlightTrajectory:
    """This class implements the flight trajectory module and handles all the
    operations on the flight trajectory."""

    def __init__(self):
        self.flightData = {}

    def __bool__(self):
        """Defines the 'truthiness' of the object."""
        return bool(self.flightData)

    def createFT(self):
        """Creates and returns an empty DataFrame for storing aircraft flight
        trajectory data.

        :returns: An empty DataFrame for flight trajectory data.
        :rtype: pd.DataFrame
        """
        return pd.DataFrame(columns=list(_TRAJECTORY_COLUMNS))

    @staticmethod
    def createFlightTrajectoryDataframe(flight_data):
        """Creates a pandas DataFrame from flight trajectory data, padding
        shorter lists with None without mutating the input dictionary.

        :param flight_data: Dictionary mapping parameter names to lists.
        :type flight_data: dict
        :returns: A pandas DataFrame representing the flight trajectory.
        :rtype: pd.DataFrame
        """
        max_length = max(
            (
                len(lst) if isinstance(lst, list) else 0
                for key, lst in flight_data.items()
                if key != "Aircraft"
            ),
            default=0,
        )

        padded = {
            key: (
                lst + [None] * (max_length - len(lst))
                if isinstance(lst, list)
                else [None] * max_length
            )
            for key, lst in flight_data.items()
        }

        flightTrajectory = pd.DataFrame(padded)

        has_nested_lists = any(
            isinstance(v, list)
            for col in padded.values()
            for v in col
        )
        if has_nested_lists:
            return flightTrajectory.explode(list(padded.keys()))
        return flightTrajectory

    def getACList(self):
        """Returns a list of aircraft present in the flight trajectory object."""
        return list(self.flightData.keys())

    def addFT(self, AC, flightTrajectory):
        """Adds or overwrites the flight trajectory DataFrame for an aircraft."""
        self.flightData[AC] = flightTrajectory

    def getFT(self, AC):
        """Returns the flight trajectory DataFrame for a specific aircraft."""
        return self.flightData.get(AC)

    def getAllValues(self, AC, parameter):
        """Retrieves all values for a specific parameter from the aircraft's
        flight trajectory."""
        df = self.getFT(AC)
        if df is None or parameter not in df.columns:
            return []
        return df[parameter].tolist()

    def getFinalValue(self, AC, parameter):
        """Retrieves the last value for a parameter or list of parameters."""
        df = self.getFT(AC)

        if isinstance(parameter, list):
            if df is None or df.empty:
                return [None] * len(parameter)
            return [
                df[param].iloc[-1] if param in df.columns else None
                for param in parameter
            ]

        if df is None or df.empty or parameter not in df.columns:
            return None
        return df[parameter].iloc[-1]

    def append(self, AC, flightTrajectoryToAppend, overwriteLastRow=False):
        """Appends two consecutive flight trajectories and adjusts cumulative
        fields (time, dist, FUELCONSUMED)."""
        if flightTrajectoryToAppend is None:
            return

        flightTrajectory = self.getFT(AC)
        if flightTrajectory is not None:
            flightTrajectory = flightTrajectory.dropna(axis=1, how="all")

        to_append = flightTrajectoryToAppend.dropna(axis=1, how="all").copy()

        cumulative_columns = ("time", "dist", "FUELCONSUMED")

        if flightTrajectory is not None and not flightTrajectory.empty:
            offset_values = {
                col: float(flightTrajectory[col].iloc[-1])
                for col in cumulative_columns
                if col in flightTrajectory.columns and col in to_append.columns
            }

            if overwriteLastRow:
                flightTrajectory = flightTrajectory.iloc[:-1]

            for col, offset in offset_values.items():
                to_append[col] = to_append[col].astype(float) + offset

            flightTrajectoryCombined = pd.concat(
                [flightTrajectory, to_append], ignore_index=True
            )
        else:
            flightTrajectoryCombined = to_append.reset_index(drop=True)

        self.addFT(AC, flightTrajectoryCombined)

    def cut(self, AC, parameter, threshold, direction="BELOW"):
        """Cuts the aircraft's flight trajectory based on a parameter threshold.

        :param direction: 'ABOVE' removes values >= threshold, 'BELOW' removes
            values <= threshold.
        """
        flightTrajectory = self.getFT(AC)
        if flightTrajectory is None:
            return

        if direction == "ABOVE":
            flightTrajectoryCut = flightTrajectory[
                flightTrajectory[parameter] < threshold
            ]
        elif direction == "BELOW":
            flightTrajectoryCut = flightTrajectory[
                flightTrajectory[parameter] > threshold
            ]
        else:
            raise ValueError(
                f"Unknown direction '{direction}'. Expected 'ABOVE' or 'BELOW'."
            )

        self.addFT(AC, flightTrajectoryCut)

    def removeLines(self, AC, numberOfLines=1):
        """Removes the last `numberOfLines` rows from the aircraft's trajectory."""
        flightTrajectory = self.getFT(AC)
        if flightTrajectory is None or numberOfLines <= 0:
            return

        if numberOfLines < len(flightTrajectory):
            flightTrajectoryCut = flightTrajectory.iloc[:-numberOfLines]
        else:
            flightTrajectoryCut = flightTrajectory.iloc[0:0]

        self.addFT(AC, flightTrajectoryCut)

    def overwriteLastValue(self, AC, parameter, new_value):
        """Overwrites the last value of a specified column in the trajectory."""
        flightTrajectory = self.getFT(AC)
        if flightTrajectory is None or flightTrajectory.empty:
            return

        if parameter not in flightTrajectory.columns:
            raise ValueError(
                f"The parameter '{parameter}' is not in the flight trajectory columns."
            )

        flightTrajectory.loc[flightTrajectory.index[-1], parameter] = new_value
        self.addFT(AC, flightTrajectory)

    def save2csv(self, saveToPath, separator=","):
        """Saves each aircraft's flight trajectory to a CSV file."""
        filepath = _create_export_dir(saveToPath)

        for AC in self.getACList():
            flightTrajectory = self.getFT(AC)
            filename = os.path.join(filepath, f"{AC.acName}_ID{id(AC)}.csv")
            customHeader = _get_custom_header(AC, flightTrajectory.columns)
            flightTrajectory.to_csv(
                filename, sep=separator, index=False, header=customHeader
            )

    def save2xlsx(self, saveToPath):
        """Saves each aircraft's flight trajectory to an Excel (.xlsx) file."""
        filepath = _create_export_dir(saveToPath)

        for AC in self.getACList():
            flightTrajectory = self.getFT(AC)
            filename = os.path.join(filepath, f"{AC.acName}_ID{id(AC)}.xlsx")
            customHeader = _get_custom_header(AC, flightTrajectory.columns)
            with pd.ExcelWriter(filename, engine="xlsxwriter") as writer:
                flightTrajectory.to_excel(
                    writer, index=False, header=customHeader
                )

    def save2kml(self, saveToPath):
        """Saves each aircraft's flight trajectory to its own KML file."""
        filepath = _create_export_dir(saveToPath)

        for AC in self.getACList():
            AC_ID = str(id(AC))
            flightTrajectory = self.getFT(AC)

            if not all(
                col in flightTrajectory.columns for col in ("LAT", "LON", "Hp")
            ):
                print(
                    f"Skipping {AC_ID}: Required columns (LAT, LON, Hp) are missing."
                )
                continue

            kml = simplekml.Kml()
            filename = os.path.join(filepath, f"{AC.acName}_ID{AC_ID}.kml")

            alt_m = conv.ft2m(flightTrajectory["Hp"].to_numpy(dtype=float))
            linestring = kml.newlinestring(name=f"{AC.acName} Trajectory")
            linestring.coords = list(
                zip(
                    flightTrajectory["LON"].to_numpy(dtype=float),
                    flightTrajectory["LAT"].to_numpy(dtype=float),
                    alt_m,
                )
            )
            linestring.altitudemode = simplekml.AltitudeMode.absolute
            linestring.style.linestyle.color = simplekml.Color.yellow
            linestring.style.linestyle.width = 3
            linestring.extrude = 1
            linestring.style.polystyle.color = simplekml.Color.changealpha(
                "80", simplekml.Color.yellow
            )

            kml.save(filename)
