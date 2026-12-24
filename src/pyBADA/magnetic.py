"""
Magnetic declination module
"""

import bisect
import json
import os

from pyBADA import configuration


class Grid:
    """Calculates magnetic declination at a given latitude and longitude
    using pre-loaded grid data."""

    def __init__(self, inputJSON=None):
        """Initializes the grid with magnetic declination data.

        :param inputJSON: Path to the JSON file containing grid data.
        :type inputJSON: str, optional
        """
        if inputJSON is None:
            inputJSON = os.path.join(
                configuration.getDataPath(), "magneticDeclinationGridData.json"
            )

        with open(inputJSON, "r") as f:
            grid = json.load(f)

        latitudeList = []
        longitudeList = []
        magneticDeclinationList = []
        coord_to_idx = {}

        for idx, result in enumerate(grid["result"]):
            lat = result["latitude"]
            lon = result["longitude"]
            latitudeList.append(lat)
            longitudeList.append(lon)
            magneticDeclinationList.append(result["declination"])
            coord_to_idx[(lat, lon)] = idx

        self.gridData = {
            "LAT": latitudeList,
            "LON": longitudeList,
            "declination": magneticDeclinationList,
        }
        self._sorted_lats = sorted(set(latitudeList))
        self._sorted_lons = sorted(set(longitudeList))
        self._coord_to_idx = coord_to_idx

    @staticmethod
    def _find_closest(sorted_values, target):
        """Return closest value in a sorted list, or None if out of bounds."""
        if target < sorted_values[0] or target > sorted_values[-1]:
            return None

        index = bisect.bisect_left(sorted_values, target)
        if index == 0:
            return sorted_values[0]
        if index == len(sorted_values):
            return sorted_values[-1]

        before = sorted_values[index - 1]
        after = sorted_values[index]
        return before if (after - target) > (target - before) else after

    def getClosestLatitude(self, LAT_target):
        """Finds the closest latitude in the grid to the target latitude."""
        return self._find_closest(self._sorted_lats, LAT_target)

    def getClosestLongitude(self, LON_target):
        """Finds the closest longitude in the grid to the target longitude."""
        return self._find_closest(self._sorted_lons, LON_target)

    def getClosestIdx(self, LAT_target, LON_target):
        """Finds the index of the closest grid point for a given latitude and
        longitude."""
        closestLAT = self.getClosestLatitude(LAT_target=LAT_target)
        closestLON = self.getClosestLongitude(LON_target=LON_target)
        if closestLAT is None or closestLON is None:
            return None
        return self._coord_to_idx.get((closestLAT, closestLON))

    def getMagneticDeclination(self, LAT_target, LON_target):
        """Returns the magnetic declination for the closest grid point."""
        idx = self.getClosestIdx(LAT_target=LAT_target, LON_target=LON_target)
        if idx is None:
            return None
        return self.gridData["declination"][idx]
