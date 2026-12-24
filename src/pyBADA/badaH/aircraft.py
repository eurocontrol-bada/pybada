"""BADAH aircraft model container."""

import os

from pyBADA import configuration
from pyBADA.aircraft import BadaFamily

from .arpm import ARPM
from .envelope import FlightEnvelope
from .model import BADAH
from .optimization import Optimization
from .parser import Parser
from .ptd import PTD
from .ptf import PTF


class BadaHAircraft(BADAH):
    """This class encapsulates the BADAH performance model for an aircraft,
    extending the BADAH base class.

    :param badaVersion: The version of the BADAH model being used.
    :param acName: The ICAO designation or name of the aircraft.
    :param filePath: (Optional) Path to the BADAH XML file. If not provided, a
        default path is used.
    :param allData: (Optional) Dataframe containing pre-loaded aircraft data.
    :type badaVersion: str
    :type acName: str
    :type filePath: str, optional
    :type allData: pd.DataFrame, optional
    """

    _FIELDS = (
        "model",
        "engineType",
        "engines",
        "WTC",
        "ICAO",
        "MR_radius",
        "MR_Speed",
        "cpr",
        "n_eng",
        "P0",
        "cf",
        "Pmax_",
        "cpa",
        "hmo",
        "vne",
        "MTOW",
        "OEW",
        "MFL",
        "MREF",
        "MPL",
        "VMO",
        "MMO",
    )

    def __init__(self, badaVersion, acName, filePath=None, allData=None):
        super().__init__(self)

        self.BADAFamily = BadaFamily(BADAH=True)
        self.BADAFamilyName = "BADAH"
        self.BADAVersion = badaVersion
        self.acName = acName
        self.SearchedACName = acName
        self.ACModelAvailable = False
        self.synonymFileAvailable = False
        self.ACinSynonymFile = False

        if filePath is None:
            self.filePath = configuration.getBadaVersionPath(
                badaFamily="BADAH", badaVersion=badaVersion
            )
        else:
            self.filePath = filePath

        if allData is not None and acName in allData["acName"].values:
            filtered_df = allData[allData["acName"] == acName]
            self.ACModelAvailable = True
            self._load_from_df(filtered_df)
            return

        synonymFile = os.path.join(self.filePath, "SYNONYM.xml")
        if os.path.isfile(synonymFile):
            self.synonymFileAvailable = True
            resolved = Parser.parseSynonym(self.filePath, acName)
            if resolved is not None:
                self.SearchedACName = resolved
                self.ACinSynonymFile = True

        acXmlFile = os.path.join(
            self.filePath, self.SearchedACName, f"{self.SearchedACName}.xml"
        )
        if not os.path.isfile(acXmlFile):
            raise ValueError(f"{acName} Cannot be found at: {self.filePath}")

        self.ACModelAvailable = True
        self.OPTFilePath = os.path.join(self.filePath, acName)
        ACparsed_df = Parser.parseXML(self.filePath, self.SearchedACName)
        self._load_from_df(ACparsed_df)

    def _load_from_df(self, df):
        """Populate aircraft attributes from a single-row DataFrame and wire sub-models."""
        for field in self._FIELDS:
            setattr(self, field, configuration.safe_get(df, field, None))

        self.flightEnvelope = FlightEnvelope(self)
        self.OPT = Optimization(self)
        self.ARPM = ARPM(self)
        self.PTD = PTD(self)
        self.PTF = PTF(self)

    def __str__(self):
        return (
            f"(BADAH, AC_name: {self.acName}, "
            f"searched_AC_name: {self.SearchedACName}, "
            f"model_ICAO: {self.ICAO}, ID: {id(self.AC)})"
        )
