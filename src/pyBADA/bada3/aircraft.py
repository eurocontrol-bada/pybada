"""BADA3 aircraft model container."""

import os

from pyBADA import configuration
from pyBADA.aircraft import BadaFamily

from .arpm import ARPM
from .envelope import FlightEnvelope
from .model import BADA3
from .parser import Parser
from .ptd import PTD
from .ptf import PTF


class Bada3Aircraft(BADA3):
    """Implements the BADA3 performance model for an aircraft following the
    BADA3 manual.

    :param badaVersion: The BADA version being used.
    :param acName: The ICAO aircraft designation (e.g., "A320").
    :param filePath: Optional path to the BADA3 formatted files.
    :param allData: Optional DataFrame containing pre-loaded aircraft data.
    :type badaVersion: str
    :type acName: str
    :type filePath: str, optional
    :type allData: pd.DataFrame, optional
    """

    _FIELDS = (
        "acName",
        "xmlFiles",
        "modificationDateOPF",
        "modificationDateAPF",
        "ICAO",
        "numberOfEngines",
        "engineType",
        "engines",
        "WTC",
        "mass",
        "MTOW",
        "OEW",
        "MPL",
        "MLW",
        "MREF",
        "VMO",
        "MMO",
        "hmo",
        "Hmax",
        "tempGrad",
        "S",
        "Clbo",
        "k",
        "Vstall",
        "CD0",
        "CD2",
        "HLids",
        "Ct",
        "CTdeslow",
        "CTdeshigh",
        "CTdesapp",
        "CTdesld",
        "HpDes",
        "Cf",
        "CfDes",
        "CfCrz",
        "TOL",
        "LDL",
        "span",
        "length",
        "V1",
        "V2",
        "M",
        "GPFdata",
        "drone",
        "DeltaCD",
        "speedSchedule",
        "aeroConfig",
    )

    def __init__(self, badaVersion, acName, filePath=None, allData=None):
        super().__init__(self)

        self.APFavailable = False
        self.OPFavailable = False
        self.ACModelAvailable = False
        self.synonymFileAvailable = False
        self.ACinSynonymFile = False
        self.SearchedACName = acName
        self._gpf_cache = {}

        self.BADAFamilyName = "BADA3"
        self.BADAFamily = BadaFamily(BADA3=True)
        self.BADAVersion = badaVersion

        if filePath is None:
            self.filePath = configuration.getBadaVersionPath(
                badaFamily="BADA3", badaVersion=badaVersion
            )
        else:
            self.filePath = filePath

        if allData is not None and acName in allData["acName"].values:
            filtered_df = allData[allData["acName"] == acName]
            self.ACModelAvailable = True
            self._load_from_df(filtered_df)
            return

        GPFDataFrame = Parser.parseGPF(self.filePath)

        synonymFile = os.path.join(self.filePath, "SYNONYM.NEW")
        synonymFileXML = os.path.join(self.filePath, "SYNONYM.xml")

        if os.path.isfile(synonymFile) or os.path.isfile(synonymFileXML):
            self.synonymFileAvailable = True
            resolved = Parser.parseSynonym(self.filePath, acName)
            if resolved is None:
                self.SearchedACName = acName.ljust(6, "_")
            else:
                self.SearchedACName = resolved
                self.ACinSynonymFile = True
        else:
            self.SearchedACName = acName

        if self.SearchedACName is not None:
            OPFfile = os.path.join(self.filePath, f"{self.SearchedACName}.OPF")
            APFfile = os.path.join(self.filePath, f"{self.SearchedACName}.APF")
            self.OPFavailable = os.path.isfile(OPFfile)
            self.APFavailable = os.path.isfile(APFfile)

            if self.OPFavailable and self.APFavailable:
                self.ACModelAvailable = True
                OPFDataFrame = Parser.parseOPF(
                    self.filePath, self.SearchedACName
                )
                APFDataFrame = Parser.parseAPF(
                    self.filePath, self.SearchedACName
                )
                combined_df = Parser.combineACDATA_GPF(
                    Parser.combineOPF_APF(OPFDataFrame, APFDataFrame),
                    GPFDataFrame,
                )
                self._load_from_df(combined_df)
                return

            if not self.OPFavailable and not self.APFavailable:
                XMLDataFrame = Parser.parseXML(
                    self.filePath, self.SearchedACName
                )
                combined_df = Parser.combineACDATA_GPF(
                    XMLDataFrame, GPFDataFrame
                )
                self.ACModelAvailable = True
                self._load_from_df(combined_df)
                return

        raise ValueError(f"{acName} Cannot be found")

    def _load_from_df(self, df):
        """Populate aircraft attributes from a single-row DataFrame and wire sub-models."""
        self._gpf_cache.clear()
        for field in self._FIELDS:
            setattr(self, field, configuration.safe_get(df, field, None))

        self.flightEnvelope = FlightEnvelope(self)
        self.ARPM = ARPM(self)
        self.PTD = PTD(self)
        self.PTF = PTF(self)

    def __str__(self):
        return (
            f"(BADA3, AC_name: {self.acName}, "
            f"searched_AC_name: {self.SearchedACName}, "
            f"model_ICAO: {self.ICAO}, ID: {id(self.AC)})"
        )
