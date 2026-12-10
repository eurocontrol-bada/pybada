"""BADA4 aircraft model container."""

import os

from pyBADA import configuration
from pyBADA.aircraft import BadaFamily

from .arpm import ARPM
from .envelope import FlightEnvelope
from .model import BADA4
from .optimization import Optimization
from .parser import Parser
from .ptd import PTD
from .ptf import PTF


class Bada4Aircraft(BADA4):
    """This class encapsulates the BADA4 performance model for an aircraft,
    extending the BADA4 base class.

    :param badaVersion: The version of the BADA4 model being used.
    :param acName: The ICAO designation or name of the aircraft.
    :param filePath: (Optional) Path to the BADA4 XML files.
    :param allData: (Optional) Pre-loaded DataFrame of aircraft data.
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
        "MREF",
        "WREF",
        "LHV",
        "n_eng",
        "rho",
        "TFA",
        "p_delta",
        "p_theta",
        "kink",
        "b",
        "c",
        "max_power",
        "p",
        "a",
        "f",
        "ti",
        "fi",
        "throttle",
        "prop_dia",
        "max_eff",
        "Hd_turbo",
        "CPSFC",
        "P",
        "S",
        "HLPosition",
        "configName",
        "VFE",
        "d",
        "CL_max",
        "bf",
        "HLids",
        "CL_clean",
        "M_max",
        "scalar",
        "Mmin",
        "Mmax",
        "CL_Mach0",
        "MTOW",
        "OEW",
        "MFL",
        "MTW",
        "MZFW",
        "MPL",
        "MLW",
        "hmo",
        "mfa",
        "MMO",
        "MLE",
        "VLE",
        "VMO",
        "span",
        "length",
        "aeroConfig",
        "speedSchedule",
        "CVminTO",
        "CVmin",
        "HmaxPhase",
        "V_des",
        "V_cl",
    )

    def __init__(self, badaVersion, acName, filePath=None, allData=None):
        super().__init__(self)

        self.BADAFamily = BadaFamily(BADA4=True)
        self.BADAFamilyName = "BADA4"
        self.BADAVersion = badaVersion
        self.acName = acName
        self.SearchedACName = acName
        self.ACModelAvailable = False
        self.synonymFileAvailable = False
        self.ACinSynonymFile = False

        if filePath is None:
            self.filePath = configuration.getBadaVersionPath(
                badaFamily="BADA4", badaVersion=badaVersion
            )
        else:
            self.filePath = filePath

        if allData is not None and acName in allData["acName"].values:
            filtered_df = allData[allData["acName"] == acName]
            self.ACModelAvailable = True
            self._load_from_df(filtered_df)
            return

        synonymFile = os.path.join(self.filePath, "aircraft_model_default.xml")
        if os.path.isfile(synonymFile):
            self.synonymFileAvailable = True
            resolved = Parser.parseMappingFile(
                filePath=self.filePath, acName=acName
            )
            if resolved is not None:
                self.SearchedACName = resolved
                self.ACinSynonymFile = True

        acXmlFile = os.path.join(
            self.filePath, self.SearchedACName, f"{self.SearchedACName}.xml"
        )
        if not os.path.isfile(acXmlFile):
            raise ValueError(
                f"{acName} Cannot be found at path {self.filePath}"
            )

        self.ACModelAvailable = True
        self.acName = self.SearchedACName

        XMLDataFrame = Parser.parseXML(
            filePath=self.filePath, acName=self.SearchedACName
        )
        GPFDataframe = Parser.parseGPF(filePath=self.filePath)
        combined_df = Parser.combineXML_GPF(XMLDataFrame, GPFDataframe)
        self._load_from_df(combined_df)

    def _load_from_df(self, df):
        """Populate aircraft attributes from a single-row DataFrame and wire sub-models."""
        for field in self._FIELDS:
            setattr(self, field, configuration.safe_get(df, field, None))

        self.flightEnvelope = FlightEnvelope(self)
        self.ARPM = ARPM(self)
        self.OPT = Optimization(self)
        self.PTD = PTD(self)
        self.PTF = PTF(self)

    def __str__(self):
        return (
            f"(BADA4, AC_name: {self.acName}, "
            f"searched_AC_name: {self.SearchedACName}, "
            f"model_ICAO: {self.ICAO}, ID: {id(self.AC)})"
        )
