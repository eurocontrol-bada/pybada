"""BADAH XML and synonym file parser."""

import os
import xml.etree.ElementTree as ET

import pandas as pd

from pyBADA import configuration


class Parser:
    """This class implements the BADAH parsing mechanism to parse xml BADAH
    files."""

    def __init__(self):
        pass

    @staticmethod
    def parseXML(filePath, acName):
        """Parses the BADAH XML file for a specific aircraft model and
        extracts various parameters.

        :param filePath: The path to the folder containing the BADAH XML file.
        :param acName: The aircraft code name for which the XML file is being
            parsed.
        :type filePath: str
        :type acName: str
        :raises IOError: If the XML file cannot be found or parsed.
        :return: A pandas DataFrame containing the parsed data for the
            specified aircraft.
        :rtype: pd.DataFrame
        """
        acXmlFile = os.path.join(filePath, acName, f"{acName}.xml")

        try:
            tree = ET.parse(acXmlFile)
            root = tree.getroot()
        except Exception:
            raise IOError(f"{acXmlFile} not found or in correct format")

        # Parse general aircraft data
        model = root.find("model").text
        engineType = root.find("type").text
        engines = root.find("engine").text

        ICAO = root.find("ICAO").find("designator").text
        WTC = root.find("ICAO").find("WTC").text

        # Parse Aerodynamic Forces Model
        AFM = root.find("AFM")
        MR_radius = float(AFM.find("MR_radius").text)
        MR_Speed = float(AFM.find("MR_speed").text)
        cpr = [float(i.text) for i in AFM.find("CPreq").findall("cpr")]

        # Parse engine data
        PFM = root.find("PFM")
        n_eng = int(PFM.find("n_eng").text)

        TPM = PFM.find("TPM")
        P0 = float(TPM.find("P0").text)
        cf = [float(i.text) for i in TPM.find("CF").findall("cf")]

        Pmax_ = {}
        cpa = {}
        for rating in ("MTKF", "MCNT"):
            rating_node = TPM.find(rating)
            Pmax_[rating] = float(rating_node.find("Pmax").text)
            cpa[rating] = [
                float(i.text)
                for i in rating_node.find("CPav").findall("cpa")
            ]

        # Parse Aircraft Limitation Model (ALM)
        ALM = root.find("ALM")
        hmo = float(ALM.find("GLM").find("hmo").text)
        vne = float(ALM.find("KLM").find("vne").text)
        DLM = ALM.find("DLM")
        MTOW = float(DLM.find("MTOW").text)
        OEW = float(DLM.find("OEW").text)
        MFL = float(DLM.find("MFL").text)

        MREF = 2 * (MTOW - OEW) / 3 + OEW
        MPL = None

        data = {
            "acName": [acName],
            "model": [model],
            "engineType": [engineType],
            "engines": [engines],
            "ICAO": [ICAO],
            "WTC": [WTC],
            "MR_radius": [MR_radius],
            "MR_Speed": [MR_Speed],
            "cpr": [cpr],
            "n_eng": [n_eng],
            "P0": [P0],
            "cf": [cf],
            "Pmax_": [Pmax_],
            "cpa": [cpa],
            "hmo": [hmo],
            "vne": [vne],
            "MTOW": [MTOW],
            "OEW": [OEW],
            "MFL": [MFL],
            "MREF": [MREF],
            "MPL": [MPL],
        }
        return pd.DataFrame(data)

    @staticmethod
    def readSynonym(filePath):
        """Parses the BADAH Synonym XML file and returns a dictionary mapping
        aircraft code names to their respective model files.

        :param filePath: Path to the directory containing the BADAH synonym
            XML file.
        :type filePath: str
        :returns: A dictionary where the keys are aircraft codes and the
            values are associated file names.
        :rtype: dict
        :raises IOError: If the XML file is missing or has an invalid format.
        """
        filename = os.path.join(filePath, "SYNONYM.xml")
        synonym_fileName = {}

        if os.path.isfile(filename):
            try:
                tree = ET.parse(filename)
                root = tree.getroot()
            except Exception:
                raise IOError(f"{filename} not found or in correct format")

            for child in root.iter("SYN"):
                code = child.find("code").text
                file = child.find("file").text
                synonym_fileName[code] = file

        return synonym_fileName

    @staticmethod
    def parseSynonym(filePath, acName):
        """Retrieves the file name associated with a given aircraft code from
        the BADAH synonym file.

        :param filePath: Path to the directory containing the BADAH synonym XML file.
        :param acName: The ICAO aircraft code or name to search for in the synonym file.
        :type filePath: str
        :type acName: str
        :returns: The associated file name if found, otherwise None.
        :rtype: str or None
        """
        synonym_fileName = Parser.readSynonym(filePath)
        return synonym_fileName.get(acName)

    @staticmethod
    def parseAll(badaVersion, filePath=None):
        """Parses all BADAH XML-formatted files and compiles the data into a
        single DataFrame.

        :param badaVersion: The version of BADAH being used (e.g., '1.1').
        :param filePath: Optional path to the directory containing the BADAH
            files. If not provided, it uses the default path.
        :type badaVersion: str
        :type filePath: str, optional
        :returns: A pandas DataFrame containing all parsed BADAH model data,
            including any synonyms found.
        :rtype: pd.DataFrame
        :raises IOError: If an error occurs while reading or parsing the XML
            files.
        """
        if filePath is None:
            filePath = configuration.getBadaVersionPath(
                badaFamily="BADAH", badaVersion=badaVersion
            )

        synonym_fileName = Parser.readSynonym(filePath)
        subfolders = set(configuration.list_subfolders(filePath))

        dfs = []
        if synonym_fileName:
            for synonym, file in synonym_fileName.items():
                if file in subfolders:
                    df = Parser.parseXML(filePath, file)
                    df.at[0, "acName"] = synonym
                    dfs.append(df)
        else:
            for file in sorted(subfolders):
                dfs.append(Parser.parseXML(filePath, file))

        if not dfs:
            return pd.DataFrame()
        return pd.concat(dfs, ignore_index=True)
