"""BADA4 XML, GPF, and mapping file parser."""

import os
import xml.etree.ElementTree as ET

import pandas as pd

from pyBADA import configuration
from pyBADA import constants as const


class Parser:
    """This class implements the BADA4 parsing mechanism to parse xml and
    GPF(xml) BADA4 files."""

    def __init__(self):
        pass

    @staticmethod
    def readMappingFile(filePath):
        """Parses the BADA4 mapping XML file and returns a dictionary mapping
        aircraft code names to their corresponding XML model filenames.

        :param filePath: The path to the directory containing the BADA4
            mapping XML file.
        :type filePath: str
        :raises IOError: If the XML file cannot be found or parsed.
        :return: A dictionary with aircraft code names as keys and
            corresponding file names as values.
        :rtype: dict
        """
        filename = os.path.join(filePath, "aircraft_model_default.xml")
        code_fileName = {}

        if os.path.isfile(filename):
            try:
                tree = ET.parse(filename)
                root = tree.getroot()
            except Exception:
                raise IOError(f"{filename} not found or in correct format")

            for child in root.iter("MAP"):
                code = child.find("code").text
                file = child.find("file").text
                code_fileName[code] = file

        return code_fileName

    @staticmethod
    def parseMappingFile(filePath, acName):
        """Retrieves the file name for a given aircraft name from the parsed
        BADA4 mapping file.

        :param filePath: The path to the directory containing the BADA4
            mapping XML file.
        :param acName: The aircraft code name.
        :type filePath: str
        :type acName: str
        :return: The file name corresponding to the aircraft code, or None.
        :rtype: str or None
        """
        code_fileName = Parser.readMappingFile(filePath)
        return code_fileName.get(acName)

    @staticmethod
    def parseXML(filePath, acName):
        """Parses the BADA4 XML file for a specific aircraft model and
        extracts performance, aerodynamic, limitation, and ARPM parameters.

        :param filePath: The path to the folder containing the BADA4 XML file.
        :param acName: The aircraft code name.
        :type filePath: str
        :type acName: str
        :raises IOError: If the XML file cannot be found or parsed.
        :return: A single-row pandas DataFrame containing the parsed data.
        :rtype: pd.DataFrame
        """
        acXmlFile = os.path.join(filePath, acName, f"{acName}.xml")

        try:
            tree = ET.parse(acXmlFile)
            root = tree.getroot()
        except Exception:
            raise IOError(f"{acXmlFile} not found or in correct format")

        # General aircraft data
        model = root.find("model").text
        engineType = root.find("type").text
        engines = root.find("engine").text

        ICAO = root.find("ICAO").find("designator").text
        WTC = root.find("ICAO").find("WTC").text

        # Engine / propulsion data
        PFM = root.find("PFM")
        MREF = float(PFM.find("MREF").text)
        WREF = MREF * const.g
        LHV = float(PFM.find("LHV").text)
        n_eng = int(PFM.find("n_eng").text)
        rho = float(PFM.find("rho").text)

        TFA = (
            float(PFM.find("TFA").text)
            if PFM.find("TFA") is not None
            else None
        )
        p_delta = (
            float(PFM.find("p_delta").text)
            if PFM.find("p_delta") is not None
            else None
        )
        p_theta = (
            float(PFM.find("p_theta").text)
            if PFM.find("p_theta") is not None
            else None
        )

        a = f = b = c = ti = fi = throttle = None
        prop_dia = max_eff = p = Hd_turbo = CPSFC = P = None
        kink = {}
        max_power = {}

        if engineType == "JET":
            TFM = PFM.find("TFM")
            a = [float(i.text) for i in TFM.find("CT").findall("a")]
            f = [float(i.text) for i in TFM.find("CF").findall("f")]

            b = {}
            c = {}
            for rating in ("MCMB", "MCRZ", "MTKF"):
                ENG = TFM.find(rating)
                if ENG is not None:
                    kink[rating] = float(ENG.find("kink").text)
                    b[rating] = [
                        float(i.text)
                        for i in ENG.find("flat_rating").findall("b")
                    ]
                    c[rating] = [
                        float(i.text)
                        for i in ENG.find("temp_rating").findall("c")
                    ]

            LIDL = TFM.find("LIDL")
            ti = [float(i.text) for i in LIDL.find("CT").findall("ti")]
            fi = [float(i.text) for i in LIDL.find("CF").findall("fi")]

            throttle = {
                "low": float(TFM.find("throttle").find("low").text),
                "high": float(TFM.find("throttle").find("high").text),
            }

        elif engineType == "TURBOPROP":
            TPM = PFM.find("TPM")
            prop_dia = float(TPM.find("prop_dia").text)
            max_eff = float(TPM.find("max_eff").text)
            p = {}

            a = [float(i.text) for i in TPM.find("CP").findall("a")]
            f = [float(i.text) for i in TPM.find("CF").findall("f")]

            for rating in ("MCMB", "MCRZ"):
                ENG = TPM.find(rating)
                if ENG is not None:
                    max_power[rating] = float(ENG.find("max_power").text)
                    p[rating] = [
                        float(i.text) for i in ENG.find("rating").findall("p")
                    ]

            LIDL = TPM.find("LIDL")
            ti = [float(i.text) for i in LIDL.find("CT").findall("ti")]
            fi = [float(i.text) for i in LIDL.find("CF").findall("fi")]

            throttle = {
                "low": float(TPM.find("throttle").find("low").text),
                "high": float(TPM.find("throttle").find("high").text),
            }

        elif engineType == "PISTON":
            PEM = PFM.find("PEM")
            prop_dia = float(PEM.find("prop_dia").text)
            max_eff = float(PEM.find("max_eff").text)
            Hd_turbo = float(PEM.find("Hd_turbo").text)
            CPSFC = float(PEM.find("CPSFC").text)
            P = float(PEM.find("P").text)

        # Aerodynamic data
        AFCM = root.find("AFCM")
        S = float(AFCM.find("S").text)

        HLPosition = {}
        configName = {}
        VFE = {}
        d = {}
        CL_max = {}
        bf = []
        HLids = []

        Mmin = Mmax = CL_Mach0 = CL_clean = M_max = scalar = None

        for conf in AFCM.findall("Configuration"):
            HLid = float(conf.get("HLid"))
            HLids.append(str(HLid))
            HLPosition[HLid] = float(conf.find("HLPosition").text)
            configName[HLid] = conf.find("name").text
            VFE[HLid] = float(conf.find("vfe").text)
            d[HLid] = {}

            LGUP = conf.find("LGUP")
            LGDN = conf.find("LGDN")

            if LGUP is not None:
                DPM = LGUP.find("DPM_nonclean")
                if DPM is not None:
                    CD = DPM.find("CD_nonclean")
                    if CD is not None and CD.find("d") is not None:
                        d[HLid]["LGUP"] = [
                            float(i.text) for i in CD.findall("d")
                        ]
                else:
                    DPM = LGUP.find("DPM_clean")
                    if DPM.find("M_max") is not None:
                        M_max = float(DPM.find("M_max").text)
                    if DPM.find("scalar") is not None:
                        scalar = float(DPM.find("scalar").text)
                    CD = DPM.find("CD_clean")
                    if CD is not None and CD.find("d") is not None:
                        d[HLid]["LGUP"] = [
                            float(i.text) for i in CD.findall("d")
                        ]

                BLM = LGUP.find("BLM")
                if BLM is not None:
                    if BLM.find("CL_max") is not None:
                        CL_max.setdefault(HLid, {})["LGUP"] = float(
                            BLM.find("CL_max").text
                        )
                else:
                    BLM = LGUP.find("BLM_clean")
                    if BLM.find("Mmin") is not None:
                        Mmin = float(BLM.find("Mmin").text)
                    if BLM.find("Mmax") is not None:
                        Mmax = float(BLM.find("Mmax").text)
                    if BLM.find("CL_Mach0") is not None:
                        CL_Mach0 = float(BLM.find("CL_Mach0").text)

                    CL_clean = BLM.find("CL_clean")
                    if CL_clean is not None:
                        bf.extend(
                            float(i.text) for i in CL_clean.findall("bf")
                        )

            if LGDN is not None:
                DPM = LGDN.find("DPM_nonclean")
                if DPM is not None:
                    CD = DPM.find("CD_nonclean")
                    if CD is not None and CD.find("d") is not None:
                        d[HLid]["LGDN"] = [
                            float(i.text) for i in CD.findall("d")
                        ]

                BLM = LGDN.find("BLM")
                if BLM is not None:
                    CL_max.setdefault(HLid, {})["LGDN"] = float(
                        BLM.find("CL_max").text
                    )

        # Aircraft Limitation Model (ALM)
        ALM = root.find("ALM")
        DLM = ALM.find("DLM")
        MTOW = float(DLM.find("MTOW").text)
        OEW = float(DLM.find("OEW").text)
        MFL = float(DLM.find("MFL").text)

        MTW = (
            float(DLM.find("MTW").text)
            if DLM.find("MTW") is not None
            else None
        )
        MZFW = (
            float(DLM.find("MZFW").text)
            if DLM.find("MZFW") is not None
            else None
        )
        MPL = (
            float(DLM.find("MPL").text)
            if DLM.find("MPL") is not None
            else None
        )
        MLW = (
            float(DLM.find("MLW").text)
            if DLM.find("MLW") is not None
            else None
        )

        GLM = ALM.find("GLM")
        hmo = float(GLM.find("hmo").text)
        mfa = (
            float(GLM.find("mfa").text)
            if GLM.find("mfa") is not None
            else None
        )

        KLM = ALM.find("KLM")
        MMO = (
            float(KLM.find("mmo").text)
            if KLM.find("mmo") is not None
            else None
        )
        MLE = (
            float(KLM.find("mle").text)
            if KLM.find("mle") is not None
            else None
        )
        VMO = (
            float(KLM.find("vmo").text)
            if KLM.find("vmo") is not None
            else None
        )
        VLE = (
            float(KLM.find("vle").text)
            if KLM.find("vle") is not None
            else None
        )

        dimensions = root.find("Ground").find("Dimensions")
        span = float(dimensions.find("span").text)
        length = float(dimensions.find("length").text)

        # ARPM model
        ARPM = root.find("ARPM")
        aeroConfig = {}
        for conf in ARPM.find("AeroConfSchedule").findall("AeroPhase"):
            name = conf.find("name").text
            HLid = float(conf.find("HLid").text)
            LG = "LG" + conf.find("LG").text
            aeroConfig[name] = {"HLid": HLid, "LG": LG}

        speedSchedule = {}
        SpeedSchedule = ARPM.find("SpeedScheduleList").find("SpeedSchedule")
        for phaseOfFlight in SpeedSchedule.findall("SpeedPhase"):
            name = phaseOfFlight.find("name").text
            speedSchedule[name] = {
                "CAS1": float(phaseOfFlight.find("CAS1").text),
                "CAS2": float(phaseOfFlight.find("CAS2").text),
                "M": float(phaseOfFlight.find("M").text),
            }

        data = {
            "acName": [acName],
            "model": [model],
            "engineType": [engineType],
            "engines": [engines],
            "ICAO": [ICAO],
            "WTC": [WTC],
            "MREF": [MREF],
            "WREF": [WREF],
            "LHV": [LHV],
            "n_eng": [n_eng],
            "rho": [rho],
            "TFA": [TFA],
            "p_delta": [p_delta],
            "p_theta": [p_theta],
            "a": [a],
            "f": [f],
            "b": [b],
            "c": [c],
            "ti": [ti],
            "fi": [fi],
            "throttle": [throttle],
            "prop_dia": [prop_dia],
            "max_eff": [max_eff],
            "p": [p],
            "Hd_turbo": [Hd_turbo],
            "CPSFC": [CPSFC],
            "P": [P],
            "kink": [kink],
            "max_power": [max_power],
            "S": [S],
            "HLPosition": [HLPosition],
            "configName": [configName],
            "VFE": [VFE],
            "d": [d],
            "CL_max": [CL_max],
            "bf": [bf],
            "HLids": [HLids],
            "Mmin": [Mmin],
            "Mmax": [Mmax],
            "CL_Mach0": [CL_Mach0],
            "CL_clean": [CL_clean],
            "M_max": [M_max],
            "scalar": [scalar],
            "MTOW": [MTOW],
            "OEW": [OEW],
            "MFL": [MFL],
            "MTW": [MTW],
            "MZFW": [MZFW],
            "MPL": [MPL],
            "MLW": [MLW],
            "hmo": [hmo],
            "mfa": [mfa],
            "MMO": [MMO],
            "MLE": [MLE],
            "VLE": [VLE],
            "VMO": [VMO],
            "span": [span],
            "length": [length],
            "aeroConfig": [aeroConfig],
            "speedSchedule": [speedSchedule],
        }
        return pd.DataFrame(data)

    @staticmethod
    def parseGPF(filePath):
        """Parses the BADA4 GPF XML file and extracts key performance factors.

        :param filePath: The path to the directory containing the BADA4 GPF
            XML file.
        :type filePath: str
        :raises IOError: If the GPF XML file cannot be found or parsed.
        :return: A pandas DataFrame containing the parsed GPF data.
        :rtype: pd.DataFrame
        """
        filename = os.path.join(filePath, "GPF.xml")

        try:
            tree = ET.parse(filename)
            root = tree.getroot()
        except Exception:
            raise IOError(f"{filename} not found or in correct format")

        CVminTO = float(root.find("CVminTO").text)
        CVmin = float(root.find("CVmin").text)

        HmaxPhase = {
            node.find("Phase").text: float(node.find("Hmax").text)
            for node in root.find("HmaxList").findall("HmaxPhase")
        }

        V_des = {}
        V_cl = {}
        for VdPhase in root.find("VdList").findall("VdPhase"):
            Phase = VdPhase.find("Phase")
            name = Phase.find("name").text
            index = int(Phase.find("index").text)
            Vd = float(VdPhase.find("Vd").text)

            if name == "CL":
                V_cl[index] = Vd
            elif name == "DES":
                V_des[index] = Vd

        data = {
            "CVminTO": [CVminTO],
            "CVmin": [CVmin],
            "HmaxPhase": [HmaxPhase],
            "V_des": [V_des],
            "V_cl": [V_cl],
        }
        return pd.DataFrame(data)

    @staticmethod
    def combineXML_GPF(XMLDataFrame, GPFDataframe):
        """Combines the parsed aircraft XML DataFrame with the parsed GPF
        DataFrame.

        :param XMLDataFrame: Parsed aircraft XML DataFrame.
        :param GPFDataframe: Parsed GPF DataFrame.
        :type XMLDataFrame: pd.DataFrame
        :type GPFDataframe: pd.DataFrame
        :return: A combined DataFrame with both aircraft and GPF data.
        :rtype: pd.DataFrame
        """
        return pd.concat(
            [
                XMLDataFrame.reset_index(drop=True),
                GPFDataframe.reset_index(drop=True),
            ],
            axis=1,
        )

    @staticmethod
    def parseAll(badaVersion, filePath=None):
        """Parses all BADA4 XML files and combines the data into a single
        DataFrame.

        :param badaVersion: The version of BADA (e.g., "4.3").
        :param filePath: Optional path to the folder containing the BADA4 files.
        :type badaVersion: str
        :type filePath: str, optional
        :raises IOError: If any necessary XML files cannot be found or parsed.
        :return: A DataFrame containing all parsed aircraft and GPF data.
        :rtype: pd.DataFrame
        """
        if filePath is None:
            filePath = configuration.getBadaVersionPath(
                badaFamily="BADA4", badaVersion=badaVersion
            )

        GPFparsedDataframe = Parser.parseGPF(filePath)
        code_fileName = Parser.readMappingFile(filePath)
        subfolders = configuration.list_subfolders(filePath)
        subfolder_set = set(subfolders)

        original_dfs = []
        for file in subfolders:
            df = Parser.parseXML(filePath, file)
            combined_df = Parser.combineXML_GPF(df, GPFparsedDataframe).dropna(
                axis=1, how="all"
            )
            if not combined_df.empty:
                original_dfs.append(combined_df)

        mapping_dfs = []
        for code, file in code_fileName.items():
            if file in subfolder_set:
                df = Parser.parseXML(filePath, file)
                df.at[0, "acName"] = code
                combined_df = Parser.combineXML_GPF(
                    df, GPFparsedDataframe
                ).dropna(axis=1, how="all")
                if not combined_df.empty:
                    mapping_dfs.append(combined_df)

        all_dfs = original_dfs + mapping_dfs
        if not all_dfs:
            return pd.DataFrame()
        return pd.concat(all_dfs, ignore_index=True)
