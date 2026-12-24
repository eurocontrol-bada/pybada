"""BADA3 OPF, APF, XML, GPF, and synonym file parser."""

import os
import xml.etree.ElementTree as ET

import pandas as pd

from pyBADA import configuration
from pyBADA import conversions as conv

_ENGINE_ALIASES = {
    "JET": ("JET", "jet"),
    "TURBOPROP": ("TURBOPROP", "turbo", "tbp"),
    "PISTON": ("PISTON", "piston", "pst"),
    "ELECTRIC": ("ELECTRIC", "electric", "elc"),
}

_HMAX_PHASE_MAP = {
    "TO": ("H_max_to", ["to"]),
    "IC": ("H_max_ic", ["ic"]),
    "AP": ("H_max_app", ["app"]),
    "LD": ("H_max_ld", ["lnd"]),
}

_CRED_ENGINE_MAP = {
    "JET": ("C_red_jet", ["jet"]),
    "TURBOPROP": ("C_red_turbo", ["tbp"]),
    "PISTON": ("C_red_piston", ["pst"]),
    "ELECTRIC": ("C_red_elec", ["elc"]),
}


class Parser:
    """This class implements the BADA3 parsing mechanism to parse APF, OPF,
    XML, and GPF BADA3 files."""

    def __init__(self):
        pass

    @staticmethod
    def parseXML(filePath, acName):
        """Parses a BADA3 XML formatted file for aircraft performance data.

        :param filePath: Path to the directory containing BADA3 XML folders.
        :param acName: Name of the aircraft model folder/file.
        :type filePath: str
        :type acName: str
        :raises IOError: If the file cannot be found or parsed.
        :returns: A single-row pandas DataFrame containing the parsed data.
        :rtype: pd.DataFrame
        """
        filename = os.path.join(filePath, acName, f"{acName}.xml")

        try:
            tree = ET.parse(filename)
            root = tree.getroot()
        except Exception:
            raise IOError(f"{filename} not found or in correct format")

        modificationDateOPF = "UNKNOWN"
        modificationDateAPF = "UNKNOWN"

        model = root.find("model").text
        engineType = root.find("type").text
        engines = root.find("engine").text
        ICAO = root.find("ICAO").find("designator").text
        WTC = root.find("ICAO").find("WTC").text

        AFCM = root.find("AFCM")
        PFM = root.find("PFM")
        ALM = root.find("ALM")
        Ground = root.find("Ground")
        ARPM = root.find("ARPM")

        # AFCM
        S = float(AFCM.find("S").text)
        MREF = float(AFCM.find("mref").text)
        mass = {"reference": MREF}

        config_names = {}
        HLids = []
        d = {}
        CD0 = {}
        CD2 = {}
        Vstall = {}
        Clbo = 0.0
        k = 0.0
        DeltaCD = 0.0

        for conf in AFCM.findall("Configuration"):
            HLid = int(conf.get("HLid"))
            HLids.append(str(HLid))
            config_names[HLid] = conf.find("name").text

            d[HLid] = {}
            CD0[HLid] = {}
            CD2[HLid] = {}
            Vstall[HLid] = {}

            LGUP = conf.find("LGUP")
            LGDN = conf.find("LGDN")

            if LGUP is not None:
                DPM = LGUP.find("DPM")
                d[HLid]["LGUP"] = [
                    float(i.text) for i in DPM.find("CD").findall("d")
                ]
                CD0[HLid]["LGUP"] = d[HLid]["LGUP"][0]
                CD2[HLid]["LGUP"] = d[HLid]["LGUP"][1]

                BLM = LGUP.find("BLM")
                if BLM is not None:
                    Vstall[HLid]["LGUP"] = float(BLM.find("VS").text)
                else:
                    BLM = LGUP.find("BLM_clean")
                    Vstall[HLid]["LGUP"] = float(BLM.find("VS").text)
                    CL_clean = BLM.find("CL_clean")
                    Clbo = float(CL_clean.find("Clbo").text)
                    k = float(CL_clean.find("k").text)

            if LGDN is not None:
                d[HLid]["LGDN"] = [
                    float(i.text)
                    for i in LGDN.find("DPM").find("CD").findall("d")
                ]
                CD0[HLid]["LGDN"] = d[HLid]["LGDN"][0]
                CD2[HLid]["LGDN"] = d[HLid]["LGDN"][1]

                delta_cd_node = LGDN.find("DPM").find("DeltaCD")
                DeltaCD = (
                    0.0 if delta_cd_node is None else float(delta_cd_node.text)
                )
                Vstall[HLid]["LGDN"] = float(LGDN.find("BLM").find("VS").text)
            else:
                CD0[HLid]["LGDN"] = 0.0
                CD2[HLid]["LGDN"] = 0.0
                DeltaCD = 0.0

        drone = Vstall[0]["LGUP"] == 0.0

        # PFM
        numberOfEngines = float(PFM.find("n_eng").text)

        CT = PFM.find("CT")
        CTc1 = float(CT.find("CTc1").text)
        CTc2 = float(CT.find("CTc2").text)
        CTc3 = float(CT.find("CTc3").text)
        CTc4 = float(CT.find("CTc4").text)
        CTc5 = float(CT.find("CTc5").text)
        Ct = [CTc1, CTc2, CTc3, CTc4, CTc5]

        CTdeslow = float(CT.find("CTdeslow").text)
        CTdeshigh = float(CT.find("CTdeshigh").text)
        CTdesapp = float(CT.find("CTdesapp").text)
        CTdesld = float(CT.find("CTdesld").text)
        HpDes = float(CT.find("Hpdes").text)

        CF = PFM.find("CF")
        Cf1 = float(CF.find("Cf1").text)
        Cf2 = float(CF.find("Cf2").text)
        Cf3 = float(CF.find("Cf3").text)
        Cf4 = float(CF.find("Cf4").text)
        Cfcr = float(CF.find("Cfcr").text)
        Cf = [Cf1, Cf2]
        CfDes = [Cf3, Cf4]
        CfCrz = Cfcr

        # ALM
        GLM = ALM.find("GLM")
        hmo = float(GLM.find("hmo").text)
        Hmax = float(GLM.find("hmax").text)
        tempGrad = float(GLM.find("temp_grad").text)
        massGrad = float(GLM.find("mass_grad").text)
        mass["mass grad"] = massGrad

        KLM = ALM.find("KLM")
        MMO = float(KLM.find("mmo").text)
        VMO = float(KLM.find("vmo").text)

        DLM = ALM.find("DLM")
        MTOW = float(DLM.find("MTOW").text)
        OEW = float(DLM.find("OEW").text)
        MPL = float(DLM.find("MPL").text)
        mass["minimum"] = OEW
        mass["maximum"] = MTOW
        mass["max payload"] = MPL

        # Ground
        dimensions = Ground.find("Dimensions")
        Runway = Ground.find("Runway")
        TOL = float(Runway.find("TOL").text)
        LDL = float(Runway.find("LDL").text)
        span = float(dimensions.find("span").text)
        length = float(dimensions.find("length").text)

        # ARPM
        aeroConfig = {}
        for conf in ARPM.find("AeroConfSchedule").findall("AeroPhase"):
            phase_name = conf.find("name").text
            aeroConfig[phase_name] = {
                "name": phase_name,
                "HLid": int(conf.find("HLid").text),
                "LG": "LG" + conf.find("LG").text,
            }

        speedSchedule = {}
        SpeedSchedule = ARPM.find("SpeedScheduleList").find("SpeedSchedule")
        for phaseOfFlight in SpeedSchedule.findall("SpeedPhase"):
            phase_name = phaseOfFlight.find("name").text
            speedSchedule[phase_name] = {
                "CAS1": conv.kt2ms(float(phaseOfFlight.find("CAS1").text)),
                "CAS2": conv.kt2ms(float(phaseOfFlight.find("CAS2").text)),
                "M": float(phaseOfFlight.find("M").text),
            }

        V1 = {
            "cl": speedSchedule["Climb"]["CAS1"],
            "cr": speedSchedule["Cruise"]["CAS1"],
            "des": speedSchedule["Descent"]["CAS1"],
        }
        V2 = {
            "cl": speedSchedule["Climb"]["CAS2"],
            "cr": speedSchedule["Cruise"]["CAS2"],
            "des": speedSchedule["Descent"]["CAS2"],
        }
        M = {
            "cl": speedSchedule["Climb"]["M"],
            "cr": speedSchedule["Cruise"]["M"],
            "des": speedSchedule["Descent"]["M"],
        }

        data = {
            "acName": [acName],
            "model": [model],
            "engineType": [engineType],
            "engines": [engines],
            "ICAO": [ICAO],
            "WTC": [WTC],
            "modificationDateOPF": [modificationDateOPF],
            "modificationDateAPF": [modificationDateAPF],
            "S": [S],
            "MREF": [MREF],
            "mass": [mass],
            "name": [config_names],
            "HLids": [HLids],
            "d": [d],
            "CD0": [CD0],
            "CD2": [CD2],
            "Vstall": [Vstall],
            "Clbo": [Clbo],
            "k": [k],
            "DeltaCD": [DeltaCD],
            "drone": [drone],
            "numberOfEngines": [numberOfEngines],
            "CTc1": [CTc1],
            "CTc2": [CTc2],
            "CTc3": [CTc3],
            "CTc4": [CTc4],
            "CTc5": [CTc5],
            "Ct": [Ct],
            "CTdeslow": [CTdeslow],
            "CTdeshigh": [CTdeshigh],
            "CTdesapp": [CTdesapp],
            "CTdesld": [CTdesld],
            "HpDes": [HpDes],
            "Cf1": [Cf1],
            "Cf2": [Cf2],
            "Cf3": [Cf3],
            "Cf4": [Cf4],
            "Cfcr": [Cfcr],
            "CfDes": [CfDes],
            "CfCrz": [CfCrz],
            "Cf": [Cf],
            "hmo": [hmo],
            "Hmax": [Hmax],
            "tempGrad": [tempGrad],
            "massGrad": [massGrad],
            "MMO": [MMO],
            "VMO": [VMO],
            "MTOW": [MTOW],
            "OEW": [OEW],
            "MPL": [MPL],
            "TOL": [TOL],
            "LDL": [LDL],
            "span": [span],
            "length": [length],
            "aeroConfig": [aeroConfig],
            "speedSchedule": [speedSchedule],
            "V1": [V1],
            "V2": [V2],
            "M": [M],
            "xmlFiles": [True],
        }
        return pd.DataFrame(data)

    @staticmethod
    def findData(f):
        """Searches for the next 'CD' data line in an open file stream.

        :param f: An open file object.
        :returns: Tuple of (file object, list of whitespace-split tokens or None).
        """
        line = f.readline()
        while line and not line.startswith("CD"):
            line = f.readline()

        if not line:
            return f, None

        return f, line.split()

    @staticmethod
    def parseOPF(filePath, acName):
        """Parses a BADA3 OPF (Operational Performance File) ASCII file."""
        filename = os.path.join(filePath, f"{acName}.OPF")

        modificationDateOPF = "UNKNOWN"
        engines = "unknown"
        idx = 0

        with open(filename, "r", encoding="latin-1") as f:
            while True:
                line = f.readline()
                if not line:
                    break

                if idx == 13:
                    if "with" in line:
                        engines = (
                            line.split("with")[1].split("engines")[0].strip()
                        )
                idx += 1

                if "Modification_date" in line:
                    parts = line.split(":")[1].split()
                    modificationDateOPF = " ".join(parts[:3])

                elif "CC====== Actype" in line:
                    f, tokens = Parser.findData(f=f)
                    if tokens is None:
                        break
                    ICAO = tokens[1].replace("_", "")
                    numberOfEngines = int(tokens[2])
                    engineType = tokens[4].upper()
                    WTC = tokens[5]

                elif "CC====== Mass (t)" in line:
                    f, tokens = Parser.findData(f=f)
                    if tokens is None:
                        break
                    MREF = float(tokens[1]) * 1000.0
                    OEW = float(tokens[2]) * 1000.0
                    MTOW = float(tokens[3]) * 1000.0
                    MPL = float(tokens[4]) * 1000.0
                    massGrad = float(tokens[5])
                    mass = {
                        "reference": MREF,
                        "minimum": OEW,
                        "maximum": MTOW,
                        "max payload": MPL,
                        "mass grad": massGrad,
                    }

                elif "CC====== Flight envelope" in line:
                    f, tokens = Parser.findData(f=f)
                    if tokens is None:
                        break
                    VMO = float(tokens[1])
                    MMO = float(tokens[2])
                    hmo = float(tokens[3])
                    Hmax = float(tokens[4])
                    tempGrad = float(tokens[5])

                elif "CC====== Aerodynamics" in line:
                    f, tokens = Parser.findData(f=f)
                    if tokens is None:
                        break
                    ndrst = int(tokens[1])
                    S = float(tokens[2])
                    Clbo = float(tokens[3])
                    k = float(tokens[4])

                    Vstall = {}
                    CD0 = {}
                    CD2 = {}
                    HLids = []
                    for _ in range(ndrst):
                        f, tokens = Parser.findData(f=f)
                        if tokens is None:
                            break
                        HLid = tokens[2]
                        Vstall[HLid] = float(tokens[-5])
                        CD0[HLid] = float(tokens[-4])
                        CD2[HLid] = float(tokens[-3])
                        HLids.append(str(HLid))

                    drone = Vstall.get("CR") == 0.0

                    for _ in range(2):
                        f, tokens = Parser.findData(f=f)
                        if tokens and "EXT" in tokens[2]:
                            CD2["SPOILER_EXT"] = float(tokens[3])

                    for _ in range(2):
                        f, tokens = Parser.findData(f=f)
                        if tokens and "DOWN" in tokens[2]:
                            CD0["GEAR_DOWN"] = float(tokens[3])
                            CD2["GEAR_DOWN"] = float(tokens[4])

                    for _ in range(2):
                        f, tokens = Parser.findData(f=f)
                        if tokens and "ON" in tokens[2]:
                            CD2["BRAKES_ON"] = float(tokens[3])

                elif "CC====== Engine Thrust" in line:
                    f, tokens = Parser.findData(f=f)
                    if tokens is None:
                        break
                    Ct = [float(i) for i in tokens[1:-1]]
                    f, tokens = Parser.findData(f=f)
                    if tokens is None:
                        break
                    CTdeslow = float(tokens[1])
                    CTdeshigh = float(tokens[2])
                    HpDes = float(tokens[3])
                    CTdesapp = float(tokens[4])
                    CTdesld = float(tokens[5])
                    f, tokens = Parser.findData(f=f)
                    if tokens is None:
                        break

                elif "CC====== Fuel Consumption" in line:
                    f, tokens = Parser.findData(f=f)
                    if tokens is None:
                        break
                    Cf = [float(i) for i in tokens[1:-1]]
                    f, tokens = Parser.findData(f=f)
                    if tokens is None:
                        break
                    CfDes = [float(i) for i in tokens[1:-1]]
                    f, tokens = Parser.findData(f=f)
                    if tokens is None:
                        break
                    CfCrz = float(tokens[1])

                elif "CC====== Ground" in line:
                    f, tokens = Parser.findData(f=f)
                    if tokens is None:
                        break
                    TOL = float(tokens[1])
                    LDL = float(tokens[2])
                    span = float(tokens[3])
                    length = float(tokens[4])

        data = {
            "acName": [acName],
            "engineType": [engineType],
            "engines": [engines],
            "ICAO": [ICAO],
            "WTC": [WTC],
            "modificationDateOPF": [modificationDateOPF],
            "S": [S],
            "MREF": [MREF],
            "mass": [mass],
            "HLids": [HLids],
            "CD0": [CD0],
            "CD2": [CD2],
            "Vstall": [Vstall],
            "Clbo": [Clbo],
            "k": [k],
            "drone": [drone],
            "numberOfEngines": [numberOfEngines],
            "Ct": [Ct],
            "CTdeslow": [CTdeslow],
            "CTdeshigh": [CTdeshigh],
            "CTdesapp": [CTdesapp],
            "CTdesld": [CTdesld],
            "HpDes": [HpDes],
            "CfDes": [CfDes],
            "CfCrz": [CfCrz],
            "Cf": [Cf],
            "hmo": [hmo],
            "Hmax": [Hmax],
            "tempGrad": [tempGrad],
            "MMO": [MMO],
            "VMO": [VMO],
            "massGrad": [massGrad],
            "MTOW": [MTOW],
            "OEW": [OEW],
            "MPL": [MPL],
            "TOL": [TOL],
            "LDL": [LDL],
            "span": [span],
            "length": [length],
        }
        return pd.DataFrame(data)

    @staticmethod
    def parseAPF(filePath, acName):
        """Parses a BADA3 APF ASCII formatted file."""
        filename = os.path.join(filePath, f"{acName}.APF")

        modificationDateAPF = "UNKNOWN"
        dataLines = []
        with open(filename, "r", encoding="latin-1") as f:
            for line in f:
                if line.startswith("CC") and "Modification_date" in line:
                    parts = line.split(":")[1].split()
                    modificationDateAPF = " ".join(parts[:3])
                elif line.startswith("CD"):
                    tokens = line.split()
                    for tag in ("LO", "AV", "HI"):
                        if tag in tokens:
                            tokens = tokens[tokens.index(tag) + 1 :]
                            break
                    dataLines.append(tokens)
                elif "THE END" in line:
                    break

        dataLines.pop(0)
        AVLine = dataLines[1]

        V1 = {
            "cl": conv.kt2ms(float(AVLine[0])),
            "cr": conv.kt2ms(float(AVLine[3])),
            "des": conv.kt2ms(float(AVLine[8])),
        }
        V2 = {
            "cl": conv.kt2ms(float(AVLine[1])),
            "cr": conv.kt2ms(float(AVLine[4])),
            "des": conv.kt2ms(float(AVLine[7])),
        }
        M = {
            "cl": float(AVLine[2]) / 100.0,
            "cr": float(AVLine[5]) / 100.0,
            "des": float(AVLine[6]) / 100.0,
        }

        return pd.DataFrame(
            {
                "modificationDateAPF": [modificationDateAPF],
                "V1": [V1],
                "V2": [V2],
                "M": [M],
            }
        )

    @staticmethod
    def combineOPF_APF(OPFDataFrame, APFDataFrame):
        """Combines data from OPF and APF DataFrames."""
        return pd.concat(
            [
                OPFDataFrame.reset_index(drop=True),
                APFDataFrame.reset_index(drop=True),
            ],
            axis=1,
        )

    @staticmethod
    def readSynonym(filePath):
        """Reads a BADA3 SYNONYM.NEW ASCII file into a model-filename dict."""
        filename = os.path.join(filePath, "SYNONYM.NEW")
        synonym_fileName = {}

        if os.path.isfile(filename):
            with open(filename, "r", encoding="latin-1") as f:
                for line in f:
                    if line.startswith("CD"):
                        tokens = line.split()
                        synonym_fileName[str(tokens[2])] = str(tokens[-3])

        return synonym_fileName

    @staticmethod
    def readSynonymXML(filePath):
        """Reads a BADA3 SYNONYM.xml file into a code-filename dict."""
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
        """Parses ASCII or XML synonym file and returns the model filename."""
        synonym_fileName = Parser.readSynonym(filePath)
        if not synonym_fileName:
            synonym_fileName = Parser.readSynonymXML(filePath)
        return synonym_fileName.get(acName)

    @staticmethod
    def readGPF(filePath):
        """Parses a BADA3 BADA.GPF ASCII file."""
        filename = os.path.join(filePath, "BADA.GPF")
        GPFparamList = []

        if os.path.isfile(filename):
            with open(filename, "r", encoding="latin-1") as f:
                for line in f:
                    if line.startswith("CD"):
                        tokens = line.split()
                        GPFparamList.append(
                            {
                                "name": str(tokens[1]),
                                "value": float(tokens[5]),
                                "engine": str(tokens[3]).split(","),
                                "phase": str(tokens[4]).split(","),
                                "flight": str(tokens[2]),
                            }
                        )
        return GPFparamList

    @staticmethod
    def readGPFXML(filePath):
        """Parses a BADA3 GPF.xml file."""
        filename = os.path.join(filePath, "GPF.xml")
        GPFparamList = []

        if not os.path.isfile(filename):
            return GPFparamList

        try:
            tree = ET.parse(filename)
            root = tree.getroot()
        except Exception:
            raise IOError(f"{filename} not found or in correct format")

        allEngines = ["JET", "TURBOPROP", "PISTON", "ELECTRIC"]
        allPhases = ["to", "ic", "cl", "cr", "des", "hold", "app", "lnd"]
        allFlights = ["civ", "mil"]

        def _add(name, value, engine=None, phase=None, flight=None):
            GPFparamList.append(
                {
                    "name": name,
                    "value": float(value),
                    "engine": allEngines if engine is None else engine,
                    "phase": allPhases if phase is None else phase,
                    "flight": allFlights if flight is None else flight,
                }
            )

        AccMax = root.find("AccMax")
        _add("acc_long_max", AccMax.find("long").text)
        _add("acc_norm_max", AccMax.find("norm").text)

        AngBank = root.find("AngBank")
        nom_civ = AngBank.find("Nom").find("Civ")
        max_civ = AngBank.find("Max").find("Civ")
        _add(
            "ang_bank_nom",
            nom_civ.find("ToLd").text,
            phase=["to", "ld"],
            flight=["civ"],
        )
        _add(
            "ang_bank_nom",
            nom_civ.find("Others").text,
            phase=["ic", "cl", "cr", "des", "hold", "app"],
            flight=["civ"],
        )
        _add(
            "ang_bank_nom",
            AngBank.find("Nom").find("Mil").text,
            flight=["mil"],
        )
        _add(
            "ang_bank_max",
            max_civ.find("ToLd").text,
            phase=["to", "ld"],
            flight=["civ"],
        )
        _add(
            "ang_bank_max",
            max_civ.find("Hold").text,
            phase=["hold"],
            flight=["civ"],
        )
        _add(
            "ang_bank_max",
            max_civ.find("Others").text,
            phase=["ic", "cl", "cr", "des", "app"],
            flight=["civ"],
        )
        _add(
            "ang_bank_max",
            AngBank.find("Max").find("Mil").text,
            flight=["mil"],
        )

        for param_name, tag in (
            ("C_des_exp", "CDesExp"),
            ("C_th_to", "CThTO"),
            ("C_th_cr", "CTcr"),
            ("C_v_min_to", "CVminTO"),
            ("C_v_min", "CVmin"),
        ):
            _add(param_name, root.find(tag).text)

        for phase_node in root.find("HmaxList").findall("HmaxPhase"):
            key = phase_node.find("Phase").text
            if key in _HMAX_PHASE_MAP:
                param_name, phase_list = _HMAX_PHASE_MAP[key]
                _add(
                    param_name, phase_node.find("Hmax").text, phase=phase_list
                )

        for vdphase in root.find("VdList").findall("VdPhase"):
            Phase = vdphase.find("Phase")
            name = Phase.find("name").text
            index = int(Phase.find("index").text)
            vd = vdphase.find("Vd").text
            if name == "CL" and 1 <= index <= 8:
                _add(f"V_cl_{index}", vd, phase=["cl"])
            elif name == "DES" and 1 <= index <= 7:
                _add(f"V_des_{index}", vd, phase=["des"])

        for vphase in root.find("VList").findall("VPhase"):
            Phase = vphase.find("Phase")
            name = Phase.find("name").text
            index = int(Phase.find("index").text)
            if name == "HOLD" and 1 <= index <= 4:
                _add(f"V_hold_{index}", vphase.find("V").text, phase=["hold"])

        vground = root.find("Vground")
        for gnd_key in ("backtrack", "taxi", "apron", "gate"):
            _add(f"V_{gnd_key}", vground.find(gnd_key).text, phase=["gnd"])

        for CredEng in root.find("CredList").findall("CredEng"):
            eng_type = CredEng.find("EngineType").text
            if eng_type in _CRED_ENGINE_MAP:
                param_name, eng_list = _CRED_ENGINE_MAP[eng_type]
                _add(
                    param_name,
                    CredEng.find("Cred").text,
                    engine=eng_list,
                    phase=["ic", "cl"],
                )

        return GPFparamList

    @staticmethod
    def parseGPF(filePath):
        """Parses a BADA3 GPF from ASCII or XML format."""
        GPFdata = Parser.readGPF(filePath)
        if not GPFdata:
            GPFdata = Parser.readGPFXML(filePath)
        return pd.DataFrame({"GPFdata": [GPFdata]})

    @staticmethod
    def getGPFValue(GPFdata, name, engine="JET", phase="cr", flight="civ"):
        """Retrieves the value of a specified GPF parameter."""
        engineList = _ENGINE_ALIASES.get(engine, (engine,))

        for param in GPFdata:
            if (
                param["name"] == name
                and any(i in engineList for i in param["engine"])
                and phase in param["phase"]
                and flight in param["flight"]
            ):
                return float(param["value"])
        return None

    @staticmethod
    def combineACDATA_GPF(ACDataFrame, GPFDataframe):
        """Combines aircraft-specific data and GPF data DataFrames."""
        return pd.concat(
            [
                ACDataFrame.reset_index(drop=True),
                GPFDataframe.reset_index(drop=True),
            ],
            axis=1,
        )

    @staticmethod
    def parseAll(badaVersion, filePath=None):
        """Parses all BADA3 formatted files and combines them into a single
        DataFrame."""
        if filePath is None:
            filePath = configuration.getBadaVersionPath(
                badaFamily="BADA3", badaVersion=badaVersion
            )

        GPFparsedDataframe = Parser.parseGPF(filePath)
        subfolders = configuration.list_subfolders(filePath)

        dfs = []
        if not subfolders:
            synonym_fileName = Parser.readSynonym(filePath)
            for synonym, file in synonym_fileName.items():
                OPFDataFrame = Parser.parseOPF(filePath, file)
                APFDataFrame = Parser.parseAPF(filePath, file)
                df = Parser.combineOPF_APF(OPFDataFrame, APFDataFrame)
                df.at[0, "acName"] = synonym
                dfs.append(Parser.combineACDATA_GPF(df, GPFparsedDataframe))
        else:
            subfolder_set = set(subfolders)
            synonym_fileName = Parser.readSynonymXML(filePath)
            for synonym, file in synonym_fileName.items():
                if file in subfolder_set:
                    df = Parser.parseXML(filePath, file)
                    df.at[0, "acName"] = synonym
                    dfs.append(
                        Parser.combineACDATA_GPF(df, GPFparsedDataframe)
                    )

        if not dfs:
            return pd.DataFrame()
        return pd.concat(dfs, ignore_index=True)
