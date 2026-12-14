"""Transcription-factor vocabulary shared by 07_integrate.py, 10_apply_review.py and 11_export.py."""
import re

# PlantTFDB family -> description used in the table
TF_NAME = {
    "AP2": "AP2/ERF transcription factor, AP2 subfamily", "ERF": "AP2/ERF transcription factor, ERF subfamily",
    "RAV": "AP2/ERF-B3 transcription factor, RAV subfamily", "ARF": "Auxin response factor (B3-type transcription factor)",
    "B3": "B3-domain transcription factor", "BBR-BPC": "BASIC PENTACYSTEINE (BBR/BPC) transcription factor",
    "BES1": "BES1/BZR1-family transcription factor", "bHLH": "bHLH transcription factor", "bZIP": "bZIP transcription factor",
    "CO-like": "CONSTANS-like B-box zinc-finger transcription factor", "DBB": "Double B-box zinc-finger protein (DBB/BBX)",
    "Dof": "Dof zinc-finger transcription factor", "GATA": "GATA zinc-finger transcription factor",
    "LSD": "LSD1-like zinc-finger protein", "YABBY": "YABBY transcription factor",
    "C2H2": "C2H2 zinc-finger transcription factor", "C3H": "CCCH-type (C3H) zinc-finger protein",
    "CAMTA": "Calmodulin-binding transcription activator (CAMTA)", "CPP": "CPP (CXC/TCR-domain) transcription factor",
    "E2F/DP": "E2F/DP transcription factor", "EIL": "ETHYLENE INSENSITIVE3-like (EIL) transcription factor",
    "FAR1": "FAR1-related sequence (FRS) protein", "ARR-B": "Type-B response regulator (ARR-B, GARP family)",
    "G2-like": "GARP G2-like transcription factor", "GeBP": "GeBP transcription factor", "GRAS": "GRAS-family transcriptional regulator",
    "GRF": "Growth-regulating factor (GRF)", "HD-ZIP": "Homeobox-leucine zipper (HD-ZIP) transcription factor",
    "TALE": "TALE homeobox transcription factor (KNOX/BELL)", "WOX": "WUSCHEL-related homeobox (WOX) transcription factor",
    "HB-PHD": "PHD-finger homeobox (HB-PHD) transcription factor", "HB-other": "Homeobox transcription factor",
    "HRT-like": "HRT-like transcription factor", "HSF": "Heat stress transcription factor (HSF)",
    "LBD": "LOB-domain (LBD) transcription factor", "LFY": "FLORICAULA/LEAFY transcription factor",
    "M-type_MADS": "Type I (M-type) MADS-box transcription factor", "MIKC_MADS": "MIKC-type MADS-box transcription factor",
    "MYB": "R2R3/3R MYB transcription factor", "MYB_related": "MYB-related (single-repeat) transcription factor",
    "NAC": "NAC transcription factor", "NF-X1": "NF-X1-type zinc-finger transcription factor",
    "NF-YA": "Nuclear transcription factor Y subunit A (NF-YA)", "NF-YB": "Nuclear transcription factor Y subunit B (NF-YB)",
    "NF-YC": "Nuclear transcription factor Y subunit C (NF-YC)", "Nin-like": "NIN-like (RWP-RK) transcription factor",
    "NZZ/SPL": "NOZZLE/SPOROCYTELESS transcription factor", "S1Fa-like": "S1Fa-like DNA-binding protein",
    "SAP": "STERILE APETALA-like protein", "SBP": "SQUAMOSA promoter-binding (SBP) transcription factor",
    "SRS": "SHI-related sequence (SRS) transcription factor", "STAT": "STAT-type transcription factor",
    "TCP": "TCP transcription factor", "Trihelix": "Trihelix transcription factor", "VOZ": "VOZ transcription factor",
    "Whirly": "Whirly single-stranded DNA-binding protein", "WRKY": "WRKY transcription factor",
    "ZF-HD": "Zinc-finger homeodomain (ZF-HD) protein",
}
# family labels used by PlantTFcat / iTAK in the published annotation -> PlantTFDB families
LABEL2FAM = {
    "C2H2": {"C2H2"}, "MYB-HB-like": {"MYB", "MYB_related", "G2-like", "ARR-B", "Trihelix"}, "MYB/SANT": {"MYB", "MYB_related"},
    "MYB": {"MYB"}, "MYB-related": {"MYB_related"}, "AP2-EREBP": {"ERF", "AP2", "RAV"}, "AP2/ERF-AP2": {"AP2"}, "AP2/ERF-ERF": {"ERF"},
    "AP2/ERF-RAV": {"RAV"}, "RAV": {"RAV"}, "bHLH": {"bHLH"}, "Hap3/NF-YB": {"NF-YB", "NF-YC"}, "NF-YB": {"NF-YB"}, "NF-YC": {"NF-YC"},
    "Hap2/NF-YA": {"NF-YA"}, "NF-YA": {"NF-YA"}, "B3-Domain": {"B3", "ARF", "RAV"}, "B3": {"B3"}, "B3-ARF": {"ARF"}, "ARF": {"ARF"},
    "MADS-type1": {"M-type_MADS"}, "MADS-M-type": {"M-type_MADS"}, "MADS-MIKC": {"MIKC_MADS"}, "NAM": {"NAC"}, "NAC": {"NAC"},
    "WRKY": {"WRKY"}, "bZIP": {"bZIP"}, "C3H": {"C3H"}, "GRAS": {"GRAS"}, "AS2-LOB": {"LBD"}, "LOB": {"LBD"},
    "Homobox-WOX": {"WOX"}, "HB-WOX": {"WOX"}, "GRF": {"GRF"}, "FAR": {"FAR1"}, "FAR1": {"FAR1"}, "C2C2-Dof": {"Dof"},
    "C2C2-GATA": {"GATA"}, "HSF-type-DNA-binding": {"HSF"}, "HSF": {"HSF"}, "SBP": {"SBP"}, "C2C2-CO-like": {"CO-like", "DBB"},
    "DBB": {"DBB"}, "TCP": {"TCP"}, "ZF-HD": {"ZF-HD"}, "zf-HD": {"ZF-HD"}, "Homeodomain-TALE-BEL": {"TALE"},
    "Homeodomain-TALE-KNOX": {"TALE"}, "HB-BELL": {"TALE"}, "HB-KNOX": {"TALE"}, "HD-ZIP": {"HD-ZIP"}, "HB-HD-ZIP": {"HD-ZIP"},
    "HB-PHD": {"HB-PHD"}, "HB-other": {"HB-other", "WOX", "TALE", "HD-ZIP", "HB-PHD"}, "Nin-like": {"Nin-like"},
    "RWP-RK": {"Nin-like"}, "Trihelix": {"Trihelix"}, "SAP": {"SAP"}, "STY-LRP1": {"SRS"}, "SRS": {"SRS"},
    "RR-B-type": {"ARR-B"}, "GARP-ARR-B": {"ARR-B"}, "GARP-G2-like": {"G2-like"}, "EIL": {"EIL"}, "C2C2-YABBY": {"YABBY"},
    "CG1-CAMTA": {"CAMTA"}, "CAMTA": {"CAMTA"}, "BES/BZR": {"BES1"}, "BES1": {"BES1"}, "E2F-DP": {"E2F/DP"}, "Znf-LSD": {"LSD"},
    "C2C2-LSD": {"LSD"}, "GeBP": {"GeBP"}, "GAGA-Binding-like": {"BBR-BPC"}, "BBR-BPC": {"BBR-BPC"}, "HRT": {"HRT-like"},
    "S1Fa-like": {"S1Fa-like"}, "VOZ": {"VOZ"}, "NOZZLE": {"NZZ/SPL"}, "LFY": {"LFY"}, "STAT": {"STAT"}, "Tesmin": {"CPP"},
    "CPP": {"CPP"}, "ssDNA-binding-TF": {"Whirly"}, "Whirly": {"Whirly"}, "NF-X1": {"NF-X1"},
}


# descriptions that name a sequence-specific TF (used to recognise TF genes with incomplete models)
TF_DESC = re.compile(r"transcription factor|\bMYB|bHLH|\bNAC\b|WRKY|MADS|homeobox|homeodomain|bZIP|\bAP2\b|\bERF\b|"
                     r"ethylene-responsive|GRAS|SQUAMOSA|\bSBP\b|\bSPL\d*|\bLOB\b|\bLBD|\bHSF|heat stress transcription|C2H2|"
                     r"\bB3\b|auxin response factor|\bDof\b|GATA|\bTCP\b|FAR1|\bFRS|CONSTANS|\bCOL\d|B-box|SHI-related|\bSRS\b|"
                     r"\bCPP\b|VOZ|\bWOX|KNOX|BELL|trihelix|NIN-like|growth-regulating|YABBY|\bE2F|EIN3|CAMTA|NF-Y", re.I)
NOT_TF_DESC = re.compile(r"transcription initiation|general transcription factor|TFII|TATA|mediator|co-?repressor|topless|elongation|histone|polymerase", re.I)


def is_tf_name(desc):
    return bool(TF_DESC.search(desc)) and not NOT_TF_DESC.search(desc)
