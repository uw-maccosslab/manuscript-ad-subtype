"""Paths, names and colors shared by every figure script."""

import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]

# Folder holding the Skyline-PRISM output directories (<Region>-PRISM-Output).
DATA_ROOT = Path(os.environ.get("HUAD_DATA_ROOT", r"W:\redo-HuAD-Clean"))

RESULTS_ROOT = REPO_ROOT / "results"   # cached statistics, clusters and enrichment queries
FIGURES_ROOT = REPO_ROOT / "figures"   # rendered figures and the CSV files that go with them
SUPPLEMENTARY_DATA_ROOT = REPO_ROOT / "supplementary_data"   # Supplementary Data 1-3 (tracked)
REFERENCE_FASTA = REPO_ROOT / "data" / "reference_sequences.fasta"

# Updated donor metadata (last MMSE, cerebral amyloid angiopathy, atherosclerosis), one row per
# sample label of every region.
UPDATED_METADATA = Path(os.environ.get("HUAD_METADATA",
                                       DATA_ROOT / "HuAD Clean Diagnosis Samples-Metadata-updated.csv"))

# Each region's PRISM output (transition-sum rollup to peptides).
OUTPUT_DIR = "{region}-PRISM-Output"

# Regions in the manuscript's figure order, with its panel labels and strip colors.
REGIONS = ["Hippocampus", "SMTG", "IPL", "Caudate"]
REGION_LABELS = {"Hippocampus": "HIPP", "SMTG": "SMTG", "IPL": "IPL", "Caudate": "CN"}
REGION_COLORS = {"Hippocampus": "#FDE7B4", "SMTG": "#BFE3F5", "IPL": "#C5E8C2", "Caudate": "#F6B3B4"}

# Skyline Condition annotation -> manuscript group.
CONDITION_TO_GROUP = {
    "HCF/Low ADNC": "HC",
    "HCF/High ADNC": "RAD",
    "Sporadic ADD": "SAD",
    "Autosomal Dominant ADD": "ADAD",
}
GROUPS4 = ["HC", "RAD", "SAD", "ADAD"]
GROUPS5 = ["HC", "RAD", "SAD group 1", "SAD group 2", "ADAD"]
GROUP_LABELS = {
    "HC": "Healthy (HC)",
    "RAD": "Resilient to AD (RAD)",
    "SAD": "Sporadic AD (SAD)",
    "ADAD": "Autosomal Dominant AD (ADAD)",
    "SAD group 1": "SAD group 1",
    "SAD group 2": "SAD group 2",
}
GROUP_COLORS = {
    "HC": "#4A8FD4",
    "RAD": "#2B2D7E",
    "SAD": "#F3B83C",
    "SAD group 1": "#F7D23E",
    "SAD group 2": "#F59A32",
    "ADAD": "#F0582B",
}
GROUP_MARKERS = {"HC": "^", "RAD": "D", "SAD group 1": "v", "SAD group 2": "s", "ADAD": "o", "SAD": "v"}

# Proteins and peptides the manuscript follows.
APP, TAU, APOE = "P05067", "P10636", "P02649"
TAU_2N4R = "P10636-8"   # the 441-residue isoform the manuscript numbers tau residues on
ABETA_17_28 = "LVFFAEDVGSNK"
TAU_354_369 = "IGSLDNITHVPGGGNK"
TAU_195_209 = "SGYSSPGSPGTPGSR"
APOE_199_207 = "LGPLVEQGR"
APP_439_450 = "VESLEQEAANER"

# Peptides shown in the manuscript's Figure 5, by residues (APP on P05067, tau on 2N4R).
MANUSCRIPT_FIG5_PEPTIDES = {
    APP: [(289, 301), (439, 450), (451, 460), (569, 585), (586, 601), (677, 687), (688, 699)],
    TAU: [(6, 23), (25, 44), (68, 87), (181, 190), (195, 209), (212, 221), (231, 240), (260, 267), (275, 281),
          (282, 290), (299, 317), (322, 340), (354, 369), (386, 395), (396, 406)],
}

# Residues numbered under the protein drawing of Figure 5 and Supplementary Figures 2 and 5:
# APP 672 is the first residue of Abeta; tau 45, 103, 151, 244 and 369 bound its N-terminal inserts,
# proline-rich region and microtubule-binding repeats on 2N4R.
TRACK_RESIDUES = {APP: [672], TAU: [45, 103, 151, 244, 369]}

FDR = 0.05           # Benjamini-Hochberg threshold for differential abundance
BONFERRONI = 0.05     # family-wise threshold for the Spearman correlations


def output_dir(region):
    """The PRISM output directory of one region."""
    return DATA_ROOT / OUTPUT_DIR.format(region=region)


def results_dir():
    RESULTS_ROOT.mkdir(parents=True, exist_ok=True)
    return RESULTS_ROOT


def supplementary_data_dir():
    SUPPLEMENTARY_DATA_ROOT.mkdir(parents=True, exist_ok=True)
    return SUPPLEMENTARY_DATA_ROOT


def figures_dir(*parts):
    path = FIGURES_ROOT.joinpath(*parts)
    path.mkdir(parents=True, exist_ok=True)
    return path
