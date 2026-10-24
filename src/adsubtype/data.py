"""Loading the Skyline-PRISM peptide and protein matrices with their sample metadata.

PRISM writes normalized, batch-corrected quantities on a linear scale with one column per
replicate (``<replicate>__@__<document>``). Everything here works on log2 values and on the
individual brain samples only: the region pool (PRISM *reference*) and the HAD brain
reference (PRISM *qc*) are dropped.
"""

import re
from dataclasses import dataclass
from functools import lru_cache

import numpy as np
import pandas as pd

from . import config

PEPTIDE_ANNOTATIONS = ["PeptideModifiedSequenceUnimodIds", "n_transitions", "mean_rt", "protein_group",
                       "leading_protein", "leading_name", "leading_gene_name"]
PROTEIN_ANNOTATIONS = ["protein_group", "leading_protein", "leading_name", "leading_uniprot_id",
                       "leading_gene_name", "leading_description", "n_peptides", "n_unique_peptides",
                       "low_confidence"]

# Columns that together identify a donor; they are properties of the person, so they agree
# across the four regions' metadata and link one donor's samples between regions.
DONOR_KEY = ["Condition", "Age", "Sex", "Mutation Status", "PMI (hrs)", "APOE Alleles",
             "Study Name", "Braak Stage", "CERAD Score"]


@dataclass
class RegionData:
    region: str
    analysis: str
    meta: pd.DataFrame            # one row per brain sample, indexed by the PRISM sample column
    peptides: pd.DataFrame        # log2 peptide quantities, peptides x samples
    peptide_info: pd.DataFrame    # sequence, stripped sequence, protein and gene per peptide
    proteins: pd.DataFrame        # log2 protein quantities, protein groups x samples
    protein_info: pd.DataFrame    # accession, gene, description, peptide count per protein group

    @property
    def samples(self):
        return list(self.meta.index)

    @property
    def label(self):
        return config.REGION_LABELS[self.region]


def strip_modifications(sequence):
    """LVFFAEDVGSNK from a modified sequence such as C[UNIMOD:4]..."""
    return re.sub(r"\[[^\]]*\]", "", sequence)


def _log2(frame):
    values = frame.to_numpy(dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        logged = np.where(values > 0, np.log2(values), np.nan)
    return pd.DataFrame(logged, index=frame.index, columns=frame.columns)


def _read_metadata(region, analysis):
    meta = pd.read_csv(config.output_dir(region, analysis) / "sample_metadata.csv")
    meta = meta[meta["sample_type"] == "experimental"].copy()
    meta["region"] = region
    meta["label"] = meta["sample"].str.rsplit("-", n=1).str[-1]
    meta["group"] = meta["Condition"].map(config.CONDITION_TO_GROUP)
    return meta


def _donor_key(meta):
    return meta[DONOR_KEY].astype(object).where(meta[DONOR_KEY].notna(), "NA").astype(str).apply("|".join, axis=1)


@lru_cache(maxsize=None)
def donor_table():
    """One row per (region, sample label) with a donor id shared across regions."""
    frames = [_read_metadata(region, "standard") for region in config.REGIONS]
    table = pd.concat(frames, ignore_index=True)
    table["donor_key"] = _donor_key(table)
    if table.duplicated(["region", "donor_key"]).any():
        raise ValueError("Two samples in one region share a donor key; donors cannot be linked across regions.")
    keys = (table.drop_duplicates("donor_key")
            .sort_values(["Condition", "Age", "Sex", "PMI (hrs)"])["donor_key"].tolist())
    ids = {key: f"D{i + 1:02d}" for i, key in enumerate(keys)}
    table["donor"] = table["donor_key"].map(ids)
    return table[["region", "label", "donor"]]


@lru_cache(maxsize=None)
def load_region(region, analysis="standard"):
    """Load one region's PRISM peptide and protein matrices (log2, brain samples only)."""
    out = config.output_dir(region, analysis)
    meta = _read_metadata(region, analysis)
    donors = donor_table()
    meta = meta.merge(donors[donors.region == region][["label", "donor"]], on="label", how="left")
    meta = meta.set_index("sample_id")
    samples = list(meta.index)

    pep = pd.read_parquet(out / "corrected_peptides.parquet")
    pep = pep.set_index("PeptideModifiedSequenceUnimodIds", drop=False)
    peptide_info = pep[PEPTIDE_ANNOTATIONS].copy()
    peptide_info["sequence"] = peptide_info["PeptideModifiedSequenceUnimodIds"].map(strip_modifications)
    peptides = _log2(pep[samples])

    prot = pd.read_parquet(out / "corrected_proteins.parquet").set_index("protein_group", drop=False)
    protein_info = prot[PROTEIN_ANNOTATIONS].copy()
    proteins = _log2(prot[samples])

    return RegionData(region, analysis, meta, peptides, peptide_info, proteins, protein_info)


def peptide_row(rd, sequence):
    """The peptide matrix row for a peptide sequence, preferring its unmodified form."""
    matches = rd.peptide_info.index[rd.peptide_info["sequence"] == sequence]
    if len(matches) == 0:
        return None
    if sequence in matches:
        return rd.peptides.loc[sequence]
    return rd.peptides.loc[rd.peptides.loc[matches].mean(axis=1).idxmax()]


def protein_row(rd, accession):
    """The protein matrix row whose leading protein is ``accession``."""
    groups = rd.protein_info.index[rd.protein_info["leading_protein"] == accession]
    if len(groups) == 0:
        return None
    return rd.proteins.loc[groups[0]]


def zscore(values):
    """z-score across samples (a Series) or per row across columns (a DataFrame)."""
    if isinstance(values, pd.Series):
        return (values - values.mean()) / values.std()
    return values.sub(values.mean(axis=1), axis=0).div(values.std(axis=1), axis=0)
