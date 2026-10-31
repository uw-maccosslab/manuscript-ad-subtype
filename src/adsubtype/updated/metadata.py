"""Clinical scores from the updated donor metadata, appended to a region's sample metadata.

The updated metadata has one row per sample label of every region (HZR.. hippocampus, TZR.. SMTG,
PZR.. IPL, CZR.. caudate), so a region's samples are matched on their label.
"""

from functools import lru_cache

import pandas as pd

from .. import config, data

# Updated metadata column -> name used in the figures and tables.
COLUMNS = {
    "last Mmse": "Last MMSE",
    "micro_AmyloidAngiopathyOccipitalLobe_ID": "CAA occipital lobe",
    "GE_atherosclerosis_ID": "Atherosclerosis",
}


@lru_cache(maxsize=None)
def updated_metadata():
    meta = pd.read_csv(config.UPDATED_METADATA)
    meta = meta[meta["Condition"].isin(config.CONDITION_TO_GROUP)]   # donors only, not the pooled references
    if meta["Sample Label"].duplicated().any():
        raise ValueError(f"Duplicate sample labels in {config.UPDATED_METADATA}")
    return meta.set_index("Sample Label")


def region_meta(region):
    """The region's sample metadata with the last MMSE, CAA and atherosclerosis scores appended."""
    meta = data.load_region(region).meta
    scores = updated_metadata()[list(COLUMNS)].rename(columns=COLUMNS)
    missing = set(meta["label"]) - set(scores.index)
    if missing:
        raise ValueError(f"{region} samples missing from the updated metadata: {sorted(missing)}")
    return meta.join(scores, on="label")
