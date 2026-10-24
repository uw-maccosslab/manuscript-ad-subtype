"""SAD subgroups from the SMTG peptides that track Abeta 17-28 (LVFFAEDVGSNK).

As in the manuscript: the SMTG peptides significantly correlated with LVFFAEDVGSNK are z-scored
and clustered (Ward linkage) over the brain samples. The sample dendrogram splits into an
ADAD-like cluster and an HC/RAD-like cluster; SAD cases in the ADAD-like cluster are
*SAD group 2* (dominant-like), the rest *SAD group 1* (dominant-unlike). Donors are carried to
the other regions through their donor id.
"""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy.cluster import hierarchy

from . import config, data, stats


@dataclass
class SmtgClustering:
    correlated: pd.DataFrame       # Spearman results of the significant peptides
    z: pd.DataFrame                # z-scored peptides x samples used for clustering
    row_linkage: np.ndarray
    col_linkage: np.ndarray
    sample_cluster: pd.Series      # 1 = HC/RAD-like, 2 = ADAD-like
    sad_groups: pd.DataFrame       # donor, label, sad_group for the SMTG SAD samples


@lru_cache(maxsize=None)
def smtg_clustering(analysis="standard"):
    rd = data.load_region("SMTG", analysis)
    correlated = stats.correlated_peptides(rd)
    z = data.zscore(rd.peptides.loc[correlated.index]).fillna(0.0)
    row_linkage = hierarchy.linkage(z.to_numpy(), method="ward")
    col_linkage = hierarchy.linkage(z.to_numpy().T, method="ward")
    clusters = pd.Series(hierarchy.fcluster(col_linkage, 2, criterion="maxclust"), index=z.columns)
    adad_share = clusters.groupby(rd.meta["group"].eq("ADAD")).value_counts().unstack(fill_value=0)
    adad_cluster = adad_share.loc[True].idxmax()
    sample_cluster = clusters.map(lambda c: 2 if c == adad_cluster else 1)
    sad = rd.meta[rd.meta["group"] == "SAD"]
    sad_groups = pd.DataFrame({
        "donor": sad["donor"],
        "label": sad["label"],
        "sad_group": [f"SAD group {sample_cluster[s]}" for s in sad.index],
    })
    return SmtgClustering(correlated, z, row_linkage, col_linkage, sample_cluster, sad_groups)


def sad_groups(analysis="standard"):
    """donor -> 'SAD group 1' / 'SAD group 2', cached as CSV for inspection."""
    path = config.results_dir(analysis) / "sad_groups_smtg.csv"
    groups = smtg_clustering(analysis).sad_groups
    groups.to_csv(path, index_label="sample")
    return groups.set_index("donor")["sad_group"]


def five_groups(rd):
    """HC, RAD, SAD group 1, SAD group 2, ADAD per sample of a region.

    SAD donors without an SMTG sample have no subgroup and get NaN.
    """
    groups = sad_groups(rd.analysis)
    five = rd.meta["group"].copy()
    is_sad = five == "SAD"
    five[is_sad] = rd.meta.loc[is_sad, "donor"].map(groups)
    return five
