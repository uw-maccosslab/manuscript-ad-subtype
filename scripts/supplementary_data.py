"""Supplementary Data 1-3 of the manuscript, as CSV files in supplementary_data/.

- Supplementary_Data_1_differential_counts.csv: the number of significant proteins and peptides
  per region and contrast (moderated t, BH-adjusted p < 0.05), for the four clinical groups and for
  five groups with SAD split into its two subgroups. "any contrast" counts the features
  significant in at least one.
- Supplementary_Data_2_significant_proteins.csv: the proteins behind Figure 1, one row per region,
  protein and contrast with a BH-adjusted p < 0.05 in that region's moderated t-tests between HC,
  RAD, SAD and ADAD: the toolkit's statistics (logFC, average log2 abundance, t, p, adjusted p,
  group sizes, posterior variance), each group's mean log2 abundance, and the regions in which the
  protein is significant in any contrast (Figure 1a).
- Supplementary_Data_3_abeta_correlated_peptides.csv: the peptides whose abundance correlates with
  the Abeta 17-28 peptide LVFFAEDVGSNK in each region (Spearman, Bonferroni-adjusted p < 0.05), as
  used for Figures 3 and 4.

The files are tracked in the repository, so they can be read without the PRISM output.

Usage: python scripts/supplementary_data.py
"""

import argparse
import itertools

import pandas as pd

from adsubtype import config, data, stats, subgroups

STAT_COLUMNS = ["logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "n_group1", "n_group2", "posterior_s2",
                "posterior_df"]


def significant_proteins():
    """Per region: every significant (protein, contrast) of the four-group moderated t-tests."""
    tables = {}
    for region in config.REGIONS:
        rd = data.load_region(region)
        groups = rd.meta["group"]
        frames = []
        for reference, study in itertools.combinations(config.GROUPS4, 2):
            res = stats.moderated_contrast(rd, groups.to_dict(), reference, study, "protein")
            frames.append(res[res["adj.P.Val"] < config.FDR])
        sig = pd.concat(frames, ignore_index=True)
        means = rd.proteins.T.groupby(groups).mean().T[config.GROUPS4]
        means.columns = [f"mean log2 abundance {g}" for g in config.GROUPS4]
        info = rd.protein_info[["leading_protein", "leading_gene_name", "leading_description", "n_peptides"]]
        table = (sig[["Protein", "contrast", *STAT_COLUMNS]]
                 .rename(columns={"Protein": "protein_group"})
                 .join(info, on="protein_group")
                 .join(means, on="protein_group"))
        tables[region] = table
    # regions in which each leading accession is significant, the sets of Figure 1a
    regions_of = {}
    for region, table in tables.items():
        for accession in table["leading_protein"].unique():
            regions_of.setdefault(accession, []).append(config.REGION_LABELS[region])
    for region, table in tables.items():
        table["significant in regions"] = table["leading_protein"].map(lambda a: ";".join(regions_of[a]))
        front = ["protein_group", "leading_protein", "leading_gene_name", "leading_description", "n_peptides",
                 "significant in regions", "contrast"]
        tables[region] = table[front + [c for c in table.columns if c not in front]].sort_values(
            ["contrast", "adj.P.Val"])
    return tables


def correlated_peptides():
    out = {}
    for region in config.REGIONS:
        rd = data.load_region(region)
        corr = stats.correlated_peptides(rd)
        corr = corr.join(rd.peptide_info[["protein_group", "leading_name"]])
        corr.index.name = "modified_sequence"
        out[region] = corr[["sequence", "protein_group", "leading_protein", "leading_name", "leading_gene_name",
                            "rho", "p", "p_bonferroni", "n"]].sort_values("rho")
    return out


def differential_counts():
    """Significant feature counts per region, design (4 or 5 groups), level and contrast."""
    rows = []
    for region in config.REGIONS:
        rd = data.load_region(region)
        designs = {"4 groups": (rd.meta["group"], config.GROUPS4),
                   "5 groups": (subgroups.five_groups(rd), config.GROUPS5)}
        for design, (groups, order) in designs.items():
            present = [g for g in order if (groups == g).sum() >= 2]
            for level in ["protein", "peptide"]:
                tag = design.replace(" ", "")
                cache = config.results_dir() / f"diff_{level}_{tag}_{region}.parquet"
                pairwise = stats.all_pairwise(rd, groups.dropna().to_dict(), present, level, cache)
                counts = pairwise[pairwise["adj.P.Val"] < config.FDR].groupby("contrast").size()
                rows.append({"region": region, "design": design, "level": level,
                             "any contrast": len(stats.significant_features(pairwise)), **counts.to_dict()})
    return pd.DataFrame(rows).set_index(["region", "design", "level"]).fillna(0).astype(int)


def _by_region(tables):
    """One table of every region, with the region (HIPP, SMTG, IPL, CN) as its first column."""
    frames = []
    for region, table in tables.items():
        table = table.copy()
        table.insert(0, "region", config.REGION_LABELS[region])
        frames.append(table)
    return pd.concat(frames, ignore_index=True)


def main(argv=None):
    argparse.ArgumentParser(description=__doc__).parse_args(argv)
    out = config.supplementary_data_dir()

    path = out / "Supplementary_Data_1_differential_counts.csv"
    differential_counts().to_csv(path, lineterminator="\n")
    print(path)

    proteins = _by_region(significant_proteins())
    path = out / "Supplementary_Data_2_significant_proteins.csv"
    proteins.to_csv(path, index=False, lineterminator="\n")
    print(path, proteins.groupby("region", sort=False)["protein_group"].nunique().to_dict())

    peptides = _by_region({region: table.reset_index() for region, table in correlated_peptides().items()})
    path = out / "Supplementary_Data_3_abeta_correlated_peptides.csv"
    peptides.to_csv(path, index=False, lineterminator="\n")
    print(path, peptides.groupby("region", sort=False).size().to_dict())


if __name__ == "__main__":
    main()
