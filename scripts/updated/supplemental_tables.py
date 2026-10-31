"""Supplemental data tables as CSV, in figures/updated/supplemental.

- sig_proteins_<region>.csv: the proteins behind Figure 1, one row per protein and contrast with a
  BH-adjusted p < 0.05 in that region's moderated t-tests between HC, RAD, SAD and ADAD: the
  toolkit's statistics (logFC, average log2 abundance, t, p, adjusted p, group sizes, posterior
  variance), each group's mean log2 abundance, and the regions in which the protein is significant
  in any contrast (Figure 1a).
- abeta_correlated_peptides_<region>.csv: the peptides whose abundance correlates with the Abeta
  17-28 peptide LVFFAEDVGSNK in that region (Spearman, Bonferroni-adjusted p < 0.05), as used for
  Figures 3 and 4.
- differential_counts.csv: significant proteins and peptides per region, design and contrast
  (scripts/table_differential_counts.py).

Usage: python scripts/updated/supplemental_tables.py
"""

import argparse
import itertools

import pandas as pd

from adsubtype import config, data, stats
from adsubtype.updated import originals, style

table_differential_counts = originals.load("table_differential_counts")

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


def main(argv=None):
    argparse.ArgumentParser(description=__doc__).parse_args(argv)
    out = style.output_dir("supplemental")
    for region, table in significant_proteins().items():
        path = out / f"sig_proteins_{config.REGION_LABELS[region]}.csv"
        table.to_csv(path, index=False)
        print(path, len(table), "rows,", table["protein_group"].nunique(), "proteins")
    for region, table in correlated_peptides().items():
        path = out / f"abeta_correlated_peptides_{config.REGION_LABELS[region]}.csv"
        table.to_csv(path)
        print(path, len(table), "peptides")
    path = out / "differential_counts.csv"
    table_differential_counts.make_table().to_csv(path)
    print(path)


if __name__ == "__main__":
    main()
