"""Differential abundance counts by region (the manuscript's supplemental table of significant
features).

Moderated t-tests (proteomics-toolkit) for every pair of groups, at protein and peptide level,
with the four clinical groups and with SAD split into its two subgroups (five groups).
Significant: Benjamini-Hochberg adjusted p < 0.05. The "any contrast" column is the number of
features significant in at least one contrast.

Usage: python scripts/table_differential_counts.py [--analysis standard|libassist|both]
"""

import matplotlib.pyplot as plt
import pandas as pd

from adsubtype import cli, config, data, stats, subgroups


def make_table(analysis="standard"):
    rows = []
    for region in config.REGIONS:
        rd = data.load_region(region, analysis)
        designs = {"4 groups": (rd.meta["group"], config.GROUPS4),
                   "5 groups": (subgroups.five_groups(rd), config.GROUPS5)}
        for design, (groups, order) in designs.items():
            present = [g for g in order if (groups == g).sum() >= 2]
            for level in ["protein", "peptide"]:
                tag = design.replace(" ", "")
                cache = config.results_dir(analysis) / f"diff_{level}_{tag}_{region}.parquet"
                pairwise = stats.all_pairwise(rd, groups.dropna().to_dict(), present, level, cache)
                counts = pairwise[pairwise["adj.P.Val"] < config.FDR].groupby("contrast").size()
                rows.append({"region": region, "design": design, "level": level,
                             "any contrast": len(stats.significant_features(pairwise)), **counts.to_dict()})
    table = pd.DataFrame(rows).set_index(["region", "design", "level"]).fillna(0).astype(int)
    table.to_csv(config.results_dir(analysis) / "differential_counts.csv")
    return table


def make_figure(analysis="standard"):
    table = make_table(analysis).reset_index()
    fig, ax = plt.subplots(figsize=(16, 0.3 * len(table) + 1.2))
    ax.set_axis_off()
    t = ax.table(cellText=table.values, colLabels=table.columns, loc="center", cellLoc="center")
    t.auto_set_font_size(False)
    t.set_fontsize(6.5)
    t.scale(1, 1.25)
    ax.set_title(f"Significant features (BH adj. p < 0.05) - {config.ANALYSIS_TITLES[analysis]}", fontsize=10)
    return fig


if __name__ == "__main__":
    cli.run(make_figure, "table_differential_counts", __doc__)
