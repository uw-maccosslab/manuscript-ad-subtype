"""Supplementary Table 1. Donors per diagnostic group and brain region.

One row per diagnostic group (HC, RAD, SAD, ADAD), with the number of donors, the number with a
sample in each brain region, their age at death and sex. The two SAD subgroups from the SMTG
clustering of Figure 3 are listed under SAD; SAD donors without an SMTG sample have no subgroup,
so the subgroups do not add up to the SAD row in the other regions. Donors are matched across
regions as in adsubtype.data.donor_table. Also written to figures/suptable1_cohort.csv.

Usage: python scripts/suptable1_cohort.py
"""

import matplotlib.pyplot as plt
import pandas as pd

from adsubtype import cli, config, data, plotting, subgroups

ROWS = ["HC", "RAD", "SAD", "SAD group 1", "SAD group 2", "ADAD"]


def make_table():
    samples = pd.concat([data.load_region(region).meta[["region", "donor", "group", "Age", "Sex"]]
                         for region in config.REGIONS], ignore_index=True)
    sad_group = subgroups.sad_groups()
    rows = []
    for name in ROWS:
        if name in config.GROUPS4:
            members = samples[samples["group"] == name]
        else:
            members = samples[samples["donor"].map(sad_group) == name]
        donors = members.drop_duplicates("donor")
        age = donors["Age"].astype(float)
        female = donors["Sex"] == "Female"
        row = {"Group": ("   " if name not in config.GROUPS4 else "") + config.GROUP_LABELS[name],
               "Donors": len(donors)}
        for region in config.REGIONS:
            row[config.REGION_LABELS[region]] = int((members["region"] == region).sum())
        row["Age at death, years, mean (±SD)"] = f"{age.mean():.1f} (±{age.std():.1f})"
        row["Female, n (%)"] = f"{int(female.sum())} ({female.mean() * 100:.0f}%)"
        rows.append(row)
    table = pd.DataFrame(rows)
    table.to_csv(config.figures_dir() / "suptable1_cohort.csv", index=False, encoding="utf-8-sig")
    return table


def make_figure():
    plotting.setup_style()
    table = make_table()
    fig, ax = plt.subplots(figsize=(13, 0.4 * len(table) + 1))
    ax.set_axis_off()
    t = ax.table(cellText=table.values, colLabels=table.columns, loc="center", cellLoc="center",
                 colLoc="center", colWidths=[0.26, 0.08, 0.08, 0.08, 0.08, 0.08, 0.24, 0.14])
    t.auto_set_font_size(False)
    t.set_fontsize(plotting.LABEL_SIZE)
    t.scale(1, 1.5)
    for (r, c), cell in t.get_celld().items():
        cell.set_edgecolor("#dddddd")
        if r == 0:
            cell.set_text_props(fontweight="bold")
        if c == 0 and r > 0:
            cell.set_text_props(ha="left")
            cell._loc = "left"
    ax.set_title("Supplementary Table 1", fontsize=12)
    return fig


if __name__ == "__main__":
    cli.run(make_figure, "suptable1_cohort", __doc__)
