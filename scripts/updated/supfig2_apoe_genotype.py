"""Supplemental Figure 2 (revised). APOE and APP abundance by APOE genotype.

The figure of scripts/supfig2_apoe_genotype.py with larger type, a 600 dpi PNG and a PDF.

Usage: python scripts/updated/supfig2_apoe_genotype.py
"""

import matplotlib.pyplot as plt
from matplotlib.patches import Patch

from adsubtype import config, data, plotting
from adsubtype.updated import cli, originals, style

original = originals.load("supfig2_apoe_genotype")


def make_figure():
    style.setup_style()
    fig, axes = plt.subplots(4, 4, figsize=(15, 11.5), gridspec_kw=dict(width_ratios=[1, 1.6, 1.6, 1.6],
                                                                         wspace=0.25, hspace=0.42, left=0.09,
                                                                         right=0.99, top=0.92, bottom=0.1))
    for i, region in enumerate(config.REGIONS):
        rd = data.load_region(region)
        g = rd.meta["group"]
        geno = rd.meta["APOE Alleles"]
        apoe = data.zscore(data.protein_row(rd, config.APOE))
        app = data.zscore(data.protein_row(rd, config.APP))
        abeta = data.zscore(data.peptide_row(rd, config.ABETA_17_28))
        plotting.box_points(axes[i, 0], apoe, g, config.GROUPS4, point_size=12)
        axes[i, 0].set_xticklabels([original.SHORT[x] for x in config.GROUPS4])
        axes[i, 0].axhline(0, color="#999999", linewidth=0.6)
        for j, values in enumerate([apoe, app, abeta], start=1):
            original.by_genotype(axes[i, j], values, g, geno)
            axes[i, j].tick_params(axis="x", labelsize=style.TICK_SIZE - 1.5)
            for coll in axes[i, j].collections:
                coll.set_sizes([10])
        style.region_label(fig, axes[i, 0], region, pad=0.045, width=0.018)
    axes[1, 0].set_ylabel("z-score protein abundance")
    axes[1, 1].set_ylabel("z-score abundance")
    for j, title in enumerate(["APOE protein", "APOE protein by genotype", "APP protein by genotype",
                               "APP LVFFAEDVGSNK by genotype"]):
        axes[0, j].set_title(title)
        fig.text(axes[0, j].get_position().x0 - 0.025, 0.95, "abcd"[j], fontsize=style.LETTER_SIZE,
                 fontweight="bold")
    handles = [Patch(facecolor=config.GROUP_COLORS[x], edgecolor="#555555", label=original.LEGEND[x])
               for x in config.GROUPS4]
    style.legend_inline_title(fig, handles, "Condition:", x=0.54, y=0.01)
    fig.suptitle("Supplemental Figure 2", y=0.99)
    return fig


if __name__ == "__main__":
    cli.run(make_figure, "supfig2_apoe_genotype", __doc__)
