"""Supplementary Figure 4. APOE and APP abundance by APOE genotype.

a) APOE protein abundance by condition (HCF/Low ADNC, HCF/High ADNC, sporadic AD, ADAD).
b-d) Within each condition, by APOE genotype (2/3, 3/3, 3/4, 4/4): b) APOE protein, c) APP
protein, d) Abeta 17-28 peptide LVFFAEDVGSNK. All z-scored across the region's samples.

Usage: python scripts/supfig4_apoe_genotype.py
"""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

from adsubtype import cli, config, data, plotting

GENOTYPES = ["2_3", "3_3", "3_4", "4_4"]
SHORT = {"HC": "Low", "RAD": "High", "SAD": "sAD", "ADAD": "ADAD"}
LEGEND = {"HC": "HCF/Low ADNC", "RAD": "HCF/High ADNC", "SAD": "Sporadic AD", "ADAD": "Autosomal Dominant AD"}


def by_genotype(ax, values, groups, genotypes):
    """Genotype boxes inside a block per condition, colored by condition."""
    block = len(GENOTYPES) + 1
    rng = np.random.default_rng(0)
    for k, g in enumerate(config.GROUPS4):
        for j, geno in enumerate(GENOTYPES):
            d = values[(groups == g) & (genotypes == geno)].dropna().to_numpy()
            if not len(d):
                continue
            x = k * block + j
            bp = ax.boxplot([d], positions=[x], widths=0.75, patch_artist=True, showfliers=False,
                            medianprops=dict(color="black", linewidth=0.9), whiskerprops=dict(linewidth=0.6),
                            capprops=dict(linewidth=0.6), boxprops=dict(linewidth=0.6))
            bp["boxes"][0].set_facecolor(config.GROUP_COLORS[g])
            ax.scatter(x + rng.uniform(-0.15, 0.15, len(d)), d, s=6, color=config.GROUP_COLORS[g],
                       edgecolor="#555555", linewidth=0.3, zorder=3)
        if k:
            ax.axvline(k * block - 1, color="#bbbbbb", linewidth=0.6)
    ax.set_xticks([k * block + j for k in range(4) for j in range(len(GENOTYPES))])
    ax.set_xticklabels([g.replace("_", "/") for _ in range(4) for g in GENOTYPES], rotation=90, fontsize=5.5)
    ax.set_xlim(-0.8, 4 * block - 1.2)
    ax.axhline(0, color="#999999", linewidth=0.6)
    ax.grid(axis="x", visible=False)


def make_figure():
    plotting.setup_style()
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
        axes[i, 0].set_xticklabels([SHORT[x] for x in config.GROUPS4])
        axes[i, 0].axhline(0, color="#999999", linewidth=0.6)
        for j, values in enumerate([apoe, app, abeta], start=1):
            by_genotype(axes[i, j], values, g, geno)
            axes[i, j].tick_params(axis="x", labelsize=plotting.TICK_SIZE - 1.5)
            for coll in axes[i, j].collections:
                coll.set_sizes([10])
        plotting.region_label(fig, axes[i, 0], region, pad=0.045, width=0.018)
    axes[1, 0].set_ylabel("z-score protein abundance")
    axes[1, 1].set_ylabel("z-score abundance")
    for j, title in enumerate(["APOE protein", "APOE protein by genotype", "APP protein by genotype",
                               "APP LVFFAEDVGSNK by genotype"]):
        axes[0, j].set_title(title)
        fig.text(axes[0, j].get_position().x0 - 0.025, 0.95, "abcd"[j], fontsize=plotting.LETTER_SIZE,
                 fontweight="bold")
    handles = [Patch(facecolor=config.GROUP_COLORS[x], edgecolor="#555555", label=LEGEND[x])
               for x in config.GROUPS4]
    plotting.legend_inline_title(fig, handles, "Condition:", x=0.54, y=0.01)
    fig.suptitle("Supplementary Figure 4", y=0.99)
    return fig


if __name__ == "__main__":
    cli.run(make_figure, "supfig4_apoe_genotype", __doc__)
