"""Supplemental Figure 3. Principal component analysis of all quantified peptides.

PCA per region of every quantified peptide (z-scored per peptide), with SAD split into the
dominant-unlike SAD group 1 and the dominant-like SAD group 2 from the SMTG clustering.

Usage: python scripts/supfig3_pca_all_peptides.py
"""

import matplotlib.pyplot as plt

from adsubtype import cli, config, data, plotting, stats, subgroups

LABELS = {"HC": "HC", "RAD": "RAD", "SAD group 1": "dominant-unlike SAD", "SAD group 2": "dominant-like SAD",
          "ADAD": "ADAD"}


def make_figure():
    plotting.setup_style()
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 9), gridspec_kw=dict(wspace=0.3, hspace=0.42, left=0.1,
                                                                        right=0.76, top=0.88, bottom=0.08))
    order = ["RAD", "HC", "SAD group 1", "SAD group 2", "ADAD"]
    for ax, region in zip(axes.flat, config.REGIONS):
        rd = data.load_region(region)
        five = subgroups.five_groups(rd)
        scores, explained, n = stats.pca(rd.peptides)
        for g in order:
            pts = scores[five.reindex(scores.index) == g]
            ax.scatter(pts["PC1"], pts["PC2"], marker=config.GROUP_MARKERS[g], s=42, color=config.GROUP_COLORS[g],
                       edgecolor="#222222", linewidth=0.5, label=LABELS[g], zorder=3)
        ax.axhline(0, color="#bbbbbb", linestyle="--", linewidth=0.6)
        ax.axvline(0, color="#bbbbbb", linestyle="--", linewidth=0.6)
        ax.set_xlabel(f"PC1 ({explained[0]:.2%})")
        ax.set_ylabel(f"PC2 ({explained[1]:.2%})")
        # the colored box extends past the text by its padding, so the title is lifted further than that
        ax.set_title(f"{config.REGION_LABELS[region]} (n = {n:,} peptides)", pad=12,
                     bbox=dict(facecolor=config.REGION_COLORS[region], edgecolor="none", boxstyle="square,pad=0.3"))
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="center left", bbox_to_anchor=(0.77, 0.5), title="Group:", frameon=False,
               markerscale=1.2)
    fig.suptitle("Supplemental Figure 3. All quantified tryptic peptides", y=0.98)
    return fig


if __name__ == "__main__":
    cli.run(make_figure, "supfig3_pca_all_peptides", __doc__)
