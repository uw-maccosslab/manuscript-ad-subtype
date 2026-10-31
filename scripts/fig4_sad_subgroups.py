"""Figure 4. SAD subgroups are most distinct in SMTG.

a) Principal component analysis, per region, of the peptides whose abundance correlates with the
   Abeta 17-28 peptide LVFFAEDVGSNK in that region (Spearman, Bonferroni-adjusted p < 0.05),
   z-scored per peptide.
b) log2 abundance by group of LVFFAEDVGSNK (APP 688-699), tau SGYSSPGSPGTPGSR (195-209) and
   IGSLDNITHVPGGGNK (354-369), and ApoE LGPLVEQGR (199-207).

SAD groups come from the SMTG clustering (Figure 3) and are carried to the other regions by
donor; SAD donors with no SMTG sample have no subgroup and are not plotted.

Usage: python scripts/fig4_sad_subgroups.py
"""

import matplotlib.pyplot as plt

from adsubtype import cli, config, data, plotting, stats, subgroups

PEPTIDES = [("APP", config.ABETA_17_28), ("TAU", config.TAU_195_209), ("TAU", config.TAU_354_369),
            ("ApoE", config.APOE_199_207)]


def scatter_groups(ax, scores, groups, order):
    for g in order:
        pts = scores[groups.reindex(scores.index) == g]
        ax.scatter(pts["PC1"], pts["PC2"], marker=config.GROUP_MARKERS[g], s=26, color=config.GROUP_COLORS[g],
                   edgecolor="#222222", linewidth=0.5, label=g, zorder=3)
    ax.axhline(0, color="#bbbbbb", linestyle="--", linewidth=0.6)
    ax.axvline(0, color="#bbbbbb", linestyle="--", linewidth=0.6)


def make_figure():
    plotting.setup_style()
    order = config.GROUPS5
    fig, axes = plt.subplots(4, 5, figsize=(14.5, 11.8),
                             gridspec_kw=dict(width_ratios=[1.6, 1, 1, 1, 1], wspace=0.34, hspace=0.36,
                                              left=0.09, right=0.86, top=0.91, bottom=0.06))
    for i, region in enumerate(config.REGIONS):
        rd = data.load_region(region)
        five = subgroups.five_groups(rd)
        corr = stats.correlated_peptides(rd)
        scores, explained, _ = stats.pca(rd.peptides.loc[corr.index])
        scatter_groups(axes[i, 0], scores, five, order)
        for coll in axes[i, 0].collections:
            coll.set_sizes([40])
        axes[i, 0].set_xlabel(f"PC1 ({explained[0]:.1%})")
        axes[i, 0].set_ylabel(f"PC2 ({explained[1]:.1%})")
        axes[i, 0].text(0.02, 0.97, f"n = {len(corr)} peptides", transform=axes[i, 0].transAxes,
                        fontsize=plotting.TICK_SIZE, va="top")
        for j, (protein, seq) in enumerate(PEPTIDES, start=1):
            row = data.peptide_row(rd, seq)
            if row is None:
                axes[i, j].text(0.5, 0.5, "not quantified", ha="center", transform=axes[i, j].transAxes)
                continue
            plotting.box_points(axes[i, j], row, five, order, point_size=12)
            axes[i, j].set_xticklabels([])
            axes[i, j].tick_params(axis="x", length=0)
            if i == 0:
                axes[i, j].set_title(f"{protein}: {seq}", fontsize=plotting.LABEL_SIZE)
        plotting.region_label(fig, axes[i, 0], region, pad=0.05, width=0.02)
    for j in range(1, 5):
        lims = [axes[i, j].get_ylim() for i in range(4)]
        for i in range(4):
            axes[i, j].set_ylim(min(lo for lo, _ in lims), max(hi for _, hi in lims))
    axes[0, 0].set_title("Abeta 17-28 correlated peptides", fontsize=plotting.LABEL_SIZE)
    axes[1, 1].set_ylabel("log2(peptide abundance)")
    fig.text(0.06, 0.95, "a", fontsize=plotting.LETTER_SIZE, fontweight="bold")
    fig.text(0.33, 0.95, "b", fontsize=plotting.LETTER_SIZE, fontweight="bold")
    plotting.group_legend(fig, order, loc="center left", ncol=1, bbox_to_anchor=(0.87, 0.5), markers=True,
                          markerscale=1.3)
    fig.suptitle("Figure 4", y=0.985)
    return fig


if __name__ == "__main__":
    cli.run(make_figure, "fig4_sad_subgroups", __doc__)
