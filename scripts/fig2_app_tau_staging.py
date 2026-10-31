"""Figure 2. APP and tau peptide measurements distinguish between diagnosis groups.

a) APP protein abundance (z-scored across the region's samples), the log2 abundance of the
   Abeta 17-28 tryptic peptide LVFFAEDVGSNK (APP 688-699), and the same peptide split by each
   donor's CERAD score for neuritic plaques (C0, C2, C3; no donor scored C1).
b) Tau protein abundance (z-scored), the log2 abundance of IGSLDNITHVPGGGNK (tau 354-369, 2N4R
   numbering), and the same peptide split by neurofibrillary degeneration.

The PRISM sample metadata carry the NIA-AA "B" score (B0-B3: Braak stages 0, I-II, III-IV, V-VI),
not the Braak stage I-VI the manuscript plotted, so panel b's split is by B score.

Usage: python scripts/fig2_app_tau_staging.py
"""

import matplotlib.pyplot as plt
from matplotlib.patches import Patch

from adsubtype import cli, config, data, plotting


def make_figure():
    plotting.setup_style()
    order = config.GROUPS4
    fig, axes = plt.subplots(4, 6, figsize=(15, 10.8),
                             gridspec_kw=dict(width_ratios=[1, 1, 1.8, 1, 1, 2.2], wspace=0.36, hspace=0.2,
                                              left=0.08, right=0.99, top=0.9, bottom=0.1))
    regions = {region: data.load_region(region) for region in config.REGIONS}
    cerad_levels = sorted(set().union(*(rd.meta["CERAD Score"].dropna() for rd in regions.values())))
    braak_levels = sorted(set().union(*(rd.meta["Braak Stage"].dropna() for rd in regions.values())))
    for i, (region, rd) in enumerate(regions.items()):
        g = rd.meta["group"]
        app = data.zscore(data.protein_row(rd, config.APP))
        abeta = data.peptide_row(rd, config.ABETA_17_28)
        tau = data.zscore(data.protein_row(rd, config.TAU))
        tau354 = data.peptide_row(rd, config.TAU_354_369)

        plotting.box_points(axes[i, 0], app, g, order, point_size=12)
        plotting.box_points(axes[i, 1], abeta, g, order, point_size=12)
        plotting.stratified_box_points(axes[i, 2], abeta, g, rd.meta["CERAD Score"], cerad_levels, order,
                                       [f"C{int(c)}" for c in cerad_levels], point_size=10)
        plotting.box_points(axes[i, 3], tau, g, order, point_size=12)
        plotting.box_points(axes[i, 4], tau354, g, order, point_size=12)
        plotting.stratified_box_points(axes[i, 5], tau354, g, rd.meta["Braak Stage"], braak_levels, order,
                                       [f"B{int(b)}" for b in braak_levels], point_size=10)
        for ax in axes[i]:
            if ax not in (axes[i, 2], axes[i, 5]):
                ax.set_xticklabels([])
                ax.tick_params(axis="x", length=0)
            if i < 3 and ax in (axes[i, 2], axes[i, 5]):
                ax.xaxis.set_ticks_position("top") if i == 0 else ax.set_xticklabels([])
            ax.tick_params(axis="x", labelsize=plotting.LABEL_SIZE)
        axes[i, 2].sharey(axes[i, 1])
        axes[i, 5].sharey(axes[i, 4])
        plotting.region_label(fig, axes[i, 0], region, pad=0.04, width=0.02)

    axes[1, 0].set_ylabel("z-score protein abundance")
    axes[1, 1].set_ylabel("log2(LVFFAEDVGSNK peptide)")
    axes[1, 3].set_ylabel("z-score protein abundance")
    axes[1, 4].set_ylabel("log2(IGSLDNITHVPGGGNK peptide)")
    for j, title in enumerate(["APP protein", "LVFFAEDVGSNK", "LVFFAEDVGSNK by CERAD score",
                               "Tau protein", "IGSLDNITHVPGGGNK", "IGSLDNITHVPGGGNK by B score"]):
        axes[0, j].set_title(title, pad=20 if j in (2, 5) else 5)
    for ax in (axes[3, 2], axes[3, 5]):
        ax.xaxis.set_ticks_position("bottom")
    fig.text(0.065, 0.94, "a", fontsize=plotting.LETTER_SIZE, fontweight="bold")
    fig.text(0.535, 0.94, "b", fontsize=plotting.LETTER_SIZE, fontweight="bold")
    handles = [Patch(facecolor=config.GROUP_COLORS[g], edgecolor="#555555", label=config.GROUP_LABELS[g])
               for g in order]
    plotting.legend_inline_title(fig, handles, "Group:", x=0.535, y=0.02)
    fig.suptitle("Figure 2", y=0.985)
    return fig


if __name__ == "__main__":
    cli.run(make_figure, "fig2_app_tau_staging", __doc__)
