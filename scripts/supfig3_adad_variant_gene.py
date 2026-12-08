"""Supplementary Figure 3. Protein and peptide abundance in autosomal dominant AD by causal variant gene.

ADAD cases only, split by the gene carrying their causal variant (APP, PSEN1, PSEN2):
a) APP protein, b) APP peptide VESLEQEAANER (439-450), c) Abeta 17-28 peptide LVFFAEDVGSNK, and
d) APOE protein. Each is z-scored across all of the region's samples before the ADAD cases are
taken out.

Usage: python scripts/supfig3_adad_variant_gene.py
"""

import matplotlib.pyplot as plt
from matplotlib.patches import Patch

from adsubtype import cli, config, data, plotting

GENES = ["APP", "PSEN1", "PSEN2"]
GENE_COLORS = {"APP": "#D6559F", "PSEN1": "#8C7AD9", "PSEN2": "#5FD39A"}

PANELS = [("APP protein", "z-score protein abundance", lambda rd: data.protein_row(rd, config.APP)),
          ("APP VESLEQEAANER", "z-score peptide abundance", lambda rd: data.peptide_row(rd, config.APP_439_450)),
          ("APP LVFFAEDVGSNK", "z-score peptide abundance", lambda rd: data.peptide_row(rd, config.ABETA_17_28)),
          ("APOE protein", "z-score protein abundance", lambda rd: data.protein_row(rd, config.APOE))]


def make_figure():
    plotting.setup_style()
    fig_w, fig_h = 12.0, 11.0
    fig, axes = plt.subplots(4, 4, figsize=(fig_w, fig_h), gridspec_kw=dict(wspace=0.5, hspace=0.15, left=0.13,
                                                                             right=0.98, top=0.92, bottom=0.09))
    for i, region in enumerate(config.REGIONS):
        rd = data.load_region(region)
        adad = rd.meta["group"] == "ADAD"
        gene = rd.meta.loc[adad, "Mutation Status"]
        for j, (title, _, getter) in enumerate(PANELS):
            ax = axes[i, j]
            values = getter(rd)
            if values is None:
                ax.text(0.5, 0.5, "not quantified", ha="center", transform=ax.transAxes)
                continue
            z = data.zscore(values)[adad]
            plotting.box_points(ax, z, gene, GENES, colors=GENE_COLORS, point_size=18)
            ax.axhline(0, color="#999999", linewidth=0.6)
            ax.set_xticklabels([])
            ax.tick_params(axis="x", length=0)
            if i == 0:
                ax.set_title(title)
        plotting.region_label(fig, axes[i, 0], region, pad=0.62 / fig_w, width=0.25 / fig_w)
    middle = (axes[0, 0].get_position().y1 + axes[3, 0].get_position().y0) / 2
    for j, (_, ylabel, _) in enumerate(PANELS):
        x0 = axes[0, j].get_position().x0
        fig.text(x0 - 0.42 / fig_w, middle, ylabel, rotation=90, ha="right", va="center",
                 fontsize=plotting.LABEL_SIZE + 1)
        fig.text(x0 - 0.75 / fig_w, 0.955, "abcd"[j], fontsize=plotting.LETTER_SIZE, fontweight="bold")
    handles = [Patch(facecolor=GENE_COLORS[g], edgecolor="#555555", label=g) for g in GENES]
    plotting.legend_inline_title(fig, handles, "Causal variant gene:", x=0.55, y=0.02)
    fig.suptitle("Supplementary Figure 3", y=0.99)
    return fig


if __name__ == "__main__":
    cli.run(make_figure, "supfig3_adad_variant_gene", __doc__)
