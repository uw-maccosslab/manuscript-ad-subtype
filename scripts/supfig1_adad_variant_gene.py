"""Supplemental Figure 1. Protein and peptide abundance in autosomal dominant AD by causal variant gene.

ADAD cases only, split by the gene carrying their causal variant (APP, PSEN1, PSEN2):
a) APP protein, b) APP peptide VESLEQEAANER (439-450), c) Abeta 17-28 peptide LVFFAEDVGSNK, and
d) APOE protein. Each is z-scored across all of the region's samples before the ADAD cases are
taken out.

Usage: python scripts/supfig1_adad_variant_gene.py [--analysis standard|libassist|both]
"""

import matplotlib.pyplot as plt
from matplotlib.patches import Patch

from adsubtype import cli, config, data, plotting

GENES = ["APP", "PSEN1", "PSEN2"]
GENE_COLORS = {"APP": "#D6559F", "PSEN1": "#8C7AD9", "PSEN2": "#5FD39A"}


def make_figure(analysis="standard"):
    plotting.setup_style()
    fig, axes = plt.subplots(4, 4, figsize=(9, 9), gridspec_kw=dict(wspace=0.35, hspace=0.15, left=0.12,
                                                                     right=0.98, top=0.92, bottom=0.09))
    panels = [("APP protein", lambda rd: data.protein_row(rd, config.APP)),
              ("APP VESLEQEAANER", lambda rd: data.peptide_row(rd, config.APP_439_450)),
              ("APP LVFFAEDVGSNK", lambda rd: data.peptide_row(rd, config.ABETA_17_28)),
              ("APOE protein", lambda rd: data.protein_row(rd, config.APOE))]
    for i, region in enumerate(config.REGIONS):
        rd = data.load_region(region, analysis)
        adad = rd.meta["group"] == "ADAD"
        gene = rd.meta.loc[adad, "Mutation Status"]
        for j, (title, getter) in enumerate(panels):
            ax = axes[i, j]
            values = getter(rd)
            if values is None:
                ax.text(0.5, 0.5, "not quantified", ha="center", transform=ax.transAxes)
                continue
            z = data.zscore(values)[adad]
            plotting.box_points(ax, z, gene, GENES, colors=GENE_COLORS, point_size=10)
            ax.axhline(0, color="#999999", linewidth=0.6)
            ax.set_xticklabels([])
            if i == 0:
                ax.set_title(title)
        plotting.region_label(fig, axes[i, 0], region, pad=0.05)
    axes[1, 0].set_ylabel("z-score abundance")
    for j, letter in enumerate("abcd"):
        fig.text(axes[0, j].get_position().x0 - 0.03, 0.94, letter, fontsize=13, fontweight="bold")
    fig.legend(handles=[Patch(facecolor=GENE_COLORS[g], edgecolor="#555555", label=g) for g in GENES],
               loc="lower center", ncol=3, title="Causal variant gene:", frameon=False)
    fig.suptitle(f"Supplemental Figure 1 - {config.ANALYSIS_TITLES[analysis]}", fontsize=10, y=0.985)
    return fig


if __name__ == "__main__":
    cli.run(make_figure, "supfig1_adad_variant_gene", __doc__)
