"""Figure 1. Differential protein abundance profiles among brain regions.

a) UpSet plot of the proteins with significantly different abundance between the four
   diagnostic groups (HC, RAD, SAD, ADAD) in each region. A protein counts as significant when
   any of the six pairwise moderated t-tests (proteomics-toolkit, limma-trend prior with peptide
   count) has a Benjamini-Hochberg adjusted p < 0.05. Proteins are matched across regions by
   their leading UniProt accession.
b-d) GO Biological Process terms (Enrichr) enriched in the proteins significant only in the
   caudate nucleus, only in the SMTG, and only in the IPL. Each panel title gives the number of
   those proteins, as in panel a; Enrichr is queried with their gene symbols. Terms too long for the label column
   are cut, keeping their whole (GO:nnnnnnn) id; each panel is as tall as its number of terms.

The proteins and their statistics are written by scripts/supplementary_data.py.

Usage: python scripts/fig1_region_overlap.py
"""

import matplotlib.pyplot as plt

from adsubtype import cli, config, data, enrich, plotting, stats


PANEL_W = 6.0      # every panel, labels included (in)
LABEL_W = 3.45     # GO term label column (in)
TERM_H = 0.3       # height of one GO term row (in)
UPSET_H = 3.6
X_PAD = 0.55       # room under each panel for its x axis label
TITLE_PAD = 0.55   # room above each panel for its title and letter
COL_X = [0.45, 7.25]
FIG_W = 13.6


def differential_proteins():
    """Per region: the pairwise contrast table and the set of significant leading accessions."""
    out = {}
    for region in config.REGIONS:
        rd = data.load_region(region)
        cache = config.results_dir() / f"diff_protein_4groups_{region}.parquet"
        pairwise = stats.all_pairwise(rd, rd.meta["group"].to_dict(), config.GROUPS4, "protein", cache)
        sig = stats.significant_features(pairwise)
        accessions = set(rd.protein_info.loc[list(sig), "leading_protein"])
        out[region] = (pairwise, accessions)
    return out


def unique_genes(sets, region, rd):
    others = set().union(*(s for r, s in sets.items() if r != region))
    only = sets[region] - others
    genes = rd.protein_info.set_index("leading_protein").loc[list(only), "leading_gene_name"]
    return len(only), sorted(set(genes.dropna()))


def _strip_color(region):
    # Stronger versions of the region strip colors, as in the manuscript's UpSet and GO bars.
    return {"Hippocampus": "#F5C342", "SMTG": "#5DADE2", "IPL": "#58B368", "Caudate": "#E8686C"}[region]


def go_terms():
    diff = differential_proteins()
    sets = {region: acc for region, (_, acc) in diff.items()}
    out = {}
    for region in ["Caudate", "SMTG", "IPL"]:
        n_proteins, genes = unique_genes(sets, region, data.load_region(region))
        terms = enrich.low_overlap_terms(enrich.enrichr(genes)) if len(genes) >= 5 else None
        out[region] = (n_proteins, terms)
    return sets, out


def make_figure():
    plotting.setup_style()
    sets, go = go_terms()
    n_terms = {r: (0 if t is None else len(t)) or 1 for r, (_, t) in go.items()}
    top_h = max(UPSET_H, TERM_H * n_terms["Caudate"])
    bottom_h = max(TERM_H * n_terms["SMTG"], TERM_H * n_terms["IPL"])
    fig_h = 0.5 + 2 * (TITLE_PAD + X_PAD) + top_h + bottom_h + 0.3
    fig = plt.figure(figsize=(FIG_W, fig_h))

    top_y = fig_h - 0.5 - TITLE_PAD                  # top edge of the first row's axes
    bottom_y = top_y - top_h - X_PAD - TITLE_PAD     # top edge of the second row's axes

    colors = {r: _strip_color(r) for r in config.REGIONS}
    plotting.upset(fig, COL_X[0], top_y - UPSET_H, PANEL_W, UPSET_H, sets, config.REGIONS, colors, max_bars=15)
    plotting.letter_in(fig, COL_X[0] - 0.35, top_y + TITLE_PAD, "a")

    panels = [("Caudate", COL_X[1], top_y, "b"), ("SMTG", COL_X[0], bottom_y, "c"),
              ("IPL", COL_X[1], bottom_y, "d")]
    for region, x, y, letter in panels:
        n_proteins, terms = go[region]
        h = TERM_H * n_terms[region]
        ax = plotting.axes_in(fig, x + LABEL_W, y - h, PANEL_W - LABEL_W, h)
        title = {"Caudate": "caudate nucleus"}.get(region, region)
        plotting.enrichment_bars(ax, terms, colors[region], f"{title} ({n_proteins} unique proteins)",
                              label_width=LABEL_W - 0.12)
        plotting.letter_in(fig, x - 0.35, y + TITLE_PAD, letter)
    fig.suptitle("Figure 1", y=1 - 0.15 / fig_h, va="top")
    return fig


if __name__ == "__main__":
    cli.run(make_figure, "fig1_region_overlap", __doc__)
