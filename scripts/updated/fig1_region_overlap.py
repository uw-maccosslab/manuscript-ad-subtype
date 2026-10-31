"""Figure 1 (revised). Differential protein abundance profiles among brain regions.

The analysis of scripts/fig1_region_overlap.py, redrawn:
- panel letters sit at the left edge of their own panel;
- the UpSet plot (a) is as wide as the GO panels with their labels, and its labels clear each
  other and the axes;
- GO terms (b-d) too long for the label column are cut, keeping the whole (GO:nnnnnnn) id at the
  tick; each GO panel is as tall as its number of terms, so c shows only its significant terms;
- larger type, 600 dpi PNG and a PDF.

Usage: python scripts/updated/fig1_region_overlap.py
"""

import matplotlib.pyplot as plt

from adsubtype import config, data, enrich
from adsubtype.updated import cli, originals, style

original = originals.load("fig1_region_overlap")

PANEL_W = 6.0      # every panel, labels included (in)
LABEL_W = 3.45     # GO term label column (in)
TERM_H = 0.3       # height of one GO term row (in)
UPSET_H = 3.6
X_PAD = 0.55       # room under each panel for its x axis label
TITLE_PAD = 0.55   # room above each panel for its title and letter
COL_X = [0.45, 7.25]
FIG_W = 13.6


def go_terms():
    diff = original.differential_proteins()
    sets = {region: acc for region, (_, acc) in diff.items()}
    out = {}
    for region in ["Caudate", "SMTG", "IPL"]:
        genes = original.unique_genes(sets, region, data.load_region(region))
        terms = enrich.low_overlap_terms(enrich.enrichr(genes)) if len(genes) >= 5 else None
        out[region] = (genes, terms)
    return sets, out


def make_figure():
    style.setup_style()
    sets, go = go_terms()
    n_terms = {r: (0 if t is None else len(t)) or 1 for r, (_, t) in go.items()}
    top_h = max(UPSET_H, TERM_H * n_terms["Caudate"])
    bottom_h = max(TERM_H * n_terms["SMTG"], TERM_H * n_terms["IPL"])
    fig_h = 0.5 + 2 * (TITLE_PAD + X_PAD) + top_h + bottom_h + 0.3
    fig = plt.figure(figsize=(FIG_W, fig_h))

    top_y = fig_h - 0.5 - TITLE_PAD                  # top edge of the first row's axes
    bottom_y = top_y - top_h - X_PAD - TITLE_PAD     # top edge of the second row's axes

    colors = {r: original._strip_color(r) for r in config.REGIONS}
    style.upset(fig, COL_X[0], top_y - UPSET_H, PANEL_W, UPSET_H, sets, config.REGIONS, colors, max_bars=15)
    style.letter_in(fig, COL_X[0] - 0.35, top_y + TITLE_PAD, "a")

    panels = [("Caudate", COL_X[1], top_y, "b"), ("SMTG", COL_X[0], bottom_y, "c"),
              ("IPL", COL_X[1], bottom_y, "d")]
    for region, x, y, letter in panels:
        genes, terms = go[region]
        h = TERM_H * n_terms[region]
        ax = style.axes_in(fig, x + LABEL_W, y - h, PANEL_W - LABEL_W, h)
        title = {"Caudate": "caudate nucleus"}.get(region, region)
        style.enrichment_bars(ax, terms, colors[region], f"{title} ({len(genes)} unique proteins)",
                              label_width=LABEL_W - 0.12)
        style.letter_in(fig, x - 0.35, y + TITLE_PAD, letter)
    fig.suptitle("Figure 1", y=1 - 0.15 / fig_h, va="top")
    return fig


if __name__ == "__main__":
    cli.run(make_figure, "fig1_region_overlap", __doc__)
