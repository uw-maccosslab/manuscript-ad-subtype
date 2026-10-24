"""Figure 1. Differential protein abundance profiles among brain regions.

a) UpSet plot of the proteins with significantly different abundance between the four
   diagnostic groups (HC, RAD, SAD, ADAD) in each region. A protein counts as significant when
   any of the six pairwise moderated t-tests (proteomics-toolkit, limma-trend prior with peptide
   count) has a Benjamini-Hochberg adjusted p < 0.05. Proteins are matched across regions by
   their leading UniProt accession.
b-d) GO Biological Process terms (Enrichr) enriched in the proteins significant only in the
   caudate nucleus, only in the SMTG, and only in the IPL.

Usage: python scripts/fig1_region_overlap.py [--analysis standard|libassist|both]
"""

import matplotlib.pyplot as plt
import pandas as pd

from adsubtype import cli, config, data, enrich, plotting, stats


def differential_proteins(analysis):
    """Per region: the pairwise contrast table and the set of significant leading accessions."""
    out = {}
    for region in config.REGIONS:
        rd = data.load_region(region, analysis)
        cache = config.results_dir(analysis) / f"diff_protein_4groups_{region}.parquet"
        pairwise = stats.all_pairwise(rd, rd.meta["group"].to_dict(), config.GROUPS4, "protein", cache)
        sig = stats.significant_features(pairwise)
        accessions = set(rd.protein_info.loc[list(sig), "leading_protein"])
        out[region] = (pairwise, accessions)
    return out


def unique_genes(sets, region, rd):
    others = set().union(*(s for r, s in sets.items() if r != region))
    only = sets[region] - others
    genes = rd.protein_info.set_index("leading_protein").loc[list(only), "leading_gene_name"]
    return sorted(set(genes.dropna()))


def make_figure(analysis="standard"):
    plotting.setup_style()
    diff = differential_proteins(analysis)
    sets = {region: acc for region, (_, acc) in diff.items()}

    fig = plt.figure(figsize=(11, 7.2))
    outer = fig.add_gridspec(2, 2, hspace=0.45, wspace=0.75, left=0.06, right=0.98, top=0.93, bottom=0.08)
    ax_bar, _, _ = plotting.upset(fig, outer[0, 0], sets, config.REGIONS,
                                  {r: _strip_color(r) for r in config.REGIONS}, max_bars=15)
    ax_bar.set_title("a", loc="left", fontweight="bold", fontsize=12, x=-0.45)

    panels = [("Caudate", outer[0, 1], "b"), ("SMTG", outer[1, 0], "c"), ("IPL", outer[1, 1], "d")]
    for region, spec, letter in panels:
        ax = fig.add_subplot(spec)
        genes = unique_genes(sets, region, data.load_region(region, analysis))
        terms = enrich.low_overlap_terms(enrich.enrichr(genes)) if len(genes) >= 5 else None
        title = {"Caudate": "caudate nucleus"}.get(region, region)
        plotting.enrichment_bars(ax, terms, _strip_color(region), f"{title} ({len(genes)} unique proteins)")
        ax.set_title(letter, loc="left", fontweight="bold", fontsize=12, x=-0.9)
    fig.suptitle(f"Figure 1 - {config.ANALYSIS_TITLES[analysis]}", fontsize=10)
    return fig


def summary(analysis="standard"):
    """Significant protein counts per region and contrast."""
    rows = []
    for region, (pairwise, acc) in differential_proteins(analysis).items():
        counts = pairwise[pairwise["adj.P.Val"] < config.FDR].groupby("contrast").size()
        rows.append({"region": region, "any contrast": len(acc), **counts.to_dict()})
    return pd.DataFrame(rows).set_index("region").fillna(0).astype(int)


def _strip_color(region):
    # Stronger versions of the region strip colors, as in the manuscript's UpSet and GO bars.
    return {"Hippocampus": "#F5C342", "SMTG": "#5DADE2", "IPL": "#58B368", "Caudate": "#E8686C"}[region]


if __name__ == "__main__":
    cli.run(make_figure, "fig1_region_overlap", __doc__)
