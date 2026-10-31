"""Figure 5 (revised). Comparison of APP and tau peptide abundances across brain regions.

a) APP and b) tau tryptic peptides quantified in all four regions of the PRISM reanalysis (tau:
those on the 441-residue 2N4R isoform, P10636-8), z-scored across each region's samples and
plotted as mean +/- standard error per group, N- to C-terminus. Below, the protein with the
peptides colored by mean log2 intensity in SMTG; residue numbers only, marking APP 672 (start of
Abeta) and tau 45, 103, 151, 244 and 369. Larger type, 600 dpi PNG, a PDF, and a CSV of the
plotted means and standard errors.

Usage: python scripts/updated/fig5_app_tau_peptides.py
"""

from adsubtype import config
from adsubtype.updated import cli, profiles


def make_figure_app():
    return profiles.figure(config.APP, "all_regions", "Figure 5a. APP peptides quantified in all four regions",
                           "fig5a_app_peptides")


def make_figure_tau():
    return profiles.figure(config.TAU, "all_regions", "Figure 5b. Tau (2N4R) peptides quantified in all four regions",
                           "fig5b_tau_peptides")


if __name__ == "__main__":
    cli.run(make_figure_app, "fig5a_app_peptides", __doc__)
    cli.run(make_figure_tau, "fig5b_tau_peptides", __doc__)
