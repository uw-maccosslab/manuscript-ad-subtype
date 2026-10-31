"""Figure 5. Comparison of APP and tau peptide abundances across brain regions.

a) APP and b) tau tryptic peptides quantified in all four regions (tau: those on the
441-residue 2N4R isoform, P10636-8), z-scored across each region's samples and plotted as
mean +/- standard error per group, N- to C-terminus (APP residues on P05067). Under each panel
the protein is drawn with the peptides colored by their mean log2 intensity in SMTG, numbered
at APP 672 (the first residue of Abeta) and tau 45, 103, 151, 244 and 369. The plotted means and
standard errors are written to fig5a_app_peptides.csv and fig5b_tau_peptides.csv.

Usage: python scripts/fig5_app_tau_peptides.py
"""

from adsubtype import cli, config, profiles


def make_figure_app():
    return profiles.figure(config.APP, "all_regions", "Figure 5a. APP peptides quantified in all four regions",
                           "fig5a_app_peptides")


def make_figure_tau():
    return profiles.figure(config.TAU, "all_regions", "Figure 5b. Tau (2N4R) peptides quantified in all four regions",
                           "fig5b_tau_peptides")


if __name__ == "__main__":
    cli.run(make_figure_app, "fig5a_app_peptides", __doc__)
    cli.run(make_figure_tau, "fig5b_tau_peptides", __doc__)
