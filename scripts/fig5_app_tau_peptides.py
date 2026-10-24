"""Figure 5. Comparison of APP and tau peptide abundances across brain regions.

a) APP and b) tau tryptic peptides shown in the manuscript's Figure 5 (by residue range),
z-scored across each region's samples and plotted as mean +/- standard error per group,
ordered from N- to C-terminus (APP residues on P05067, tau residues on the 441-residue 2N4R
isoform P10636-8). Under each panel the protein is drawn N- to C-terminus with the peptides
colored by their mean log2 intensity in SMTG. The reanalysis quantifies many more APP and tau
peptides in every region; Supplemental Figures 4 and 5 show all of them.

Usage: python scripts/fig5_app_tau_peptides.py [--analysis standard|libassist|both]
"""

from adsubtype import cli, config, profiles


def make_figure_app(analysis="standard"):
    return profiles.figure(analysis, config.APP, "manuscript", "Figure 5a. APP peptides")


def make_figure_tau(analysis="standard"):
    return profiles.figure(analysis, config.TAU, "manuscript", "Figure 5b. Tau peptides")


if __name__ == "__main__":
    cli.run(make_figure_app, "fig5a_app_peptides", __doc__)
    cli.run(make_figure_tau, "fig5b_tau_peptides", __doc__)
