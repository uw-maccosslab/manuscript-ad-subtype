"""Figure 5. Comparison of APP and tau peptide abundances across brain regions.

One figure with a) APP (P05067) and b) tau (2N4R isoform, P10636-8): the tryptic peptides quantified
in all four regions, z-scored across each region's samples and plotted as mean +/- standard error per
group, N- to C-terminus. Above each panel the protein is drawn with its domains (APP: E1, KPI, E2,
Abeta, transmembrane, AICD; tau: N1/N2 inserts, proline-rich P1/P2, repeats R1-R4); each peptide is
placed at its residues, colored by its mean log2 intensity in SMTG, and joined by a line to its bars.

The plotted values are written to fig5a_app_peptides.csv and fig5b_tau_peptides.csv. With
--from-csv the figure is redrawn from those files, without the PRISM data.

Usage: python scripts/fig5_app_tau_peptides.py [--from-csv]
"""

import argparse

import matplotlib

from adsubtype import plotting, profiles


def make_figure(from_csv=False):
    return profiles.figure5(profiles.figure5_from_csv() if from_csv else None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--from-csv", action="store_true",
                        help="redraw from figures/fig5a_app_peptides.csv and fig5b_tau_peptides.csv")
    args = parser.parse_args()
    matplotlib.use("Agg")
    print(plotting.save(make_figure(args.from_csv), "fig5_app_tau_peptides"))
