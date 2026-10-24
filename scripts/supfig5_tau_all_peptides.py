"""Supplemental Figure 5. All quantified tau tryptic peptides.

Every peptide mapping to microtubule-associated protein tau that is quantified in at least one
region, z-scored and plotted as mean +/- standard error per group. Residues are numbered on the
441-residue 2N4R isoform; peptides absent from 2N4R (from the PNS-tau exons of the 758-residue
canonical sequence) are numbered on that sequence, marked * and shown in red. Grey residue
numbers are peptides not in Figure 5.

Usage: python scripts/supfig5_tau_all_peptides.py [--analysis standard|libassist|both]
"""

from adsubtype import cli, config, profiles


def make_figure(analysis="standard"):
    return profiles.figure(analysis, config.TAU, "all", "Supplemental Figure 5. Tau - all quantified peptides")


if __name__ == "__main__":
    cli.run(make_figure, "supfig5_tau_all_peptides", __doc__)
