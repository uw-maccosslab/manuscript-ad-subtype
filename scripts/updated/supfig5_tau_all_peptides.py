"""Supplemental Figure 5 (revised). All quantified tau tryptic peptides.

The figure of scripts/supfig5_tau_all_peptides.py with the protein drawing reduced to residue
numbers (adding 45, 103, 151, 244 and 369 on 2N4R) and closer to the peptides, a shorter
intensity scale, larger type, 600 dpi PNG, a PDF, and a CSV of the plotted means and standard
errors.

Usage: python scripts/updated/supfig5_tau_all_peptides.py
"""

from adsubtype import config
from adsubtype.updated import cli, profiles


def make_figure():
    return profiles.figure(config.TAU, "all", "Supplemental Figure 5. Tau - all quantified peptides",
                           "supfig5_tau_all_peptides")


if __name__ == "__main__":
    cli.run(make_figure, "supfig5_tau_all_peptides", __doc__)
