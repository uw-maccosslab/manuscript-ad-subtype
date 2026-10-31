"""Supplemental Figure 4 (revised). All quantified APP tryptic peptides.

The figure of scripts/supfig4_app_all_peptides.py with the protein drawing reduced to residue
numbers (adding 672, the start of Abeta) and closer to the peptides, a shorter intensity scale,
larger type, 600 dpi PNG, a PDF, and a CSV of the plotted means and standard errors.

Usage: python scripts/updated/supfig4_app_all_peptides.py
"""

from adsubtype import config
from adsubtype.updated import cli, profiles


def make_figure():
    return profiles.figure(config.APP, "all", "Supplemental Figure 4. APP - all quantified peptides",
                           "supfig4_app_all_peptides")


if __name__ == "__main__":
    cli.run(make_figure, "supfig4_app_all_peptides", __doc__)
