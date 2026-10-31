"""Supplemental Figure 4. All quantified APP tryptic peptides.

Every peptide mapping to APP that is quantified in at least one region, z-scored and plotted
as mean +/- standard error per group, from N- to C-terminus, in the format of Figure 5. Peptides
with grey residue numbers are not among the manuscript's Figure 5 peptides. The plotted means
and standard errors are written to supfig4_app_all_peptides.csv.

Usage: python scripts/supfig4_app_all_peptides.py
"""

from adsubtype import cli, config, profiles


def make_figure():
    return profiles.figure(config.APP, "all", "Supplemental Figure 4. APP - all quantified peptides",
                           "supfig4_app_all_peptides")


if __name__ == "__main__":
    cli.run(make_figure, "supfig4_app_all_peptides", __doc__)
