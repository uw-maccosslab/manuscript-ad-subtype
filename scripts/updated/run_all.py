"""Make every revised figure, table and supplemental CSV, in figures/updated.

Usage: python scripts/updated/run_all.py
"""

import argparse
import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib.pyplot as plt  # noqa: E402

import fig1_region_overlap  # noqa: E402
import fig2_app_tau_staging  # noqa: E402
import fig3_smtg_abeta_correlation  # noqa: E402
import fig4_sad_subgroups  # noqa: E402
import fig5_app_tau_peptides  # noqa: E402
import supfig1_adad_variant_gene  # noqa: E402
import supfig2_apoe_genotype  # noqa: E402
import supfig3_pca_all_peptides  # noqa: E402
import supfig4_app_all_peptides  # noqa: E402
import supfig5_tau_all_peptides  # noqa: E402
import supplemental_tables  # noqa: E402
import suptable1_sad_subgroups  # noqa: E402
from adsubtype.updated import style  # noqa: E402

FIGURES = [
    ("fig1_region_overlap", fig1_region_overlap.make_figure),
    ("fig2_app_tau_staging", fig2_app_tau_staging.make_figure),
    ("fig3_smtg_abeta_correlation", fig3_smtg_abeta_correlation.make_figure),
    ("fig4_sad_subgroups", fig4_sad_subgroups.make_figure),
    ("fig5a_app_peptides", fig5_app_tau_peptides.make_figure_app),
    ("fig5b_tau_peptides", fig5_app_tau_peptides.make_figure_tau),
    ("supfig1_adad_variant_gene", supfig1_adad_variant_gene.make_figure),
    ("supfig2_apoe_genotype", supfig2_apoe_genotype.make_figure),
    ("supfig3_pca_all_peptides", supfig3_pca_all_peptides.make_figure),
    ("supfig4_app_all_peptides", supfig4_app_all_peptides.make_figure),
    ("supfig5_tau_all_peptides", supfig5_tau_all_peptides.make_figure),
    ("suptable1_sad_subgroups", suptable1_sad_subgroups.make_figure),
]


def main():
    argparse.ArgumentParser(description=__doc__).parse_args()
    for name, make in FIGURES:
        start = time.time()
        fig = make()
        path = style.save(fig, name)
        plt.close(fig)
        print(f"{name:30s} {time.time() - start:6.1f} s  {path}", flush=True)
    supplemental_tables.main([])


if __name__ == "__main__":
    main()
