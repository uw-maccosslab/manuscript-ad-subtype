"""Make every figure and table in figures/, and Supplementary Data 1-3 in supplementary_data/.

Usage: python scripts/run_all.py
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
import supfig1_pca_all_peptides  # noqa: E402
import supfig2_app_all_peptides  # noqa: E402
import supfig3_adad_variant_gene  # noqa: E402
import supfig4_apoe_genotype  # noqa: E402
import supfig5_tau_all_peptides  # noqa: E402
import supplementary_data  # noqa: E402
import suptable1_cohort  # noqa: E402
import suptable2_sad_subgroups  # noqa: E402
from adsubtype import plotting  # noqa: E402

FIGURES = [
    ("fig1_region_overlap", fig1_region_overlap.make_figure),
    ("fig2_app_tau_staging", fig2_app_tau_staging.make_figure),
    ("fig3_smtg_abeta_correlation", fig3_smtg_abeta_correlation.make_figure),
    ("fig4_sad_subgroups", fig4_sad_subgroups.make_figure),
    ("fig5_app_tau_peptides", fig5_app_tau_peptides.make_figure),
    ("supfig1_pca_all_peptides", supfig1_pca_all_peptides.make_figure),
    ("supfig2_app_all_peptides", supfig2_app_all_peptides.make_figure),
    ("supfig3_adad_variant_gene", supfig3_adad_variant_gene.make_figure),
    ("supfig4_apoe_genotype", supfig4_apoe_genotype.make_figure),
    ("supfig5_tau_all_peptides", supfig5_tau_all_peptides.make_figure),
    ("suptable1_cohort", suptable1_cohort.make_figure),
    ("suptable2_sad_subgroups", suptable2_sad_subgroups.make_figure),
]


def main():
    argparse.ArgumentParser(description=__doc__).parse_args()
    for name, make in FIGURES:
        start = time.time()
        fig = make()
        path = plotting.save(fig, name)
        plt.close(fig)
        print(f"{name:30s} {time.time() - start:6.1f} s  {path}", flush=True)
    supplementary_data.main([])


if __name__ == "__main__":
    main()
