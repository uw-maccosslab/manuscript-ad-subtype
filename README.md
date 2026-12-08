# manuscript-ad-subtype

Scripts for the statistical analysis and figure generation for the manuscript "Peptide-centric proteomics reveals molecular subtypes of sporadic Alzheimer’s disease"

The figures are made from the 2026 reanalysis of the HuAD "clean diagnosis" DIA data (Panorama Public
[PXD034525](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD034525)).
- **Search:** Carafe + DIA-NN 2.6.1.
- **Quantification:** Skyline.
- **Normalization:** [Skyline-PRISM](https://github.com/maccoss/skyline-prism) 26.30.0.

The figures use each region's PRISM output (`<Region>-PRISM-Output`), with peptides rolled up as the sum of their
transitions.

Statistics use [proteomics-toolkit](https://github.com/uw-maccosslab/proteomics-toolkit):
- differential abundance: its moderated t-test (empirical Bayes, limma-trend style);
- GO enrichment: Enrichr.

## Setup

```bash
uv sync
```

This creates `.venv` with the dependencies in `uv.lock`, including the Jupyter tools in the `dev` group.

Inputs, read from `W:\redo-HuAD-Clean` by default:
- the PRISM output directories, `<Region>-PRISM-Output`. To read them from somewhere else, point `HUAD_DATA_ROOT` at
  the folder that holds them.
- the updated donor metadata, `HuAD Clean Diagnosis Samples-Metadata-updated.csv`, with the last MMSE, amyloid
  angiopathy and atherosclerosis scores. It is read from the same folder, or from the path in `HUAD_METADATA`.

## Figures

One script per figure, in `scripts/`. Each writes a 600 dpi PNG and a PDF to `figures/`; the scripts that also write
CSV files say so below.

| Script | Manuscript item |
|---|---|
| `fig1_region_overlap.py` | Figure 1: overlap of differential proteins between regions; GO terms of region-specific proteins |
| `fig2_app_tau_staging.py` | Figure 2: APP and tau proteins, Aβ 17-28 and tau 354-369 peptides by CERAD and B score |
| `fig3_smtg_abeta_correlation.py` | Figure 3: SMTG peptides correlated with Aβ 17-28; SAD subgroups; GO terms; age, last MMSE and APOE alleles |
| `fig4_sad_subgroups.py` | Figure 4: PCA of Aβ-correlated peptides per region; Aβ, tau and ApoE peptides by group |
| `fig5_app_tau_peptides.py` | Figure 5 (one figure): APP and tau (2N4R) peptides quantified in all four regions, as bars per group and region, linked to a domain map of each protein; CSVs of the plotted values (`--from-csv` redraws from them) |
| `supfig1_pca_all_peptides.py` | Supplementary Figure 1: PCA of all peptides |
| `supfig2_app_all_peptides.py` | Supplementary Figure 2: all APP peptides; CSV of the plotted values |
| `supfig3_adad_variant_gene.py` | Supplementary Figure 3: ADAD by causal variant gene |
| `supfig4_apoe_genotype.py` | Supplementary Figure 4: APOE and APP by APOE genotype |
| `supfig5_tau_all_peptides.py` | Supplementary Figure 5: all tau peptides; CSV of the plotted values |
| `suptable1_cohort.py` | Supplementary Table 1: donors per diagnostic group and brain region, as PNG, PDF and CSV |
| `suptable2_sad_subgroups.py` | Supplementary Table 2: SAD subgroup characteristics, as PNG, PDF and CSV |
| `supplementary_data.py` | Supplementary Data 1-3, as CSV files in `supplementary_data/` (below) |

Table 1 of the manuscript (variants called by exome sequencing) comes from the sequencing analysis and has no script
here.

## Supplementary Data

`scripts/supplementary_data.py` writes the manuscript's Supplementary Data files to `supplementary_data/`. They are
tracked in this repository, so they can be read without the PRISM output.

| File | Contents |
|---|---|
| `Supplementary_Data_1_differential_counts.csv` | Numbers of significant proteins and peptides per brain region and contrast, for four groups and for five groups with SAD split into its subgroups |
| `Supplementary_Data_2_significant_proteins.csv` | Proteins with significantly different abundance between HC, RAD, SAD and ADAD in each region (Figure 1), with their statistics |
| `Supplementary_Data_3_abeta_correlated_peptides.csv` | Peptides whose abundance correlates with the Aβ 17-28 peptide LVFFAEDVGSNK in each region (Figures 3 and 4) |

```bash
uv run python scripts/fig3_smtg_abeta_correlation.py   # one figure
uv run python scripts/run_all.py                       # everything
```

`notebooks/figures.ipynb` runs the scripts, shows each figure, and describes the figures and the methods.

```bash
uv run jupyter lab notebooks/figures.ipynb
```

## Layout

- `src/adsubtype/`: shared code.
  - `data.py`: PRISM matrices, sample metadata, and donor linking across regions.
  - `metadata.py`: clinical scores from the updated donor metadata.
  - `stats.py`: moderated t-tests, Spearman correlation, PCA.
  - `subgroups.py`: SMTG clustering that defines the SAD subgroups.
  - `enrich.py`: Enrichr GO enrichment.
  - `profiles.py`: APP and tau peptide profiles.
  - `plotting.py`: shared style and plot helpers.
- `data/reference_sequences.fasta`: APP, tau (canonical and 2N4R) and ApoE, for residue numbering.
- `results/`: cached statistics, regenerated as needed. `results/enrichr/` keeps the Enrichr responses so the GO
  panels reproduce offline.
- `figures/`: rendered figures and the CSV files of their plotted values (not tracked).
- `supplementary_data/`: Supplementary Data 1-3 (tracked).
- `Manuscript_figures_Oct2026.Rmd`: R Markdown of the manuscript's figures, for reference; the scripts do not use it.
