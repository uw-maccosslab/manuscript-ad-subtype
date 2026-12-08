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
- differential abundance: its moderated t-test (limma-trend empirical Bayes);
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
| `supfig1_adad_variant_gene.py` | Supplemental Figure 1: ADAD by causal variant gene |
| `supfig2_apoe_genotype.py` | Supplemental Figure 2: APOE and APP by APOE genotype |
| `supfig3_pca_all_peptides.py` | Supplemental Figure 3: PCA of all peptides |
| `supfig4_app_all_peptides.py` | Supplemental Figure 4: all APP peptides; CSV of the plotted values |
| `supfig5_tau_all_peptides.py` | Supplemental Figure 5: all tau peptides; CSV of the plotted values |
| `suptable1_sad_subgroups.py` | Supplemental Table 1: SAD subgroup characteristics, as PNG, PDF and CSV |
| `supplemental_tables.py` | CSV files in `figures/supplemental/`: significant proteins (Figure 1) and Aβ-correlated peptides by region, and significant protein and peptide counts per contrast |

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
- `figures/`: rendered figures and CSV files (not tracked).
- `Manuscript_figures_Oct2026.Rmd`: R Markdown of the manuscript's figures, for reference; the scripts do not use it.
