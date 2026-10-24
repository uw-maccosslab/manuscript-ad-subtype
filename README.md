# manuscript-ad-subtype

Scripts for the statistical analysis and figure generation for the manuscript "Peptide-centric proteomics reveals molecular subtypes of sporadic Alzheimer’s disease"

The figures are remade from the 2026 reanalysis of the HuAD "clean diagnosis" DIA data (Panorama Public
[PXD034525](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD034525)).
- **Search:** Carafe + DIA-NN 2.6.1.
- **Quantification:** Skyline.
- **Normalization:** [Skyline-PRISM](https://github.com/maccoss/skyline-prism) 26.30.0.

Every figure is made from two PRISM analyses of each brain region:

| Analysis | PRISM output directory | Transition to peptide rollup |
|---|---|---|
| `standard` | `<Region>-PRISM-Output` | sum of transitions |
| `libassist` | `<Region>-PRISM-Output-LibAssist` | library-assisted fit to the region's spectral library |

Statistics use [proteomics-toolkit](https://github.com/uw-maccosslab/proteomics-toolkit):
- differential abundance: its moderated t-test (limma-trend empirical Bayes);
- GO enrichment: Enrichr.

## Setup

```bash
uv sync
```

This creates `.venv` with the dependencies in `uv.lock`, including the Jupyter tools in the `dev` group.

The PRISM output directories are read from `W:\redo-HuAD-Clean`. To read them from somewhere else, point
`HUAD_DATA_ROOT` at the folder that holds them.

## Figures

One script per figure, in `scripts/`. Each writes PNG and PDF to `figures/<analysis>/`.

| Script | Manuscript item |
|---|---|
| `fig1_region_overlap.py` | Figure 1: overlap of differential proteins between regions; GO terms of region-specific proteins |
| `fig2_app_tau_staging.py` | Figure 2: APP and tau proteins, Aβ 17-28 and tau 354-369 peptides by CERAD and B score |
| `fig3_smtg_abeta_correlation.py` | Figure 3: SMTG peptides correlated with Aβ 17-28; SAD subgroups; GO terms; case characteristics |
| `fig4_sad_subgroups.py` | Figure 4: PCA of Aβ-correlated peptides per region; Aβ, tau and ApoE peptides by group |
| `fig5_app_tau_peptides.py` | Figure 5: APP and tau peptide profiles along each protein |
| `supfig1_adad_variant_gene.py` | Supplemental Figure 1: ADAD by causal variant gene |
| `supfig2_apoe_genotype.py` | Supplemental Figure 2: APOE and APP by APOE genotype |
| `supfig3_pca_all_peptides.py` | Supplemental Figure 3: PCA of all peptides |
| `supfig4_app_all_peptides.py` | Supplemental Figure 4: all APP peptides |
| `supfig5_tau_all_peptides.py` | Supplemental Figure 5: all tau peptides |
| `suptable1_sad_subgroups.py` | Supplemental Table 1: SAD subgroup characteristics |
| `table_differential_counts.py` | Significant protein and peptide counts per contrast |

```bash
uv run python scripts/fig3_smtg_abeta_correlation.py --analysis standard   # one figure, one analysis
uv run python scripts/run_all.py                                           # everything, both analyses
```

`notebooks/figures.ipynb` runs the scripts, shows each figure for both analyses, and describes the figures, the
methods, and where the reanalysis differs from the manuscript.

```bash
uv run jupyter lab notebooks/figures.ipynb
```

## Layout

- `src/adsubtype/`: shared code.
  - `data.py`: PRISM matrices, sample metadata, and donor linking across regions.
  - `stats.py`: moderated t-tests, Spearman correlation, PCA.
  - `subgroups.py`: SMTG clustering that defines the SAD subgroups.
  - `enrich.py`: Enrichr GO enrichment.
  - `profiles.py`: APP and tau peptide profiles.
  - `plotting.py`: shared style and plot helpers.
- `data/reference_sequences.fasta`: APP, tau (canonical and 2N4R) and ApoE, for residue numbering.
- `results/`: cached statistics, regenerated as needed. `results/enrichr/` keeps the Enrichr responses so the GO
  panels reproduce offline.
- `figures/`: rendered figures (not tracked).
