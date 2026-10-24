"""Differential abundance (proteomics-toolkit moderated t) and correlation statistics."""

import contextlib
import io
import itertools
import warnings

import numpy as np
import pandas as pd
import proteomics_toolkit as ptk
from scipy import stats

from . import config

ANNOTATION_COLUMNS = ["Protein", "Description", "Protein Gene", "UniProt_Accession", "UniProt_Entry_Name"]


def _toolkit_table(rd, level):
    """The toolkit's standard layout: 5 annotation columns, then samples (log2)."""
    if level == "protein":
        info, values = rd.protein_info, rd.proteins
        annot = pd.DataFrame({
            "Protein": info.index,
            "Description": info["leading_description"].values,
            "Protein Gene": info["leading_gene_name"].values,
            "UniProt_Accession": info["leading_protein"].values,
            "UniProt_Entry_Name": info["leading_name"].values,
        }, index=info.index)
        table = pd.concat([annot, values], axis=1)
        table["n_peptides"] = info["n_peptides"]   # peptide-count covariate of the default prior
    else:
        info, values = rd.peptide_info, rd.peptides
        annot = pd.DataFrame({
            "Protein": info.index,
            "Description": info["leading_name"].values,
            "Protein Gene": info["leading_gene_name"].values,
            "UniProt_Accession": info["leading_protein"].values,
            "UniProt_Entry_Name": info["sequence"].values,
        }, index=info.index)
        table = pd.concat([annot, values], axis=1)
    return table


def moderated_contrast(rd, groups, reference, study, level="protein"):
    """limma-style moderated t of ``study`` vs ``reference`` (proteomics-toolkit).

    ``groups`` maps sample column -> group name; samples outside the two groups are left out.
    The prior is the toolkit's default for the level: limma-trend with the peptide count as a
    second covariate for proteins, limma-trend for peptides. P-values are BH-adjusted over the
    features tested.
    """
    table = _toolkit_table(rd, level)
    meta = {s: {"Group": g} for s, g in groups.items() if g in (reference, study)}
    cfg = ptk.StatisticalConfig()
    cfg.analysis_type = "unpaired"
    cfg.statistical_test_method = "moderated_linear_model"
    cfg.group_column = "Group"
    cfg.group_labels = [reference, study]
    cfg.correction_method = "fdr_bh"
    cfg.p_value_threshold = config.FDR
    cfg.log_transform_before_stats = False   # the matrices are already log2
    cfg.validate()
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res = ptk.run_comprehensive_statistical_analysis(table, meta, cfg, protein_annotations=table[ANNOTATION_COLUMNS])
    res = res.set_index("Protein", drop=False)
    res["contrast"] = f"{study} vs {reference}"
    return res


def all_pairwise(rd, groups, order, level="protein", cache=None):
    """Moderated t for every pair of groups in ``order``; cached as parquet when ``cache`` is given."""
    if cache is not None and cache.exists():
        return pd.read_parquet(cache)
    frames = []
    for reference, study in itertools.combinations(order, 2):
        res = moderated_contrast(rd, groups, reference, study, level)
        frames.append(res[["Protein", "Protein Gene", "UniProt_Accession", "logFC", "P.Value", "adj.P.Val", "contrast"]])
    out = pd.concat(frames, ignore_index=True)
    if cache is not None:
        out.to_parquet(cache)
    return out


def significant_features(pairwise, fdr=config.FDR):
    """Features significant (BH) in at least one contrast."""
    return set(pairwise.loc[pairwise["adj.P.Val"] < fdr, "Protein"])


def spearman_with(values, target):
    """Spearman rho and p of every row of ``values`` (features x samples) against ``target``.

    Rows with missing values use the samples they have; complete rows are done in one pass.
    """
    target = target.reindex(values.columns).astype(float)
    keep = target.notna()
    x = values.loc[:, keep]
    t = target[keep]
    complete = x.notna().all(axis=1)
    rho = pd.Series(np.nan, index=values.index)
    pval = pd.Series(np.nan, index=values.index)
    n = pd.Series(0, index=values.index)

    ranks = x[complete].rank(axis=1).to_numpy()
    tr = t.rank().to_numpy()
    ranks = ranks - ranks.mean(axis=1, keepdims=True)
    trc = tr - tr.mean()
    with np.errstate(invalid="ignore", divide="ignore"):
        r = ranks @ trc / (np.sqrt((ranks ** 2).sum(axis=1)) * np.sqrt((trc ** 2).sum()))
    m = len(tr)
    with np.errstate(invalid="ignore", divide="ignore"):
        tstat = r * np.sqrt((m - 2) / (1 - r ** 2))
    rho[complete] = r
    pval[complete] = 2 * stats.t.sf(np.abs(tstat), m - 2)
    n[complete] = m

    for idx in x.index[~complete]:
        row = x.loc[idx]
        ok = row.notna()
        if ok.sum() >= 5:
            res = stats.spearmanr(row[ok], t[ok])
            rho[idx], pval[idx], n[idx] = res.statistic, res.pvalue, int(ok.sum())
    tested = pval.notna()
    bonf = (pval * tested.sum()).clip(upper=1.0)
    return pd.DataFrame({"rho": rho, "p": pval, "p_bonferroni": bonf, "n": n})


def correlated_peptides(rd, sequence=config.ABETA_17_28, samples=None):
    """Peptides whose abundance tracks ``sequence`` (Spearman, Bonferroni < 0.05)."""
    from .data import peptide_row
    target = peptide_row(rd, sequence)
    values = rd.peptides if samples is None else rd.peptides[samples]
    target_key = target.name
    res = spearman_with(values.drop(index=target_key), target)
    res = res.join(rd.peptide_info[["sequence", "leading_protein", "leading_gene_name"]])
    return res[res["p_bonferroni"] < config.BONFERRONI].sort_values("rho")


def welch_t(a, b):
    a, b = pd.Series(a).dropna(), pd.Series(b).dropna()
    return stats.ttest_ind(a, b, equal_var=False).pvalue


def pca(values, n_components=2):
    """PCA of samples on z-scored features (features x samples in, samples x PCs out).

    Sample coordinates are the unit-length left singular vectors, the scale R's prcomp-based
    plots (ggfortify) show, with each component's share of the variance.
    """
    z = values.sub(values.mean(axis=1), axis=0).div(values.std(axis=1), axis=0)
    z = z.dropna(how="any")
    x = z.to_numpy().T
    x = x - x.mean(axis=0)
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    explained = s ** 2 / (s ** 2).sum()
    scores = pd.DataFrame(u[:, :n_components], index=z.columns, columns=[f"PC{i + 1}" for i in range(n_components)])
    return scores, explained[:n_components], len(z)
