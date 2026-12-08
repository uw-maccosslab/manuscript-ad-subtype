"""Supplementary Table 2. Case characteristics of the dominant-like (SAD group 2) and dominant-unlike
(SAD group 1) sporadic AD cases.

The SMTG SAD cases, split by the Figure 3 clustering, compared as in the manuscript: sex and APOE
genotype by Fisher's exact test (Freeman-Halton for more than two genotypes), age, last MMSE and
post-mortem interval by Welch's t-test, and the ordinal scores (Braak B score here, CERAD,
occipital-lobe amyloid angiopathy, atherosclerosis) by Mann-Whitney U. Last MMSE, amyloid
angiopathy and atherosclerosis come from the updated donor metadata. A score missing for some
cases gives the number of cases it is based on.

Usage: python scripts/suptable2_sad_subgroups.py
"""

import itertools
from math import comb

import matplotlib.pyplot as plt
import pandas as pd
from scipy import stats as sstats

from adsubtype import cli, config, data, metadata, plotting, subgroups



def fisher_exact_2xk(table):
    """Exact test of a k x 2 contingency table (rows: categories), two-sided as in R's fisher.test."""
    table = [list(map(int, row)) for row in table]
    row_totals = [sum(r) for r in table]
    col_a = sum(r[0] for r in table)
    n = sum(row_totals)

    def prob(a_counts):
        p = 1.0
        for a, total in zip(a_counts, row_totals):
            p *= comb(total, a)
        return p / comb(n, col_a)

    observed = prob([r[0] for r in table])
    total = 0.0
    for a_counts in itertools.product(*(range(t + 1) for t in row_totals)):
        if sum(a_counts) == col_a:
            p = prob(a_counts)
            if p <= observed * (1 + 1e-7):
                total += p
    return min(total, 1.0)


def make_table():
    rd = data.load_region("SMTG")
    meta = metadata.region_meta("SMTG")
    five = subgroups.five_groups(rd)
    g2 = meta[five == "SAD group 2"]
    g1 = meta[five == "SAD group 1"]

    def mean_sd(frame, col):
        values = frame[col].dropna()
        text = f"{values.mean():.2f} (±{values.std():.2f})"
        return text if len(values) == len(frame) else f"{text}, n={len(values)}"

    def count_pct(frame, mask):
        return f"{int(mask.sum())} ({mask.mean() * 100:.2f}%)"

    def welch(col, label):
        p = sstats.ttest_ind(g2[col].dropna(), g1[col].dropna(), equal_var=False).pvalue
        return [label, mean_sd(g2, col), mean_sd(g1, col), p, "Welch's T-test"]

    def mann_whitney(col, label):
        p = sstats.mannwhitneyu(g2[col].dropna(), g1[col].dropna(), alternative="two-sided").pvalue
        return [label, mean_sd(g2, col), mean_sd(g1, col), p, "Mann-Whitney U"]

    rows = []
    sex = [[(g2["Sex"] == s).sum(), (g1["Sex"] == s).sum()] for s in ["Female", "Male"]]
    rows.append(["Sex [F (%)]", count_pct(g2, g2["Sex"] == "Female"), count_pct(g1, g1["Sex"] == "Female"),
                 sstats.fisher_exact(sex).pvalue, "Fisher's Exact"])
    rows.append(welch("Age", "Age [yrs (±SD)]"))
    rows.append(welch("Last MMSE", "Last MMSE [mean (±SD)]"))
    rows.append(welch("PMI (hrs)", "PMI [hrs (±SD)]"))
    genotypes = sorted(set(g2["APOE Alleles"].dropna()) | set(g1["APOE Alleles"].dropna()))
    apoe = [[(g2["APOE Alleles"] == x).sum(), (g1["APOE Alleles"] == x).sum()] for x in genotypes]
    rows.append(["APOE genotype", "", "", fisher_exact_2xk(apoe), "Fisher's Exact"])
    for x in genotypes:
        label = "ε" + x.replace("_", "/ε")
        rows.append([f"   {label} count (%)", count_pct(g2, g2["APOE Alleles"] == x),
                     count_pct(g1, g1["APOE Alleles"] == x), None, ""])
    rows.append(mann_whitney("Braak Stage", "Braak B score [mean (±SD)]"))
    rows.append(mann_whitney("CERAD Score", "CERAD score [mean (±SD)]"))
    rows.append(mann_whitney("CAA occipital lobe", "Amyloid angiopathy, occipital lobe [mean (±SD)]"))
    rows.append(mann_whitney("Atherosclerosis", "Atherosclerosis [mean (±SD)]"))
    table = pd.DataFrame(rows, columns=["", f"dominant-like SAD (n={len(g2)})",
                                        f"dominant-unlike SAD (n={len(g1)})", "P-value", "Significance test"])
    table.to_csv(config.figures_dir() / "suptable2_sad_subgroups.csv", index=False, encoding="utf-8-sig")
    return table


def make_figure():
    plotting.setup_style()
    table = make_table()
    shown = table.copy()
    shown["P-value"] = [("" if pd.isna(p) else ("<0.0001" if p < 1e-4 else f"{p:.2g}")) for p in table["P-value"]]
    fig, ax = plt.subplots(figsize=(12, 0.4 * len(shown) + 1))
    ax.set_axis_off()
    t = ax.table(cellText=shown.values, colLabels=shown.columns, loc="center", cellLoc="center",
                 colLoc="center", colWidths=[0.34, 0.2, 0.2, 0.09, 0.15])
    t.auto_set_font_size(False)
    t.set_fontsize(plotting.LABEL_SIZE)
    t.scale(1, 1.5)
    for (r, c), cell in t.get_celld().items():
        cell.set_edgecolor("#dddddd")
        if r == 0:
            cell.set_text_props(fontweight="bold")
        if c == 0 and r > 0:
            cell.set_text_props(ha="left")
            cell._loc = "left"
    ax.set_title("Supplementary Table 2", fontsize=12)
    return fig


if __name__ == "__main__":
    cli.run(make_figure, "suptable2_sad_subgroups", __doc__)
