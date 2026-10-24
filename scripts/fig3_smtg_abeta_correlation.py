"""Figure 3. Peptides correlated with APP LVFFAEDVGSNK in SMTG distinguish subgroups of sporadic AD.

a) Heatmap of the SMTG peptides whose abundance correlates with the Abeta 17-28 peptide
   LVFFAEDVGSNK (Spearman, Bonferroni-adjusted p < 0.05), z-scored per peptide, with Ward
   hierarchical clustering of peptides and cases. The case dendrogram's two clusters define
   SAD group 1 (with HC and RAD) and SAD group 2 (with ADAD).
b) GO Biological Process terms enriched in the proteins of the positively and the negatively
   correlated peptides (Enrichr).
c) Age at death and APOE allele frequencies by group, with SAD split into its two subgroups
   (Welch's t-test between the SAD subgroups). The manuscript's last-MMSE panel is left out:
   MMSE is not in the sample metadata available here.

Usage: python scripts/fig3_smtg_abeta_correlation.py [--analysis standard|libassist|both]
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import colors as mcolors
from matplotlib.patches import Patch
from scipy.cluster import hierarchy

from adsubtype import cli, config, data, enrich, plotting, stats, subgroups

TRACKS = {
    "APOE alleles": {"2_3": "#D9D2EC", "3_3": "#A897CF", "3_4": "#7A63B0", "4_4": "#4A2F84"},
    "Variant gene": {"APP": "#C6DB3A", "PSEN1": "#F06BD0", "PSEN2": "#2FCB8E"},
    "Sex": {"Female": "#27C3EE", "Male": "#F6A6D1"},
    "Cognitive status": {"Dementia": "#FFF34D", "No dementia": "#2FD4D4"},
    "Condition": {"ADAD": config.GROUP_COLORS["ADAD"], "RAD": config.GROUP_COLORS["RAD"],
                  "HC": config.GROUP_COLORS["HC"], "SAD": "#F59A32"},
}
AGE_CMAP = mcolors.LinearSegmentedColormap.from_list("age", ["#F2FBF5", "#2E9E6B"])


def _track_colors(meta, name):
    if name == "Age":
        return [AGE_CMAP(np.clip((a - 40) / 60, 0, 1)) if pd.notna(a) else (1, 1, 1, 1) for a in meta["Age"]]
    column = {"APOE alleles": "APOE Alleles", "Variant gene": "Mutation Status", "Sex": "Sex",
              "Cognitive status": "Cognitive Status", "Condition": "group"}[name]
    return [mcolors.to_rgba(TRACKS[name].get(v, "#FFFFFF")) for v in meta[column]]


def _heatmap(fig, clustering, meta):
    ax_col = fig.add_axes([0.10, 0.835, 0.55, 0.075])
    ax_tracks = fig.add_axes([0.10, 0.765, 0.55, 0.065])
    ax_row = fig.add_axes([0.045, 0.42, 0.05, 0.34])
    ax_heat = fig.add_axes([0.10, 0.42, 0.55, 0.34])

    col = hierarchy.dendrogram(clustering.col_linkage, ax=ax_col, color_threshold=0, above_threshold_color="#333333",
                               no_labels=True)
    row = hierarchy.dendrogram(clustering.row_linkage, ax=ax_row, orientation="left", color_threshold=0,
                               above_threshold_color="#333333", no_labels=True)
    for ax in (ax_col, ax_row):
        ax.set_axis_off()
    ax_row.invert_yaxis()
    col_order = [clustering.z.columns[i] for i in col["leaves"]]
    row_order = [clustering.z.index[i] for i in row["leaves"]]

    ordered = meta.loc[col_order]
    names = ["APOE alleles", "Variant gene", "Sex", "Age", "Cognitive status", "Condition"]
    ax_tracks.imshow(np.array([_track_colors(ordered, n) for n in names]), aspect="auto", interpolation="nearest")
    ax_tracks.set_yticks(range(len(names)))
    ax_tracks.set_yticklabels(names, fontsize=7)
    ax_tracks.yaxis.tick_right()
    ax_tracks.set_xticks([])
    ax_tracks.tick_params(length=0)
    ax_tracks.grid(False)

    im = ax_heat.imshow(clustering.z.loc[row_order, col_order].to_numpy(), aspect="auto", cmap="RdBu_r",
                        vmin=-4, vmax=4, interpolation="nearest")
    ax_heat.set_xticks([])
    ax_heat.set_yticks([])
    ax_heat.grid(False)
    sad = clustering.sad_groups.reindex(col_order)["sad_group"]
    for x, g in enumerate(sad):
        if isinstance(g, str):
            ax_heat.add_patch(plt.Rectangle((x - 0.5, len(row_order) + 8), 1, 18, clip_on=False,
                                            color=config.GROUP_COLORS[g]))
    ax_heat.set_xlabel("SAD group 1 (yellow) and SAD group 2 (orange) cases marked below the map", fontsize=7,
                       labelpad=14)
    cax = fig.add_axes([0.035, 0.835, 0.012, 0.075])
    fig.colorbar(im, cax=cax)
    cax.set_title("peptide\nz-score", fontsize=7)
    return ax_heat


def _track_legend(fig, x, y):
    handles = []
    for name, mapping in TRACKS.items():
        handles.append(Patch(color="none", label=name))
        handles += [Patch(facecolor=c, label=k.replace("_", "/")) for k, c in mapping.items()]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(x, y), frameon=False, fontsize=6.5,
               handlelength=1.2, borderaxespad=0, ncol=2, columnspacing=1.2)


def _allele_fractions(meta, groups, order):
    rows = []
    for g in order:
        alleles = meta.loc[groups == g, "APOE Alleles"].dropna().str.split("_").sum()
        counts = pd.Series(alleles).value_counts()
        total = counts.sum()
        rows.append({k: counts.get(k, 0) / total * 100 if total else np.nan for k in ["2", "3", "4"]} | {"group": g})
    return pd.DataFrame(rows).set_index("group")


def make_figure(analysis="standard"):
    plotting.setup_style()
    clustering = subgroups.smtg_clustering(analysis)
    rd = data.load_region("SMTG", analysis)
    meta = rd.meta
    five = subgroups.five_groups(rd)
    order = config.GROUPS5

    fig = plt.figure(figsize=(12, 13))
    _heatmap(fig, clustering, meta)
    fig.text(0.01, 0.93, "a", fontsize=14, fontweight="bold")
    _track_legend(fig, 0.79, 0.93)

    # c) case characteristics
    ax_age = fig.add_axes([0.80, 0.605, 0.18, 0.13])
    plotting.box_points(ax_age, meta["Age"], five, order)
    ax_age.set_xticklabels([])
    ax_age.set_ylabel("Age (yrs)")
    ax_age.set_title("Age at death", loc="left")
    p = stats.welch_t(meta.loc[five == "SAD group 1", "Age"], meta.loc[five == "SAD group 2", "Age"])
    top = meta["Age"].max() + 4
    ax_age.plot([2, 2, 3, 3], [top - 1.5, top, top, top - 1.5], color="#333333", linewidth=0.7)
    ax_age.text(2.5, top + 1, f"P = {p:.2g}", ha="center", fontsize=7)
    ax_age.set_ylim(None, top + 8)

    ax_apoe = fig.add_axes([0.80, 0.42, 0.18, 0.14])
    frac = _allele_fractions(meta, five, order)
    bottom = np.zeros(len(order))
    for allele, alpha in [("4", 1.0), ("3", 0.75), ("2", 0.45)]:
        ax_apoe.bar(range(len(order)), frac[allele], bottom=bottom, color=[config.GROUP_COLORS[g] for g in order],
                    alpha=alpha, edgecolor="white", linewidth=0.5)
        if allele == "4":
            for x, v in enumerate(frac[allele]):
                ax_apoe.text(x, 2, f"{v:.1f}%", ha="center", va="bottom", fontsize=6.5, color="white",
                             fontweight="bold")
        bottom += frac[allele].fillna(0).to_numpy()
    for y, label in [(8, "ε4"), (55, "ε3"), (98, "ε2")]:
        ax_apoe.text(len(order) - 0.35, y, label, fontsize=7, va="center")
    ax_apoe.set_xticks(range(len(order)))
    ax_apoe.set_xticklabels(order, rotation=30, ha="right")
    ax_apoe.set_ylabel("allele percentage")
    ax_apoe.set_title("APOE allele", loc="left")
    ax_apoe.grid(axis="x", visible=False)
    counts = five.value_counts()
    fig.text(0.755, 0.765, "c", fontsize=14, fontweight="bold")
    fig.text(0.80, 0.785, f"SAD group 1 n={counts.get('SAD group 1', 0)}, "
             f"SAD group 2 n={counts.get('SAD group 2', 0)}\nLast MMSE: not in the available metadata",
             fontsize=7, color="#555555", va="top")

    # b) enrichment of positively and negatively correlated peptides' proteins
    corr = clustering.correlated
    for k, (sign, title, color) in enumerate([(1, "Positive LVFFAEDVGSNK correlation", "#E8262B"),
                                              (-1, "Negative LVFFAEDVGSNK correlation", "#2E3192")]):
        genes = corr.loc[np.sign(corr["rho"]) == sign, "leading_gene_name"].dropna().unique()
        ax = fig.add_axes([0.27 + 0.48 * k, 0.05, 0.22, 0.29])
        plotting.enrichment_bars(ax, enrich.low_overlap_terms(enrich.enrichr(genes)), color,
                                 f"{title} ({(np.sign(corr['rho']) == sign).sum()} peptides)")
        if k == 0:
            fig.text(0.01, 0.35, "b", fontsize=14, fontweight="bold")
    fig.suptitle(f"Figure 3 - {config.ANALYSIS_TITLES[analysis]}: {len(corr)} SMTG peptides correlated with "
                 f"LVFFAEDVGSNK ({corr['leading_protein'].nunique()} proteins)", fontsize=10)
    return fig


if __name__ == "__main__":
    cli.run(make_figure, "fig3_smtg_abeta_correlation", __doc__)
