"""Figure 3. Peptides correlated with APP LVFFAEDVGSNK in SMTG distinguish subgroups of sporadic AD.

a) Heatmap of the SMTG peptides whose abundance correlates with the Abeta 17-28 peptide
   LVFFAEDVGSNK (Spearman, Bonferroni-adjusted p < 0.05), z-scored per peptide, with Ward
   hierarchical clustering of peptides and cases. The case dendrogram's two clusters define
   SAD group 1 (with HC and RAD) and SAD group 2 (with ADAD). The legend of the case
   annotations is the column right of the heatmap, in the order of the tracks.
b) GO Biological Process terms enriched in the proteins of the positively and the negatively
   correlated peptides (Enrichr); terms too long for the label column are cut, keeping their
   whole (GO:nnnnnnn) id.
c) Age at death, last MMSE and APOE allele frequencies by group, with SAD split into its two
   subgroups (Welch's t-test between the SAD subgroups). The last MMSE comes from the updated
   donor metadata, appended to the SMTG sample metadata.

Usage: python scripts/fig3_smtg_abeta_correlation.py
"""

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import colors as mcolors
from scipy.cluster import hierarchy

from adsubtype import cli, config, data, enrich, metadata, plotting, stats, subgroups

TRACKS = {
    "APOE alleles": {"2_3": "#D9D2EC", "3_3": "#A897CF", "3_4": "#7A63B0", "4_4": "#4A2F84"},
    "Variant gene": {"APP": "#C6DB3A", "PSEN1": "#F06BD0", "PSEN2": "#2FCB8E"},
    "Sex": {"Female": "#27C3EE", "Male": "#F6A6D1"},
    "Cognitive status": {"Dementia": "#FFF34D", "No dementia": "#2FD4D4"},
    "Condition": {"ADAD": config.GROUP_COLORS["ADAD"], "RAD": config.GROUP_COLORS["RAD"],
                  "HC": config.GROUP_COLORS["HC"], "SAD": "#F59A32"},
}
AGE_CMAP = mcolors.LinearSegmentedColormap.from_list("age", ["#F2FBF5", "#2E9E6B"])

FIG_W, FIG_H = 14.5, 16.3
TRACK_NAMES = ["APOE alleles", "Variant gene", "Sex", "Age", "Cognitive status", "Condition"]
HEAT_X, HEAT_W = 1.05, 6.1           # heatmap (in)
HEAT_Y, HEAT_H = 8.0, 4.6
TRACK_ROW = 0.24
LEGEND_X = HEAT_X + HEAT_W + 1.45    # legend column, right of the track names
C_X, C_W = 11.35, 2.75               # panel c column
TERM_H = 0.36


def _track_colors(meta, name):
    if name == "Age":
        return [AGE_CMAP(np.clip((a - 40) / 60, 0, 1)) if pd.notna(a) else (1, 1, 1, 1) for a in meta["Age"]]
    column = {"APOE alleles": "APOE Alleles", "Variant gene": "Mutation Status", "Sex": "Sex",
              "Cognitive status": "Cognitive Status", "Condition": "group"}[name]
    return [mcolors.to_rgba(TRACKS[name].get(v, "#FFFFFF")) for v in meta[column]]


def _allele_fractions(meta, groups, order):
    rows = []
    for g in order:
        alleles = meta.loc[groups == g, "APOE Alleles"].dropna().str.split("_").sum()
        counts = pd.Series(alleles).value_counts()
        total = counts.sum()
        rows.append({k: counts.get(k, 0) / total * 100 if total else np.nan for k in ["2", "3", "4"]} | {"group": g})
    return pd.DataFrame(rows).set_index("group")


def _heatmap(fig, clustering, meta):
    tracks_h = TRACK_ROW * len(TRACK_NAMES)
    tracks_y = HEAT_Y + HEAT_H + 0.08
    ax_heat = plotting.axes_in(fig, HEAT_X, HEAT_Y, HEAT_W, HEAT_H)
    ax_tracks = plotting.axes_in(fig, HEAT_X, tracks_y, HEAT_W, tracks_h)
    ax_col = plotting.axes_in(fig, HEAT_X, tracks_y + tracks_h + 0.05, HEAT_W, 1.0)
    ax_row = plotting.axes_in(fig, HEAT_X - 0.6, HEAT_Y, 0.55, HEAT_H)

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
    ax_tracks.imshow(np.array([_track_colors(ordered, n) for n in TRACK_NAMES]), aspect="auto",
                     interpolation="nearest")
    ax_tracks.set_yticks(range(len(TRACK_NAMES)))
    ax_tracks.set_yticklabels(TRACK_NAMES, fontsize=plotting.LABEL_SIZE)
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
            ax_heat.add_patch(plt.Rectangle((x - 0.5, len(row_order) * 1.012), 1, len(row_order) * 0.022,
                                            clip_on=False, color=config.GROUP_COLORS[g]))
    ax_heat.set_xlabel("SAD group 1 (yellow) and SAD group 2 (orange) cases marked below the map",
                       fontsize=plotting.TICK_SIZE, labelpad=20)
    cax = plotting.axes_in(fig, 0.3, tracks_y + tracks_h + 0.1, 0.15, 0.85)
    fig.colorbar(im, cax=cax, ticks=[-4, -2, 0, 2, 4])
    cax.set_title("peptide\nz-score", fontsize=plotting.TICK_SIZE)
    return tracks_y + tracks_h


def _track_legend(fig, x, top):
    """The track colors stacked in one column, in the order of the tracks, top edge at ``top`` inches."""
    line, swatch = 0.205, 0.17
    entries = []
    for name in TRACK_NAMES:
        entries.append(("header", name))
        if name == "Age":
            entries.append(("age", None))
        else:
            entries += [("item", (k.replace("_", "/"), c)) for k, c in TRACKS[name].items()]
    height = line * len(entries)
    ax = plotting.axes_in(fig, x, top - height, 1.9, height)
    ax.set_xlim(0, 1.9)
    ax.set_ylim(height, 0)
    ax.set_axis_off()
    for i, (kind, value) in enumerate(entries):
        y = (i + 0.5) * line
        if kind == "header":
            ax.text(0, y + 0.02, value, va="center", fontsize=plotting.LABEL_SIZE, fontweight="bold")
        elif kind == "item":
            label, color = value
            ax.add_patch(mpl.patches.Rectangle((0.05, y - swatch / 2), 0.26, swatch, color=color))
            ax.text(0.4, y, label, va="center", fontsize=plotting.TICK_SIZE)
        else:
            ax.text(0.05, y, "40", va="center", fontsize=plotting.TICK_SIZE)
            cax = plotting.axes_in(fig, x + 0.3, top - y - swatch / 2, 0.75, swatch)
            mpl.colorbar.ColorbarBase(cax, cmap=AGE_CMAP, norm=mpl.colors.Normalize(40, 100),
                                      orientation="horizontal")
            cax.set_xticks([])
            ax.text(1.12, y, "100 yrs", va="center", fontsize=plotting.TICK_SIZE)


def _sad_p(ax, values, five, x0=2, x1=3):
    """Welch's t-test between the SAD subgroups, drawn as a bracket over their boxes."""
    a = values[five == "SAD group 1"].dropna()
    b = values[five == "SAD group 2"].dropna()
    p = stats.welch_t(a, b)
    lo, hi = np.nanmin(values), np.nanmax(values)
    step = (hi - lo) * 0.06
    top = hi + 2 * step
    ax.plot([x0, x0, x1, x1], [top - step, top, top, top - step], color="#333333", linewidth=0.8)
    ax.text((x0 + x1) / 2, top + step * 0.5, f"P = {p:.2g}", ha="center", va="bottom", fontsize=plotting.TICK_SIZE)
    ax.set_ylim(lo - step * 2, top + step * 4.5)


def _box_panel(fig, y, h, values, five, order, title, ylabel):
    ax = plotting.axes_in(fig, C_X, y, C_W, h)
    plotting.box_points(ax, values, five, order, point_size=16)
    ax.set_xticklabels([])
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel(ylabel)
    ax.set_title(title, loc="left")
    _sad_p(ax, values, five)
    return ax


def _apoe_panel(fig, y, h, meta, five, order):
    ax = plotting.axes_in(fig, C_X, y, C_W, h)
    frac = _allele_fractions(meta, five, order)
    bottom = np.zeros(len(order))
    for allele, alpha in [("4", 1.0), ("3", 0.75), ("2", 0.45)]:
        ax.bar(range(len(order)), frac[allele], bottom=bottom, color=[config.GROUP_COLORS[g] for g in order],
               alpha=alpha, edgecolor="white", linewidth=0.6)
        if allele == "4":
            for x, v in enumerate(frac[allele]):
                ax.text(x, 2, f"{v:.1f}%", ha="center", va="bottom", fontsize=plotting.TICK_SIZE - 0.5,
                        color="white", fontweight="bold")
        bottom += frac[allele].fillna(0).to_numpy()
    # ε labels outside the right edge, level with the middle of each allele's share in the last bar
    last = frac.iloc[-1].fillna(0)
    middles = {"4": last["4"] / 2, "3": last["4"] + last["3"] / 2, "2": last["4"] + last["3"] + last["2"] / 2}
    for allele, y_mid in middles.items():
        ax.annotate(f"ε{allele}", xy=(1, y_mid), xycoords=("axes fraction", "data"), xytext=(4, 0),
                    textcoords="offset points", ha="left", va="center", fontsize=plotting.LABEL_SIZE)
    ax.set_ylim(0, 100)
    ax.set_xlim(-0.6, len(order) - 0.4)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, rotation=35, ha="right")
    ax.set_ylabel("allele percentage")
    ax.set_title("APOE allele", loc="left")
    ax.grid(axis="x", visible=False)
    return ax


def make_figure():
    plotting.setup_style()
    clustering = subgroups.smtg_clustering()
    rd = data.load_region("SMTG")
    meta = metadata.region_meta("SMTG")
    five = subgroups.five_groups(rd)
    order = config.GROUPS5

    fig = plt.figure(figsize=(FIG_W, FIG_H))
    tracks_top = _heatmap(fig, clustering, rd.meta)
    _track_legend(fig, LEGEND_X, tracks_top)
    top = tracks_top + 1.15
    plotting.letter_in(fig, 0.05, top + 0.45, "a")

    # c) case characteristics: three stacked panels level with the heatmap
    panel_h, gap = 1.95, 0.62
    y_age = top - 0.35 - panel_h
    _box_panel(fig, y_age, panel_h, meta["Age"], five, order, "Age at death", "Age (yrs)")
    y_mmse = y_age - gap - panel_h
    _box_panel(fig, y_mmse, panel_h, meta["Last MMSE"], five, order, "Last MMSE", "MMSE score")
    y_apoe = y_mmse - gap - panel_h
    _apoe_panel(fig, y_apoe, panel_h, meta, five, order)
    plotting.letter_in(fig, C_X - 0.85, top + 0.45, "c")
    counts = five.value_counts()
    fig.text((C_X - 0.1) / FIG_W, (top + 0.3) / FIG_H,
             f"SAD group 1 n={counts.get('SAD group 1', 0)}, SAD group 2 n={counts.get('SAD group 2', 0)}",
             fontsize=plotting.TICK_SIZE, color="#555555", va="top")

    # b) enrichment of the positively and negatively correlated peptides' proteins
    corr = clustering.correlated
    b_top = 6.35
    label_w, bars_w = 3.7, 2.55
    plotting.letter_in(fig, 0.05, b_top + 0.5, "b")
    for k, (sign, title, color) in enumerate([(1, "Positive LVFFAEDVGSNK correlation", "#E8262B"),
                                              (-1, "Negative LVFFAEDVGSNK correlation", "#2E3192")]):
        genes = corr.loc[np.sign(corr["rho"]) == sign, "leading_gene_name"].dropna().unique()
        terms = enrich.low_overlap_terms(enrich.enrichr(genes))
        h = TERM_H * max(len(terms), 1)
        x = 0.3 + k * 7.2
        ax = plotting.axes_in(fig, x + label_w, b_top - h, bars_w, h)
        plotting.enrichment_bars(ax, terms, color, "", label_width=label_w - 0.12)
        # title centered over labels and bars together, so it stays inside its own panel
        fig.text((x + (label_w + bars_w) / 2) / FIG_W, (b_top + 0.12) / FIG_H,
                 f"{title} ({(np.sign(corr['rho']) == sign).sum()} peptides)", ha="center", va="bottom",
                 fontsize=plotting.TITLE_SIZE)
    fig.suptitle(f"Figure 3: {len(corr)} SMTG peptides correlated with "
                 f"LVFFAEDVGSNK ({corr['leading_protein'].nunique()} proteins)", y=1 - 0.15 / FIG_H, va="top")
    return fig


if __name__ == "__main__":
    cli.run(make_figure, "fig3_smtg_abeta_correlation", __doc__)
