"""Shared plotting style and helpers, following the manuscript's look."""

import matplotlib as mpl
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from . import config


def setup_style():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 8,
        "axes.titlesize": 9,
        "axes.labelsize": 8,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
        "axes.edgecolor": "#888888",
        "axes.linewidth": 0.6,
        "axes.grid": True,
        "grid.color": "#ebebeb",
        "grid.linewidth": 0.5,
        "axes.axisbelow": True,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
        "savefig.bbox": "tight",
        "pdf.fonttype": 42,
    })


def region_label(fig, ax, region, pad=0.012, width=0.022):
    """The manuscript's colored region strip, left of a row of panels."""
    pos = ax.get_position()
    x0 = pos.x0 - pad - width
    fig.patches.append(mpl.patches.Rectangle((x0, pos.y0), width, pos.height, transform=fig.transFigure,
                                             facecolor=config.REGION_COLORS[region], edgecolor="#999999",
                                             linewidth=0.6, zorder=0))
    fig.text(x0 + width / 2, pos.y0 + pos.height / 2, config.REGION_LABELS[region], rotation=90,
             ha="center", va="center", fontsize=9)


def box_points(ax, values, groups, order, colors=None, width=0.7, point_size=9, seed=0):
    """Boxplot per group with the individual samples jittered on top."""
    colors = colors or config.GROUP_COLORS
    rng = np.random.default_rng(seed)
    data = [pd.Series(values)[pd.Series(groups) == g].dropna().to_numpy() for g in order]
    positions = np.arange(len(order))
    present = [i for i, d in enumerate(data) if len(d)]
    if present:
        bp = ax.boxplot([data[i] for i in present], positions=positions[present], widths=width,
                        patch_artist=True, showfliers=False, medianprops=dict(color="black", linewidth=1.1),
                        whiskerprops=dict(linewidth=0.7), capprops=dict(linewidth=0.7),
                        boxprops=dict(linewidth=0.7))
        for patch, i in zip(bp["boxes"], present):
            patch.set_facecolor(colors[order[i]])
            patch.set_alpha(0.85)
    for i, d in enumerate(data):
        if len(d):
            x = positions[i] + rng.uniform(-width / 4, width / 4, len(d))
            ax.scatter(x, d, s=point_size, color=colors[order[i]], edgecolor="#555555", linewidth=0.3,
                       alpha=0.75, zorder=3)
    ax.set_xticks(positions)
    ax.set_xlim(-0.6, len(order) - 0.4)
    return data


def group_legend(fig, order, loc="lower center", ncol=None, title="Group:", markers=False, **kw):
    if markers:
        handles = [Line2D([], [], marker=config.GROUP_MARKERS[g], linestyle="", markersize=6,
                          markerfacecolor=config.GROUP_COLORS[g], markeredgecolor="#333333", label=g)
                   for g in order]
    else:
        handles = [Patch(facecolor=config.GROUP_COLORS[g], edgecolor="#555555",
                         label=config.GROUP_LABELS.get(g, g)) for g in order]
    return fig.legend(handles=handles, loc=loc, ncol=ncol or len(order), title=title, frameon=False, **kw)


def mean_se_bars(ax, table, order, colors=None, width=0.16):
    """Grouped bars of mean +/- standard error; ``table`` has feature rows and a 'group' level."""
    colors = colors or config.GROUP_COLORS
    features = list(table.index.get_level_values(0).unique())
    x = np.arange(len(features))
    offsets = (np.arange(len(order)) - (len(order) - 1) / 2) * width
    for off, g in zip(offsets, order):
        mean = [table.loc[(f, g), "mean"] if (f, g) in table.index else np.nan for f in features]
        se = [table.loc[(f, g), "se"] if (f, g) in table.index else np.nan for f in features]
        ax.bar(x + off, mean, width, yerr=se, color=colors[g], edgecolor="#444444", linewidth=0.3,
               error_kw=dict(elinewidth=0.5, capsize=0, ecolor="#444444"))
    ax.axhline(0, color="#999999", linewidth=0.5)
    ax.set_xticks(x)
    ax.set_xlim(-0.6, len(features) - 0.4)
    return features


def upset(fig, spec, sets, order, colors, max_bars=None):
    """An UpSet plot of the exclusive intersections of ``sets`` inside a gridspec cell."""
    names = list(order)
    members = set().union(*sets.values())
    combos = {}
    for item in members:
        key = tuple(n for n in names if item in sets[n])
        combos[key] = combos.get(key, 0) + 1
    combos = sorted(combos.items(), key=lambda kv: -kv[1])
    if max_bars:
        combos = combos[:max_bars]
    gs = spec.subgridspec(2, 2, height_ratios=[2.2, 1], width_ratios=[1, 3], hspace=0.05, wspace=0.22)
    ax_bar = fig.add_subplot(gs[0, 1])
    ax_mat = fig.add_subplot(gs[1, 1], sharex=ax_bar)
    ax_set = fig.add_subplot(gs[1, 0], sharey=ax_mat)
    x = np.arange(len(combos))
    heights = [c for _, c in combos]
    ax_bar.bar(x, heights, color="#555555", width=0.6)
    for xi, h in zip(x, heights):
        ax_bar.text(xi, h, str(h), ha="center", va="bottom", fontsize=6)
    ax_bar.set_ylabel("Intersection size")
    ax_bar.tick_params(labelbottom=False)
    ax_bar.grid(axis="x", visible=False)
    rows = list(reversed(names))
    for xi, (key, _) in enumerate(combos):
        ys = [rows.index(n) for n in key]
        ax_mat.scatter([xi] * len(rows), range(len(rows)), s=14, color="#dddddd", zorder=1)
        for n in key:
            ax_mat.scatter([xi], [rows.index(n)], s=16, color=colors[n], zorder=2)
        if len(ys) > 1:
            ax_mat.plot([xi, xi], [min(ys), max(ys)], color="#555555", linewidth=0.8, zorder=1)
    ax_mat.set_yticks(range(len(rows)))
    ax_mat.tick_params(labelleft=False, labelbottom=False, length=0)
    ax_mat.grid(False)
    for i in range(len(rows)):
        if i % 2 == 0:
            ax_mat.axhspan(i - 0.5, i + 0.5, color="#f4f4f4", zorder=0)
    ax_set.barh(range(len(rows)), [len(sets[n]) for n in rows], color=[colors[n] for n in rows], height=0.5)
    ax_set.invert_xaxis()
    ax_set.set_yticks(range(len(rows)))
    ax_set.set_yticklabels([config.REGION_LABELS.get(n, n) for n in rows])
    ax_set.yaxis.tick_right()
    ax_set.set_xlabel("protein count")
    ax_set.grid(axis="y", visible=False)
    return ax_bar, ax_mat, ax_set


def enrichment_bars(ax, terms, color, title):
    """Horizontal -log10(adj p) bars of enriched terms, most significant on top."""
    if terms is None or terms.empty:
        ax.text(0.5, 0.5, "no significant terms", ha="center", va="center", transform=ax.transAxes)
        ax.set_axis_off()
        ax.set_title(title)
        return
    t = terms.iloc[::-1]
    y = np.arange(len(t))
    ax.barh(y, -np.log10(t["Adj_P_Value"].astype(float)), color=color, height=0.65)
    ax.set_yticks(y)
    ax.set_yticklabels([_short_term(s) for s in t["Term"]], fontsize=6.5)
    ax.set_ylim(len(t) - 10.5, len(t) - 0.5)   # always room for 10 terms, so bars keep one height
    ax.set_xlabel("-log10(adj. p-value)")
    ax.set_title(title)
    ax.grid(axis="y", visible=False)


def _short_term(term, width=58):
    return term if len(term) <= width else term[: width - 3] + "..."


def save(fig, analysis, name):
    out = config.figures_dir(analysis)
    fig.savefig(out / f"{name}.png", dpi=200)
    fig.savefig(out / f"{name}.pdf")
    return out / f"{name}.png"


def stratified_box_points(ax, values, groups, strata, strata_order, order, labels=None, point_size=7):
    """Boxplots per group inside each stratum (e.g. CERAD score), strata side by side."""
    values, groups, strata = pd.Series(values), pd.Series(groups), pd.Series(strata)
    block = len(order) + 1
    rng = np.random.default_rng(0)
    for k, s in enumerate(strata_order):
        in_s = strata == s
        for j, g in enumerate(order):
            d = values[in_s & (groups == g)].dropna().to_numpy()
            if not len(d):
                continue
            x = k * block + j
            bp = ax.boxplot([d], positions=[x], widths=0.75, patch_artist=True, showfliers=False,
                            medianprops=dict(color="black", linewidth=1.0), whiskerprops=dict(linewidth=0.6),
                            capprops=dict(linewidth=0.6), boxprops=dict(linewidth=0.6))
            bp["boxes"][0].set_facecolor(config.GROUP_COLORS[g])
            bp["boxes"][0].set_alpha(0.85)
            ax.scatter(x + rng.uniform(-0.18, 0.18, len(d)), d, s=point_size, color=config.GROUP_COLORS[g],
                       edgecolor="#555555", linewidth=0.3, alpha=0.75, zorder=3)
        if k:
            ax.axvline(k * block - 1, color="#bbbbbb", linewidth=0.6)
    ax.set_xlim(-0.8, len(strata_order) * block - 1.2)
    ax.set_xticks([k * block + (len(order) - 1) / 2 for k in range(len(strata_order))])
    ax.set_xticklabels(labels or [str(s) for s in strata_order])
    ax.tick_params(axis="x", length=0)
    ax.grid(axis="x", visible=False)
