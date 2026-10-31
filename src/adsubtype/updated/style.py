"""Style and plot helpers of the revised figures: larger type, 600 dpi, layouts set in inches."""

import re

import matplotlib as mpl
import numpy as np
from matplotlib.font_manager import FontProperties
from matplotlib.ticker import MaxNLocator

from .. import config, plotting

DPI = 600
LETTER_SIZE = 16   # panel letters a, b, c...
TITLE_SIZE = 11
LABEL_SIZE = 10
TICK_SIZE = 9


def setup_style():
    plotting.setup_style()
    mpl.rcParams.update({
        "font.size": LABEL_SIZE,
        "axes.titlesize": TITLE_SIZE,
        "axes.labelsize": LABEL_SIZE,
        "xtick.labelsize": TICK_SIZE,
        "ytick.labelsize": TICK_SIZE,
        "legend.fontsize": TICK_SIZE + 0.5,
        "legend.title_fontsize": LABEL_SIZE,
        "figure.titlesize": 12,
    })


def output_dir(*parts):
    path = config.UPDATED_FIGURES_ROOT.joinpath(*parts)
    path.mkdir(parents=True, exist_ok=True)
    return path


def save(fig, name):
    """PNG at 600 dpi and a vector PDF in figures/updated."""
    out = output_dir()
    fig.savefig(out / f"{name}.png", dpi=DPI)
    fig.savefig(out / f"{name}.pdf")
    return out / f"{name}.png"


def axes_in(fig, left, bottom, width, height, **kw):
    """An axes placed in inches from the figure's lower left corner."""
    fw, fh = fig.get_size_inches()
    return fig.add_axes([left / fw, bottom / fh, width / fw, height / fh], **kw)


def letter_in(fig, x, y, letter):
    """A panel letter whose top left corner is at (x, y) inches."""
    fw, fh = fig.get_size_inches()
    return fig.text(x / fw, y / fh, letter, fontsize=LETTER_SIZE, fontweight="bold", ha="left", va="top")


def region_label(fig, ax, region, pad=0.012, width=0.022):
    """The colored region strip left of a row of panels, with larger type."""
    plotting.region_label(fig, ax, region, pad=pad, width=width)
    fig.texts[-1].set_fontsize(LABEL_SIZE + 1)


def legend_inline_title(fig, handles, title, x=0.5, y=0.0, **kw):
    """A one-row legend centered at ``x`` with its title on the same line, left of the entries."""
    leg = fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(x, y), ncol=len(handles),
                     frameon=False, **kw)
    renderer = fig.canvas.get_renderer()
    to_fig = fig.transFigure.inverted()
    text = fig.text(0, 0, title, fontsize=mpl.rcParams["legend.title_fontsize"], ha="right", va="center")
    title_width = text.get_window_extent(renderer).transformed(to_fig).width
    gap = 0.4 * title_width / max(len(title), 1)
    leg.set_bbox_to_anchor((x + (title_width + gap) / 2, y), transform=fig.transFigure)
    entries = leg.get_children()[0].get_window_extent(renderer).transformed(to_fig)
    text.set_position((entries.x0 - gap, entries.y0 + entries.height / 2))
    return leg


GO_ID = re.compile(r"^(.*?)\s*(\(GO:\d+\))\s*$")


def text_width(fig, text, fontsize):
    """Width of ``text`` in inches at ``fontsize``."""
    renderer = fig.canvas.get_renderer()
    w, _, _ = renderer.get_text_width_height_descent(text, FontProperties(size=fontsize), ismath=False)
    return w / fig.dpi


def fit_go_label(fig, term, width, fontsize):
    """The term cut to ``width`` inches, keeping its whole (GO:nnnnnnn) id at the end."""
    if text_width(fig, term, fontsize) <= width:
        return term
    match = GO_ID.match(term)
    description, go_id = match.groups() if match else (term, "")
    suffix = f"… {go_id}" if go_id else "…"
    for n in range(len(description), 0, -1):
        label = description[:n].rstrip(" ,-") + suffix
        if text_width(fig, label, fontsize) <= width:
            return label
    return go_id or term[:1] + "…"


def enrichment_bars(ax, terms, color, title, label_width, fontsize=TICK_SIZE):
    """Horizontal -log10(adj p) bars, one row per term and nothing more; labels cut to ``label_width`` inches."""
    if terms is None or terms.empty:
        ax.text(0.5, 0.5, "no significant terms", ha="center", va="center", transform=ax.transAxes)
        ax.set_axis_off()
        ax.set_title(title)
        return
    t = terms.iloc[::-1]
    y = np.arange(len(t))
    ax.barh(y, -np.log10(t["Adj_P_Value"].astype(float)), color=color, height=0.65)
    ax.set_yticks(y)
    ax.set_yticklabels([fit_go_label(ax.figure, s, label_width, fontsize) for s in t["Term"]], fontsize=fontsize)
    ax.set_ylim(-0.5, len(t) - 0.5)
    ax.set_xlabel("-log10(adj. p-value)")
    ax.xaxis.set_major_locator(MaxNLocator(5, integer=True))
    ax.set_title(title, loc="left")
    ax.grid(axis="y", visible=False)


def upset(fig, left, bottom, width, height, sets, order, colors, max_bars=None, row_height=0.3):
    """An UpSet plot of the exclusive intersections of ``sets``, placed in inches.

    Set-size bars on the left, the set names in their own column, then the intersection
    matrix and bars, so no label crosses another or an axis.
    """
    names = list(order)
    members = set().union(*sets.values())
    combos = {}
    for item in members:
        key = tuple(n for n in names if item in sets[n])
        combos[key] = combos.get(key, 0) + 1
    combos = sorted(combos.items(), key=lambda kv: -kv[1])
    if max_bars:
        combos = combos[:max_bars]

    set_w, name_w = 0.24 * width, 0.11 * width
    mat_w = width - set_w - name_w
    mat_h = row_height * len(names)
    gap = 0.06
    bar_h = height - mat_h - gap
    ax_set = axes_in(fig, left, bottom, set_w, mat_h)
    ax_mat = axes_in(fig, left + set_w + name_w, bottom, mat_w, mat_h)
    ax_bar = axes_in(fig, left + set_w + name_w, bottom + mat_h + gap, mat_w, bar_h, sharex=ax_mat)

    x = np.arange(len(combos))
    heights = [c for _, c in combos]
    ax_bar.bar(x, heights, color="#555555", width=0.6)
    count_size = TICK_SIZE - 0.5
    spacing = mat_w / len(combos)
    rotate = max(text_width(fig, str(h), count_size) for h in heights) > 0.9 * spacing
    for xi, h in zip(x, heights):
        ax_bar.text(xi, h + max(heights) * 0.02, str(h), ha="center", va="bottom", fontsize=count_size,
                    rotation=90 if rotate else 0)
    ax_bar.set_ylim(0, max(heights) * (1.28 if rotate else 1.14))
    ax_bar.set_ylabel("Intersection size")
    ax_bar.tick_params(labelbottom=False)
    ax_bar.grid(axis="x", visible=False)
    ax_bar.yaxis.set_major_locator(MaxNLocator(5, integer=True))

    rows = list(reversed(names))
    for xi, (key, _) in enumerate(combos):
        ys = [rows.index(n) for n in key]
        ax_mat.scatter([xi] * len(rows), range(len(rows)), s=30, color="#dddddd", zorder=1)
        for n in key:
            ax_mat.scatter([xi], [rows.index(n)], s=34, color=colors[n], zorder=2)
        if len(ys) > 1:
            ax_mat.plot([xi, xi], [min(ys), max(ys)], color="#555555", linewidth=1.0, zorder=1)
    ax_mat.set_ylim(-0.5, len(rows) - 0.5)
    ax_mat.set_xlim(-0.6, len(combos) - 0.4)
    ax_mat.set_yticks([])
    ax_mat.tick_params(labelbottom=False, length=0)
    ax_mat.grid(False)
    for i in range(len(rows)):
        if i % 2 == 0:
            ax_mat.axhspan(i - 0.5, i + 0.5, color="#f4f4f4", zorder=0)

    sizes = [len(sets[n]) for n in rows]
    ax_set.barh(range(len(rows)), sizes, color=[colors[n] for n in rows], height=0.55)
    ax_set.set_ylim(-0.5, len(rows) - 0.5)
    ax_set.set_xlim(max(sizes) * 1.08, 0)
    ax_set.set_yticks([])
    ax_set.xaxis.set_major_locator(MaxNLocator(3, integer=True))
    ax_set.set_xlabel("protein count")
    ax_set.grid(axis="y", visible=False)
    for i, n in enumerate(rows):
        ax_set.annotate(config.REGION_LABELS.get(n, n), xy=(1, i), xycoords=("axes fraction", "data"),
                        xytext=(name_w * 72 / 2, 0), textcoords="offset points", ha="center", va="center",
                        fontsize=LABEL_SIZE)
    return ax_bar, ax_mat, ax_set
