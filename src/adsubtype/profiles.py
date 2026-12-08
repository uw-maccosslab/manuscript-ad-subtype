"""Per-peptide abundance profiles along APP and tau (Figure 5, Supplemental Figures 4 and 5).

Each tryptic peptide of the protein is z-scored across a region's samples and summarized as
mean +/- standard error per group, ordered by its position in the protein. Below the bars, the
protein is drawn N- to C-terminus with each peptide colored by its mean log2 intensity in SMTG;
only the residue numbers are drawn under it. The plotted means and standard errors are written
to CSV next to the figure.
"""

import re
from functools import lru_cache

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import config, data, plotting, sequences, subgroups

FIXED_MODS = ("[UNIMOD:4]",)   # carbamidomethyl cysteine; any other modification is a variant form
LEGEND_W = 2.9                 # room right of the bars for the group legend (in)


@lru_cache(maxsize=None)
def _other_proteins(accession):
    """Every FASTA sequence except ``accession`` and the custom Abeta / ApoE fragments."""
    fasta = next((config.output_dir("IPL") / "fasta").glob("*.fasta"))
    seqs, header, lines = [], None, []
    for line in open(fasta, encoding="utf-8"):
        if line.startswith(">"):
            if header is not None:
                seqs.append((header, "".join(lines)))
            header, lines = line[1:].strip(), []
        else:
            lines.append(line.strip())
    seqs.append((header, "".join(lines)))
    return [s for h, s in seqs if f"|{accession}|" not in h and not h.lower().startswith(("abeta", "apoe_"))]


def is_unique(sequence, accession):
    return not any(sequence in s for s in _other_proteins(accession))


def _position(sequence, accession):
    if accession == config.TAU:
        pos, on_2n4r = sequences.tau_residues(sequence)
        return pos, on_2n4r
    return sequences.residues(sequence, accession), True


def protein_peptides(rd, accession):
    """One quantity per distinct peptide sequence of ``accession`` in a region, with its residues."""
    protein_seq = sequences.reference_sequences()[accession]
    info = rd.peptide_info[rd.peptide_info["sequence"].map(lambda s: s in protein_seq)]
    rows = []
    for seq, group in info.groupby("sequence"):
        keys = list(group.index)
        plain = [k for k in keys if all(m in FIXED_MODS for m in _mods(k))]
        candidates = plain or keys
        key = rd.peptides.loc[candidates].mean(axis=1).idxmax()
        (start, end), on_2n4r = _position(seq, accession)
        rows.append({"sequence": seq, "key": key, "start": start, "end": end, "on_2n4r": on_2n4r,
                     "unique": is_unique(seq, accession)})
    return pd.DataFrame(rows).sort_values(["start", "end"]).set_index("sequence")


def _mods(key):
    return re.findall(r"\[[^\]]*\]", key)


def peptide_table(accession, selection):
    """The peptides to plot, N- to C-terminus, and each region's peptides of the protein.

    ``selection`` = "all_regions": peptides quantified in all four regions (tau: only those on
    the 441-residue 2N4R isoform); "all": every peptide quantified in at least one region.
    """
    regions = {r: data.load_region(r) for r in config.REGIONS}
    per_region = {r: protein_peptides(rd, accession) for r, rd in regions.items()}
    union = pd.concat(per_region.values())
    union = union[~union.index.duplicated()].sort_values(["on_2n4r", "start", "end"], ascending=[False, True, True])
    if selection == "all_regions":
        everywhere = set.intersection(*(set(p.index) for p in per_region.values()))
        shown = union[union.index.isin(everywhere) & union["on_2n4r"]].sort_values(["start", "end"])
    else:
        shown = union
    return regions, per_region, shown


def summary(rd, peptides, groups, order):
    """n, mean and standard error of each peptide's z-scored abundance per group."""
    z = data.zscore(rd.peptides.loc[peptides["key"]])
    z.index = peptides.index
    long = z.T.join(groups.rename("group")).melt(id_vars="group", var_name="sequence")
    long = long[long["group"].isin(order)]
    out = long.groupby(["sequence", "group"])["value"].agg(["count", "mean", "sem"])
    return out.rename(columns={"count": "n", "sem": "se"})


def csv_table(summaries, shown, accession, order):
    """One row per region and peptide: residues, then n, mean and SE of the z-score per group."""
    numbering = {config.APP: "P05067", config.TAU: "P10636-8 (2N4R)"}.get(accession, accession)
    rows = []
    for region, table in summaries.items():
        for seq in shown.index:
            if seq not in table.index.get_level_values(0):
                continue
            row = {"region": config.REGION_LABELS[region], "sequence": seq,
                   "start": int(shown.loc[seq, "start"]), "end": int(shown.loc[seq, "end"]),
                   "numbering": numbering if shown.loc[seq, "on_2n4r"] else "P10636 (758 aa)"}
            for g in order:
                if (seq, g) in table.index:
                    n, mean, se = table.loc[(seq, g), ["n", "mean", "se"]]
                    row |= {f"{g} n": int(n), f"{g} mean z-score": mean, f"{g} SE": se}
            rows.append(row)
    return pd.DataFrame(rows)


def figure(accession, selection, title, csv_name):
    """Profiles of one protein's peptides in the four regions; also writes the plotted values to CSV."""
    plotting.setup_style()
    order = config.GROUPS5
    regions, per_region, shown = peptide_table(accession, selection)
    in_manuscript = {seq for seq, row in shown.iterrows()
                     if row["on_2n4r"] and (row["start"], row["end"]) in set(config.MANUSCRIPT_FIG5_PEPTIDES[accession])}
    n = len(shown)

    width = max(10.0, 0.34 * n + 4.5)
    fig, axes = plt.subplots(6, 1, figsize=(width, 11.5),
                             gridspec_kw=dict(height_ratios=[1, 1, 1, 1, 0.3, 0.3], hspace=0.12,
                                              left=1.25 / width, right=1 - LEGEND_W / width, top=0.94,
                                              bottom=0.07))
    axes[4].set_axis_off()   # room for the residue labels
    axes = [*axes[:4], axes[5]]
    summaries = {}
    for i, (region, rd) in enumerate(regions.items()):
        ax = axes[i]
        peptides = per_region[region].reindex(shown.index).dropna(subset=["key"])
        table = summary(rd, peptides, subgroups.five_groups(rd), order)
        summaries[region] = table
        plotting.mean_se_bars(ax, table.reindex(pd.MultiIndex.from_product([shown.index, order])), order,
                              width=0.16)
        ax.set_xticklabels([])
        ax.grid(axis="x", visible=False)
        plotting.region_label(fig, ax, region, pad=0.45 / width, width=0.3 / width)
    fig.text(0.08 / width, 0.62, "z-score peptide abundance", rotation=90, va="center",
             fontsize=plotting.LABEL_SIZE + 1)
    axes[3].set_xticklabels([_label(row) for _, row in shown.iterrows()], rotation=45, ha="right",
                            fontsize=plotting.TICK_SIZE)
    for label, (seq, row) in zip(axes[3].get_xticklabels(), shown.iterrows()):
        if not row["on_2n4r"]:
            label.set_color("#D62728")
        elif selection == "all" and seq not in in_manuscript:
            label.set_color("#999999")
    protein_track(axes[4], regions["SMTG"], per_region["SMTG"].reindex(shown.index).dropna(subset=["key"]),
                  accession)
    handles = [mpl.patches.Patch(facecolor=config.GROUP_COLORS[g], edgecolor="#555555",
                                 label=config.GROUP_LABELS.get(g, g)) for g in order]
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(1 - (LEGEND_W - 0.2) / width, 0.62),
               title="Group:", frameon=False)
    fig.suptitle(title, fontsize=13)
    csv_table(summaries, shown, accession, order).to_csv(config.figures_dir() / f"{csv_name}.csv", index=False)
    return fig


def protein_track(ax, rd, peptides, accession):
    """The protein N- to C-terminus with the peptides colored by mean log2 intensity in SMTG.

    Only the residue numbers are drawn under it (no axis line or ticks), at the ends and at the
    landmarks of ``config.TRACK_RESIDUES``.
    """
    length = len(sequences.reference_sequences()[config.TAU_2N4R if accession == config.TAU else accession])
    ax.set_xlim(-length * 0.02, length * 1.02)
    ax.set_ylim(-0.62, 0.78)
    ax.add_patch(mpl.patches.Rectangle((1, 0.2), length, 0.5, color="#888888"))
    ax.text(-length * 0.015, 0.45, "N-", ha="right", va="center", fontsize=plotting.LABEL_SIZE)
    ax.text(length * 1.015, 0.45, "-C", ha="left", va="center", fontsize=plotting.LABEL_SIZE)
    keep = peptides[peptides["on_2n4r"]]
    intensity = rd.peptides.loc[keep["key"]].mean(axis=1).to_numpy()
    if len(keep):
        norm = mpl.colors.Normalize(vmin=np.floor(intensity.min()), vmax=np.ceil(intensity.max()))
        cmap = plt.get_cmap("magma")
        for (_, row), value in zip(keep.iterrows(), intensity):
            ax.add_patch(mpl.patches.Rectangle((row["start"], -0.55), row["end"] - row["start"] + 1, 0.5,
                                               color=cmap(norm(value))))
        cax = ax.inset_axes([1.045, 0.0, 0.01, 1.0])
        plt.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
        cax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(3, integer=True))
        cax.tick_params(labelsize=plotting.TICK_SIZE - 1)
        cax.annotate("log2(intensity)\nin SMTG", xy=(1, 0.5), xycoords="axes fraction", xytext=(28, 0),
                     textcoords="offset points", ha="left", va="center", fontsize=plotting.TICK_SIZE)
    ax.set_xticks(sorted({1, *config.TRACK_RESIDUES.get(accession, []), length}))
    ax.tick_params(axis="x", length=0, pad=2, labelsize=plotting.TICK_SIZE)
    ax.set_yticks([])
    ax.set_xlabel("amino acid residues", labelpad=3)
    ax.grid(False)
    for spine in ax.spines.values():
        spine.set_visible(False)


def _label(row):
    star = "*" if not row["on_2n4r"] else ""
    return f"{star}[{int(row['start'])}, {int(row['end'])}]"


# --------------------------------------------------------------------------------------------
# Figure 5: APP and tau in one figure.
#
# Each panel keeps the grouped bars (mean +/- SE of the z-scored peptide, per group and region)
# and adds a domain map of the protein above them. Every peptide is drawn on the map at its
# residues, colored by its mean log2 intensity in SMTG, and joined by a line to its bar group,
# so the reader can see which part of the protein each set of bars comes from.
# --------------------------------------------------------------------------------------------

# Domains drawn on the maps, (start, end, label, color): APP on P05067 (APP770), tau on the
# 441-residue 2N4R isoform (P10636-8). APP from UniProt (E1, Kunitz/KPI, E2, transmembrane);
# Abeta is 672-713 (Abeta42); the transmembrane segment (700-723), which overlaps Abeta, is drawn
# as an open frame. Tau: N-terminal inserts N1/N2, proline-rich P1/P2 and the
# microtubule-binding repeats R1-R4.
DOMAINS = {
    config.APP: [(28, 189, "E1", "#C9D7E8"), (291, 341, "KPI", "#E3D3EA"), (374, 565, "E2", "#C9D7E8"),
                 (672, 713, "Aβ", "#F3B6A0"), (724, 770, "AICD", "#E0E0E0")],
    config.TAU: [(45, 73, "N1", "#E3D3EA"), (74, 102, "N2", "#E3D3EA"), (151, 197, "P1", "#F7DFA6"),
                 (198, 243, "P2", "#F7DFA6"), (244, 274, "R1", "#C9D7E8"), (275, 305, "R2", "#A9C3E0"),
                 (306, 336, "R3", "#A9C3E0"), (337, 368, "R4", "#A9C3E0")],
}
TRANSMEMBRANE = {config.APP: (700, 723)}
FIG5_TITLES = {config.APP: "APP (P05067)", config.TAU: "Tau, 2N4R isoform (P10636-8)"}
FIG5_CSV = {config.APP: "fig5a_app_peptides", config.TAU: "fig5b_tau_peptides"}
INTENSITY_COLUMN = "SMTG mean log2 intensity"


def protein_length(accession):
    return len(sequences.reference_sequences()[config.TAU_2N4R if accession == config.TAU else accession])


def _lanes(starts, ends):
    """Row of each peptide on the map, so that overlapping peptides sit on separate rows."""
    lane_ends, lanes = [], []
    for start, end in zip(starts, ends):
        for lane, last in enumerate(lane_ends):
            if start > last:
                lane_ends[lane] = end
                lanes.append(lane)
                break
        else:
            lane_ends.append(end)
            lanes.append(len(lane_ends) - 1)
    return lanes


def figure5_tables(selection="all_regions"):
    """Per protein: the plotted peptides (residues, SMTG intensity) and each region's summary table.

    Also writes fig5a_app_peptides.csv and fig5b_tau_peptides.csv, from which
    ``figure5_from_csv`` redraws the figure without the PRISM data.
    """
    order = config.GROUPS5
    out = {}
    for accession in (config.APP, config.TAU):
        regions, per_region, shown = peptide_table(accession, selection)
        summaries = {}
        for region, rd in regions.items():
            peptides = per_region[region].reindex(shown.index).dropna(subset=["key"])
            summaries[region] = summary(rd, peptides, subgroups.five_groups(rd), order)
        keys = per_region["SMTG"].reindex(shown.index)["key"]
        smtg = regions["SMTG"]
        shown = shown.copy()
        shown[INTENSITY_COLUMN] = [smtg.peptides.loc[k].mean() if isinstance(k, str) else np.nan for k in keys]
        table = csv_table(summaries, shown, accession, order)
        table[INTENSITY_COLUMN] = table["sequence"].map(shown[INTENSITY_COLUMN])
        table.to_csv(config.figures_dir() / f"{FIG5_CSV[accession]}.csv", index=False)
        out[accession] = (shown[["start", "end", INTENSITY_COLUMN]], summaries)
    return out


def figure5_from_csv(folder=None):
    """The Figure 5 tables read back from the CSV files written by ``figure5_tables``."""
    folder = folder or config.figures_dir()
    order = config.GROUPS5
    region_of = {label: region for region, label in config.REGION_LABELS.items()}
    out = {}
    for accession in (config.APP, config.TAU):
        table = pd.read_csv(folder / f"{FIG5_CSV[accession]}.csv")
        if INTENSITY_COLUMN not in table:
            table[INTENSITY_COLUMN] = np.nan
        shown = (table.drop_duplicates("sequence").set_index("sequence")[["start", "end", INTENSITY_COLUMN]]
                 .sort_values(["start", "end"]))
        summaries = {}
        for label, part in table.groupby("region"):
            rows = []
            for _, row in part.iterrows():
                for g in order:
                    if f"{g} mean z-score" in row and pd.notna(row[f"{g} mean z-score"]):
                        rows.append({"sequence": row["sequence"], "group": g, "n": row[f"{g} n"],
                                     "mean": row[f"{g} mean z-score"], "se": row[f"{g} SE"]})
            summaries[region_of[label]] = pd.DataFrame(rows).set_index(["sequence", "group"])
        out[accession] = (shown, summaries)
    return out


def _protein_map(ax, accession, shown, intensity_norm):
    """Domain map in residue coordinates, with the peptides as blocks below the backbone."""
    length = protein_length(accession)
    pad = length * 0.01
    ax.set_xlim(1 - pad, length + pad)
    ax.set_ylim(0, 1)
    ax.set_axis_off()
    ax.add_patch(mpl.patches.Rectangle((1, 0.66), length, 0.12, facecolor="#D9D9D9", edgecolor="none"))
    for start, end, name, color in DOMAINS[accession]:
        ax.add_patch(mpl.patches.Rectangle((start, 0.56), end - start + 1, 0.32, facecolor=color,
                                           edgecolor="#777777", linewidth=0.4))
        ax.text((start + end) / 2, 0.72, name, ha="center", va="center", fontsize=plotting.TICK_SIZE - 2.5)
    if accession in TRANSMEMBRANE:
        start, end = TRANSMEMBRANE[accession]
        ax.add_patch(mpl.patches.Rectangle((start, 0.52), end - start + 1, 0.40, facecolor="none",
                                           edgecolor="#222222", linewidth=0.8))
        ax.text((start + end) / 2, 0.95, "TM", ha="center", va="bottom", fontsize=plotting.TICK_SIZE - 3)
    ax.text(1 - pad * 1.5, 0.72, "N", ha="right", va="center", fontsize=plotting.TICK_SIZE - 1)
    ax.text(length + pad * 1.5, 0.72, "C", ha="left", va="center", fontsize=plotting.TICK_SIZE - 1)
    for tick in sorted({1, *config.TRACK_RESIDUES.get(accession, []), length}):
        ax.text(tick, 0.93, str(tick), ha="center", va="bottom", fontsize=plotting.TICK_SIZE - 3, color="#555555")
    lanes = _lanes(shown["start"], shown["end"])
    n_lanes = max(lanes) + 1
    lane_h = min(0.14, 0.46 / n_lanes)
    cmap = plt.get_cmap("magma")
    anchors = []
    for (seq, row), lane in zip(shown.iterrows(), lanes):
        y0 = 0.50 - (lane + 1) * lane_h
        value = row[INTENSITY_COLUMN]
        color = cmap(intensity_norm(value)) if pd.notna(value) else "#555555"
        ax.add_patch(mpl.patches.Rectangle((row["start"], y0 + lane_h * 0.12), row["end"] - row["start"] + 1,
                                           lane_h * 0.76, facecolor=color, edgecolor="none"))
        anchors.append(((row["start"] + row["end"]) / 2, y0 + lane_h * 0.12))
    return anchors


def figure5_panel(fig, accession, shown, summaries, left, top, width, letter, intensity_norm,
                  row_h=0.62, gap=0.07, map_h=0.42, conn_h=0.32, label_h=0.42):
    """One protein: map, connectors and the four regions' bars. Returns the panel's bottom (in)."""
    order = config.GROUPS5
    n = len(shown)
    fw, fh = fig.get_size_inches()
    plotting.letter_in(fig, 0.02, top, letter)
    fig.text(left / fw, (top - 0.13) / fh, FIG5_TITLES[accession], fontsize=plotting.LABEL_SIZE,
             ha="left", va="center")
    y = top - 0.24 - map_h
    map_ax = plotting.axes_in(fig, left, y, width, map_h)
    anchors = _protein_map(map_ax, accession, shown, intensity_norm)
    y -= conn_h
    conn_ax = plotting.axes_in(fig, left, y, width, conn_h)
    conn_ax.set_xlim(-0.6, n - 0.4)
    conn_ax.set_ylim(0, 1)
    conn_ax.set_axis_off()
    for i, (x, y_map) in enumerate(anchors):
        fig.add_artist(mpl.patches.ConnectionPatch(xyA=(x, y_map), coordsA=map_ax.transData, xyB=(i, 0.0),
                                                   coordsB=conn_ax.transData, color="#A0A0A0", linewidth=0.45))
    bar_axes = []
    for region in config.REGIONS:
        y -= row_h
        ax = plotting.axes_in(fig, left, y, width, row_h)
        table = summaries[region].reindex(pd.MultiIndex.from_product([shown.index, order]))
        plotting.mean_se_bars(ax, table, order, width=0.16)
        ax.set_xticklabels([])
        ax.tick_params(axis="x", length=0)
        ax.tick_params(axis="y", labelsize=plotting.TICK_SIZE - 2, length=2, pad=1)
        ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(3))
        ax.grid(axis="x", visible=False)
        plotting.region_label(fig, ax, region, pad=0.32 / fw, width=0.16 / fw)
        fig.texts[-1].set_fontsize(plotting.TICK_SIZE - 1)
        bar_axes.append(ax)
        y -= gap
    y += gap
    bar_axes[-1].set_xticklabels([f"{int(r['start'])}–{int(r['end'])}" for _, r in shown.iterrows()],
                                 rotation=90, fontsize=plotting.TICK_SIZE - 2.5)
    mid = (bar_axes[0].get_position().y1 + bar_axes[-1].get_position().y0) / 2
    fig.text((left - 0.62) / fw, mid, "peptide z-score (mean ± s.e.)", rotation=90, ha="center",
             va="center", fontsize=plotting.TICK_SIZE - 0.5)
    return y - label_h


def figure5(tables=None, selection="all_regions"):
    """Figure 5: a) APP and b) tau (2N4R) peptides quantified in all four regions, in one figure."""
    plotting.setup_style()
    tables = tables or figure5_tables(selection)
    values = np.concatenate([t[0][INTENSITY_COLUMN].to_numpy(dtype=float) for t in tables.values()])
    values = values[np.isfinite(values)]
    norm = (mpl.colors.Normalize(vmin=np.floor(values.min()), vmax=np.ceil(values.max())) if len(values)
            else mpl.colors.Normalize(0, 1))
    width_in, left, bars_w = 7.2, 0.95, 6.0
    fig = plt.figure(figsize=(width_in, 9.0))
    top = 8.95
    bottom_a = figure5_panel(fig, config.APP, *tables[config.APP], left, top, bars_w, "a", norm)
    bottom_b = figure5_panel(fig, config.TAU, *tables[config.TAU], left, bottom_a - 0.05, bars_w, "b", norm)
    fw, fh = fig.get_size_inches()
    handles = [mpl.patches.Patch(facecolor=config.GROUP_COLORS[g], edgecolor="#555555",
                                 label=config.GROUP_LABELS.get(g, g)) for g in config.GROUPS5]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(left / fw, (bottom_b - 0.42) / fh),
               ncol=len(handles), frameon=False, fontsize=plotting.TICK_SIZE - 1, handlelength=1.2,
               columnspacing=1.0, handletextpad=0.4)
    if len(values):
        # intensity color bar in the title row of panel a, over the E2 domain (no residue numbers there)
        cax = plotting.axes_in(fig, left + 3.3, top - 0.21, 1.0, 0.06)
        cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap="magma"), cax=cax, orientation="horizontal")
        cb.ax.xaxis.set_ticks_position("top")
        cb.ax.tick_params(labelsize=plotting.TICK_SIZE - 3, length=1.5, pad=1)
        cb.ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(4, integer=True))
        cb.outline.set_linewidth(0.4)
        fig.text((left + 3.22) / fw, (top - 0.18) / fh, "peptide log\u2082 intensity in SMTG", ha="right",
                 va="center", fontsize=plotting.TICK_SIZE - 2.5)
    return fig
