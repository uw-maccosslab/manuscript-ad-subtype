"""APP and tau peptide profiles of the revised Figure 5 and Supplemental Figures 4 and 5.

The peptides and their per-group summaries come from ``adsubtype.profiles``; what changes is the
selection for Figure 5 (peptides quantified in all four regions), the protein drawing (residue
numbers only, no axis line, numbered landmarks, less space above the numbers, a shorter intensity
scale), larger type, and a CSV of the plotted means and standard errors.
"""

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .. import config, data, plotting, profiles, sequences, subgroups
from . import style

LEGEND_W = 2.9   # room right of the bars for the group legend (in)


def peptide_table(accession, selection):
    """The peptides to plot, N- to C-terminus, and each region's peptides of the protein.

    ``selection`` = "all_regions": peptides quantified in all four regions (tau: only those on
    the 441-residue 2N4R isoform); "all": every peptide quantified in at least one region.
    """
    regions = {r: data.load_region(r) for r in config.REGIONS}
    per_region = {r: profiles.protein_peptides(rd, accession) for r, rd in regions.items()}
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
    style.setup_style()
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
        style.region_label(fig, ax, region, pad=0.45 / width, width=0.3 / width)
    fig.text(0.08 / width, 0.62, "z-score peptide abundance", rotation=90, va="center",
             fontsize=style.LABEL_SIZE + 1)
    axes[3].set_xticklabels([profiles._label(row) for _, row in shown.iterrows()], rotation=45, ha="right",
                            fontsize=style.TICK_SIZE)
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
    csv_table(summaries, shown, accession, order).to_csv(style.output_dir() / f"{csv_name}.csv", index=False)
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
    ax.text(-length * 0.015, 0.45, "N-", ha="right", va="center", fontsize=style.LABEL_SIZE)
    ax.text(length * 1.015, 0.45, "-C", ha="left", va="center", fontsize=style.LABEL_SIZE)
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
        cax.tick_params(labelsize=style.TICK_SIZE - 1)
        cax.annotate("log2(intensity)\nin SMTG", xy=(1, 0.5), xycoords="axes fraction", xytext=(28, 0),
                     textcoords="offset points", ha="left", va="center", fontsize=style.TICK_SIZE)
    ax.set_xticks(sorted({1, *config.TRACK_RESIDUES.get(accession, []), length}))
    ax.tick_params(axis="x", length=0, pad=2, labelsize=style.TICK_SIZE)
    ax.set_yticks([])
    ax.set_xlabel("amino acid residues", labelpad=3)
    ax.grid(False)
    for spine in ax.spines.values():
        spine.set_visible(False)
