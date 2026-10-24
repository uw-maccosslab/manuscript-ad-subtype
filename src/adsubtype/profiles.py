"""Per-peptide abundance profiles along APP and tau (Figure 5, Supplemental Figures 4 and 5).

Each tryptic peptide of the protein is z-scored across a region's samples and summarized as
mean +/- standard error per group, ordered by its position in the protein. Below the bars, the
protein is drawn N- to C-terminus with each peptide colored by its mean log2 intensity in SMTG.
"""

import re
from functools import lru_cache

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import config, data, plotting, sequences, subgroups

FIXED_MODS = ("[UNIMOD:4]",)   # carbamidomethyl cysteine; any other modification is a variant form


@lru_cache(maxsize=None)
def _other_proteins(accession):
    """Every FASTA sequence except ``accession`` and the custom Abeta / ApoE fragments."""
    fasta = next((config.output_dir("IPL", "standard") / "fasta").glob("*.fasta"))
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


def group_summary(rd, peptides, groups, order):
    """mean and standard error of each peptide's z-scored abundance per group."""
    z = data.zscore(rd.peptides.loc[peptides["key"]])
    z.index = peptides.index
    long = z.T.join(groups.rename("group")).melt(id_vars="group", var_name="sequence")
    long = long[long["group"].isin(order)]
    summary = long.groupby(["sequence", "group"])["value"].agg(["mean", "sem"]).rename(columns={"sem": "se"})
    return summary.reindex(pd.MultiIndex.from_product([peptides.index, order]))


def figure(analysis, accession, selection, title):
    """Profiles of one protein's peptides in the four regions.

    ``selection`` = "manuscript": the peptides of the manuscript's Figure 5, by residue range;
    "all": every quantified peptide, with the ones not in Figure 5 labeled in grey and tau
    peptides absent from 2N4R numbered on the 758-residue sequence and labeled in red.
    """
    plotting.setup_style()
    order = config.GROUPS5
    regions = {r: data.load_region(r, analysis) for r in config.REGIONS}
    per_region = {r: protein_peptides(rd, accession) for r, rd in regions.items()}
    union = pd.concat(per_region.values())
    union = union[~union.index.duplicated()].sort_values(["on_2n4r", "start", "end"], ascending=[False, True, True])
    wanted = set(config.MANUSCRIPT_FIG5_PEPTIDES[accession])
    in_manuscript = {seq for seq, row in union.iterrows() if row["on_2n4r"] and (row["start"], row["end"]) in wanted}
    if selection == "manuscript":
        shown = union[union.index.isin(in_manuscript)].sort_values(["start", "end"])
    else:
        shown = union
    n = len(shown)

    width = max(8.0, 0.3 * n + 2.5)
    fig, axes = plt.subplots(6, 1, figsize=(width, 10), gridspec_kw=dict(height_ratios=[1, 1, 1, 1, 0.42, 0.45],
                             hspace=0.12, left=0.1, right=0.86, top=0.93, bottom=0.07))
    axes[4].set_axis_off()   # room for the residue labels
    axes = [*axes[:4], axes[5]]
    for i, (region, rd) in enumerate(regions.items()):
        ax = axes[i]
        peptides = per_region[region].reindex(shown.index).dropna(subset=["key"])
        summary = group_summary(rd, peptides, subgroups.five_groups(rd), order)
        summary = summary.reindex(pd.MultiIndex.from_product([shown.index, order]))
        plotting.mean_se_bars(ax, summary, order, width=0.16)
        ax.set_xticklabels([])
        ax.grid(axis="x", visible=False)
        plotting.region_label(fig, ax, region, pad=0.04, width=0.022)
    fig.text(0.005, 0.6, "z-score peptide abundance", rotation=90, va="center", fontsize=8)
    axes[3].set_xticklabels([_label(row) for _, row in shown.iterrows()], rotation=45,
                            ha="right", fontsize=6.5)
    for label, (seq, row) in zip(axes[3].get_xticklabels(), shown.iterrows()):
        if not row["on_2n4r"]:
            label.set_color("#D62728")
        elif selection == "all" and seq not in in_manuscript:
            label.set_color("#999999")
    _protein_track(axes[4], regions["SMTG"], per_region["SMTG"].reindex(shown.index).dropna(subset=["key"]),
                   accession)
    if selection == "manuscript":
        found = {(row["start"], row["end"]) for _, row in shown.iterrows()}
        missing = sorted(wanted - found)
        if missing:
            fig.text(0.1, 0.005, "Manuscript peptides not quantified in this reanalysis: "
                     + ", ".join(f"[{a}, {b}]" for a, b in missing), fontsize=7, color="#777777")
    plotting.group_legend(fig, order, loc="center left", ncol=1, bbox_to_anchor=(0.87, 0.6))
    fig.suptitle(f"{title} - {config.ANALYSIS_TITLES[analysis]}", fontsize=10)
    return fig


def _label(row):
    star = "*" if not row["on_2n4r"] else ""
    return f"{star}[{int(row['start'])}, {int(row['end'])}]"


def _protein_track(ax, rd, peptides, accession):
    length = len(sequences.reference_sequences()[config.TAU_2N4R if accession == config.TAU else accession])
    ax.set_xlim(-length * 0.02, length * 1.02)
    ax.set_ylim(-1.6, 1.2)
    ax.add_patch(mpl.patches.Rectangle((1, 0.2), length, 0.5, color="#888888"))
    ax.text(-length * 0.015, 0.45, "N-", ha="right", va="center", fontsize=7)
    ax.text(length * 1.015, 0.45, "-C", ha="left", va="center", fontsize=7)
    keep = peptides[peptides["on_2n4r"]]
    intensity = rd.peptides.loc[keep["key"]].mean(axis=1).to_numpy()
    if len(keep):
        norm = mpl.colors.Normalize(vmin=np.floor(intensity.min()), vmax=np.ceil(intensity.max()))
        cmap = plt.get_cmap("magma")
        for (seq, row), value in zip(keep.iterrows(), intensity):
            ax.add_patch(mpl.patches.Rectangle((row["start"], -0.55), row["end"] - row["start"] + 1, 0.5,
                                               color=cmap(norm(value))))
        cax = ax.inset_axes([1.02, -0.2, 0.012, 1.3])
        plt.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
        cax.set_title("log2(intensity)\nin SMTG", fontsize=6)
    ticks = [1, length]
    ax.set_xticks(ticks)
    ax.set_yticks([])
    ax.set_xlabel("amino acid residues")
    ax.grid(False)
    for spine in ("left", "right", "top"):
        ax.spines[spine].set_visible(False)
