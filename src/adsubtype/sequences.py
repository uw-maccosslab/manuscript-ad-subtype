"""Placing peptides on the APP, tau and ApoE sequences used for residue numbering."""

from functools import lru_cache

from . import config


@lru_cache(maxsize=None)
def reference_sequences():
    seqs = {}
    for block in config.REFERENCE_FASTA.read_text().split(">")[1:]:
        header, *lines = block.splitlines()
        seqs[header.split("|")[1]] = "".join(lines)
    return seqs


def residues(peptide, accession):
    """1-based (start, end) of ``peptide`` in ``accession``, or None."""
    seq = reference_sequences()[accession]
    start = seq.find(peptide)
    return None if start < 0 else (start + 1, start + len(peptide))


def tau_residues(peptide):
    """Tau residues on 2N4R (441 aa), as the manuscript numbers them.

    Peptides from the exons missing from 2N4R are numbered on the 758-residue canonical
    sequence instead; ``on_2n4r`` says which.
    """
    pos = residues(peptide, config.TAU_2N4R)
    if pos is not None:
        return pos, True
    return residues(peptide, config.TAU), False
