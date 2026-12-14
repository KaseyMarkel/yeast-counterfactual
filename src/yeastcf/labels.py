"""Yeast naming conventions for figures.

Gene ACT1 -> deletion strain "act1Δ", protein "Act1".
Systematic ORF names without a standard name (e.g. YAL004W) are left as is.
The trailing delta keeps the gene name legible, so a strain reads like
a gene with its tail struck off.
"""
import re

ORF = re.compile(r"^Y[A-P][LR]\d{3}[WC](-[A-Z])?$", re.I)
UNIPROT = re.compile(r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$")


def strain_label(gene: str) -> str:
    if not gene or ORF.match(gene):
        return f"{gene.upper()}Δ"
    return f"{gene.lower()}Δ"


def protein_label(gene: str) -> str:
    if not gene or ORF.match(gene) or UNIPROT.match(gene):
        return gene
    return gene[0].upper() + gene[1:].lower()
