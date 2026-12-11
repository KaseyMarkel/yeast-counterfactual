"""Yeast naming conventions for figures.

Gene ACT1 -> deletion strain "act1Δ", protein "Act1".
Systematic ORF names without a standard name (e.g. YAL004W) are left as is.
"""
import re

ORF = re.compile(r"^Y[A-P][LR]\d{3}[WC](-[A-Z])?$")


def strain_label(gene: str) -> str:
    if not gene or ORF.match(gene):
        return f"{gene}Δ"
    return f"{gene.lower()}Δ"


def protein_label(gene: str) -> str:
    if not gene or ORF.match(gene):
        return gene
    return gene[0].upper() + gene[1:].lower()
