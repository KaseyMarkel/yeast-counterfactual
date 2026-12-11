# Pre-registered prediction: Pib2 represses SER3

**Registered:** December 11, 2026, by Kasey Markel and Claude Opus 5.5, in this
repository's history (the commit that adds this file is the timestamp). We will not edit
the claims below; corrections go in a dated section at the end.

## What we saw

In the Messner et al. (2023) knockout proteomes, three strains that disrupt *PIB2*
(YGL023C) are three of the top four knockouts, out of 4,699, for pushing Ser3
(YER081W) above its counterfactual:

| Strain | Plate | Ser3 surprise z | Rank of 4,699 | Measured − counterfactual (log2) |
|---|---|---|---|---|
| pib2Δ | hpr55 | 23.3 | 1 | +2.02 |
| YGL024WΔ (overlaps *PIB2*) | hpr27 | 21.7 | 2 | +1.88 |
| pib2Δ | hpr27 | 19.4 | 4 | +1.68 |

Ser3 is the largest surprise in each of the three proteomes. The paralog Ser33 rises a
little (z 3.5 to 4.7). Deleting the neighbouring gene *PGD1* leaves Ser3 alone (z 1.8),
and so do knockouts of the other TORC1 inputs *GTR1* (1.3), *GTR2* (1.3) and *TOR1*
(−2.0). The figures and explorer links are in the README section
"A known regulator, recovered, and a new prediction".

## The claims

**Claim 1 (core): Pib2 represses *SER3*.** Loss of Pib2 raises Ser3 protein and *SER3*
mRNA. Confidence: about 80%.

**Claim 2 (mechanism): through serine and *SRG1*.** Without Pib2, TORC1 no longer
phosphorylates Ser3 and Ser33 (Zeng et al. 2024; Cecil et al. 2025), serine synthesis
slows and intracellular serine falls (consistent with Mülleder et al. 2016), so the
serine-dependent activator Cha4 stops switching on *SRG1*, and *SER3* is no longer held
off by *SRG1* transcription (Martens et al. 2004, 2005). Confidence: about 40%.

## What would confirm or refute each claim

Claim 1 is **confirmed** if an independent measurement (a new deletion proteome or
transcriptome, or a targeted experiment) of a *pib2Δ* strain grown without added serine
shows Ser3 protein or *SER3* mRNA at least 1.5-fold above wild type (log2 ≥ 0.58), and
**refuted** if it shows less than 1.15-fold (log2 < 0.2) or a decrease. Anything in
between counts as unresolved. A dataset that lists *pib2Δ* as aneuploid or carrying a
suppressor is excluded.

Claim 2 is **confirmed** if, in *pib2Δ* compared with wild type, all three hold:

1. *SRG1* RNA is lower (at least 1.5-fold).
2. Adding serine to the medium removes at least half of the Ser3 increase.
3. A *pib2Δ cha4Δ* double mutant has no more than 1.25-fold the Ser3 of *cha4Δ* alone.

It is **refuted** if *SRG1* RNA is unchanged or higher in *pib2Δ*, or if serine
leaves the Ser3 increase intact. Claim 2 can fail while claim 1 holds.

## Why we might be wrong

- All three strains share one locus, and two share one plate; a lab error or second
  mutation carried by both could mimic the effect, though the hpr55 sample is separate.
- Most single-sample surprises in this dataset do not replicate (27%). This one appears
  in three strains, which is why claim 1 is at 80% and not higher.
- The effect could run through TORC1 more broadly rather than through serine, or through
  Pib2's other roles (at the vacuole and mitochondria) that we have not considered.

## Where we looked for prior reports

Google web searches (for Pib2 with SER3, SRG1, serine, and transcriptome or proteome),
the *Saccharomyces* Genome Database page for *PIB2* (no transcriptional targets listed),
and the papers cited here. PubMed, Europe PMC and Google Scholar could not be searched
from our analysis environment. We found reports linking Pib2 to Ser3 phosphorylation and
to amino acid levels, but none reporting that Pib2 changes how much Ser3 the cell makes.

## References

- Martens, Laprade and Winston (2004). *Nature* 429:571–574.
  [doi:10.1038/nature02538](https://doi.org/10.1038/nature02538)
- Martens, Wu and Winston (2005). *Genes Dev* 19(22):2695–2704.
  [doi:10.1101/gad.1367605](https://doi.org/10.1101/gad.1367605)
- Messner et al. (2023). *Cell*.
  [doi:10.1016/j.cell.2023.03.026](https://doi.org/10.1016/j.cell.2023.03.026)
- Mülleder et al. (2016). *Cell*.
  [doi:10.1016/j.cell.2016.09.007](https://doi.org/10.1016/j.cell.2016.09.007)
- Zeng, Araki and Noda (2024). *Cell Rep* 43:113599.
  [doi:10.1016/j.celrep.2023.113599](https://doi.org/10.1016/j.celrep.2023.113599)
- Cecil et al. (2025). *eLife*.
  [doi:10.7554/eLife.94628](https://doi.org/10.7554/eLife.94628)

Each citation was checked three times (exists, says what we say, is the right paper);
the table is in [notes/outliers.md](notes/outliers.md).
