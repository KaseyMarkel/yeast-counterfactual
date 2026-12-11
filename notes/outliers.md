# What the top surprises are

First pass, Dec 11, 2026, from `results/messner2023/top_surprises.csv` (run with
UniProt release 2026_04 names). Treat everything here as leads: each pair below comes
from a single sample unless noted.

## Four kinds of surprise

**1. A partner protein falls apart when its partner is deleted.** The model fills the
deleted protein's missing value with its average, so it "expects" the partner to be
normal. When the two proteins need each other to be stable, the partner drops and the
model calls it a surprise. Two of the labelled points have a published explanation:

- **Rvs161 in rvs167Δ** (z −75). Rvs161 and Rvs167 are the two yeast amphiphysins.
  Lombardi and Riezman (2001) report that "the level of Rvs161p is strongly reduced in
  an rvs167Delta strain", because each protein is less stable without the other.
- **Phb1 in phb2Δ** (z −79). Phb1 and Phb2 form the mitochondrial prohibitin complex.
  Berger and Yaffe (1998) report that Phb1p was undetectable by Western blot in
  phb2-null cells (and Phb2p in phb1-null cells), with only modest changes in mRNA.

These are a sanity check rather than a discovery: the counterfactual recovers known
obligate partners without being told about complexes.

**2. The deleted gene's neighbour.** Deleting one open reading frame (ORF) can disturb
the gene next to it. Ben-Shitrit et al. (2012) call this the neighbouring gene effect and
estimate it in 7 to 15% of strains across four datasets. Here, 11 of the top 100
surprises (and 53 of the top 2,000) involve a protein whose ORF sits within two
positions of the deleted ORF on the same chromosome arm, for example Pgi1 in
YBR196C-AΔ (both replicates), Pdb1 in YBR221W-AΔ and Ald6 in YPL062WΔ. These are
flagged as `neighbouring_gene` in the table, tagged in the explorer, and left off the
hero figure's labels. ORF numbering is a proxy for adjacency; we have not checked
chromosome coordinates.

**3. Batch-shaped surprises.** Atp17 (ATP synthase subunit f) is among the top 2,000
surprises 50 times, and 29 of those come from three neighbouring plates (hpr56 to hpr58).
Qcr7 and Tim11 show the same plates. The model has no plate term, so a few proteins that
shift in one batch look surprising. Adding plate as a covariate is the obvious next fix.

**4. Single-sample drops to the detection floor.** Many of the largest |z| values are a
protein measured near zero (log2 < 2; 0.01% of all values) while the rest of the strain
predicts a normal level: Atp17 in opt2Δ, Rps14b in ltv1Δ, Tif4632 in tif1Δ, Trp1 in
rma1Δ. None of these deletions was measured twice, so we can't yet tell a real loss
from a quantification dropout. Messner et al. (2023) note that a subset of strains carry
compensatory or unknown secondary mutations and report 92 strains with whole-chromosome
aneuploidies, so some of these may be strain-specific rather than caused by the
deletion. We have not checked these against the aneuploid strains yet.

## Sources (checked Dec 11, 2026)

| cite | P1 exists | P2 claim | P3 right paper | evidence |
|---|---|---|---|---|
| Messner et al. 2023, Cell, doi:10.1016/j.cell.2023.03.026 | pass | pass | pass | PMC7615649: "the *bona fide* deleted gene product was not detected (87%)"; "92 strains with a PP that corresponded to a chromosomal aneuploidy"; "a subset of strains contain compensatory mutations" |
| Lombardi & Riezman 2001, J Biol Chem 276(8):6016–6022, doi:10.1074/jbc.M008735200 | pass | pass | pass | Metadata from Scilit and SGD (PMID 11096097); abstract: "the level of Rvs161p is strongly reduced in an rvs167Delta strain" |
| Berger & Yaffe 1998, Mol Cell Biol 18(7):4043–4052, doi:10.1128/MCB.18.7.4043 | pass | pass | pass | PMC108989: "In phb1-null cells, Phb2p was no longer detectable by Western analysis"; reciprocal result for Phb1p in phb2-null cells |
| Ben-Shitrit et al. 2012, Nat Methods 9(4):373–378, PMID 22306811 | partial | pass | pass | Title, authors, venue from CRIS (Tel Aviv/IUCC) and SGD; "a similar magnitude of NGE in each (7-15%)". DOI not yet confirmed, so it is cited by PMID only |
| Martens, Laprade & Winston 2004, Nature 429:571–574, doi:10.1038/nature02538 | pass | pass | pass | doi.org redirects to nature.com/articles/nature02538; RePEc record gives title, authors, volume, pages; abstract: "Expression of the SRG1 RNA is required for repression of SER3" |
| Martens, Wu & Winston 2005, Genes Dev 19(22):2695–2704, doi:10.1101/gad.1367605 | pass | pass | pass | PMC1283962: "SRG1, represses the transcription of the adjacent gene, SER3"; "This regulation requires Cha4, a serine-dependent activator that binds to the SRG1 promoter"; spt3Δ and spt8Δ "both had dramatically increased levels of SER3 mRNA"; gcn5Δ and ubp8Δ no effect |
| Thebault et al. 2011, Mol Cell Biol 31(6):1288–1300, doi:10.1128/MCB.01083-10 | pass | pass | pass | PMC3067896 (PMID 21220514): "We find that Spt2 and Spt6 are required for the repression of SER3 by SRG1 transcription"; spt2Δ raises SER3 mRNA 30- to 40-fold |
| Hainer et al. 2011, Genes Dev 25(1):29–40, doi:10.1101/gad.1975011 | pass | pass | pass | PMC3012934 (PMID 21156811): "Repression by SRG1 transcription is dependent on the Spt6 and Spt16 transcription elongation factors" |
| Zeng, Araki & Noda 2024, Cell Rep 43:113599, doi:10.1016/j.celrep.2023.113599 | pass | pass | pass | doi.org redirects to Elsevier pii S221112472301611X; Osaka University repository copy: "Ser3 phosphorylation was totally suppressed during growth conditions in pib2D cells"; no serine measurements and no Ser3 abundance reported |
| Cecil et al. 2025, eLife, doi:10.7554/eLife.94628 | pass | pass | pass | PMC12234008: Ser3/Ser33 N-terminal phosphorylation is "completely dependent on Pib2, but [is] not altered in the gtr1Δgtr2Δ strain"; phosphorylation "helps drive serine and glycine synthesis"; phosphoproteomics only, no Ser3 abundance |
| Mülleder et al. 2016, Cell, doi:10.1016/j.cell.2016.09.007 | pass | pass | pass | doi.org redirects to Elsevier pii S0092867416312375; PMC5055083: deleting "the activator PIB2 ... resulted in a matching signature" to rapamycin, whose profile includes "reduction in glycine, serine, and lysine". Per-strain PIB2 values not read |

Crossref was not reachable from the analysis machine, so P1 used publisher-indexed
pages (PubMed Central, SGD, Scilit) rather than Crossref.

The SRG1 and Pib2 rows (Dec 11, 2026) were checked against PubMed Central pages, a
university repository copy and doi.org redirects. doi.org was rate limited for the three
Genes Dev and MCB entries, so their DOIs come from their PubMed Central pages.
