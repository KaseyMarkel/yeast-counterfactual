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

Crossref was not reachable from the analysis machine, so P1 used publisher-indexed
pages (PubMed Central, SGD, Scilit) rather than Crossref.
