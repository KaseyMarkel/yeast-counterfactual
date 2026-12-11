# What each protein should have been

**A counterfactual expression map of the yeast deletion proteome**

*Kasey Markel and Claude Opus 5.5. Data from Messner et al. (2023); all credit for the measurements is theirs.*

Knock out a gene in yeast and hundreds of proteins change. Most of those changes are
not about the gene at all: a sick strain grows slowly, a slow-growing cell turns its
ribosomes down, and a protein complex rises or falls as one unit. This project asks a
narrower question for every protein in every one of ~4,700 deletion strains: **given
everything else measured in this strain, what level should this protein have had?**
The gap between that counterfactual and the measured level is the surprise. The big
changes that the rest of the proteome predicts drop out; what is left is a much shorter
list of changes nothing else explains.

The short version: the rest of the proteome predicts the typical protein about half
well (median out-of-fold R² 0.49); the method recovers known biology and planted effects
that a naive score misses; and only about a quarter of single-sample surprises replicate
in a second sample, so the list is a source of leads rather than findings. Every
knockout and protein can be explored in the
[interactive version of this write-up](https://kaseymarkel.github.io/yeast-counterfactual/).

## The data

Messner, Demichev, Muenzner and colleagues measured the proteomes of the yeast
deletion collection by fast data-independent acquisition (DIA) mass spectrometry:
*The proteomic landscape of genome-wide genetic perturbations*, Cell (2023),
[doi:10.1016/j.cell.2023.03.026](https://doi.org/10.1016/j.cell.2023.03.026). We use
their batch-corrected, non-imputed protein table from
[Mendeley Data w8jtmnszd9](https://data.mendeley.com/datasets/w8jtmnszd9): 4,699
knockout samples (4,549 distinct deletions; some were measured more than once) by
1,821 proteins quantified in at least 80% of samples, log2-transformed. Proteins are
named from [UniProt](https://www.uniprot.org/) (release 2026_04).

## The method

For each protein in each strain, predict its level from every *other* protein in the
same strain, using a model fitted only on *other* strains.

1. **Standardize** each protein using the training strains.
2. **Estimate a regularized covariance** of all proteins, Σ = S + λI, and invert it
   (Θ = Σ<sup>-1</sup>).
3. **Predict each protein from all the others.** The conditional mean of protein *j*
   given every other protein is *z*<sub>j</sub> − (Θz)<sub>j</sub> / Θ<sub>jj</sub>. This
   is exactly a ridge regression of protein *j* on every other protein, so one matrix
   inverse gives all 1,821 regressions at once
   ([the test suite](tests/test_model.py) checks the equivalence against explicit ridge fits).
4. **Cross-fit over strains** (5-fold): a strain never helps estimate the covariance used
   to predict it, and a protein's own value cancels out of its own prediction, so nothing
   leaks in either direction (also tested).
5. **Score the surprise:** measured minus counterfactual, divided by that protein's robust
   residual spread (1.4826 × median absolute deviation, MAD, across strains). The penalty
   λ = 2 is the value that maximizes the median out-of-fold R².

The **naive** score for comparison is the usual one: distance from the protein's median
level across all strains, in robust standard deviations. Throughout, a "hit" is
|z| > 5.

Why this model: it is the simplest model that uses the whole proteome. It has one
tuning knob, a closed form, and it fits all 4,699 × 1,821 in about 10 seconds. A low-rank or
nonlinear model could predict better; the point of a first version is a counterfactual
whose mistakes are easy to reason about. The code is in
[`src/yeastcf/model.py`](src/yeastcf/model.py).

## One knockout, two baselines

Rpl39 is a ribosomal protein. Its deletion strain grows at about two-thirds of the
typical rate in the dataset's growth measurements, and a slow-growing cell reshapes its
proteome. Against each protein's usual level, 245 proteins in this sample of rpl39Δ look
like hits. Against the counterfactual, 18 do: the rest of the proteome already predicts
the slow-growth response.

![rpl39Δ against the usual level and against the counterfactual](figures/fig1_worked_example.png)

You can [open this sample of rpl39Δ in the explorer](https://kaseymarkel.github.io/yeast-counterfactual/#strain=81_75_hpr55_ko_YJL189W_RPL39_0.18)
and hover over the 18 that remain.

## How well does the counterfactual predict?

A surprise is only as meaningful as the prediction it departs from. The out-of-fold R²
(coefficient of determination: the share of a protein's variation across knockouts that
the model predicts in strains it was not fitted on) has a median of 0.49, with the
10th to 90th percentile running from 0.11 to 0.83. The distribution has two humps.
Ribosomal proteins, which move together, are among the more predictable (median 0.64);
proteins that vary little across knockouts, or vary for reasons of their own, are poorly
predicted, and their surprises should be read with that in mind (the explorer shows each
protein's R² on hover).

![Distribution of per-protein R², with three example proteins](figures/fig2_predictability.png)

## Does it find the right things?

**On simulated data with a known answer.** [`scripts/demo_simulated.py`](scripts/demo_simulated.py)
builds 4,700 knockouts × 1,900 proteins with the structure that makes real knockout
proteomes hard: a growth axis that moves ribosomes and stress proteins in opposite
directions, plate batch shifts, protein complexes that move together, missing values,
and the deleted protein missing from its own strain. It then plants 590
protein-specific effects of 1.5 to 3 log2 units in 240 strains. Of the top 100
counterfactual surprises, 80 are planted effects; of the top 100 naive outliers, none
are. The naive list fills up with knockouts that are simply slow growers or sit on an
odd plate.

![Share of the ranked list that are planted effects](figures/fig4_simulation.png)

**On known biology.** Some proteins are unstable without a partner. Rvs161 and Rvs167,
the two yeast amphiphysins, need each other: Lombardi and Riezman (2001) report that
"the level of Rvs161p is strongly reduced in an rvs167Delta strain". Phb1 and Phb2 form
the mitochondrial prohibitin complex, and Berger and Yaffe (1998) found each undetectable
by Western blot in cells lacking the other. The model was told nothing about protein
complexes. It flags all four cases, most strongly
[Rvs161 in rvs167Δ](https://kaseymarkel.github.io/yeast-counterfactual/#ko=rvs167%CE%94&protein=Rvs161)
(z −75) and
[Phb1 in phb2Δ](https://kaseymarkel.github.io/yeast-counterfactual/#ko=phb2%CE%94&protein=Phb1)
(z −79).

![Partner proteins in each other's deletion strains](figures/fig3_partners.png)

This is a sanity check, not a discovery: the counterfactual expects the partner to be
normal because the deleted protein's missing value is filled with its average.

## The whole map

<!-- explorer:start -->
[![Every protein in every knockout, measured against its counterfactual. Click to open the interactive explorer.](figures/hero.png)](https://kaseymarkel.github.io/yeast-counterfactual/#explorer)

*Every protein in every knockout. Left: measured against counterfactual; the labelled
points are the largest surprises, at most one per knockout. Right: most pairs that look
extreme against the usual level are explained by the rest of the proteome (bottom right),
while 23,770 pairs are surprising only against the counterfactual (top left).
[Click the figure to open the interactive explorer](https://kaseymarkel.github.io/yeast-counterfactual/#explorer),
where you can click any knockout, search any protein and browse the biggest surprises.*
<!-- explorer:end -->

## What the surprises look like

A first pass over the 2,000 largest surprises (details and sources in
[notes/outliers.md](notes/outliers.md)) finds four kinds:

1. **A partner falls apart without its partner**, as above.
2. **The deleted gene's neighbour.** Deleting one open reading frame (ORF) can disturb
   the gene next to it, which Ben-Shitrit et al. (2012) call the neighbouring gene effect.
   Here, 53 of the top 2,000 surprises involve a protein whose ORF sits within two
   positions of the deleted ORF, for example
   [Pgi1 in YBR196C-AΔ](https://kaseymarkel.github.io/yeast-counterfactual/#ko=YBR196C-A%CE%94&protein=Pgi1),
   seen in both samples of that deletion. These are tagged in the explorer and left off
   the figure labels.
3. **Batch-shaped surprises.**
   [Atp17](https://kaseymarkel.github.io/yeast-counterfactual/#protein=Atp17) (a subunit
   of ATP synthase) is among the top 2,000 surprises 50 times, 29 of them from three
   neighbouring plates. The model has no plate term yet.
4. **Single-sample drops to the detection floor**, such as
   [Atp17 in opt2Δ](https://kaseymarkel.github.io/yeast-counterfactual/#ko=opt2%CE%94&protein=Atp17)
   (z −128) and
   [Rps14b in ltv1Δ](https://kaseymarkel.github.io/yeast-counterfactual/#ko=ltv1%CE%94&protein=Rps14b).
   These may be real losses or quantification dropouts, and some deletion strains carry
   secondary mutations or extra chromosome copies (Messner et al. report 92 aneuploid
   strains), which we have not yet checked against.

## Limits

**Most single-sample surprises do not replicate.** 146 deletions were measured more than
once. Counting a hit as replicated when the other sample shows the same sign at
|z| > 2.5, hits that only the counterfactual flags replicate 27% of the time, against
3% when the "other sample" is a random different knockout, and 46% for hits that only
the naive score flags. The model removes reproducible strain-wide shifts, so what is left
is more specific but noisier. Treat a single-sample surprise as a lead, not a finding.

![Replication of hits between repeated samples](figures/fig5_replicates.png)

Other caveats:

- **Linear.** A protein with a curved relationship to the rest of the proteome will throw
  false surprises at the extremes.
- **Missing values are mean-filled** (in standardized units) when used as predictors.
- **The deleted protein itself** is excluded from the surprise tables. Where it is still
  quantified (149 strains), it should come out far below its counterfactual, but the
  median z is only −1.7. That fits Messner et al.'s finding that most deleted proteins are
  simply not detected, and it may also mean quantification near the detection floor is
  noisy.
- **Strain problems look like biology.** A whole chromosome's proteins rising together in
  one strain is an aneuploidy, not a knockout effect.
- **A surprise means "not explained by the rest of this proteome"**, not "direct target of
  the deleted gene".

## Next steps

- Add plate as a covariate, to remove batch-shaped surprises like Atp17's.
- Use the 146 repeated deletions to calibrate the threshold, so a reported surprise comes
  with an estimated chance of replicating.
- Flag the 92 aneuploid strains and check neighbouring genes by chromosome coordinates
  rather than ORF numbering.
- Try a low-rank or nonlinear counterfactual and see whether better predictions make the
  surprises more reproducible.

## Reproduce

```bash
pip install -r requirements.txt
make test        # unit tests (ridge equivalence, no leakage, beats naive)
make simulated   # results/simulated/ with the SIMULATED banner
make data        # Mendeley files + UniProt names -> data/processed/matrix.npz
make results     # fit; tables in results/messner2023/, hero figure, then the write-up
```

`make results` runs [`scripts/03_run.py`](scripts/03_run.py) (tables, hero figure and a
standalone explorer in `results/messner2023/`) and then
[`scripts/04_writeup.py`](scripts/04_writeup.py), which makes the five figures above and
turns this README into the [interactive web version](https://kaseymarkel.github.io/yeast-counterfactual/),
with the live explorer in place of the clickable figure. This README is the only copy of
the text: edit it and rerun `make results`. The 25 figure ideas these five were picked
from are in [docs/figure-ideas.md](docs/figure-ideas.md).

| Path | What it is |
|---|---|
| [`src/yeastcf/model.py`](src/yeastcf/model.py) | counterfactual model (closed-form cross-fitted ridge) |
| [`src/yeastcf/figures.py`](src/yeastcf/figures.py) | the five write-up figures |
| [`src/yeastcf/explorer.py`](src/yeastcf/explorer.py) | interactive explorer (one HTML file, Plotly) |
| [`src/yeastcf/simulate.py`](src/yeastcf/simulate.py) | simulated knockout proteomes with a known answer |
| [`results/messner2023/`](results/messner2023/) | top surprises, per-strain summary, per-protein R², run statistics |
| [`notes/outliers.md`](notes/outliers.md) | what the top surprises are, biologically, with checked sources |

## References

- Messner, Demichev, Muenzner, et al. (2023). The proteomic landscape of
  genome-wide genetic perturbations. *Cell*.
  [doi:10.1016/j.cell.2023.03.026](https://doi.org/10.1016/j.cell.2023.03.026)
- Lombardi and Riezman (2001). *J Biol Chem* 276(8):6016–6022.
  [doi:10.1074/jbc.M008735200](https://doi.org/10.1074/jbc.M008735200)
- Berger and Yaffe (1998). *Mol Cell Biol* 18(7):4043–4052.
  [doi:10.1128/MCB.18.7.4043](https://doi.org/10.1128/MCB.18.7.4043)
- Ben-Shitrit et al. (2012). *Nat Methods* 9(4):373–378.
  [PMID 22306811](https://pubmed.ncbi.nlm.nih.gov/22306811/)

Figures and code by Kasey Markel and Claude Opus 5.5. Data from Messner et al.
(2023); all credit for the measurements is theirs. Code under the MIT licence.

The tables, figures and explorer in `results/`, `figures/` and `docs/` are adapted
from the [Messner et al. dataset](https://data.mendeley.com/datasets/w8jtmnszd9)
([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)): log2-transformed,
filtered to proteins quantified in at least 80% of knockout samples, and turned into
counterfactual predictions and surprise scores. Protein names come from
[UniProt](https://www.uniprot.org/) (release 2026_04, CC BY 4.0). Neither source
endorses this work.
