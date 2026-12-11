# What each protein should have been

**A counterfactual expression map of the yeast deletion proteome.**

For every one of ~4,700 yeast gene-deletion strains and every quantified protein,
this repo asks: *given everything else measured in this strain, what level would
this protein have had?* The gap between that counterfactual and the measured level
is the surprise. Most big changes in a knockout turn out to be expected (a slow
grower turns its ribosomes down, a complex falls apart together). The interesting
ones are the changes the rest of the proteome does not predict.

![Hero figure](figures/hero.png)

> **Status (Dec 11, 2026): first full run on the real data.** 4,699 knockout samples
> (4,549 distinct deletions) × 1,821 proteins from Messner et al. (2023), named with
> UniProt (release 2026_04). The ridge penalty chosen by cross-validation is λ = 2 on
> the standardized scale; the median protein's out-of-fold R² is 0.49 (10th to 90th
> percentile: 0.11 to 0.83). At |z| > 5, 23,770 protein × knockout pairs are surprising
> only against the counterfactual, 47,112 only against the protein's usual level, and
> 40,979 against both. What the top surprises are: [notes/outliers.md](notes/outliers.md).
>
> **Caveat from replicates.** 146 deletions were measured twice. A |z| > 5 hit counts as
> replicated when the other sample shows the same sign at |z| > 2.5 (chance: about 2.5%).
> Counterfactual-only hits replicate about 27% of the time; hits that only the naive
> score flags replicate about 46%. The model removes reproducible strain-wide shifts, so
> what is left is more specific but noisier, and it has no plate term yet. Treat
> single-sample surprises as leads, not findings.

**[Interactive explorer](https://kaseymarkel.github.io/yeast-counterfactual/)**. Click any
knockout to see every protein plotted as measured against counterfactual, search a
protein to see the knockouts where it is most surprising, and browse the table of
the biggest surprises.

## The data

Messner, Demichev, Muenzner and colleagues measured the proteomes of the yeast
deletion collection by fast data-independent acquisition (DIA) mass spectrometry:
*The proteomic landscape of genome-wide genetic perturbations*, Cell (2023),
[doi:10.1016/j.cell.2023.03.026](https://doi.org/10.1016/j.cell.2023.03.026).
Data: [Mendeley Data w8jtmnszd9](https://data.mendeley.com/datasets/w8jtmnszd9).

## The method

Let *x*<sub>ij</sub> be the log2 level of protein *j* in strain *i*.

1. **Standardize** each protein using training strains only.
2. **Estimate a regularized covariance** of all proteins, Σ = S + λI, and invert it
   (Θ = Σ<sup>-1</sup>).
3. **Predict each protein from all the others.** The conditional mean of
   *z*<sub>j</sub> given every other protein is
   *z*<sub>j</sub> − (Θz)<sub>j</sub> / Θ<sub>jj</sub>. This is exactly a ridge
   regression of protein *j* on every other protein, so one matrix inverse gives all
   ~2,000 regressions at once (the test suite checks the equivalence against
   explicit ridge fits).
4. **Cross-fit over strains** (5-fold). A strain never helps estimate the
   covariance used to predict it, and a protein's own value cancels out of its own
   prediction, so there is no leakage in either direction (also tested).
5. **Score the surprise.** Residual = measured − counterfactual, divided by that
   protein's robust residual spread (1.4826 × median absolute deviation, MAD)
   across strains. The penalty λ is the value that maximizes the median
   out-of-fold R² across proteins.

Why this model: it is the simplest model that uses the whole proteome, has one
tuning knob, has a closed form, and runs on a laptop in about 15 seconds for
4,700 × 1,900. A low-rank or nonlinear model could predict better; the point of
a first version is a counterfactual whose mistakes are easy to reason about.

The **naive** score for comparison is the usual one: distance from the protein's
median level across all strains, in robust standard deviations.

### Does it find the right things? (simulation)

`scripts/demo_simulated.py` builds 4,700 knockouts × 1,900 proteins with the
structure that makes real knockout proteomes hard (a growth-rate axis that moves
ribosomes and stress proteins in opposite directions, plate batch shifts, protein
complexes that move together, missing values, the deleted protein missing from its
own strain) and plants 590 protein-specific effects of 1.5 to 3 log2 in 240
strains.

| | top 100 | top 500 | top 1,000 |
|---|---|---|---|
| counterfactual score: share that are planted effects | 0.80 | 0.67 | 0.47 |
| naive score: share that are planted effects | 0.00 | 0.00 | 0.00 |

The naive list is filled with knockouts that are simply slow growers or sit on an
odd plate. The counterfactual list is mostly the planted effects; the rest are
real module-wide responses in the simulation.

## Caveats

- **Linear.** A protein with a curved relationship to the rest of the proteome
  will throw false surprises at the extremes.
- **Missing values are mean-filled** (in standardized units) when used as
  predictors. Proteins missing in more than 20% of strains are dropped.
- **The deleted protein itself** is excluded from the surprise tables and drawn
  as a cross in the explorer. Where it is still quantified, it is a sanity check:
  it should come out far below its counterfactual. In this run it often does not:
  of the 149 strains where the deleted protein is still quantified, the median z is
  only −1.7 and 45% fall below −3 (`run_stats.json`). That fits Messner et al.'s
  own finding that most deleted proteins are simply not detected, and the few that
  are detected are often not significantly lower; it may also mean quantification
  near the detection floor is noisy.
- **Strain problems look like biology.** Deletion collections carry some strains
  with extra mutations or chromosome copy-number changes. A whole chromosome's
  proteins rising together in one strain is a strain artefact, not a
  knockout effect. Check a surprise's neighbours on the chromosome before
  believing it.
- **Batch.** Shared plate shifts are absorbed by the model, but a single-protein
  artefact on one plate looks like a surprise. This happens: Atp17, Qcr7 and Tim11
  surprises cluster on three neighbouring plates (see notes/outliers.md). A plate
  covariate is the next fix.
- **Neighbouring genes.** A deletion can disturb the adjacent gene. Surprises where
  the protein's open reading frame (ORF) sits within two positions of the deleted ORF are flagged
  `neighbouring_gene` and left off the hero labels.
- A surprise means "not explained by the rest of this proteome", not "direct
  target of the deleted gene".

## Reproduce

```bash
pip install -r requirements.txt
make test        # unit tests (ridge equivalence, no leakage, beats naive)
make simulated   # results/simulated/ with the SIMULATED banner
make data        # Mendeley files + UniProt names -> data/processed/matrix.npz
make results     # fit, then write figures/hero.png and docs/index.html
```

`scripts/02_prepare_messner.py` reads `yeast5k_noimpute_wide.csv` (the
non-imputed, batch-corrected protein table), keeps knockout samples, log2-transforms,
and keeps proteins quantified in at least 80% of samples. `scripts/02_prepare.py` is a
generic loader for other knockout proteome tables.

## Layout

```
src/yeastcf/model.py      counterfactual model (closed-form cross-fitted ridge)
src/yeastcf/simulate.py   simulated knockout proteomes with a known answer
src/yeastcf/plots.py      static hero figure
src/yeastcf/explorer.py   single-file interactive explorer (Plotly)
scripts/                  download, prepare, run, simulated demo
tests/                    pytest
notes/outliers.md         what the top surprises are, biologically
```

## Credits

Figures and code by Kasey Markel and Claude Opus 5.5. Data from Messner et al.
(2023); all credit for the measurements is theirs. Code under the MIT licence.

The tables, figures and explorer in `results/`, `figures/` and `docs/` are adapted
from the [Messner et al. dataset](https://data.mendeley.com/datasets/w8jtmnszd9)
([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)): log2-transformed,
filtered to proteins quantified in at least 80% of knockout samples, and turned into
counterfactual predictions and surprise scores. Protein names come from
[UniProt](https://www.uniprot.org/) (release 2026_04, CC BY 4.0). Neither source
endorses this work.
