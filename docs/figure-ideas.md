# Figure ideas for the write-up

Twenty-five candidate figures for showing what this project builds and finds, then the
five that made it into the [README](../README.md). Picked Dec 11, 2026 by Kasey Markel
and Claude Opus 5.5.

## The long list

**What the method does**

1. Method schematic: one strain's proteome, hide one protein, predict it from the rest, compare.
2. One knockout, two baselines: measured vs usual level, and measured vs counterfactual, side by side.
3. The same comparison as a before/after count for every knockout (naive outliers vs counterfactual surprises per strain).
4. Measured vs counterfactual for every protein in every knockout (the existing hero, left panel).
5. Naive |z| vs counterfactual |z| for every pair, with the "hidden" and "explained" corners (hero, right panel).

**How well the counterfactual predicts**

6. Distribution of per-protein out-of-fold R² (coefficient of determination), with three example proteins.
7. Cross-validation curve: median R² against the ridge penalty.
8. R² against how much a protein varies across knockouts.
9. R² by functional group (ribosome, mitochondria, proteasome, and so on).
10. The ridge weights behind one prediction: which proteins predict Rps14b.

**Does it find the right things**

11. Simulation: share of the ranked list that are planted effects, counterfactual vs naive.
12. Known obligate partners: Rvs161/Rvs167 and Phb1/Phb2, each in the other's deletion.
13. Deleted-protein self-check: where the deleted protein is still detected, how far below its counterfactual is it.
14. Growth rate against naive outlier count and against counterfactual surprise count.
15. Comparison with Messner et al.'s own differential-expression calls for the same strains.

**What the surprises look like**

16. Gallery of the four kinds of surprise (partner loss, neighbouring gene, batch, detection floor).
17. Neighbouring-gene effect: surprise size against distance between the deleted ORF and the protein's ORF.
18. Proteins that are surprising most often, and the plates they come from (Atp17, Qcr7, Tim11).
19. Surprise counts by plate, to show batch structure the model does not yet remove.
20. Chromosome map of one strain's residuals, to spot aneuploid strains.
21. Bipartite network of knockouts and the proteins they surprise.
22. Correlation of residuals across proteins: which modules move together after the counterfactual.

**Limits**

23. Replicates: how often a |z| > 5 hit shows up again in the second sample, by score.
24. z in the first sample against z in the second, for every protein.
25. Screenshot of the interactive explorer, linking to it.

## The five picked

| # | Figure | Why it made the cut |
|---|---|---|
| 1 | [One knockout, two baselines](../figures/fig1_worked_example.png) (idea 2) | Shows the whole idea in one strain: 245 naive hits shrink to 18 once the slow-growth response is expected. |
| 2 | [How well the rest of the proteome predicts each protein](../figures/fig2_predictability.png) (idea 6) | The counterfactual is only as good as its predictions; this shows how good, honestly, protein by protein. |
| 3 | [Partners fall apart without each other](../figures/fig3_partners.png) (idea 12) | A biological sanity check with a published answer, found in both directions without telling the model about complexes. |
| 4 | [Simulation](../figures/fig4_simulation.png) (idea 11) | The only place with a known right answer: the counterfactual finds planted effects that the naive score misses entirely. |
| 5 | [Replicates](../figures/fig5_replicates.png) (ideas 23 and 24) | The main limit, shown rather than buried: about a quarter of counterfactual-only hits replicate. |

The existing hero figure (ideas 4 and 5) stays as the clickable preview of the
[interactive explorer](https://kaseymarkel.github.io/yeast-counterfactual/#explorer).

Close calls left out: 14 (growth rate) because the contrast is weaker than expected
(Spearman correlation with growth is −0.43 for naive outlier counts and −0.35 for
counterfactual surprise counts, so slow growers still collect more counterfactual
surprises); 18 and 19 (batch) because they are better as the next fix than as a figure;
16 (gallery) because the explorer links in the text do the same job interactively.
