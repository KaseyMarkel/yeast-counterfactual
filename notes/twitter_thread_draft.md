# Twitter thread draft (not posted; waits for Kasey's yes and the public repo)

1/ Knock out one yeast gene and many proteins move. Most of that movement is predictable from the rest of the cell. So which changes are actually surprising? A counterfactual map of 4,699 knockout proteomes 🧵

2/ The idea: for every protein in every knockout, predict its level from the rest of that strain's proteome. That prediction is the counterfactual: what this protein "should" have been, given everything else the cell is doing.

3/ The plot: measured vs counterfactual, every protein × every knockout. On the diagonal = explained. Far below or above = the cell did something the rest of its proteome doesn't account for. [hero figure]

4/ The usual approach (distance from a protein's normal level) flags 88,091 protein-knockout pairs at |z| > 5. 53% of them are explained by the rest of the proteome. Another 23,770 pairs look ordinary that way but are surprising against the counterfactual.

5/ Sanity check: with no complex annotations, it finds partners that fall apart together. Rvs161 drops in rvs167Δ and Phb1 drops in phb2Δ, both known to need their partner to be stable (Lombardi & Riezman 2001; Berger & Yaffe 1998).

6/ It also finds the classic artefacts of deletion collections: a deletion disturbing the gene next door (Pgi1 in YBR196C-AΔ, in both replicates) and a few proteins shifting on one batch of plates. Those are flagged, not hidden.

7/ Honest caveat: for deletions measured twice, counterfactual-only surprises replicate ~27% of the time (chance ~2.5%). Real signal, but single-sample hits are leads, not findings.

8/ Method: ridge regression of each protein on all ~1,800 others, cross-fitted over strains so nothing leaks. One eigendecomposition per fold gives all 1,821 regressions. Checked on simulated knockouts first.

9/ Data: Messner et al. 2023, Cell (doi.org/10.1016/j.cell.2023.03.026). Interactive explorer + code: [GitHub Pages link] [repo link]

Made by Kasey Markel and Claude Opus 5.5.
