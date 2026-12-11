# Twitter thread draft (not posted; numbers and examples get filled from the real run)

1/ If you knock out a yeast gene, thousands of proteins move. Most of that movement is boring: slow growers turn ribosomes down, broken complexes fall apart together. So which changes are actually *surprising*? A new plot type, on 4,700 knockout proteomes 🧵

2/ The idea: for every protein in every knockout, predict its level from the rest of that strain's proteome. That prediction is the counterfactual: what this protein "should" have been, given everything else the cell is doing.

3/ The plot: measured vs counterfactual, every protein × every knockout. On the diagonal = explained. Off the diagonal = the cell did something the rest of its proteome doesn't account for. [hero figure]

4/ The naive way (distance from a protein's usual level) flags [N] protein-knockout pairs. [X%] of those are fully explained by the rest of the proteome. Meanwhile [M] pairs that look ordinary by the naive score are real surprises.

5/ The top surprises: [3 to 4 examples with one line of biology each, every claim checked against the source].

6/ Method, for the curious: ridge regression of each protein on all ~2,000 others, cross-fitted over strains so nothing leaks. One matrix inverse per fold gives all 2,000 regressions. Checked on simulated knockouts first: top-100 precision 0.80 vs 0.00 for the naive score.

7/ Data: Messner et al. 2023, Cell (doi.org/10.1016/j.cell.2023.03.026), an amazing resource. Interactive explorer + code: [GitHub Pages link] [repo link]

Made with Claude Opus 5.5.
