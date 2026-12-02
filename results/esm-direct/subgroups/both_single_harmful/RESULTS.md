# SecondSite: retrospective results

This is a within-GB1, whole-site-held-out benchmark on published binding data. All measured single-mutant effects remain available. No new wet-lab experiments were performed. This directory includes an exploratory ESM covariate comparison. Direct ESM score diagnostics were specified after inspecting the learned-ESM results. They use frozen sequence scores without fitting to double-mutant outcomes; measured singles still define eligible parents and the restricted subgroup. This exploratory subgroup requires BOTH single-mutant fitnesses <=0.25. The original score cache is re-ranked on that restricted candidate pool, without refitting.

| Method | Hit@1 | Hit@5 | Hit@10 |
|---|---:|---:|---:|
| Random ranking | 0.0% | 0.0% | 0.3% |
| Additive singles | 0.0% | 0.0% | 0.0% |
| Global epistasis | 0.0% | 0.0% | 0.0% |
| Universal suppressor | 0.0% | 0.0% | 0.3% |
| Sequence + chemistry | 0.0% | 0.0% | 0.0% |
| + AlphaFold geometry | 0.0% | 0.0% | 0.0% |
| + Protein language model | 0.0% | 0.0% | 0.0% |
| Direct ESM conditional | 0.0% | 0.0% | 0.3% |
| Direct ESM context shift | 0.0% | 0.6% | 0.6% |
| Direct ESM symmetric interaction | 0.3% | 0.6% | 0.6% |

Eligible damaged parents: 351. Any-rescue ceiling in evaluated candidate pools: 3.1%.



Damage means <=25% WT single-mutant binding-selection enrichment. Rescue means >=50% WT double-mutant enrichment, with original damage retained. This assay readout is not a direct measurement of binding affinity or occupancy. All methods use the same eligible measured candidates. Reported bootstrap intervals cluster parents by their damaged residue and condition on fitted models.

These results do not demonstrate a molecular rescue mechanism or generalization to another protein. Robustness refits and external-protein validation remain future work.
