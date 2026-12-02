# SecondSite: retrospective results

This is a within-GB1, whole-site-held-out benchmark on published binding data. All measured single-mutant effects remain available. No new wet-lab experiments were performed. This directory includes an exploratory ESM covariate comparison. Direct ESM score diagnostics were specified after inspecting the learned-ESM results. They use frozen sequence scores without fitting to double-mutant outcomes; measured singles still define eligible parents and the restricted subgroup.

| Method | Hit@1 | Hit@5 | Hit@10 |
|---|---:|---:|---:|
| Random ranking | 1.1% | 4.6% | 7.7% |
| Additive singles | 46.2% | 48.1% | 49.0% |
| Global epistasis | 46.2% | 48.1% | 49.0% |
| Universal suppressor | 46.2% | 49.0% | 49.0% |
| Sequence + chemistry | 42.5% | 48.1% | 49.0% |
| + AlphaFold geometry | 42.5% | 48.1% | 48.7% |
| + Protein language model | 46.2% | 48.1% | 49.0% |
| Direct ESM conditional | 0.0% | 0.0% | 1.1% |
| Direct ESM context shift | 0.9% | 2.3% | 6.3% |
| Direct ESM symmetric interaction | 1.1% | 4.0% | 5.7% |

Eligible damaged parents: 351. Any-rescue ceiling in evaluated candidate pools: 51.0%.

Geometry minus sequence/chemistry: +0.0 percentage points; site-bootstrap 95% interval [+0.0, +0.0]. The methods had identical per-parent hit@5 outcomes. This interval conditions on these fitted models; it does not establish general equivalence or zero uncertainty.

Damage means <=25% WT single-mutant binding-selection enrichment. Rescue means >=50% WT double-mutant enrichment, with original damage retained. This assay readout is not a direct measurement of binding affinity or occupancy. All methods use the same eligible measured candidates. Reported bootstrap intervals cluster parents by their damaged residue and condition on fitted models.

These results do not demonstrate a molecular rescue mechanism or generalization to another protein. Robustness refits and external-protein validation remain future work.
