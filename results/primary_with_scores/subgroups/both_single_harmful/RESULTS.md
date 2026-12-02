# SecondSite: retrospective results

This is a within-GB1, whole-site-held-out benchmark on published binding data. All measured single-mutant effects remain available. No new wet-lab experiments were performed. This is the CPU/geometry comparison; optional ESM inference is a separate extension.

| Method | Hit@1 | Hit@5 | Hit@10 |
|---|---:|---:|---:|
| Random ranking | 0.0% | 0.0% | 0.3% |
| Additive singles | 0.0% | 0.0% | 0.0% |
| Global epistasis | 0.0% | 0.0% | 0.0% |
| Universal suppressor | 0.0% | 0.0% | 0.3% |
| Sequence + chemistry | 0.0% | 0.0% | 0.0% |
| + AlphaFold geometry | 0.0% | 0.0% | 0.3% |

Eligible damaged parents: 351. Any-rescue ceiling in evaluated candidate pools: 3.1%.



Damage means <=25% WT single-mutant binding. Rescue means >=50% WT double-mutant binding, with original damage retained. All methods use the same eligible measured candidates. Confidence intervals cluster parents by their damaged residue and condition on fitted models.

These results do not demonstrate a molecular rescue mechanism or generalization to another protein. ESM features, robustness refits, and external-protein validation remain separate extensions.
