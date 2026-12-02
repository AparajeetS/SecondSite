# SecondSite: initial retrospective results

This is a within-GB1, whole-site-held-out benchmark on published binding data. All measured single-mutant effects remain available. No new experiments or Kaggle GPU runs were performed in the CPU analysis.

| Method | Hit@1 | Hit@5 | Hit@10 |
|---|---:|---:|---:|
| Random ranking | 1.1% | 4.6% | 7.7% |
| Additive singles | 46.2% | 48.1% | 49.0% |
| Global epistasis | 46.2% | 48.1% | 49.0% |
| Universal suppressor | 46.2% | 49.0% | 49.0% |
| Sequence + chemistry | 42.5% | 48.1% | 49.0% |
| + AlphaFold geometry | 43.6% | 48.1% | 49.0% |

Eligible damaged parents: 351. Any-rescue ceiling in evaluated candidate pools: 51.0%.

Geometry minus sequence/chemistry: +0.0 percentage points; site-bootstrap 95% interval [+0.0, +0.0].

Damage means <=25% WT single-mutant binding. Rescue means >=50% WT double-mutant binding, with original damage retained. All methods use the same eligible measured candidates. Confidence intervals cluster parents by their damaged residue and condition on fitted models.

These results do not demonstrate a molecular rescue mechanism or generalization to another protein. ESM features, robustness refits, and external-protein validation remain separate extensions.
