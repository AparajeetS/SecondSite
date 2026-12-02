# SecondSite: retrospective rescue-ranking protocol

Protocol date: **20 November 2026, Asia/Calcutta (IST)**. This document specifies the primary analysis before inspection of final held-out results. It is a local, preregistration-style analysis plan, not an externally registered or prospective experiment. Any later change must be dated and described as a deviation; it must not silently replace this plan.

## Question and scope

Can a small predictor rank second-site substitutions that recover the published GB1 IgG-binding phenotype while retaining an impaired first substitution? Does adding structure-derived geometry improve ranking beyond measured single-mutant effects and shallow sequence/chemistry features?

The endpoint is **published experimental binding data**, used retrospectively. The project does not perform new wet-lab validation. It does not establish restoration of every biological function, treatment of disease, transfer to unseen proteins, or a causal structural mechanism. The initial mutation is always retained; direct reversion and a second change at the same site are excluded.

## Data and coordinates

Use the single- and double-substitution data from [Olson, Wu and Sun (2014)](https://doi.org/10.1016/j.cub.2014.09.072). Retain source URLs, checksums, source column names, and all filtering counts in the execution record. Use the source's WT-relative binding fitness, with WT equal to 1; do not mix it with a log-transformed ProteinGym score without an explicit conversion.

The modeled reference contains **55 residues corresponding to original GB1 sites 2 through 56**. Original site `r` maps to zero-based local index `r - 2`, or one-based local position `r - 1`. Validate every wild-type residue against the declared reference. Do not interpret these domain coordinates as the full-length protein's coordinates.

Primary quality filter: the input-library count for each variant used as an endpoint is at least **20**. Require finite fitness and a valid sequence/mutation mapping. Both constituent single mutants must have eligible, finite measured effects. Do not filter on a minimum output count: zero/low output is potentially part of the impaired phenotype. Report duplicate/replicate handling and censoring/floor conventions from the actual source; never fabricate an unavailable raw count.

The evaluation is a **closed, experimentally assayed candidate pool**. A candidate is included if its different-site double mutant and required singles pass the coverage/mapping filters, regardless of whether it is a rescue. Pool membership cannot depend on its fitness value. Predictions for unmeasured variants, if shown later, are explicitly unvalidated candidates and are outside these metrics.

## Labels and eligible parents

Write `F(a)` for the measured WT-relative fitness of single substitution `a`, and `F(ab)` for its double mutant with a different-site substitution `b`.

- Primary impaired parent: `F(a) <= 0.25`.
- Primary rescue: `F(ab) >= 0.50`.
- Every eligible impaired parent with at least one assayed candidate is included, including parents with **no** rescuing candidate.
- Report how many parents have fewer than five candidates; evaluate their available `min(5, N)` candidates and identify them separately.

This definition measures recovery to a declared fraction of WT in this assay. A small gain over an impaired parent, a favorable model score, higher pLDDT, or positive epistasis alone is insufficient. It does not require that `b` be harmful by itself. An exploratory, stricter subset requires **both** `F(a) <= 0.25` and `F(b) <= 0.25`; report that subset separately without changing the primary endpoint.

## Fixed information budget and split

**Measured single-mutant effects are known at all 55 sites**, including held-out sites. Therefore this is not a zero-shot, single-label-free, or unseen-protein task. These same single-mutant measurements are available to all relevant baselines.

Create one five-fold split of whole original sites, with seed **20261120**. Store the explicit site-to-fold table. For each fold:

1. Train on double mutants whose **both sites are outside** the held-out fold. If orientation is duplicated for training, do so only after applying this exclusion.
2. Test impaired parents whose focal site is held out, using candidates whose second site is outside that fold.
3. Exclude doubles with both sites held out from that fold's evaluation. Each eligible tested pair has one held-out focal site.
4. No double-mutant training row may contain a held-out site in either mutation column. A row cannot leak back into training by reversing the parent/candidate orientation.

No held-out double fitness, rescue label, per-test-site rescue frequency, or test-derived feature enters training, preprocessing, feature selection, calibration, candidate ranking, or tie-breaking. Structural features come from a WT reference independent of double-mutant labels. Report the test pool sizes per parent and the numbers of parents and independent focal sites per fold.

## Comparators and fixed models

Compare all methods on exactly the same per-parent pools:

1. **Random:** seed-controlled uniform ranking without replacement; state whether the reported comparator is an exact expected hit rate or a seeded realization.
2. **Best single / additivity:** rank `b` by measured `F(b)`; multiplicative/additive-log fitness predictions give the same ordering for a fixed `a`. This is a strong, data-using comparator.
3. **Universal suppressor:** a candidate's mean log-fitness residual over additive single effects across **training** pairs only, shrunk toward zero with 50 pseudo-observations. Add this candidate-only residual to the additive score; missing candidates get residual zero. Never use test-parent outcomes to build this score. This is a background-independent comparator, not a learned mechanism.
4. **Chemistry + sequence shallow regressor:** constituent measured single effects, fixed amino-acid chemistry descriptors, and sequence-position/separation features, with no geometry.
5. **The same regressor + geometry:** append reference-structure geometry/exposure/contact features without changing the model hyperparameters, data split, or single-effect information.

All feature names, transformations, model hyperparameters, software versions, and tie-breaking rules must be written into the run configuration **before fitting or inspecting final fold predictions**. Hyperparameters are fixed across folds and across the two shallow regressors. Do not tune on any held-out fold, select a model after viewing test performance, or replace a failed geometry result with the strongest unplanned variant. Document any additional language-model feature or alternative learner as a separate exploratory extension.

When regressing a log-transformed fitness, record the exact positive floor and transform in the run configuration. Outcome clipping/floors affect training only as declared; evaluate rescue against the original eligible experimental fitness values.

## Structure provenance and feasibility

Prefer an existing AlphaFold model with verified reference mapping. Record accession, model version, download URL, chain/fragment coverage, and coordinate alignment. Do not call experimental B-factors pLDDT. Neither pLDDT nor geometric proximity is an experimental rescue endpoint.

If an AlphaFold structure cannot be obtained or mapped reliably, an experimental PDB structure may be used as a **clearly labeled fallback**. Record its ID, chain, experimental origin, sequence differences, and missing residues. Results from that run support a geometry-aware method, not an AlphaFold-specific contribution. If geometry is unavailable for a site, apply a fixed missingness rule and compare all methods on a common declared pool; do not remove examples because their outcomes are inconvenient.

The first complete CPU analysis is sufficient to test the main hypothesis. GPU use, if added, is capped at the available 30-hour budget and is not a reason to omit the simpler baselines. Pipeline correctness and coverage must be checked before a long run.

## Primary estimand and uncertainty

For each eligible parent, `hit@5` is 1 if at least one of its top `min(5, N)` candidates meets the rescue threshold, and 0 otherwise. The primary estimate is the mean across parents after combining their out-of-fold predictions. Also report hit@1, eligible parents/sites, candidate counts, selected-candidate measured fitness, and recovery relative to the impaired parent as descriptive secondary outcomes.

Report the **oracle ceiling**: the fraction of all eligible impaired parents with at least one rescuing candidate anywhere in their permitted assayed pool. Also report, separately, success conditional on that rescue being available. The conditional statistic must not replace the primary all-parent denominator. The ceiling measures this filtered pool, not biological impossibility of rescue.

Compare geometry with each baseline using paired per-parent differences and a **paired focal-site cluster bootstrap**: resample focal sites, carrying all of their parents and all methods together. Use 1,000 resamples, fixed seed 20261120, and report the 2.5th/97.5th percentiles and number of independent sites. Do not treat every double mutant as an independent experimental replicate. These intervals condition on fitted models and do not include refitting, all experimental, or source-selection uncertainty. Bootstrap comparisons are descriptive; no multiplicity-adjusted confirmatory significance is claimed.

## Prespecified sensitivity analyses

The initial delivery runs the full primary model comparison and a data-availability sensitivity grid. A subsequent robustness campaign, required before a strong publication claim, repeats model fitting over the full grid:

- impaired-parent threshold: `0.10`, `0.25`;
- rescue threshold: `0.50`, `0.80`;
- minimum input count: `10`, `20`, `50`.

Keep the site assignment, feature schema, hyperparameters, and ranking rules fixed. Rebuild eligible pools and train-only universal-suppressor summaries under the applicable filters. Refit trained models where the quality-filtered training data changes. Present every feasible grid cell, with empty/small cells marked, rather than highlighting only favorable thresholds. The primary cell remains `(0.25, 0.50, 20)`.

## Interpretation and publication

The main outcome is whether geometry adds useful held-out ranking information to a strong single-effect-aware baseline. It is a valid finding if it does not. A predictive improvement does not identify its molecular mechanism: nonlinear folding/binding relationships and general suppressors can create apparent epistasis without a specific physical contact.

Publish the split manifest, configuration, checksums, exclusions, per-parent candidate denominators, out-of-fold predictions, and aggregate tables needed to reproduce the analysis. Examples for a post/demo must come from held-out predictions and show both successes and failures, with the original damaging substitution visibly retained. State the selection rule for examples. Keep measured retrospective rescues separate from model-proposed unmeasured variants. Any claim that new experiments restored function requires new experimental evidence.
