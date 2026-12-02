# Prior work and claim boundaries

Literature scope checked **20 November 2026 (IST)**. This is a focused positioning note, not an exhaustive systematic review. The proposed contribution is a useful **fixed-lesion, held-out second-site rescue benchmark and tool**, with a controlled test of structure-derived features. Neither second-site rescue nor computational rescue prediction is new.

## Experimental foundation: GB1

**Olson, C. A., Wu, N. C., and Sun, R. (2014).** *A comprehensive biophysical description of pairwise epistasis throughout an entire protein domain.* Current Biology 24, 2643-2651. [DOI: 10.1016/j.cub.2014.09.072](https://doi.org/10.1016/j.cub.2014.09.072); [primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC4254498/).

The experimental study quantified single and nearly all double substitutions in the GB1 IgG-binding domain. It established that secondary changes can compensate deleterious substitutions and examined folding/stability contributions. SecondSite reuses those published measurements; it does not discover or newly validate those experimental rescues. The assay is a binding phenotype, not a general clinical or organismal-function endpoint.

**Azbukina, N., Zharikova, A., and Ramensky, V. (2022).** *Intragenic compensation through the lens of deep mutational scanning.* Biophysical Reviews 14, 1161-1182. [DOI: 10.1007/s12551-022-01005-w](https://doi.org/10.1007/s12551-022-01005-w); [full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC9636336/).

This review and comparative reanalysis examined published single/double-mutant datasets, including GB1, and used explicit compensation definitions. Positive epistasis is broader than functional recovery. Its dataset completeness and definition caveats motivate SecondSite's fixed recovery thresholds, coverage reporting, and distinction between all-parent success and success conditional on an assayed rescue being available. Our thresholds are project choices, not a reproduction of that paper's score convention.

## Direct computational rescue prior art

**Soylemez, O., and Cordero, P. (2022).** *Protein language model rescue mutations highlight variant effects and structure in clinically relevant genes.* NeurIPS 2022 Workshop on Learning Meaningful Representations of Life; [arXiv:2211.10000](https://arxiv.org/abs/2211.10000).

The authors searched for putative compensatory changes on pathogenic-variant backgrounds using protein language models. This directly precedes a claim of using a language model to propose second-site rescue. A favorable sequence-model prediction is a candidate hypothesis; it does not itself demonstrate restored experimental function. SecondSite must not present language-model-assisted rescue search as its invention.

**Klos, W., Bender, S., and Kades, L. (2026).** *Protein Counterfactuals via Diffusion-Guided Latent Optimization.* Gen2 Workshop at ICLR 2026; [arXiv:2603.10811](https://arxiv.org/abs/2603.10811); [MCCOP repository](https://github.com/weroks/mccop).

MCCOP seeks sparse, plausible edits that change a learned property predictor's output using a sequence/structure latent representation and a diffusion prior. Its reported tasks include GFP fluorescence rescue, stability enhancement, and E3 ligase activity recovery. This is direct prior art for protein recourse and rescue-oriented optimization. SecondSite does not claim to invent counterfactual protein design. Its proposed emphasis is retaining a specified damaging substitution and scoring ranked second-site recommendations against experimentally measured, withheld double mutants. That narrower distinction needs an actual implementation and evaluation; it is not a verified priority claim.

## Global epistasis and general suppressors

**Otwinowski, J., McCandlish, D. M., and Plotkin, J. B. (2018).** *Inferring the shape of global epistasis.* PNAS 115, E7550-E7558. [DOI: 10.1073/pnas.1804015115](https://doi.org/10.1073/pnas.1804015115); [full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC6094095/).

A nonlinear mapping from an additive underlying trait can produce substantial epistasis in an observed phenotype. Thus a successful shallow nonlinear predictor, or a double mutant outperforming a simple product of single effects, does not prove a new residue-residue mechanism. GB1 is one of the studied experimental systems.

**Otwinowski, J. (2018).** *Biophysical Inference of Epistasis and the Effects of Mutations on Protein Stability and Function.* Molecular Biology and Evolution 35, 2345-2354. [DOI: 10.1093/molbev/msy141](https://doi.org/10.1093/molbev/msy141).

This work fitted a folding/binding thermodynamic model to GB1 data and explained binding epistasis despite additive sequence-energy assumptions. A measured binding change need not isolate fold stability from binding-interface effects. Structural illustrations in SecondSite are descriptive unless tested by an independent mechanistic experiment.

Universal suppressors and generally favorable single substitutions can help many impaired backgrounds. Consequently SecondSite includes both a best-single/additivity baseline and a training-only universal-suppressor baseline. Beating random selection alone is insufficient evidence of background-specific compensation.

## What this project may claim after evaluation

- An open, reproducible retrospective ranking task: retain a damaging GB1 substitution and recommend a different-site change from an explicitly defined assayed pool.
- Whole-site-held-out evaluation with all single-mutant measurements explicitly available, strong data-using baselines, and a matched geometry ablation.
- Quantified recovery of a stated fraction of WT **published binding fitness**, if supported by the withheld observations.
- A practical small-compute tool and documented successes, failures, and coverage limits.

It may not claim first discovery of rescue mutations, a first computational rescue method, zero-shot prediction when it uses measured singles/doubles, transfer to unseen proteins, new wet-lab validation, disease cures, or biological restoration inferred only from sequence likelihood, structural similarity, pLDDT, or favorable model outputs. If an experimental PDB structure substitutes for AlphaFold, call the result structure-aware and identify that source; do not advertise it as an AlphaFold-specific gain.

## Data-mapping caution

ProteinGym has a documented [issue about inconsistent GB1 region/MSA alignment across datasets](https://github.com/OATML-Markslab/ProteinGym/issues/44). Keep the original 55-residue construct and original-site-2-to-56 mapping explicit, validate the reference sequence, and record any conversion to full-length coordinates. A sequence number printed in a diagram is not sufficient proof of correct structural mapping.
