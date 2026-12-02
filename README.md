# SecondSite

[![CI](https://github.com/AparajeetS/SecondSite/actions/workflows/ci.yml/badge.svg)](https://github.com/AparajeetS/SecondSite/actions/workflows/ci.yml)

**Can a second mutation compensate for the first?** SecondSite is a reproducible research prototype for ranking compensatory mutations while retaining a damaging substitution. It tests predictions against published GB1 binding measurements and provides an offline structural result explorer.

**Live Interactive Explorers (GitHub Pages):** [ESM-2-150M + AlphaFold Explorer](https://aparajeets.github.io/SecondSite/results/esm-150m/report.html) · [Both-Harmful Subgroup](https://aparajeets.github.io/SecondSite/results/esm-150m/subgroups/both_single_harmful/report.html) · [Direct Sequence-Score Diagnostic](https://aparajeets.github.io/SecondSite/results/esm-direct/report.html)

## Current finding

The five-fold held-out-site experiment evaluated **351 impaired parents** using 520,316 quality-filtered measured double mutants. AlphaFold geometry and a simple single-effect baseline both reached **48.1% top-five recovery**; a train-only universal-suppressor baseline reached **49.0%**. The permitted candidate pools contain a measured rescue for **51.0%** of parents. This experiment does **not establish a geometry benefit**.

Recovery here means a double mutant reaches at least 50% of WT binding while its retained single mutation is at most 25%. This is a declared threshold in one binding assay, not proof of restoration of every biological function.

The completed exploratory **ESM-2-150M** extension also reached **169/351 (48.1%)** top-five recovery, matching the same-environment additive baseline. Its 1,045 single-mutant contexts plus WT were scored in **155 seconds on a Tesla T4**; the complete private Kaggle run took about seven minutes. Adding these language-model covariates did not improve the primary ranking endpoint.

The prespecified exploratory **both-single-harmful** restriction is much harder: 10 unique rescuing pairs remain in the evaluated fold pools, supporting 11 rescuable parent backgrounds out of 351. Every method in both the CPU and learned-ESM comparisons has zero top-five hits in this subgroup. These negative results remain visible.

The assay's fitness percentages are **WT-relative binding-selection enrichment**, not a direct measurement of affinity or occupancy. They provide an operational functional readout for this experiment.

Open the [ESM comparison and structural explorer](results/esm-150m/report.html), the [harder compensation test](results/esm-150m/subgroups/both_single_harmful/report.html), or the [original CPU results](results/primary_with_scores/RESULTS.md). [Execution notes](docs/EXECUTION_LOG.md) explain the exploratory stages and incomplete environment provenance. Source code, notebooks, protocol, and tests accompany the results.

A subsequent **direct sequence-score diagnostic** recovered one published compensatory pair, **G9L + L12G**, in both parent orientations within the both-harmful pool. Its singles have enrichment 0.196 and 0.179; the double reaches 0.529. The symmetric interaction score ranks it first of 251 and second of 254 candidates in the two pools. This is one retrospective case, identified in an explicitly post-primary exploration. Across the broader task, all three direct ESM rankings perform much worse than the single-effect baseline. See the [direct-score explorer](results/esm-direct/report.html), its [strict subgroup](results/esm-direct/subgroups/both_single_harmful/report.html), and the [case figure](results/esm-direct/figures/conditional_rescue_case.png).

## Quick start

```bash
python -m pip install -e ".[test]"
python -m secondsite prepare
python -m secondsite benchmark --results results/primary --iterations 200
python -m secondsite report --results results/primary
python -m pytest -q
```

Open `results/primary/report.html` in a browser. The report is offline and lets you inspect a held-out damaged parent, ranked compensators, the AlphaFold C-alpha trace, and the associated published measurements. Rankings and observed outcomes are kept visibly distinct.

`python -m secondsite prepare` downloads the approximately 24 MB source workbook. Processed data are cached locally. The small, hash-verified AlphaFold reference is bundled, so no folding run is necessary.

The small source archive contains code and documentation. The separate research archive includes the inspected reports, all candidate-score tables, and the complete ESM numerical cache. Large reproducible caches are ignored by Git. To regenerate the extra diagnostics after the ESM comparison, run `python -m scripts.evaluate_sequence_scores` followed by `python -m scripts.make_case_study` from the repository root. The script's help lists its source-results and data options.

## What is controlled

- All measured single-mutant effects remain available, including effects at held-out positions. This is not a zero-shot task.
- Each fold excludes training doubles involving either held-out position, in either orientation.
- The original damaging mutation is retained, and compensators must change a different residue.
- Models share the same experimentally assayed candidate pools and all eligible damaged parents remain in the primary denominator.
- Fixed configurations are written before fitting. Paired uncertainty clusters damaged variants by their residue position.
- Negative results and strong additive/global suppressor baselines remain in the report.

See [the analysis protocol](docs/PROTOCOL.md) and [prior work](docs/PRIOR_WORK.md). The original primary result is retained even when exploratory extensions are run.

## Kaggle and optional protein language model

`notebooks/secondsite-kaggle.ipynb` reproduces the CPU comparison and optionally extracts ESM-2 conditional sequence scores. Upload `secondsite-source.zip` as a private notebook input, enable Internet, and run the notebook. The CPU stage works without an accelerator. GPU inference is an explicit notebook toggle; the default model has 150 million parameters, with a cumulative inference time cap and resumable per-background caches.

```bash
python -m pip install -e '.[protein_lm]'
python -m secondsite esm --max-hours 6
python -m secondsite benchmark --with-esm --results results/esm-150m --iterations 200
```

The ESM comparison requires complete feature coverage; a partial pilot cache cannot silently remove candidates. Masking preserves the original mutation. Language-model scores are covariates, not experimental evidence of functional rescue. These experiments are exploratory additions to the original geometry comparison.

## Scope and provenance

The GB1 domain contains 55 residues, using original assay positions 2–56. The bundled ProteinGym AlphaFold model matches this sequence exactly at chain A residues 228–282. All geometry is computed on the isolated assay domain. Exposure is a neighboring-C-alpha proxy, not solvent-accessible surface area.

Data: Olson, Wu and Sun, *Current Biology* (2014), [DOI](https://doi.org/10.1016/j.cub.2014.09.072), via the [documented MAVE-NN workbook](https://mavenn.readthedocs.io/en/latest/datasets/dataset_gb1.html). Structure: [ProteinGym](https://github.com/OATML-Markslab/ProteinGym). Checksums, exact mapping, available software-version records, folds, and individual results accompany the runs. Full Kaggle package versions were not captured; see [execution notes](docs/EXECUTION_LOG.md) and [source attribution](docs/DATA_SOURCES.md).

This project performs retrospective computational evaluation. It does not claim new wet-lab validation, a clinical intervention, the first rescue predictor, or demonstrated generalization to another protein.
