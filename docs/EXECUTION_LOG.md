# Execution log

## Initial CPU experiment

The initial protocol was written on 20 November 2026 before final CPU model results were inspected. Data viability was confirmed, exact AlphaFold-to-assay mapping was checked, and the fixed 200-iteration models were evaluated on five whole-position folds.

The geometry model's hit@5 was 169/351 (48.15%), equal to additive singles. The train-only universal-suppressor comparator reached 172/351 (49.00%). The evaluated candidate-pool ceiling was 179/351 (51.00%). There was no primary geometry advantage.

## 23 November 2026 continuation

- Added full out-of-fold candidate score caching so restrictions can be re-ranked without changing or refitting models.
- Re-ran the fixed configuration. Original primary metrics reproduced within 1e-12 numeric tolerance. Raw-vs-CSV float parsing accounted for last-bit differences; the loader now requests round-trip float parsing.
- Evaluated the prespecified both-single-harmful subgroup without refitting. Candidate pools contained 10 rescuing unordered pairs and 11 rescuable damaged backgrounds; all initial CPU methods had zero top-five hits.
- Added complete-cache guards for optional ESM inference and tests for mask indexing, retained mutation, conditional-score arithmetic, interrupted resume, and model-revision compatibility.
- Checked the offline result explorer in Chrome, including changing the damaged parent and inspecting structural highlights.
- Submitted a **private** Kaggle job for ESM-2-150M covariates. The run has a three-hour total runtime limit and a two-hour cumulative inference cap. This is an exploratory extension prompted by the original results. Submission is not completion or a positive finding.

## Completed Kaggle extension on 23 November 2026

The private version 1 run completed successfully in 415.1 seconds according to Kaggle's run page. Its API status continued reporting `QUEUED` after completion, so no duplicate run was submitted. The requested accelerator was L4, but the actual environment exposed two Tesla T4 GPUs; inference used device 0. Full conditional scoring completed all 1,045 backgrounds plus WT in 155.24 seconds. These are elapsed times, not an assertion about Kaggle quota billing.

Downloaded cache SHA256: `502d65a2d16bf8239905eea28891408157eedf5e106d24069323423e2d7741c0`. Downloaded results SHA256: `41335f92e3965953ca42ff0a3ae16973168de94bfff471f151a6d6f1836c0341`. Submitted source snapshot SHA256: `7e798424e007a06bf9c4c22a1d250c566aebf1978dc5aad360e814e866f34ebf`. The source snapshot, downloaded run log, and run manifest are retained under `kaggle/`.

An independent cache audit checked every 55-by-20 probability array. WT has no missing entries. Every mutant background has exactly its own intentionally excluded site's 20 entries missing, and all other entries are finite. Features cover all 535,917 source pairs; evaluation quality filtering retains 520,316. All methods share the same 286,686 oriented held-out candidates and 351 parents.

The learned ESM model has hit@1/5/10 counts of 162/169/172 out of 351, matching the counts from additive singles. Their hit@5 and hit@10 success sets are identical. At hit@1, ESM gains one parent and loses one. The universal-suppressor baseline has 172 top-five successes. All learned-ESM comparison methods have zero top-five successes in the both-single-harmful subgroup. No functional prediction advantage is demonstrated.

The local CPU and Kaggle learned geometry predictions are not exact reproductions. Candidate identities, folds, counts, and single effects agree; measured double effects differ by at most 8.9e-16. The Kaggle geometry hit@1 is 149/351, versus 153/351 locally; hit@5 remains 169/351 in both. Environment sensitivity is plausible but not isolated. Local scikit-learn is 1.9.1 and pandas is 3.0.1; Kaggle pandas is 2.3.3. Full Kaggle package versions were not recorded. The original CPU primary directory is preserved, and ESM is compared against baselines fitted within its own Kaggle run.

The ESM manifest reports `model_commit: null`. Frozen numerical caches and their checksums support reproducing downstream analyses, but the exact upstream weight revision was not captured. Future inference should pin and record a model revision and complete software environment. The completed run is an exploratory extension, not a replacement primary experiment.

After inspecting the negative learned-ESM comparison, three direct sequence-score diagnostics were specified: candidate masked log odds conditional on the retained lesion, its change relative to the WT context, and the symmetric context interaction. These use the existing frozen cache, require no new model fit or GPU inference, and are explicitly post-primary exploratory analyses. Their candidate pools and rescue thresholds remain unchanged. They must not be presented as prospectively selected winning models.

The completed direct diagnostics have full-pool hit@5 counts of 0/351 (conditional), 8/351 (context shift), and 14/351 (symmetric interaction), all well below additive singles at 169/351. In the both-harmful pool, context shift and interaction each retrieve two parent cases from the **same one unordered pair, G9L + L12G**. Its measured single enrichments are 0.196 and 0.179; its double enrichment is 0.5287900834. Context shift ranks the partner second in both directions; interaction ranks it first of 251 for G9L and second of 254 for L12G. There are no score ties at those ranks. This is retrospective retrieval of one of the ten measured rescuing pairs in the restricted pool, not two independent biological discoveries or evidence of general predictive superiority.

The pair has 6,682 input and 6,108 selected counts. Its approximate count-only 95% lower enrichment bound is 0.510733, excluding biological-replicate and single-effect uncertainty. Its reference C-alpha separation is 4.86 angstroms, with pLDDT 68.37 and 66.35 at the two residues. Geometry supplies context; these moderate-confidence reference coordinates do not demonstrate a molecular rescue mechanism. `scripts/make_case_study.py` renders the sole retrieved unordered pair and saves the selection rule and numerical evidence. An independent audit verified score orientation, unchanged source hashes/pools, and label-independent direct-score arithmetic.

## Remaining work before strong scientific claims

Run the robustness refits in the protocol if claiming general advantage. Evaluate geometry ablations and independent proteins before claims of broad functional rescue. Keep all negative results, measured-single information assumptions, and candidate-pool restrictions visible. The current deliverable is a bounded retrospective benchmark and result explorer.
