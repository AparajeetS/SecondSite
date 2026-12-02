"""Evaluate three frozen ESM score definitions without fitting or GPU inference.

This diagnostic was specified after the negative learned-ESM experiment. It is
exploratory, with no label-driven score weights, sign choices, or model selection.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import sys
from typing import Any

import numpy as np
import pandas as pd

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from secondsite.esm import build_pair_features
from secondsite.evaluation import (
    _bootstrap_deltas, _summarize, _validate_score_cache, analyze_subgroups,
    orient_pairs, rank_parent_results,
)


DEFINITIONS = {
    "esm_conditional": "esm_cond_b: target substitution log-odds with original damaging mutation retained",
    "esm_context_shift": "esm_cond_b - esm_wt_b: change in target substitution log-odds relative to WT context",
    "esm_interaction": "esm_interaction: mean context shift for both conditional directions",
}


def direct_score_definitions(features: pd.DataFrame) -> dict[str, np.ndarray]:
    """Pure frozen-score calculations; double-mutant labels are not inspected."""
    required = {"esm_cond_b", "esm_wt_b", "esm_interaction"}
    if not required.issubset(features):
        raise ValueError(f"Missing ESM fields: {sorted(required - set(features.columns))}")
    result = {
        "esm_conditional": features.esm_cond_b.to_numpy(dtype=float),
        "esm_context_shift": features.esm_cond_b.to_numpy(dtype=float) - features.esm_wt_b.to_numpy(dtype=float),
        "esm_interaction": features.esm_interaction.to_numpy(dtype=float),
    }
    if not all(np.isfinite(value).all() for value in result.values()):
        raise ValueError("Complete finite ESM scores are required; missing candidates must not change the evaluation pool.")
    return result


def evaluate_frozen_features(
    source_scores: pd.DataFrame,
    pair_features: pd.DataFrame,
    source_config: dict[str, Any],
    output_dir: Path | str,
    provenance: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Attach canonical cached features and evaluate the unchanged OOF pools."""
    original_methods = _validate_score_cache(source_scores, source_config)
    if not {"additive_singles", "universal_suppressor"}.issubset(original_methods):
        raise ValueError("Source cache must include additive and universal-suppressor comparators.")
    keys = ["mutation_a", "mutation_b"]
    if pair_features.duplicated(keys).any():
        raise ValueError("Canonical ESM features contain duplicate mutation pairs.")
    original_columns = list(source_scores.columns)
    features = orient_pairs(pair_features)
    if features.duplicated(keys).any():
        raise ValueError("ESM pair features must contain exactly one canonical row per unordered pair.")
    wanted = [*keys, "esm_cond_b", "esm_wt_b", "esm_interaction"]
    combined = source_scores.merge(features[wanted], on=keys, how="left", validate="one_to_one", sort=False)
    if not combined[original_columns].equals(source_scores.reset_index(drop=True)):
        raise ValueError("Feature joining changed the original test candidate pool or predictions.")
    destination = Path(output_dir)
    destination.mkdir(parents=True, exist_ok=True)
    config = {**source_config, "analysis": "direct_esm_diagnostics", "status": "post_primary_exploratory_direct_ESM_diagnostic",
              "created_utc": datetime.now(timezone.utc).isoformat(),
              "model_fits_performed": 0, "GPU_inference_performed": False,
              "direct_score_definitions": DEFINITIONS,
              "selection_policy": "All three specified scores reported; no best-of-many or primary-model replacement.",
              "score_input_labels": "No double-mutant labels; measured singles used only for the existing eligible pools and inherited comparator rankings.",
              "provenance": provenance or {}}
    (destination / "run_config.json").write_text(json.dumps(config, indent=2, allow_nan=False), encoding="utf-8")
    for method, score in direct_score_definitions(combined).items():
        combined[f"score_{method}"] = score
    complete = combined.drop(columns=["esm_cond_b", "esm_wt_b", "esm_interaction"])
    methods = _validate_score_cache(complete, config)
    rows, fold_rows, candidate_rows = [], [], []
    for fold, group in complete.groupby("fold", sort=True):
        for method in methods:
            prediction = group[f"score_{method}"].to_numpy()
            parent = rank_parent_results(group, prediction, method, int(fold))
            rows.append(parent)
            fold_rows.append({"fold": int(fold), "model": method, **_summarize(parent)})
            candidates = group[["mutation_a", "mutation_b", "site_a", "site_b", "single_a", "single_b", "double_fitness"]].copy()
            candidates["score"] = prediction
            candidates = candidates.sort_values(["mutation_a", "score", "mutation_b"], ascending=[True, False, True], kind="stable")
            candidates["rank"] = candidates.groupby("mutation_a", sort=False).cumcount() + 1
            candidates = candidates.loc[candidates["rank"] <= 10].copy()
            candidates["fold"], candidates["method"] = int(fold), method
            candidate_rows.append(candidates)
    if not rows:
        raise ValueError("No eligible candidates in source score cache.")
    per_parent = pd.concat(rows, ignore_index=True)
    seed = int(source_config.get("seed", 20261120))
    primary = "structure_added" if "structure_added" in methods else "sequence_chemistry"
    metrics = {
        "schema_version": 1, "analysis": "direct_esm_diagnostics", "status": config["status"],
        "config": {"seed": seed, "model_fits_performed": 0, "GPU_inference_performed": False,
                   "direct_score_definitions": DEFINITIONS},
        "protocol": {"scope": "unchanged within-protein OOF candidate pools from source benchmark",
                     "all_single_mutant_fitness_known_for_eligibility": True,
                     "direct_rankings_use_double_mutant_labels": False,
                     "exploratory_after_negative_learned_ESM_result": True,
                     "best_of_many_model_selection": False,
                     "interpretation": "Frozen sequence-model scores rank candidates; double_fitness is observed published binding, not predicted binding."},
        "dataset": {"test_candidate_count": len(complete), "eligible_parent_count": int(complete.mutation_a.nunique())},
        "models": {method: _summarize(group) for method, group in per_parent.groupby("model")},
        "selected_model": primary,
        "exploratory_models": [*DEFINITIONS],
        "candidate_score_file": "candidate_scores.csv.gz",
        "bootstrap_deltas": _bootstrap_deltas(per_parent, primary, seed) if primary in methods else {},
        "direct_score_bootstrap_deltas": {method: _bootstrap_deltas(per_parent, method, seed) for method in DEFINITIONS},
        "provenance": provenance or {},
    }
    complete.to_csv(destination / "candidate_scores.csv.gz", compression="gzip", index=False)
    per_parent.to_csv(destination / "per_parent.csv", index=False)
    pd.DataFrame(fold_rows).to_csv(destination / "fold_summary.csv", index=False)
    pd.concat(candidate_rows, ignore_index=True).to_csv(destination / "top_candidates.csv.gz", compression="gzip", index=False)
    (destination / "metrics.json").write_text(json.dumps(metrics, indent=2, allow_nan=False), encoding="utf-8")
    subgroup = analyze_subgroups(destination)
    subgroup["source_analysis"] = "direct_esm_diagnostics"
    (destination / "subgroups" / "both_single_harmful" / "metrics.json").write_text(
        json.dumps(subgroup, indent=2, allow_nan=False), encoding="utf-8")
    metrics["subgroup_summary"] = {"both_single_harmful": {method: subgroup["models"][method] for method in DEFINITIONS}}
    (destination / "metrics.json").write_text(json.dumps(metrics, indent=2, allow_nan=False), encoding="utf-8")
    return metrics


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-results", type=Path, default=Path("results/esm-150m"))
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/esm-direct"))
    args = parser.parse_args()
    if args.source_results.resolve() == args.output_dir.resolve():
        raise ValueError("Exploratory output directory must differ from the source benchmark.")
    paths = [args.source_results / name for name in ("candidate_scores.csv.gz", "metrics.json", "run_config.json")]
    before = {path.name: _sha256(path) for path in paths}
    scores = pd.read_csv(paths[0], float_precision="round_trip")
    config = json.loads(paths[2].read_text(encoding="utf-8"))
    # Only mutation identity/site fields reach the ESM feature builder.
    features = build_pair_features(scores[["mutation_a", "mutation_b", "site_a", "site_b"]], args.data_dir)
    active = json.loads((args.data_dir / "esm" / "active.json").read_text(encoding="utf-8"))
    metadata_path = args.data_dir / "esm" / active["cache_key"] / "metadata.json"
    manifest = json.loads(metadata_path.read_text(encoding="utf-8"))
    if not manifest.get("all_backgrounds_complete") or not features.esm_complete.all():
        raise ValueError("The full original candidate pool requires a complete frozen ESM cache.")
    provenance = {"source_results": str(args.source_results), "source_sha256": before,
                  "ESM_model": active["model_name"], "ESM_cache_metadata_sha256": _sha256(metadata_path),
                  "ESM_inference_uses_DMS_labels": manifest.get("uses_dms_labels"),
                  "source_primary_files_unchanged": True}
    metrics = evaluate_frozen_features(scores, features, config, args.output_dir, provenance)
    after = {path.name: _sha256(path) for path in paths}
    if before != after:
        raise RuntimeError("Source benchmark files changed during diagnostic evaluation.")
    print(json.dumps({"output_dir": str(args.output_dir), "test_candidate_count": len(scores),
                      "primary_file_hashes_unchanged": before == after,
                      "diagnostics": {method: {"primary_pool": metrics["models"][method],
                                               "both_single_harmful": metrics["subgroup_summary"]["both_single_harmful"][method]}
                                      for method in DEFINITIONS}}, indent=2))


if __name__ == "__main__":
    main()
