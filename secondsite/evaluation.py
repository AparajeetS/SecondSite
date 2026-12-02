"""Leakage-controlled, within-protein second-site rescue benchmarks.

All single-mutant measurements are assumed available to every method. Double
mutant outcomes are training targets and evaluation labels, never input features.
The default 120 boosting iterations are the exploratory CPU configuration; pass
``max_iter=200`` for the separately specified final configuration.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.isotonic import IsotonicRegression
from threadpoolctl import threadpool_limits


DAMAGE_THRESHOLD = 0.25
RESCUE_THRESHOLD = 0.5
MIN_INPUT_COUNT = 20
FITNESS_FLOOR = 1e-4
REQUIRED = (
    "mutation_a", "mutation_b", "site_a", "site_b", "wt_a", "mut_a",
    "wt_b", "mut_b", "single_a", "single_b", "double_fitness",
    "input_count", "selected_count",
)
STRUCTURE_FIELDS = (
    "distance_A", "contact", "graph_distance", "degree_a", "degree_b",
    "exposure_a", "exposure_b", "plddt_a", "plddt_b",
)
ESM_FIELDS = ("esm_cond_a", "esm_cond_b", "esm_wt_a", "esm_wt_b", "esm_interaction")
# Fixed, interpretable residue properties: Kyte-Doolittle hydropathy, nominal
# side-chain charge, and approximate residue volume. These are not learned.
AA = {
    "A": (1.8, 0, 88.6), "R": (-4.5, 1, 173.4), "N": (-3.5, 0, 114.1),
    "D": (-3.5, -1, 111.1), "C": (2.5, 0, 108.5), "Q": (-3.5, 0, 143.8),
    "E": (-3.5, -1, 138.4), "G": (-0.4, 0, 60.1), "H": (-3.2, 0, 153.2),
    "I": (4.5, 0, 166.7), "L": (3.8, 0, 166.7), "K": (-3.9, 1, 168.6),
    "M": (1.9, 0, 162.9), "F": (2.8, 0, 189.9), "P": (-1.6, 0, 112.7),
    "S": (-0.8, 0, 89.0), "T": (-0.7, 0, 116.1), "W": (-0.9, 0, 227.8),
    "Y": (-1.3, 0, 193.6), "V": (4.2, 0, 140.0),
}


def _swap_sides(frame: pd.DataFrame) -> pd.DataFrame:
    result = frame.copy()
    for base in ("mutation", "site", "wt", "mut", "single", "degree", "exposure", "plddt", "esm_cond", "esm_wt"):
        left, right = f"{base}_a", f"{base}_b"
        if left in frame and right in frame:
            result[left] = frame[right].to_numpy()
            result[right] = frame[left].to_numpy()
    return result


def _canonicalize_sides(frame: pd.DataFrame) -> pd.DataFrame:
    reverse = frame.site_a > frame.site_b
    if reverse.any():
        swapped = _swap_sides(frame.loc[reverse])
        for column in frame.columns:
            # Assign each column independently to preserve numeric dtypes in
            # pandas 3; a mixed object matrix cannot safely update integers.
            frame.loc[reverse, column] = swapped[column].to_numpy()
    return frame


def prepare_pairs(pairs: pd.DataFrame) -> pd.DataFrame:
    """Validate WT-relative inputs, quality-filter, and canonicalize pairs.

    Duplicate unordered mutation pairs are rejected, including reversed copies.
    Repeated biological measurements require explicit upstream aggregation.
    """
    missing = sorted(set(REQUIRED) - set(pairs.columns))
    if missing:
        raise ValueError(f"Missing required pair columns: {missing}")
    frame = pairs.loc[:, REQUIRED].copy()
    numeric = ("site_a", "site_b", "single_a", "single_b", "double_fitness", "input_count", "selected_count")
    for name in numeric:
        frame[name] = pd.to_numeric(frame[name], errors="coerce")
    frame = frame.loc[np.isfinite(frame[list(numeric)]).all(axis=1)].copy()
    if (frame[["single_a", "single_b", "double_fitness", "input_count", "selected_count"]] < 0).any().any():
        raise ValueError("Fitness must be nonnegative WT-relative ratios; counts must be nonnegative.")
    for side in ("a", "b"):
        site = frame[f"site_{side}"]
        if (site != np.floor(site)).any():
            raise ValueError("Residue sites must be integers.")
        frame[f"site_{side}"] = site.astype(int)
        for col in (f"mutation_{side}", f"wt_{side}", f"mut_{side}"):
            frame[col] = frame[col].astype(str)
        if not frame[f"wt_{side}"].isin(AA).all() or not frame[f"mut_{side}"].isin(AA).all():
            raise ValueError("Only the twenty standard amino-acid substitutions are supported.")
        expected = frame[f"wt_{side}"] + frame[f"site_{side}"].astype(str) + frame[f"mut_{side}"]
        if not expected.equals(frame[f"mutation_{side}"]):
            raise ValueError(f"mutation_{side} disagrees with residue/site columns.")
    if (frame.site_a == frame.site_b).any():
        raise ValueError("Second-site candidates must retain the parent mutation at a distinct site.")
    frame = _canonicalize_sides(frame)
    if frame.duplicated(["mutation_a", "mutation_b"]).any():
        raise ValueError("Duplicate unordered mutation pairs (including reversed copies) are not allowed.")
    # A single-mutant measurement must not depend on its pair partner.
    singles = pd.concat([
        frame[["mutation_a", "single_a"]].rename(columns={"mutation_a": "mutation", "single_a": "fitness"}),
        frame[["mutation_b", "single_b"]].rename(columns={"mutation_b": "mutation", "single_b": "fitness"}),
    ], ignore_index=True)
    spans = singles.groupby("mutation").fitness.agg(["min", "max"])
    if ((spans["max"] - spans["min"]) > 1e-6 * np.maximum(1, spans["max"].abs())).any():
        raise ValueError("Inconsistent single-mutant fitness across pair partners.")
    frame = frame.loc[frame.input_count >= MIN_INPUT_COUNT].reset_index(drop=True)
    if frame.empty:
        raise ValueError("No finite pairs pass input_count >= 20.")
    return frame


def _attach_structure(pairs: pd.DataFrame, features: pd.DataFrame | None) -> tuple[pd.DataFrame, list[str]]:
    if features is None:
        return pairs, []
    if not {"site_a", "site_b"}.issubset(features.columns):
        raise ValueError("Structural features require site_a and site_b.")
    columns = [name for name in STRUCTURE_FIELDS if name in features]
    for base in ("degree", "exposure", "plddt"):
        if not {f"{base}_a", f"{base}_b"}.issubset(columns):
            columns = [c for c in columns if c not in {f"{base}_a", f"{base}_b"}]
    if not columns:
        return pairs, []
    sf = features[["site_a", "site_b", *columns]].copy()
    for name in sf:
        sf[name] = pd.to_numeric(sf[name], errors="coerce")
    sf = sf.dropna(subset=["site_a", "site_b"])
    sf = _canonicalize_sides(sf)
    # Full symmetric tables are accepted if the duplicated measurements agree.
    duplicated = sf.duplicated(["site_a", "site_b"], keep=False)
    if duplicated.any():
        for _, group in sf.loc[duplicated].groupby(["site_a", "site_b"]):
            if not np.allclose(group[columns].to_numpy(), group[columns].iloc[0].to_numpy(), equal_nan=True):
                raise ValueError("Conflicting structural features for the same unordered site pair.")
        sf = sf.drop_duplicates(["site_a", "site_b"])
    sf[columns] = sf[columns].replace([np.inf, -np.inf], np.nan)
    result = pairs.merge(sf, how="left", on=["site_a", "site_b"], validate="many_to_one", sort=False)
    return result, columns


def orient_pairs(pairs: pd.DataFrame) -> pd.DataFrame:
    """Include both possible parent/candidate orientations; never change alleles."""
    return pd.concat([pairs, _swap_sides(pairs)], ignore_index=True)


def _attach_pair_features(pairs: pd.DataFrame, features: pd.DataFrame | None) -> tuple[pd.DataFrame, list[str]]:
    if features is None:
        return pairs, []
    if not {"mutation_a", "mutation_b"}.issubset(features.columns):
        raise ValueError("pair_features require mutation_a and mutation_b.")
    columns = [name for name in ESM_FIELDS if name in features]
    for base in ("esm_cond", "esm_wt"):
        if not {f"{base}_a", f"{base}_b"}.issubset(columns):
            columns = [c for c in columns if c not in {f"{base}_a", f"{base}_b"}]
    if not columns:
        return pairs, []
    pf = features[["mutation_a", "mutation_b", *columns]].copy()
    for side in ("a", "b"):
        pf[f"mutation_{side}"] = pf[f"mutation_{side}"].astype(str)
        pf[f"site_{side}"] = pd.to_numeric(pf[f"mutation_{side}"].str.extract(r"(\d+)", expand=False), errors="raise")
    for column in columns:
        pf[column] = pd.to_numeric(pf[column], errors="coerce").replace([np.inf, -np.inf], np.nan)
    pf = _canonicalize_sides(pf)
    keys = ["mutation_a", "mutation_b"]
    if pf.duplicated(keys).any():
        raise ValueError("pair_features contain duplicate unordered mutation pairs.")
    result = pairs.merge(pf[[*keys, *columns]], on=keys, how="left", validate="one_to_one", sort=False)
    return result, [c for c in columns if result[c].notna().any()]


def build_site_folds(pairs: pd.DataFrame, n_folds: int = 5, seed: int = 20261120) -> list[np.ndarray]:
    sites = np.unique(pairs[["site_a", "site_b"]].to_numpy())
    if not 2 <= n_folds <= len(sites):
        raise ValueError("n_folds must be between 2 and the number of observed residue sites.")
    return [np.sort(part) for part in np.array_split(np.random.default_rng(seed).permutation(sites), n_folds)]


def fold_masks(oriented: pd.DataFrame, test_sites: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Train sees no double involving a test site, in either orientation."""
    a_test = oriented.site_a.isin(test_sites).to_numpy()
    b_test = oriented.site_b.isin(test_sites).to_numpy()
    train = ~a_test & ~b_test
    test = a_test & ~b_test & (oriented.single_a.to_numpy() <= DAMAGE_THRESHOLD)
    return train, test


def _features(oriented: pd.DataFrame, structure_columns: list[str]) -> tuple[np.ndarray, list[str]]:
    values: dict[str, Any] = {
        "log_single_a": np.log(np.maximum(oriented.single_a.to_numpy(), FITNESS_FLOOR)),
        "log_single_b": np.log(np.maximum(oriented.single_b.to_numpy(), FITNESS_FLOOR)),
        "sequence_separation": np.abs(oriented.site_a.to_numpy() - oriented.site_b.to_numpy()),
    }
    for side in ("a", "b"):
        for prop, index in (("hydropathy", 0), ("charge", 1), ("volume", 2)):
            wt = oriented[f"wt_{side}"].map({aa: p[index] for aa, p in AA.items()}).to_numpy()
            mut = oriented[f"mut_{side}"].map({aa: p[index] for aa, p in AA.items()}).to_numpy()
            values[f"wt_{prop}_{side}"] = wt
            values[f"delta_{prop}_{side}"] = mut - wt
        for residue in ("G", "P", "C"):
            values[f"introduces_{residue}_{side}"] = (oriented[f"mut_{side}"] == residue).to_numpy()
            values[f"removes_{residue}_{side}"] = (oriented[f"wt_{side}"] == residue).to_numpy()
    for column in structure_columns:
        values[column] = pd.to_numeric(oriented[column], errors="coerce").to_numpy()
    result = np.column_stack(list(values.values())).astype(np.float32)
    result[~np.isfinite(result)] = np.nan
    return result, list(values)


def rank_parent_results(oriented: pd.DataFrame, scores: np.ndarray, model: str, fold: int) -> pd.DataFrame:
    """Rank measured candidates; aggregate screening outcomes once per parent.

    hit@k means at least one measured rescue in the top k. gain@k is the best
    measured top-k binding minus the damaged parent's binding, not a prediction.
    """
    if len(scores) != len(oriented) or not np.isfinite(scores).all():
        raise ValueError("Each candidate needs one finite ranking score.")
    table = oriented[["mutation_a", "mutation_b", "site_a", "single_a", "double_fitness"]].copy()
    table["score"] = scores
    table = table.sort_values(["mutation_a", "score", "mutation_b"], ascending=[True, False, True], kind="stable")
    group = table.groupby("mutation_a", sort=False)
    result = group.agg(parent_site=("site_a", "first"), parent_fitness=("single_a", "first"),
                       candidate_count=("mutation_b", "size"), rescue_candidate_count=("double_fitness", lambda x: int((x >= RESCUE_THRESHOLD).sum())))
    result["rescue_possible"] = (result.rescue_candidate_count > 0).astype(int)
    ranks = group.cumcount()
    for k in (1, 5, 10):
        best = table.loc[ranks < k].groupby("mutation_a").double_fitness.max()
        result[f"best_fitness_at_{k}"] = best
        result[f"hit_at_{k}"] = (best >= RESCUE_THRESHOLD).astype(int)
        result[f"gain_at_{k}"] = best - result.parent_fitness
    result = result.reset_index().rename(columns={"mutation_a": "parent_mutation"})
    result.insert(0, "fold", fold)
    result.insert(1, "model", model)
    return result


def _summarize(frame: pd.DataFrame) -> dict[str, Any]:
    rescuable = frame.loc[frame.rescue_possible.astype(bool)]
    metrics: dict[str, Any] = {
        "eligible_parent_count": len(frame),
        "rescuable_parent_count": int(frame.rescue_possible.sum()),
        "rescued_parent_upper_bound": float(frame.rescue_possible.mean()) if len(frame) else None,
        "mean_candidate_count": float(frame.candidate_count.mean()) if len(frame) else None,
        "median_candidate_count": float(frame.candidate_count.median()) if len(frame) else None,
        "parents_fewer_than_5_candidates": int(frame.candidate_count.lt(5).sum()),
        "parents_fewer_than_10_candidates": int(frame.candidate_count.lt(10).sum()),
    }
    for k in (1, 5, 10):
        metrics[f"hit_at_{k}"] = float(frame[f"hit_at_{k}"].mean()) if len(frame) else None
        metrics[f"oracle_conditional_hit_at_{k}"] = float(rescuable[f"hit_at_{k}"].mean()) if len(rescuable) else None
        metrics[f"mean_gain_at_{k}"] = float(frame[f"gain_at_{k}"].mean()) if len(frame) else None
        metrics[f"mean_best_fitness_at_{k}"] = float(frame[f"best_fitness_at_{k}"].mean()) if len(frame) else None
    return metrics


def _random_scores(frame: pd.DataFrame, seed: int) -> np.ndarray:
    # Stable across data order, folds, Python hash randomization, and machines.
    return np.fromiter((int.from_bytes(hashlib.blake2b(f"{seed}|{a}|{b}".encode(), digest_size=8).digest(), "big") / 2**64
                        for a, b in zip(frame.mutation_a, frame.mutation_b)), dtype=float, count=len(frame))


def _bootstrap_deltas(per_parent: pd.DataFrame, selected: str, seed: int) -> dict[str, Any]:
    reference = per_parent.loc[per_parent.model == selected].set_index("parent_mutation")
    output: dict[str, Any] = {}
    for other in sorted(set(per_parent.model) - {selected, "random", "best_single"}):
        comparator = per_parent.loc[per_parent.model == other].set_index("parent_mutation")
        joined = reference[["parent_site", "hit_at_1", "hit_at_5", "hit_at_10", "gain_at_5"]].join(
            comparator[["hit_at_1", "hit_at_5", "hit_at_10", "gain_at_5"]], how="inner", rsuffix="_baseline")
        grouped = joined.groupby("parent_site")
        counts = grouped.size().to_numpy(dtype=float)
        if len(counts) < 2:
            continue
        weights = np.random.default_rng(seed).multinomial(len(counts), np.full(len(counts), 1 / len(counts)), size=1000)
        denominator = weights @ counts
        comparison: dict[str, Any] = {}
        for metric in ("hit_at_1", "hit_at_5", "hit_at_10", "gain_at_5"):
            delta = joined[metric] - joined[f"{metric}_baseline"]
            site_sums = delta.groupby(joined.parent_site).sum().to_numpy()
            draws = (weights @ site_sums) / denominator
            comparison[metric] = {"delta": float(delta.mean()), "ci95_low": float(np.quantile(draws, .025)),
                                  "ci95_high": float(np.quantile(draws, .975)), "n_sites": len(counts), "n_parents": len(joined)}
        output[other] = comparison
    return output


def run_benchmark(
    pairs: pd.DataFrame,
    structural_features: pd.DataFrame | None = None,
    output_dir: Path | str = "results",
    seed: int = 20261120,
    n_folds: int = 5,
    max_iter: int = 120,
    pair_features: pd.DataFrame | None = None,
    save_scores: bool = True,
) -> dict[str, Any]:
    """Run fixed CPU models on whole-site folds and persist honest OOF metrics.

    Test parents retain their damaging allele; second mutations lie outside the
    fold's held-out sites. No test-site double mutant enters model training.
    This evaluates generalization within GB1, not to unseen proteins. Singles
    at held-out sites remain available by design. All rankings use measured,
    count-filtered candidates, never an unmeasured candidate treated as failure.
    """
    if max_iter < 1:
        raise ValueError("max_iter must be positive.")
    cleaned = prepare_pairs(pairs)
    cleaned, structure_columns = _attach_structure(cleaned, structural_features)
    structure_columns = [c for c in structure_columns if cleaned[c].notna().any()]
    cleaned, esm_columns = _attach_pair_features(cleaned, pair_features)
    folds = build_site_folds(cleaned, n_folds=n_folds, seed=seed)
    oriented = orient_pairs(cleaned)
    sequence_x, sequence_names = _features(oriented, [])
    structure_x, structure_names = _features(oriented, structure_columns) if structure_columns else (None, [])
    esm_x, esm_names = _features(oriented, structure_columns + esm_columns) if esm_columns else (None, [])
    log_fitness = np.log(np.maximum(oriented.double_fitness.to_numpy(), FITNESS_FLOOR))
    additive = np.log(np.maximum(oriented.single_a.to_numpy(), FITNESS_FLOOR)) + np.log(np.maximum(oriented.single_b.to_numpy(), FITNESS_FLOOR))
    rows: list[pd.DataFrame] = []
    candidate_rows: list[pd.DataFrame] = []
    score_rows: list[pd.DataFrame] = []
    fold_rows: list[dict[str, Any]] = []
    coverage: list[dict[str, Any]] = []
    model_config = dict(loss="squared_error", learning_rate=.05, max_iter=max_iter, max_leaf_nodes=15,
                        min_samples_leaf=50, l2_regularization=1., early_stopping=False, random_state=seed)
    destination = Path(output_dir)
    destination.mkdir(parents=True, exist_ok=True)
    run_config = {
        "schema_version": 1, "seed": seed, "n_folds": n_folds, "max_iter": max_iter,
        "run_stage": "final_configuration" if max_iter == 200 else "exploratory",
        "damage_threshold": DAMAGE_THRESHOLD, "rescue_threshold": RESCUE_THRESHOLD,
        "min_input_count": MIN_INPUT_COUNT, "fitness_log_floor": FITNESS_FLOOR,
        "cpu_threads": 4, "hgb_parameters": model_config, "bootstrap_replicates": 1000,
        "bootstrap_seed": seed,
        "target": "log(max(double_fitness, 1e-4))",
        "all_single_mutant_fitness_known": True,
        "double_mutant_outcomes_are_input_features": False,
        "split_rule": "Train doubles have both sites outside test sites. Test damaged-parent site is held out and candidate site is outside test sites. Training orientations are symmetric.",
        "held_out_sites_by_fold": [s.astype(int).tolist() for s in folds],
        "features": {"sequence_chemistry": sequence_names, "structure_added": structure_names, "esm_added": esm_names},
        "input_pair_count": len(pairs), "retained_pair_count": len(cleaned),
        "input_content_fingerprint": hashlib.sha256(pd.util.hash_pandas_object(cleaned[list(REQUIRED)], index=False).to_numpy().tobytes()).hexdigest(),
        "fingerprint_method": "SHA256 of pandas row hashes, required input columns in current order",
        "pandas_version": pd.__version__,
        "universal_suppressor": "Train-only mean log-fitness residual over additive singles, shrunk with 50 zero-mean pseudo-observations per candidate mutation.",
        "global_epistasis": "Monotone isotonic training-only calibration of summed log singles.",
        "top_candidates": "Top ten per parent/method; score is predicted ranking, double_fitness is observed published binding.",
        "save_scores": bool(save_scores),
        "score_cache": "All oriented test candidates in wide format, preserving each method's original prediction; no top-k filtering.",
        "primary_model_rule": "structure_added if available, otherwise sequence_chemistry; esm_added is exploratory and never changes the designated primary model.",
    }
    # This protocol/configuration artifact exists before the first model fit.
    (destination / "run_config.json").write_text(json.dumps(run_config, indent=2, allow_nan=False), encoding="utf-8")
    with threadpool_limits(limits=4):
        for fold_number, test_sites in enumerate(folds):
            train_mask, test_mask = fold_masks(oriented, test_sites)
            train_index, test_index = np.flatnonzero(train_mask), np.flatnonzero(test_mask)
            coverage.append({"fold": fold_number, "held_out_sites": test_sites.astype(int).tolist(),
                             "training_orientations": len(train_index), "test_orientations": len(test_index)})
            if not len(test_index):
                continue
            if not len(train_index):
                raise ValueError(f"Fold {fold_number} has test candidates but no training pairs.")
            test = oriented.iloc[test_index]
            train = oriented.iloc[train_index]
            scores: dict[str, np.ndarray] = {
                "random": _random_scores(test, seed),
                "best_single": np.log(np.maximum(test.single_b.to_numpy(), FITNESS_FLOOR)),
                "additive_singles": additive[test_index],
            }
            ge = IsotonicRegression(increasing=True, out_of_bounds="clip")
            ge.fit(additive[train_index], log_fitness[train_index])
            scores["global_epistasis"] = ge.predict(additive[test_index])
            residuals = pd.DataFrame({"candidate": train.mutation_b.to_numpy(),
                                      "residual": log_fitness[train_index] - additive[train_index]})
            universal = residuals.groupby("candidate").residual.agg(["sum", "count"])
            shrunk = universal["sum"] / (universal["count"] + 50.)
            scores["universal_suppressor"] = additive[test_index] + test.mutation_b.map(shrunk).fillna(0).to_numpy()
            model = HistGradientBoostingRegressor(**model_config)
            model.fit(sequence_x[train_index], log_fitness[train_index])
            scores["sequence_chemistry"] = model.predict(sequence_x[test_index])
            if structure_x is not None:
                structure_model = HistGradientBoostingRegressor(**model_config)
                structure_model.fit(structure_x[train_index], log_fitness[train_index])
                scores["structure_added"] = structure_model.predict(structure_x[test_index])
            if esm_x is not None:
                esm_model = HistGradientBoostingRegressor(**model_config)
                esm_model.fit(esm_x[train_index], log_fitness[train_index])
                scores["esm_added"] = esm_model.predict(esm_x[test_index])
            if save_scores:
                score_frame = test[["mutation_a", "mutation_b", "site_a", "site_b", "single_a", "single_b", "double_fitness", "input_count"]].copy()
                score_frame["fold"] = fold_number
                for name, prediction in scores.items():
                    score_frame[f"score_{name}"] = prediction
                score_rows.append(score_frame)
            for name, prediction in scores.items():
                parent_results = rank_parent_results(test, prediction, name, fold_number)
                rows.append(parent_results)
                fold_rows.append({"fold": fold_number, "model": name, **_summarize(parent_results)})
                candidates = test[["mutation_a", "mutation_b", "site_a", "site_b", "single_a", "single_b", "double_fitness"]].copy()
                candidates["score"] = prediction
                candidates = candidates.sort_values(["mutation_a", "score", "mutation_b"], ascending=[True, False, True], kind="stable")
                candidates["rank"] = candidates.groupby("mutation_a", sort=False).cumcount() + 1
                candidates = candidates.loc[candidates["rank"] <= 10].copy()
                candidates["fold"], candidates["method"] = fold_number, name
                candidate_rows.append(candidates)
    if not rows:
        raise ValueError("No damaged parents have eligible cross-fold candidate pairs.")
    per_parent = pd.concat(rows, ignore_index=True)
    selected = "structure_added" if structure_columns else "sequence_chemistry"
    metrics: dict[str, Any] = {
        "schema_version": 1,
        "run_config_file": "run_config.json",
        "input_content_fingerprint": run_config["input_content_fingerprint"],
        "config": {"seed": seed, "n_folds": n_folds, "max_iter": max_iter,
                   "run_stage": "final_configuration" if max_iter == 200 else "exploratory",
                   "damage_threshold": DAMAGE_THRESHOLD, "rescue_threshold": RESCUE_THRESHOLD,
                   "min_input_count": MIN_INPUT_COUNT, "fitness_log_floor": FITNESS_FLOOR,
                   "cpu_threads": 4, "hgb_parameters": model_config, "bootstrap_replicates": 1000},
        "dataset": {"input_pair_count": len(pairs), "retained_pair_count": len(cleaned),
                    "observed_site_count": int(len(np.unique(cleaned[["site_a", "site_b"]].to_numpy()))),
                    "structure_complete_pair_fraction": float(cleaned[structure_columns].notna().all(axis=1).mean()) if structure_columns else None},
        "protocol": {"all_single_mutant_fitness_known": True,
                     "double_mutant_outcomes_are_input_features": False,
                     "train_excludes_both_held_out_sites": True,
                     "test_candidate_site_outside_held_out_sites": True,
                     "both_parent_candidate_orientations_in_training": True,
                     "aggregation": "macro by damaged parent mutation; site-cluster bootstrap",
                     "scope": "within-protein held-out-site generalization",
                     "global_epistasis": "Isotonic calibration of summed log singles, fitted on training doubles only; monotonic, so it cannot improve strict within-parent ordering, and flat segments may create ties.",
                     "universal_suppressor": "Train-only candidate mean log-fitness residual over additive singles, shrunk toward zero with 50 pseudo-observations.",
                     "ties": "Deterministic lexical candidate mutation order",
                     "candidate_score_semantics": "Scores rank predictions; double_fitness contains published experimental binding. HGB/global-epistasis scores predict log binding; additive/universal scores are log-scale surrogates; random is a deterministic random ranking.",
                     "bootstrap_limit": "Conditions on these fitted out-of-fold models; does not include refitting uncertainty or establish across-protein generalization."},
        "features": {"sequence_chemistry": sequence_names, "structure_added": structure_names, "esm_added": esm_names},
        "folds": coverage,
        "models": {name: _summarize(group) for name, group in per_parent.groupby("model")},
        "selected_model": selected,
        "exploratory_models": ["esm_added"] if esm_columns else [],
        "candidate_score_file": "candidate_scores.csv.gz" if save_scores else None,
        "bootstrap_deltas": _bootstrap_deltas(per_parent, selected, seed),
    }
    per_parent.to_csv(destination / "per_parent.csv", index=False)
    pd.DataFrame(fold_rows).to_csv(destination / "fold_summary.csv", index=False)
    pd.concat(candidate_rows, ignore_index=True).to_csv(destination / "top_candidates.csv.gz", index=False, compression="gzip")
    if save_scores:
        full_scores = pd.concat(score_rows, ignore_index=True)
        _validate_score_cache(full_scores, run_config)
        full_scores.to_csv(destination / "candidate_scores.csv.gz", index=False, compression="gzip")
    (destination / "metrics.json").write_text(json.dumps(metrics, indent=2, allow_nan=False), encoding="utf-8")
    return metrics


def _validate_score_cache(scores: pd.DataFrame, config: dict[str, Any] | None = None) -> list[str]:
    """Reject duplicate oriented candidates or inconsistent held-out pools."""
    required = {"mutation_a", "mutation_b", "site_a", "site_b", "single_a", "single_b", "double_fitness", "input_count", "fold"}
    missing = sorted(required - set(scores.columns))
    if missing:
        raise ValueError(f"Candidate score cache lacks required columns: {missing}")
    methods = sorted(c.removeprefix("score_") for c in scores.columns if c.startswith("score_"))
    if not methods:
        raise ValueError("Candidate score cache has no method scores.")
    if scores.duplicated(["fold", "mutation_a", "mutation_b"]).any():
        raise ValueError("Duplicate oriented candidate pairs in score cache.")
    if scores.groupby("mutation_a").fold.nunique().gt(1).any():
        raise ValueError("A damaged parent occurs in multiple folds; score cache has fold leakage.")
    numeric = ["site_a", "site_b", "single_a", "single_b", "double_fitness", "input_count", "fold", *[f"score_{m}" for m in methods]]
    if not np.isfinite(scores[numeric].to_numpy(dtype=float)).all():
        raise ValueError("Candidate score cache contains nonfinite labels or predictions.")
    if scores.single_a.gt(DAMAGE_THRESHOLD).any() or scores.input_count.lt(MIN_INPUT_COUNT).any():
        raise ValueError("Candidate score cache violates parent-damage or input-count thresholds.")
    if scores.site_a.eq(scores.site_b).any() or scores.mutation_a.eq(scores.mutation_b).any():
        raise ValueError("Candidate must be a distinct second-site mutation.")
    if config and "held_out_sites_by_fold" in config:
        folds = config["held_out_sites_by_fold"]
        for fold, group in scores.groupby("fold"):
            if int(fold) != fold or not 0 <= int(fold) < len(folds):
                raise ValueError("Candidate score cache contains an unknown fold.")
            held_out = folds[int(fold)]
            if not group.site_a.isin(held_out).all() or group.site_b.isin(held_out).any():
                raise ValueError("Candidate score cache violates the held-out-site split.")
    return methods


def analyze_subgroups(results_dir: Path | str, pairs: pd.DataFrame | None = None) -> dict[str, Any]:
    """Rerank a fixed exploratory both-single-harmful pool without refitting.

    All candidate scores are read from the complete OOF cache, never from the
    top-ten recommendation file. Every method uses exactly the same restricted
    candidate pools. Outputs live under ``subgroups/both_single_harmful`` and
    do not replace primary metrics. Optional ``pairs`` supplies full-landscape
    quality-filtered counts, distinct from the fold-restricted evaluation pool.
    """
    source = Path(results_dir)
    score_path = source / "candidate_scores.csv.gz"
    if not score_path.exists():
        raise FileNotFoundError("Subgroup analysis requires candidate_scores.csv.gz with ALL test candidates; rerun with save_scores=True.")
    # Round-trip parsing preserves near-ties from the original prediction arrays.
    scores = pd.read_csv(score_path, float_precision="round_trip")
    config_path = source / "run_config.json"
    config = json.loads(config_path.read_text(encoding="utf-8")) if config_path.exists() else None
    methods = _validate_score_cache(scores, config)
    strict = scores.loc[scores.single_a.le(DAMAGE_THRESHOLD) & scores.single_b.le(DAMAGE_THRESHOLD)].copy()
    destination = source / "subgroups" / "both_single_harmful"
    destination.mkdir(parents=True, exist_ok=True)
    frames: list[pd.DataFrame] = []
    summaries: list[dict[str, Any]] = []
    candidate_frames: list[pd.DataFrame] = []
    for fold, group in strict.groupby("fold", sort=True):
        for method in methods:
            parent = rank_parent_results(group, group[f"score_{method}"].to_numpy(), method, int(fold))
            frames.append(parent)
            summaries.append({"fold": int(fold), "model": method, **_summarize(parent)})
            candidates = group[["mutation_a", "mutation_b", "site_a", "site_b", "single_a", "single_b", "double_fitness"]].copy()
            candidates["score"] = group[f"score_{method}"].to_numpy()
            candidates = candidates.sort_values(["mutation_a", "score", "mutation_b"], ascending=[True, False, True], kind="stable")
            candidates["rank"] = candidates.groupby("mutation_a", sort=False).cumcount() + 1
            candidates = candidates.loc[candidates["rank"] <= 10].copy()
            candidates["fold"], candidates["method"] = int(fold), method
            candidate_frames.append(candidates)
    if frames:
        per_parent = pd.concat(frames, ignore_index=True)
        models = {method: _summarize(group) for method, group in per_parent.groupby("model")}
        # Each method must retain the same denominator and oracle ceiling.
        reference = per_parent.loc[per_parent.model == methods[0], ["parent_mutation", "candidate_count", "rescue_candidate_count"]].sort_values("parent_mutation").reset_index(drop=True)
        for method in methods[1:]:
            observed = per_parent.loc[per_parent.model == method, reference.columns].sort_values("parent_mutation").reset_index(drop=True)
            if not reference.equals(observed):
                raise ValueError("Subgroup methods do not share identical eligible pools.")
    else:
        per_parent = pd.DataFrame(columns=["fold", "model", "parent_mutation", "parent_site", "parent_fitness", "candidate_count", "rescue_candidate_count", "rescue_possible",
                                          *[f"{name}_at_{k}" for k in (1, 5, 10) for name in ("best_fitness", "hit", "gain")]])
        models = {method: _summarize(per_parent) for method in methods}
    def unordered_count(frame: pd.DataFrame) -> int:
        return len({tuple(sorted((a, b))) for a, b in zip(frame.mutation_a, frame.mutation_b)})
    rescuing = strict.loc[strict.double_fitness >= RESCUE_THRESHOLD]
    metrics: dict[str, Any] = {
        "schema_version": 1,
        "analysis": "both_single_harmful",
        "status": "exploratory_subgroup_without_refitting",
        "source_score_file": "candidate_scores.csv.gz",
        "source_score_sha256": hashlib.sha256(score_path.read_bytes()).hexdigest(),
        "damage_threshold": DAMAGE_THRESHOLD,
        "rescue_threshold": RESCUE_THRESHOLD,
        "model_fits_performed": 0,
        "same_fold_pools_as_primary": True,
        "candidate_restriction": "single_a <= 0.25 and single_b <= 0.25; retain original damaging mutation and original fold pool",
        "conditional_denominator": "Only parents having at least one measured rescue in the restricted candidate pool; an oracle evaluation, not a prospective eligibility rule.",
        "interpretation": "Measured double-mutant recovery despite both single mutants being harmful; does not establish a molecular mechanism.",
        "primary_parent_count": int(scores.mutation_a.nunique()),
        "eligible_parent_count": int(strict.mutation_a.nunique()),
        "parents_without_eligible_candidates": int(scores.mutation_a.nunique() - strict.mutation_a.nunique()),
        "restricted_oriented_candidate_count": len(strict),
        "restricted_unique_unordered_pair_count": unordered_count(strict),
        "rescuing_oriented_candidate_count": len(rescuing),
        "rescuing_unique_unordered_pair_count": unordered_count(rescuing),
        "models": models,
        "selected_model": "structure_added" if "structure_added" in methods else ("sequence_chemistry" if "sequence_chemistry" in methods else methods[0]),
        "top_candidates_file": "top_candidates.csv.gz",
    }
    if pairs is not None:
        landscape = prepare_pairs(pairs)
        harmful = landscape.loc[landscape.single_a.le(DAMAGE_THRESHOLD) & landscape.single_b.le(DAMAGE_THRESHOLD)]
        metrics["full_landscape_counts"] = {
            "quality_filtered_pair_count": len(landscape),
            "both_single_harmful_pair_count": len(harmful),
            "both_single_harmful_rescuing_pair_count": int(harmful.double_fitness.ge(RESCUE_THRESHOLD).sum()),
            "note": "Unordered pairs across the full landscape; not the fold-restricted evaluation denominator.",
        }
    per_parent.to_csv(destination / "per_parent.csv", index=False)
    pd.DataFrame(summaries).to_csv(destination / "fold_summary.csv", index=False)
    candidates = pd.concat(candidate_frames, ignore_index=True) if candidate_frames else pd.DataFrame(
        columns=["mutation_a", "mutation_b", "site_a", "site_b", "single_a", "single_b", "double_fitness", "score", "rank", "fold", "method"])
    candidates.to_csv(destination / "top_candidates.csv.gz", index=False, compression="gzip")
    (destination / "metrics.json").write_text(json.dumps(metrics, indent=2, allow_nan=False), encoding="utf-8")
    return metrics
