"""Protocol tests: biological alleles, site leakage, and screening outcomes."""
import json
from itertools import combinations

import numpy as np
import pandas as pd
import pytest
from sklearn.ensemble import HistGradientBoostingRegressor

from secondsite.evaluation import (
    build_site_folds, fold_masks, orient_pairs, prepare_pairs, rank_parent_results,
    run_benchmark, _attach_structure, _attach_pair_features,
    analyze_subgroups, _summarize,
)


def _pair(a=2, b=3, single_a=.1, single_b=.8, double=.7):
    return dict(mutation_a=f"Q{a}A", mutation_b=f"Q{b}V", site_a=a, site_b=b,
                wt_a="Q", mut_a="A", wt_b="Q", mut_b="V", single_a=single_a,
                single_b=single_b, double_fitness=double, input_count=100, selected_count=40)


def test_held_out_site_never_enters_training_and_damaged_allele_is_retained():
    pairs = pd.DataFrame([_pair(2, 3), _pair(2, 4), _pair(3, 4), _pair(4, 5)])
    oriented = orient_pairs(prepare_pairs(pairs))
    train, test = fold_masks(oriented, np.array([2]))
    training, testing = oriented.loc[train], oriented.loc[test]
    assert not training.site_a.eq(2).any()
    assert not training.site_b.eq(2).any()
    assert set(testing.mutation_a) == {"Q2A"}
    assert set(testing.mutation_b) == {"Q3V", "Q4V"}
    assert testing.single_a.le(.25).all()
    # Reversing every input pair cannot place the hidden allele into training.
    assert not any("Q2A" in pair for pair in zip(training.mutation_a, training.mutation_b))


def test_whole_site_folds_cover_each_site_exactly_once():
    pairs = pd.DataFrame([_pair(2, 3), _pair(4, 5), _pair(6, 7)])
    folds = build_site_folds(pairs, n_folds=3, seed=13)
    assert sorted(np.concatenate(folds)) == [2, 3, 4, 5, 6, 7]
    assert len({site for fold in folds for site in fold}) == 6
    assert all(np.array_equal(a, b) for a, b in zip(folds, build_site_folds(pairs, 3, 13)))


def test_metrics_are_macro_parent_screening_outcomes_not_variant_accuracy():
    # One parent has six candidates and its only rescue is sixth; the second
    # parent has one measured candidate, which rescues. Equal parent weighting
    # must therefore yield hit@5 = 1/2, rather than a seven-variant average.
    rows = [_pair(2, b, double=(.8 if b == 8 else .2)) for b in range(3, 9)]
    rows.append(_pair(9, 10, double=.9))
    frame = pd.DataFrame(rows)
    scores = np.array([6, 5, 4, 3, 2, 1, 7], dtype=float)
    result = rank_parent_results(frame, scores, "example", 0).set_index("parent_mutation")
    assert result.hit_at_5.mean() == .5
    assert result.loc["Q2A", "hit_at_10"] == 1
    assert result.loc["Q2A", "candidate_count"] == 6
    assert result.loc["Q2A", "gain_at_5"] == pytest.approx(.1)
    assert result.loc["Q2A", "gain_at_10"] == pytest.approx(.7)
    assert result.loc["Q9A", "hit_at_1"] == 1
    assert result.rescue_possible.mean() == 1


def test_reversed_duplicate_measurements_are_rejected():
    first = _pair()
    second = {**first, "mutation_a": first["mutation_b"], "mutation_b": first["mutation_a"],
              "site_a": 3, "site_b": 2, "mut_a": "V", "mut_b": "A", "single_a": .8, "single_b": .1}
    with pytest.raises(ValueError, match="Duplicate unordered"):
        prepare_pairs(pd.DataFrame([first, second]))


def test_negative_log_scores_are_not_silently_treated_as_relative_binding():
    with pytest.raises(ValueError, match="WT-relative"):
        prepare_pairs(pd.DataFrame([_pair(double=-2)]))


def test_quality_filter_does_not_turn_unmeasured_candidates_into_failures():
    good, noisy = _pair(), _pair(2, 4)
    noisy["input_count"] = 19
    prepared = prepare_pairs(pd.DataFrame([good, noisy]))
    assert len(prepared) == 1
    assert prepared.iloc[0].mutation_b == "Q3V"


def test_reversed_structure_features_follow_the_correct_biological_residue():
    pairs = prepare_pairs(pd.DataFrame([_pair()]))
    sf = pd.DataFrame([dict(site_a=3, site_b=2, distance_A=5., degree_a=9, degree_b=4,
                            plddt_a=91., plddt_b=78.)])
    attached, columns = _attach_structure(pairs, sf)
    orientations = orient_pairs(attached)
    assert attached.iloc[0].degree_a == 4
    assert orientations.iloc[1].degree_a == 9
    assert orientations.iloc[1].plddt_a == 91.
    assert "distance_A" in columns


def test_synthetic_benchmark_persists_same_parent_cohorts_and_no_outcome_features(tmp_path, monkeypatch):
    # This is a tiny interface/protocol check, not a full dataset benchmark.
    pairs = pd.DataFrame([_pair(a, b, double=(.8 if (a + b) % 2 else .15))
                          for a, b in combinations(range(2, 9), 2)])
    structure = pairs[["site_a", "site_b"]].copy()
    structure["distance_A"] = (structure.site_b - structure.site_a) * 2.
    structure["double_fitness"] = pairs.double_fitness  # Must never be imported.
    pair_features = pairs[["mutation_a", "mutation_b"]].copy()
    pair_features["esm_cond_a"] = pairs.site_a / 100
    pair_features["esm_cond_b"] = pairs.site_b / 100
    original_fit = HistGradientBoostingRegressor.fit
    fits_checked = []

    def verify_config_precedes_fitting(self, *args, **kwargs):
        config = json.loads((tmp_path / "run_config.json").read_text())
        assert config["max_iter"] == 2
        assert len(config["held_out_sites_by_fold"]) == 3
        assert len(config["input_content_fingerprint"]) == 64
        fits_checked.append(True)
        return original_fit(self, *args, **kwargs)

    monkeypatch.setattr(HistGradientBoostingRegressor, "fit", verify_config_precedes_fitting)
    result = run_benchmark(pairs, structure, output_dir=tmp_path, n_folds=3, max_iter=2, pair_features=pair_features)
    assert fits_checked
    loaded = json.loads((tmp_path / "metrics.json").read_text())
    assert loaded["config"]["max_iter"] == 2
    assert loaded["selected_model"] == "structure_added"
    assert loaded["exploratory_models"] == ["esm_added"]
    assert set(loaded["features"]["structure_added"]).isdisjoint({"double_fitness", "selected_count", "input_count"})
    per_parent = pd.read_csv(tmp_path / "per_parent.csv")
    cohorts = per_parent.groupby("model").parent_mutation.apply(set)
    assert all(cohort == cohorts.iloc[0] for cohort in cohorts)
    assert per_parent.groupby(["model", "parent_mutation"]).size().max() == 1
    assert (tmp_path / "fold_summary.csv").exists()
    recommendations = pd.read_csv(tmp_path / "top_candidates.csv.gz")
    assert recommendations["rank"].between(1, 10).all()
    assert recommendations.single_a.le(.25).all()
    assert set(recommendations.method) == set(per_parent.model)
    assert "double_fitness" in recommendations  # Observed, distinct from score.
    full_scores = pd.read_csv(tmp_path / "candidate_scores.csv.gz", float_precision="round_trip")
    expected_count = sum(fold_masks(orient_pairs(prepare_pairs(pairs)), fold)[1].sum()
                         for fold in build_site_folds(pairs, 3))
    assert len(full_scores) == expected_count
    assert not full_scores.duplicated(["fold", "mutation_a", "mutation_b"]).any()
    assert {c.removeprefix("score_") for c in full_scores if c.startswith("score_")} == set(per_parent.model)
    # Re-ranking persisted scores exactly reproduces original per-parent metrics.
    persisted = []
    for fold, group in full_scores.groupby("fold"):
        persisted.append(rank_parent_results(group, group.score_structure_added.to_numpy(), "structure_added", int(fold)))
    observed = pd.concat(persisted).sort_values("parent_mutation").reset_index(drop=True)
    expected = per_parent.loc[per_parent.model == "structure_added"].sort_values("parent_mutation").reset_index(drop=True)
    for metric in ("hit_at_1", "hit_at_5", "hit_at_10", "candidate_count", "rescue_possible"):
        assert observed[metric].tolist() == expected[metric].tolist()
    assert result["bootstrap_deltas"]["additive_singles"]["hit_at_5"]["n_sites"] >= 2


def test_optional_esm_orientation_preserves_conditioned_alleles():
    pairs = prepare_pairs(pd.DataFrame([_pair()]))
    esm = pd.DataFrame([dict(mutation_a="Q3V", mutation_b="Q2A", esm_cond_a=-2.,
                             esm_cond_b=-5., esm_interaction=.3)])
    attached, columns = _attach_pair_features(pairs, esm)
    assert attached.iloc[0].esm_cond_a == -5.
    assert orient_pairs(attached).iloc[1].esm_cond_a == -2.
    assert "esm_interaction" in columns


def _write_score_fixture(destination, rows):
    pd.DataFrame(rows).to_csv(destination / "candidate_scores.csv.gz", compression="gzip", index=False)
    (destination / "run_config.json").write_text(json.dumps({"held_out_sites_by_fold": [[2, 20]]}))


def test_harmful_subgroup_reranks_candidates_beyond_original_top_ten_without_refitting(tmp_path, monkeypatch):
    rows = []
    for b in range(3, 15):
        rows.append({**_pair(2, b, single_b=(.8 if b <= 12 else .1), double=(.9 if b == 13 else .1)),
                     "fold": 0, "score_structure_added": 100. - b,
                     "score_additive_singles": 100. - b})
    rows.append({**_pair(20, 21, single_b=.1, double=.1), "fold": 0,
                 "score_structure_added": 1., "score_additive_singles": 1.})
    _write_score_fixture(tmp_path, rows)
    # The first parent's true rescue is original rank 11 and is not in this file.
    pd.DataFrame(rows[:10]).to_csv(tmp_path / "top_candidates.csv.gz", compression="gzip", index=False)
    primary_bytes = b'{"primary_result":"must remain untouched"}'
    (tmp_path / "metrics.json").write_bytes(primary_bytes)

    def forbid_fit(*args, **kwargs):
        raise AssertionError("Subgroup analysis must not fit any model")

    monkeypatch.setattr(HistGradientBoostingRegressor, "fit", forbid_fit)
    result = analyze_subgroups(tmp_path)
    model = result["models"]["structure_added"]
    assert result["model_fits_performed"] == 0
    assert result["selected_model"] == "structure_added"
    assert result["restricted_oriented_candidate_count"] == 3
    assert result["rescuing_unique_unordered_pair_count"] == 1
    assert model["eligible_parent_count"] == 2
    assert model["rescuable_parent_count"] == 1
    assert model["rescued_parent_upper_bound"] == .5
    assert model["hit_at_1"] == .5
    assert model["oracle_conditional_hit_at_1"] == 1.
    assert model["parents_fewer_than_5_candidates"] == 2
    assert (tmp_path / "metrics.json").read_bytes() == primary_bytes
    assert (tmp_path / "subgroups" / "both_single_harmful" / "metrics.json").exists()
    subgroup_candidates = pd.read_csv(tmp_path / "subgroups" / "both_single_harmful" / "top_candidates.csv.gz")
    assert subgroup_candidates.columns.tolist() == ["mutation_a", "mutation_b", "site_a", "site_b", "single_a", "single_b", "double_fitness", "score", "rank", "fold", "method"]
    first = subgroup_candidates.loc[(subgroup_candidates.method == "structure_added") & (subgroup_candidates.mutation_a == "Q2A") & (subgroup_candidates["rank"] == 1)].iloc[0]
    assert first.mutation_b == "Q13V"
    assert first.double_fitness == .9
    assert subgroup_candidates.single_b.le(.25).all()


@pytest.mark.parametrize("problem", ["duplicate", "multiple_folds", "held_out_candidate"])
def test_subgroup_rejects_duplicate_candidates_and_fold_leakage(tmp_path, problem):
    row = {**_pair(2, 3, single_b=.1), "fold": 0, "score_structure_added": .2}
    if problem == "duplicate":
        rows = [row, row]
        message = "Duplicate oriented"
    elif problem == "multiple_folds":
        rows = [row, {**row, "fold": 1}]
        message = "multiple folds"
    else:
        rows = [{**row, "mutation_b": "Q20V", "site_b": 20}]
        message = "held-out-site"
    _write_score_fixture(tmp_path, rows)
    with pytest.raises(ValueError, match=message):
        analyze_subgroups(tmp_path)


def test_oracle_conditional_metrics_are_null_when_no_parent_has_a_rescue():
    frame = pd.DataFrame([_pair(double=.1)])
    parent = rank_parent_results(frame, np.array([1.]), "example", 0)
    result = _summarize(parent)
    assert result["hit_at_5"] == 0.
    assert result["oracle_conditional_hit_at_5"] is None
