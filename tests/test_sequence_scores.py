"""Frozen diagnostic definitions, orientation, and unchanged candidate pools."""
import numpy as np
import pandas as pd
import pytest
from sklearn.ensemble import HistGradientBoostingRegressor

from scripts.evaluate_sequence_scores import direct_score_definitions, evaluate_frozen_features


def test_direct_definitions_do_not_inspect_labels_or_reverse_conditional_direction():
    features = pd.DataFrame({"esm_cond_a": [99., 99.], "esm_cond_b": [-2., -4.],
                             "esm_wt_b": [-3., -1.], "esm_interaction": [.5, -.2],
                             "double_fitness": [.9, .1]})
    scores = direct_score_definitions(features)
    assert scores["esm_conditional"].tolist() == [-2., -4.]
    assert scores["esm_context_shift"].tolist() == [1., -3.]
    changed = features.assign(double_fitness=[.01, 5.])
    for method in scores:
        np.testing.assert_array_equal(scores[method], direct_score_definitions(changed)[method])


def test_diagnostics_retain_source_predictions_and_harmful_subgroup_without_fitting(tmp_path, monkeypatch):
    source = pd.DataFrame({"mutation_a": ["Q4A", "Q4A"], "mutation_b": ["Q2V", "Q3V"],
                           "site_a": [4, 4], "site_b": [2, 3], "single_a": [.1, .1],
                           "single_b": [.1, .1], "double_fitness": [.8, .1], "input_count": [40, 40],
                           "fold": [0, 0], "score_additive_singles": [.2, .3],
                           "score_universal_suppressor": [.4, .3], "score_structure_added": [.3, .2]})
    # Canonical a=site2/3, b=site4: correct orientation must use esm_cond_a.
    features = pd.DataFrame({"mutation_a": ["Q2V", "Q3V"], "mutation_b": ["Q4A", "Q4A"],
                             "site_a": [2, 3], "site_b": [4, 4],
                             "esm_cond_a": [2., 1.], "esm_cond_b": [-99., 99.],
                             "esm_wt_a": [0., 0.], "esm_wt_b": [0., 0.],
                             "esm_interaction": [.2, -.1]})
    def no_fit(*args, **kwargs):
        raise AssertionError("Frozen diagnostics must not train a model")
    monkeypatch.setattr(HistGradientBoostingRegressor, "fit", no_fit)
    metrics = evaluate_frozen_features(source, features, {"held_out_sites_by_fold": [[4]], "seed": 5}, tmp_path)
    cache = pd.read_csv(tmp_path / "candidate_scores.csv.gz", float_precision="round_trip")
    pd.testing.assert_frame_equal(cache[source.columns], source)
    assert cache.score_esm_conditional.tolist() == [2., 1.]
    assert metrics["models"]["esm_conditional"]["hit_at_1"] == 1.
    assert metrics["subgroup_summary"]["both_single_harmful"]["esm_conditional"]["hit_at_1"] == 1.
    assert metrics["selected_model"] == "structure_added"


def test_incomplete_frozen_scores_cannot_drop_difficult_candidates():
    features = pd.DataFrame({"esm_cond_b": [np.nan], "esm_wt_b": [0.], "esm_interaction": [0.]})
    with pytest.raises(ValueError, match="Complete finite"):
        direct_score_definitions(features)
