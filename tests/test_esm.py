import json
import sys
from contextlib import nullcontext
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from secondsite.data import SEQUENCE
from secondsite.esm import (
    AMINO_ACIDS, DEFAULT_MODEL, _cache_dir, _write_array,
    build_pair_features, extract_conditional_scores, masked_token_rows, mutate_background,
    pair_scores_from_arrays, token_index,
)


def test_assay_token_indices_cover_cls_offset_and_reference_boundaries():
    assert token_index(2) == 1
    assert token_index(56) == 55
    for site in (1, 57, 2.5, True):
        with pytest.raises(ValueError):
            token_index(site)


def test_single_mask_preserves_damaging_mutation_and_does_not_mutate_wt():
    aa_ids = {aa: number for number, aa in enumerate(AMINO_ACIDS, start=10)}
    original = np.array([0] + [aa_ids[aa] for aa in SEQUENCE] + [2])
    saved = original.copy()
    rows = masked_token_rows(original, [3, 56], 99, aa_ids, background="Q2A")
    assert np.array_equal(original, saved)
    assert np.all(rows[:, token_index(2)] == aa_ids["A"])
    assert rows[0, token_index(3)] == 99
    assert rows[1, token_index(56)] == 99
    assert np.all((rows == 99).sum(axis=1) == 1)
    assert mutate_background("Q2A") == "A" + SEQUENCE[1:]
    with pytest.raises(ValueError, match="erase"):
        masked_token_rows(original, [2], 99, aa_ids, background="Q2A")
    with pytest.raises(ValueError, match="disagrees"):
        mutate_background("A2G")


def _mock_arrays():
    wt = np.zeros((55, 20), dtype=np.float32)
    # WT log odds: Q2A=2; Y3F=3. Conditional odds: a|b=4; b|a=7.
    wt[0, AMINO_ACIDS.index("A")] = 2
    wt[1, AMINO_ACIDS.index("F")] = 3
    after_a, after_b = wt.copy(), wt.copy()
    after_a[1, AMINO_ACIDS.index("F")] = 7
    after_b[0, AMINO_ACIDS.index("A")] = 4
    after_a[0] = np.nan
    after_b[1] = np.nan
    return wt, {"Q2A": after_a, "Y3F": after_b}


def test_conditional_interaction_is_symmetric_and_uses_other_background():
    wt, backgrounds = _mock_arrays()
    score = pair_scores_from_arrays("Q2A", "Y3F", wt, backgrounds)
    assert score == {"esm_cond_a": 4, "esm_cond_b": 7,
                     "esm_wt_a": 2, "esm_wt_b": 3, "esm_interaction": 3}
    reverse = pair_scores_from_arrays("Y3F", "Q2A", wt, backgrounds)
    assert reverse["esm_interaction"] == score["esm_interaction"]
    assert reverse["esm_cond_a"] == score["esm_cond_b"]
    with pytest.raises(ValueError, match="different site"):
        pair_scores_from_arrays("Q2A", "Q2G", wt, backgrounds)
    partial = pair_scores_from_arrays("Q2A", "Y3F", wt, {"Q2A": backgrounds["Q2A"]})
    assert np.isnan(partial["esm_cond_a"])
    assert np.isnan(partial["esm_interaction"])


def test_pair_feature_cache_is_canonical_and_label_independent(tmp_path):
    wt, backgrounds = _mock_arrays()
    cache = _cache_dir(tmp_path, DEFAULT_MODEL)
    _write_array(cache / "wt.npy", wt)
    for mutation, array in backgrounds.items():
        _write_array(cache / "backgrounds" / f"{mutation}.npy", array)
    (cache / "metadata.json").write_text(json.dumps({"sequence": SEQUENCE, "amino_acids": AMINO_ACIDS}), encoding="utf-8")
    (tmp_path / "esm" / "active.json").write_text(json.dumps({"model_name": DEFAULT_MODEL, "cache_key": cache.name}), encoding="utf-8")
    pairs = pd.DataFrame({"mutation_a": ["Y3F", "Q2A"], "mutation_b": ["Q2A", "Y3F"],
                          "site_a": [3, 2], "site_b": [2, 3], "double_fitness": [0.0, 99999.0]})
    actual = build_pair_features(pairs, tmp_path)
    assert len(actual) == 1
    assert actual.loc[0, "mutation_a"] == "Q2A"
    assert actual.loc[0, "mutation_b"] == "Y3F"
    assert actual.loc[0, "esm_interaction"] == 3
    assert actual.loc[0, "esm_complete"]
    assert "double_fitness" not in actual.columns
    changed = build_pair_features(pairs.assign(double_fitness=np.nan), tmp_path)
    pd.testing.assert_frame_equal(actual, changed)


def test_partial_cache_keeps_unknown_candidates_with_explicit_missingness(tmp_path):
    wt, backgrounds = _mock_arrays()
    cache = _cache_dir(tmp_path, DEFAULT_MODEL)
    _write_array(cache / "wt.npy", wt)
    _write_array(cache / "backgrounds" / "Q2A.npy", backgrounds["Q2A"])
    (cache / "metadata.json").write_text(json.dumps({"sequence": SEQUENCE, "amino_acids": AMINO_ACIDS}), encoding="utf-8")
    (tmp_path / "esm" / "active.json").write_text(json.dumps({"model_name": DEFAULT_MODEL, "cache_key": cache.name}), encoding="utf-8")
    features = build_pair_features(pd.DataFrame({"mutation_a": ["Q2A"], "mutation_b": ["Y3F"]}), tmp_path)
    assert len(features) == 1
    assert not features.loc[0, "esm_complete"]
    assert np.isnan(features.loc[0, "esm_cond_a"])


def test_cpu_default_skips_before_transformers_or_model_download(tmp_path, monkeypatch):
    fake_torch = SimpleNamespace(cuda=SimpleNamespace(is_available=lambda: False))
    monkeypatch.setitem(sys.modules, "torch", fake_torch)
    metadata = extract_conditional_scores(tmp_path, max_backgrounds=8)
    assert metadata["status"] == "skipped_no_cuda"
    assert metadata["requested_backgrounds"] == 8
    assert not (tmp_path / "esm/active.json").exists()


def test_exhausted_cumulative_budget_stops_before_loading_a_model(tmp_path, monkeypatch):
    fake_torch = SimpleNamespace(cuda=SimpleNamespace(
        is_available=lambda: True, get_device_name=lambda index: "mock GPU"))
    monkeypatch.setitem(sys.modules, "torch", fake_torch)
    cache = _cache_dir(tmp_path, DEFAULT_MODEL)
    cache.mkdir(parents=True)
    (cache / "metadata.json").write_text(json.dumps({
        "model_name": DEFAULT_MODEL, "sequence": SEQUENCE, "amino_acids": AMINO_ACIDS,
        "elapsed_seconds": 6 * 3600,
    }), encoding="utf-8")
    metadata = extract_conditional_scores(tmp_path, max_hours=6, max_backgrounds=8)
    assert metadata["status"] == "time_budget_exhausted"
    assert metadata["completed_backgrounds"] == 0
    assert metadata["elapsed_seconds"] >= 6 * 3600


def _cache_metadata(cache, **extra):
    cache.mkdir(parents=True, exist_ok=True)
    (cache / "metadata.json").write_text(json.dumps({
        "model_name": DEFAULT_MODEL, "sequence": SEQUENCE,
        "amino_acids": AMINO_ACIDS, "elapsed_seconds": 3.0, **extra,
    }), encoding="utf-8")


def test_complete_cache_reuses_on_cpu_without_optional_dependencies(tmp_path, monkeypatch):
    wt, backgrounds = _mock_arrays()
    cache = _cache_dir(tmp_path, DEFAULT_MODEL)
    _write_array(cache / "wt.npy", wt)
    _write_array(cache / "backgrounds/Q2A.npy", backgrounds["Q2A"])
    _cache_metadata(cache)
    # Importing either dependency would fail, even if installed on the host.
    monkeypatch.setitem(sys.modules, "torch", None)
    monkeypatch.setitem(sys.modules, "transformers", None)
    metadata = extract_conditional_scores(tmp_path, max_backgrounds=1)
    assert metadata["status"] == "pilot_complete"
    assert metadata["completed_backgrounds"] == 1
    assert metadata["wt_complete"]
    assert (tmp_path / "esm/active.json").exists()


def _mock_inference_runtime(monkeypatch, revision="mock-revision"):
    """Small ndarray-backed runtime to exercise resume without model downloads."""
    class Tensor(np.ndarray):
        def __new__(cls, values, dtype=None):
            return np.asarray(values, dtype=dtype).view(cls)

        def float(self):
            return Tensor(self, dtype=np.float32)

        def index_select(self, dim, indices):
            return Tensor(np.take(np.asarray(self), np.asarray(indices), axis=dim))

        def cpu(self):
            return self

        def numpy(self):
            return np.asarray(self)

    aa_ids = {aa: index for index, aa in enumerate(AMINO_ACIDS, start=10)}

    class Tokenizer:
        mask_token_id, unk_token_id, cls_token_id, eos_token_id = 99, 98, 0, 2

        def __call__(self, text, add_special_tokens=True):
            return {"input_ids": [0] + [aa_ids[aa] for aa in text.split()] + [2]}

        def convert_tokens_to_ids(self, aa):
            return aa_ids[aa]

    class Model:
        config = SimpleNamespace(_commit_hash=revision)

        def __init__(self):
            self.calls = []

        def to(self, device):
            return self

        def eval(self):
            return self

        def __call__(self, input_ids, attention_mask):
            self.calls.append(np.asarray(input_ids).copy())
            return SimpleNamespace(logits=Tensor(np.zeros((*input_ids.shape, 32))))

    model = Model()
    fake_torch = SimpleNamespace(
        cuda=SimpleNamespace(is_available=lambda: False), long=np.int64,
        tensor=lambda values, dtype=None, device=None: Tensor(values, dtype),
        as_tensor=lambda values, dtype=None, device=None: Tensor(values, dtype),
        arange=lambda size, device=None: Tensor(np.arange(size)),
        ones_like=lambda values: Tensor(np.ones_like(values)),
        inference_mode=nullcontext,
        log_softmax=lambda values, dim: Tensor(np.asarray(values) - np.log(np.exp(values).sum(axis=dim, keepdims=True))),
    )
    fake_transformers = SimpleNamespace(
        AutoTokenizer=SimpleNamespace(from_pretrained=lambda name: Tokenizer()),
        AutoModelForMaskedLM=SimpleNamespace(from_pretrained=lambda name: model),
    )
    monkeypatch.setitem(sys.modules, "torch", fake_torch)
    monkeypatch.setitem(sys.modules, "transformers", fake_transformers)
    return model, aa_ids


def test_partial_resume_scores_only_missing_masks_and_preserves_checkpoint(tmp_path, monkeypatch):
    model, aa_ids = _mock_inference_runtime(monkeypatch)
    cache = _cache_dir(tmp_path, DEFAULT_MODEL)
    wt = np.zeros((55, 20), dtype=np.float32)
    partial = np.full((55, 20), -2.0, dtype=np.float32)
    partial[0] = np.nan  # Own site must always remain unscored.
    partial[1] = np.nan  # Exactly one pending target, original site 3.
    _write_array(cache / "wt.npy", wt)
    _write_array(cache / "backgrounds/Q2A.npy", partial)
    _cache_metadata(cache, model_commit="mock-revision")
    metadata = extract_conditional_scores(tmp_path, max_backgrounds=1, allow_cpu=True)
    assert metadata["status"] == "pilot_complete"
    assert metadata["completed_backgrounds"] == 1
    assert len(model.calls) == 1
    assert model.calls[0].shape == (1, 57)
    assert model.calls[0][0, token_index(2)] == aa_ids["A"]
    assert model.calls[0][0, token_index(3)] == 99
    resumed = np.load(cache / "backgrounds/Q2A.npy")
    assert np.isnan(resumed[0]).all()
    assert np.isfinite(resumed[1]).all()
    np.testing.assert_array_equal(resumed[2:], partial[2:])
    np.testing.assert_array_equal(np.load(cache / "wt.npy"), wt)
    assert metadata["elapsed_seconds"] >= 3.0
    assert not list(cache.rglob("*.tmp"))


def test_changed_model_revision_rejects_mixing_into_partial_cache(tmp_path, monkeypatch):
    model, _ = _mock_inference_runtime(monkeypatch, revision="new-revision")
    cache = _cache_dir(tmp_path, DEFAULT_MODEL)
    _write_array(cache / "wt.npy", np.zeros((55, 20), dtype=np.float32))
    partial = np.full((55, 20), np.nan, dtype=np.float32)
    partial[2] = -2.0
    _write_array(cache / "backgrounds/Q2A.npy", partial)
    _cache_metadata(cache, model_commit="old-revision")
    with pytest.raises(ValueError, match="revision differs"):
        extract_conditional_scores(tmp_path, max_backgrounds=1, allow_cpu=True)
    assert not model.calls
    np.testing.assert_array_equal(np.load(cache / "backgrounds/Q2A.npy"), partial)
    metadata = json.loads((cache / "metadata.json").read_text(encoding="utf-8"))
    assert metadata["model_commit"] == "old-revision"
    assert metadata["status"] == "error"
