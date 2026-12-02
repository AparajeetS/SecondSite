"""Optional, resumable ESM-2 covariates; never read double-mutant labels.

The cached value at each target site is the masked-token log probability of
each standard amino acid, with the focal background substitution retained.
The background's own site is deliberately left NaN: masking it would remove
the mutation whose context we intend to preserve. These are sequence-model
covariates, not measured binding, folding confidence, or validated rescue.
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import re
import time
from datetime import datetime, timezone
from typing import Mapping, Sequence

import numpy as np
import pandas as pd

from .data import SEQUENCE

DEFAULT_MODEL = "facebook/esm2_t30_150M_UR50D"
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
FEATURE_COLUMNS = ("esm_cond_a", "esm_cond_b", "esm_wt_a", "esm_wt_b", "esm_interaction")
_MUTATION = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])([0-9]+)([ACDEFGHIKLMNPQRSTVWY])$")
_SHAPE = (len(SEQUENCE), len(AMINO_ACIDS))


def _parse_mutation(mutation: str) -> tuple[str, int, str]:
    match = _MUTATION.fullmatch(str(mutation))
    if match is None:
        raise ValueError(f"Invalid mutation key: {mutation!r}")
    wt, raw_site, mutant = match.groups()
    site = int(raw_site)
    if not 2 <= site <= len(SEQUENCE) + 1 or SEQUENCE[site - 2] != wt:
        raise ValueError(f"Mutation {mutation!r} disagrees with GB1 sites 2..56")
    if wt == mutant:
        raise ValueError("A background must contain a genuine substitution")
    return wt, site, mutant


def token_index(assay_site: int) -> int:
    """ESM token index: CLS=0, original GB1 site 2=1, site 56=55."""
    if isinstance(assay_site, bool) or int(assay_site) != assay_site or not 2 <= assay_site <= 56:
        raise ValueError("assay_site must be an integer in 2..56")
    return int(assay_site) - 1


def mutate_background(mutation: str) -> str:
    """Return the 55-residue sequence with exactly one retained substitution."""
    _, site, mutant = _parse_mutation(mutation)
    return SEQUENCE[:site - 2] + mutant + SEQUENCE[site - 1:]


def masked_token_rows(
    wt_tokens: np.ndarray,
    target_sites: Sequence[int],
    mask_token_id: int,
    aa_token_ids: Mapping[str, int],
    background: str | None = None,
) -> np.ndarray:
    """Build one single-mask row per target; retain the background elsewhere.

    This numpy-only helper makes mask indexing and preservation independently
    testable without torch, transformers, a GPU, or downloaded weights.
    """
    tokens = np.asarray(wt_tokens)
    if tokens.shape != (len(SEQUENCE) + 2,):
        raise ValueError("Expected 55 amino-acid tokens between CLS and EOS")
    if set(aa_token_ids) != set(AMINO_ACIDS) or len(set(aa_token_ids.values())) != 20:
        raise ValueError("A unique token ID is required for each standard amino acid")
    expected = np.array([aa_token_ids[aa] for aa in SEQUENCE])
    if not np.array_equal(tokens[1:-1], expected):
        raise ValueError("Tokenization does not match one token per GB1 residue")
    if mask_token_id in aa_token_ids.values():
        raise ValueError("The mask token must differ from amino-acid tokens")
    targets = [int(token_index(site)) for site in target_sites]
    rows = np.tile(tokens, (len(targets), 1))
    if background is not None:
        _, site, mutant = _parse_mutation(background)
        background_index = token_index(site)
        if background_index in targets:
            raise ValueError("Masking the focal site would erase the retained mutation")
        rows[:, background_index] = aa_token_ids[mutant]
    if targets:
        rows[np.arange(len(targets)), targets] = mask_token_id
    return rows.astype(np.int64, copy=False)


def _background_keys() -> list[str]:
    # Full deterministic sequence-only enumeration: no selection using fitness.
    return [f"{wt}{site}{mutant}" for site, wt in enumerate(SEQUENCE, start=2)
            for mutant in AMINO_ACIDS if mutant != wt]


def _cache_dir(data_dir: Path | str, model_name: str) -> Path:
    key = hashlib.sha256(model_name.encode("utf-8")).hexdigest()[:16]
    return Path(data_dir) / "esm" / key


def _write_json(path: Path, value: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temporary.replace(path)


def _write_array(path: Path, value: np.ndarray) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("wb") as handle:
        np.save(handle, np.asarray(value, dtype=np.float32), allow_pickle=False)
    temporary.replace(path)


def _read_array(path: Path) -> np.ndarray:
    if not path.exists():
        return np.full(_SHAPE, np.nan, dtype=np.float32)
    values = np.load(path, allow_pickle=False)
    if values.shape != _SHAPE or np.isinf(values).any():
        raise ValueError(f"Invalid ESM cache array: {path}")
    return np.asarray(values, dtype=np.float32)


def _complete(array: np.ndarray, background: str | None = None) -> bool:
    required = np.ones(len(SEQUENCE), dtype=bool)
    if background is not None:
        required[_parse_mutation(background)[1] - 2] = False
    return bool(np.isfinite(array[required]).all())


def extract_conditional_scores(
    data_dir: Path | str,
    model_name: str = DEFAULT_MODEL,
    batch_size: int = 64,
    max_hours: float = 6,
    max_backgrounds: int | None = None,
    *,
    allow_cpu: bool = False,
) -> dict:
    """Cache WT and single-mutant masked log probabilities with a time budget.

    The default skips computation on a CPU-only machine. Install the optional
    ``protein_lm`` dependencies to use this function. Inference is optional and
    never starts on module import. ``max_backgrounds=8`` is a label-independent
    pilot, not a complete benchmark. Re-running resumes completed mask rows.

    ``max_hours`` caps cumulative wall time for this model cache, including
    loading, across calls. It is checked before model work and between batches;
    an in-flight batch/download can overrun. One background is checkpointed
    atomically after every batch. Copy the cache out of Kaggle before ending
    a session if you want to resume it in a new Kaggle session.
    """
    if batch_size < 1 or int(batch_size) != batch_size:
        raise ValueError("batch_size must be a positive integer")
    if not math.isfinite(max_hours) or max_hours <= 0:
        raise ValueError("max_hours must be finite and positive")
    if max_backgrounds is not None and (int(max_backgrounds) != max_backgrounds or max_backgrounds < 1):
        raise ValueError("max_backgrounds must be a positive integer or None")
    cache = _cache_dir(data_dir, model_name)
    manifest_path = cache / "metadata.json"
    if manifest_path.exists():
        metadata = json.loads(manifest_path.read_text(encoding="utf-8"))
        if metadata.get("model_name") != model_name or metadata.get("sequence") != SEQUENCE or metadata.get("amino_acids") != AMINO_ACIDS:
            raise ValueError("Existing ESM cache configuration is incompatible")
    else:
        metadata = {
            "schema_version": 1, "model_name": model_name, "sequence": SEQUENCE,
            "amino_acids": AMINO_ACIDS, "assay_sites": [2, 56],
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "elapsed_seconds": 0.0, "total_backgrounds": 1045,
            "uses_dms_labels": False,
            "definition": "Masked-site log probabilities; one fixed background mutation retained at every other masked target",
            "self_site": "NaN: own-site masking would remove the background substitution",
            "interpretation": "Sequence-model covariates, not experimental rescue or AlphaFold inference",
        }
    requested = _background_keys()[:max_backgrounds]
    metadata.update({"requested_backgrounds": len(requested), "batch_size": int(batch_size),
                     "max_hours": float(max_hours), "pilot": len(requested) < 1045})
    elapsed_before = float(metadata.get("elapsed_seconds", 0.0))
    started = time.monotonic()
    cap = float(max_hours) * 3600.0

    def out_of_time() -> bool:
        return elapsed_before + time.monotonic() - started >= cap

    def save_status(status: str) -> dict:
        completed = [key for key in _background_keys()
                     if _complete(_read_array(cache / "backgrounds" / f"{key}.npy"), key)]
        metadata.update({"status": status, "completed_backgrounds": len(completed),
                         "completed_keys": completed,
                         "all_backgrounds_complete": len(completed) == 1045,
                         "wt_complete": _complete(_read_array(cache / "wt.npy")),
                         "elapsed_seconds": elapsed_before + time.monotonic() - started,
                         "updated_utc": datetime.now(timezone.utc).isoformat()})
        _write_json(manifest_path, metadata)
        if metadata["wt_complete"]:
            _write_json(Path(data_dir) / "esm" / "active.json", {"cache_key": cache.name, "model_name": model_name})
        return metadata

    # Complete caches are reusable on CPU without either optional dependency.
    # Check this before the CUDA guard, which applies only to new computation.
    if _complete(_read_array(cache / "wt.npy")) and all(
        _complete(_read_array(cache / "backgrounds" / f"{key}.npy"), key) for key in requested
    ):
        return save_status("pilot_complete" if len(requested) < 1045 else "complete")
    if out_of_time():
        return save_status("time_budget_exhausted")

    try:
        import torch
    except ImportError as exc:
        raise RuntimeError("Install secondsite[protein_lm] to run optional ESM inference") from exc
    if not torch.cuda.is_available() and not allow_cpu:
        metadata.update({"device": "cpu", "note": "No model download or inference; CPU fallback must be explicitly enabled"})
        return save_status("skipped_no_cuda")
    device = "cuda" if torch.cuda.is_available() else "cpu"
    metadata["device"] = device
    if device == "cuda":
        metadata["gpu_name"] = torch.cuda.get_device_name(0)

    try:
        from transformers import AutoModelForMaskedLM, AutoTokenizer

        tokenizer = AutoTokenizer.from_pretrained(model_name)
        model = AutoModelForMaskedLM.from_pretrained(model_name).to(device).eval()
        commit = getattr(model.config, "_commit_hash", None)
        if metadata.get("model_commit") and metadata["model_commit"] != commit:
            raise ValueError("Model revision differs from cached inference; use a new cache")
        metadata["model_commit"] = commit
        metadata["precision"] = "CUDA fp16 autocast; float32 log_softmax" if device == "cuda" else "float32"
        encoded = np.asarray(tokenizer(" ".join(SEQUENCE), add_special_tokens=True)["input_ids"], dtype=np.int64)
        aa_ids = {aa: int(tokenizer.convert_tokens_to_ids(aa)) for aa in AMINO_ACIDS}
        if tokenizer.mask_token_id is None or tokenizer.unk_token_id in aa_ids.values():
            raise ValueError("Tokenizer lacks required standard amino-acid or mask tokens")
        # Validate the special-token and per-residue indexing before any inference.
        if len(encoded) != 57 or encoded[0] != tokenizer.cls_token_id or encoded[-1] != tokenizer.eos_token_id:
            raise ValueError("Unexpected ESM CLS/residue/EOS token layout")
        masked_token_rows(encoded, [2], int(tokenizer.mask_token_id), aa_ids)
        aa_indices = torch.tensor(list(aa_ids.values()), dtype=torch.long, device=device)

        def fill(path: Path, background: str | None = None) -> bool:
            array = _read_array(path)
            sites = [site for site in range(2, 57)
                     if not np.isfinite(array[site - 2]).all()
                     and (background is None or site != _parse_mutation(background)[1])]
            for offset in range(0, len(sites), int(batch_size)):
                if out_of_time():
                    return False
                targets = sites[offset:offset + int(batch_size)]
                token_rows = masked_token_rows(encoded, targets, int(tokenizer.mask_token_id), aa_ids, background)
                input_ids = torch.as_tensor(token_rows, dtype=torch.long, device=device)
                positions = torch.tensor([token_index(site) for site in targets], dtype=torch.long, device=device)
                with torch.inference_mode():
                    if device == "cuda":
                        with torch.autocast(device_type="cuda", dtype=torch.float16):
                            logits = model(input_ids=input_ids, attention_mask=torch.ones_like(input_ids)).logits
                    else:
                        logits = model(input_ids=input_ids, attention_mask=torch.ones_like(input_ids)).logits
                    masked_logits = logits[torch.arange(len(targets), device=device), positions].float()
                    values = torch.log_softmax(masked_logits, dim=-1).index_select(-1, aa_indices)
                    values = values.cpu().numpy()
                if not np.isfinite(values).all():
                    raise FloatingPointError("Non-finite ESM output; cached prior batches remain intact")
                array[np.asarray(targets) - 2] = values
                _write_array(path, array)
                # Commit time accounting after each completed batch for resumability.
                metadata["elapsed_seconds"] = elapsed_before + time.monotonic() - started
                metadata["status"] = "running"
                _write_json(manifest_path, metadata)
            return True

        if not fill(cache / "wt.npy"):
            return save_status("time_budget_exhausted")
        for background in requested:
            if not fill(cache / "backgrounds" / f"{background}.npy", background):
                return save_status("time_budget_exhausted")
        return save_status("pilot_complete" if len(requested) < 1045 else "complete")
    except BaseException as exc:
        metadata["last_error_type"] = type(exc).__name__
        save_status("interrupted" if isinstance(exc, KeyboardInterrupt) else "error")
        raise


def pair_scores_from_arrays(
    mutation_a: str,
    mutation_b: str,
    wt_log_probs: np.ndarray,
    background_log_probs: Mapping[str, np.ndarray],
) -> dict[str, float]:
    """Compute symmetric conditional log-odds covariates from mocked/cache data.

    cond_a scores mutation a with b retained; cond_b scores b with a retained.
    interaction is their mean change relative to the WT-background log odds.
    """
    wt_a, site_a, mut_a = _parse_mutation(mutation_a)
    wt_b, site_b, mut_b = _parse_mutation(mutation_b)
    if site_a == site_b:
        raise ValueError("A compensatory substitution must be at a different site")
    if np.asarray(wt_log_probs).shape != _SHAPE:
        raise ValueError("WT log probabilities must have shape (55, 20)")

    def odds(array: np.ndarray | None, wt: str, site: int, mutant: str) -> float:
        if array is None:
            return float("nan")
        if np.asarray(array).shape != _SHAPE:
            raise ValueError("Background log probabilities must have shape (55, 20)")
        return float(array[site - 2, AMINO_ACIDS.index(mutant)] - array[site - 2, AMINO_ACIDS.index(wt)])

    wt_score_a = odds(wt_log_probs, wt_a, site_a, mut_a)
    wt_score_b = odds(wt_log_probs, wt_b, site_b, mut_b)
    cond_a = odds(background_log_probs.get(mutation_b), wt_a, site_a, mut_a)
    cond_b = odds(background_log_probs.get(mutation_a), wt_b, site_b, mut_b)
    return {"esm_cond_a": cond_a, "esm_cond_b": cond_b,
            "esm_wt_a": wt_score_a, "esm_wt_b": wt_score_b,
            "esm_interaction": 0.5 * ((cond_a - wt_score_a) + (cond_b - wt_score_b))}


def build_pair_features(pairs: pd.DataFrame, data_dir: Path | str) -> pd.DataFrame:
    """Return one canonical feature row per observed unordered mutation pair.

    Only mutation keys/site columns are inspected, never DMS outcomes or counts.
    Partial/pilot caches produce explicit missing values plus esm_complete=False;
    they must not be presented as a complete benchmark or silently drop parents.
    """
    if not {"mutation_a", "mutation_b"}.issubset(pairs.columns):
        raise ValueError("Pairs require mutation_a and mutation_b")
    active_path = Path(data_dir) / "esm" / "active.json"
    if not active_path.exists():
        raise FileNotFoundError("No active ESM cache; run optional extract_conditional_scores first")
    active = json.loads(active_path.read_text(encoding="utf-8"))
    cache = _cache_dir(data_dir, active["model_name"])
    if cache.name != active.get("cache_key"):
        raise ValueError("Active ESM cache key disagrees with its model")
    metadata = json.loads((cache / "metadata.json").read_text(encoding="utf-8"))
    if metadata.get("sequence") != SEQUENCE or metadata.get("amino_acids") != AMINO_ACIDS:
        raise ValueError("ESM cache does not match this assay")
    wt = _read_array(cache / "wt.npy")
    if not _complete(wt):
        raise ValueError("WT masked-log-probability cache is incomplete")
    # Allocate <5 MB for all 1045 background arrays; no per-DMS-row model calls.
    backgrounds = {key: _read_array(cache / "backgrounds" / f"{key}.npy")
                   for key in _background_keys() if (cache / "backgrounds" / f"{key}.npy").exists()}
    columns = ["mutation_a", "mutation_b"] + [name for name in ("site_a", "site_b") if name in pairs]
    identities = pairs.loc[:, columns].copy()
    normalized = []
    for row in identities.itertuples(index=False):
        mutation_a, mutation_b = str(row.mutation_a), str(row.mutation_b)
        _, site_a, _ = _parse_mutation(mutation_a)
        _, site_b, _ = _parse_mutation(mutation_b)
        if site_a == site_b:
            raise ValueError("Pair mutations must be at different sites")
        for side, site in (("a", site_a), ("b", site_b)):
            if hasattr(row, f"site_{side}") and getattr(row, f"site_{side}") != site:
                raise ValueError("Site column disagrees with mutation key")
        if site_a > site_b:
            mutation_a, mutation_b, site_a, site_b = mutation_b, mutation_a, site_b, site_a
        normalized.append((mutation_a, mutation_b, site_a, site_b))
    canonical = pd.DataFrame(normalized, columns=["mutation_a", "mutation_b", "site_a", "site_b"]).drop_duplicates()
    values = [pair_scores_from_arrays(a, b, wt, backgrounds) for a, b in canonical[["mutation_a", "mutation_b"]].itertuples(index=False, name=None)]
    features = pd.concat([canonical.reset_index(drop=True), pd.DataFrame(values, columns=FEATURE_COLUMNS)], axis=1)
    features["esm_complete"] = np.isfinite(features[list(FEATURE_COLUMNS)]).all(axis=1)
    features.attrs["model_name"] = active["model_name"]
    features.attrs["uses_dms_labels"] = False
    features.attrs["complete_pair_fraction"] = float(features.esm_complete.mean()) if len(features) else 0.0
    return features
