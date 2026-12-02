"""Download and validate Olson et al.'s experimental GB1 landscape.

Assay numbering is 2..56; sequence offsets are 0..54. The supplied single
fitnesses are retained. Double fitness is the documented pseudocount-one,
WT-normalized selection enrichment, not an AlphaFold confidence score.
"""
from __future__ import annotations

import hashlib
import json
import math
from datetime import datetime, timezone
from pathlib import Path
from urllib.request import Request, urlopen

import numpy as np
import openpyxl
import pandas as pd

SEQUENCE = "QYKLILNGKTLKGETTTEAVDAATAEKVFKQYANDNGVDGEWTYDDATKTFTVTE"
SOURCE = "https://raw.githubusercontent.com/jbkinney/mavenn/master/mavenn/examples/datasets/raw/gb1_raw.xlsx"
ORIGINAL_SOURCE = "https://ars.els-cdn.com/content/image/1-s2.0-S0960982214012688-mmc2.xlsx"
DOCUMENTATION = "https://mavenn.readthedocs.io/en/latest/datasets/dataset_gb1.html"


def download_raw(data_dir: Path | str) -> Path:
    data_dir = Path(data_dir)
    target = data_dir / "raw" / "gb1_raw.xlsx"
    target.parent.mkdir(parents=True, exist_ok=True)
    if not target.exists():
        request = Request(SOURCE, headers={"User-Agent": "SecondSite/0.1 research reproducibility"})
        temp = target.with_suffix(".download")
        with urlopen(request, timeout=120) as response, temp.open("wb") as handle:
            while chunk := response.read(1024 * 1024):
                handle.write(chunk)
        temp.replace(target)
    digest = hashlib.sha256(target.read_bytes()).hexdigest()
    manifest_path = target.parent / "provenance.json"
    if manifest_path.exists():
        expected = json.loads(manifest_path.read_text(encoding="utf-8"))["sha256"]
        if expected != digest:
            raise ValueError("Raw data SHA256 differs from the saved provenance manifest")
    else:
        manifest_path.write_text(json.dumps({
            "source": SOURCE, "original_source": ORIGINAL_SOURCE,
            "documentation": DOCUMENTATION, "sha256": digest,
            "bytes": target.stat().st_size,
            "retrieved_utc": datetime.now(timezone.utc).isoformat(),
            "attribution": "Olson, Wu & Sun, Current Biology (2014); MAVE-NN reformatted workbook",
            "note": "Existing published experiments. No new wet-lab measurements.",
        }, indent=2), encoding="utf-8")
    return target


def prepare_data(data_dir: Path | str, force: bool = False) -> tuple[pd.DataFrame, dict]:
    data_dir = Path(data_dir)
    processed = data_dir / "processed"
    processed.mkdir(parents=True, exist_ok=True)
    output = processed / "pairs.csv.gz"
    metadata_path = processed / "metadata.json"
    raw_path = download_raw(data_dir)
    if output.exists() and metadata_path.exists() and not force:
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        if metadata["raw_sha256"] != hashlib.sha256(raw_path.read_bytes()).hexdigest():
            raise ValueError("Processed cache does not match raw data")
        if metadata.get("cache_schema_version") == 2:
            return pd.read_csv(output, float_precision="round_trip"), metadata
    wb = openpyxl.load_workbook(raw_path, read_only=True, data_only=True)
    wt_rows = wb["wild_type"].iter_rows(values_only=True)
    wt_header = [str(v).strip() for v in next(wt_rows)]
    wt_row = dict(zip(wt_header, next(wt_rows)))
    wt_input, wt_selected = float(wt_row["Input Count"]), float(wt_row["Selection Count"])
    wt_ratio = (wt_selected + 1.0) / (wt_input + 1.0)
    rows = wb["double_mutants"].iter_rows(values_only=True)
    header = [str(v).strip() for v in next(rows)]
    frame = pd.DataFrame(rows, columns=header).rename(columns={
        "Mut1 WT amino acid": "wt_a", "Mut1 Position": "site_a", "Mut1 Mutation": "mut_a",
        "Mut2 WT amino acid": "wt_b", "Mut2 Position": "site_b", "Mut2 Mutation": "mut_b",
        "Input Count": "input_count", "Selection Count": "selected_count",
        "Mut1 Fitness": "single_a", "Mut2 Fitness": "single_b",
    })
    single_rows = wb["single_mutants"].iter_rows(values_only=True)
    single_header = [str(v).strip() for v in next(single_rows)]
    single_counts = pd.DataFrame(single_rows, columns=single_header)
    wb.close()
    expected = ["wt_a", "site_a", "mut_a", "wt_b", "site_b", "mut_b", "input_count", "selected_count", "single_a", "single_b"]
    frame = frame[expected].copy()
    if frame.isna().any().any():
        raise ValueError("Missing source cells require explicit handling")
    for col in ["site_a", "site_b", "input_count", "selected_count"]:
        frame[col] = pd.to_numeric(frame[col]).astype(int)
    for col in ["single_a", "single_b"]:
        frame[col] = pd.to_numeric(frame[col]).astype(float)
        if (frame[col] < 0).any():
            raise ValueError("Negative supplied single-mutant fitness")
    for suffix in ["a", "b"]:
        if not frame[f"site_{suffix}"].between(2, 56).all():
            raise ValueError("Unexpected assay numbering")
        expected_wt = frame[f"site_{suffix}"].map(lambda site: SEQUENCE[site - 2])
        if not expected_wt.eq(frame[f"wt_{suffix}"]).all():
            raise ValueError("Source sequence and mutation numbering disagree")
        if frame[f"wt_{suffix}"].eq(frame[f"mut_{suffix}"]).any():
            raise ValueError("Non-mutation in source")
    if frame.site_a.eq(frame.site_b).any():
        raise ValueError("Two substitutions at the same position")
    # Canonical order is important: unordered pairs must not cross folds twice.
    reverse = frame.site_a.gt(frame.site_b)
    for name in ["site", "wt", "mut", "single"]:
        left, right = f"{name}_a", f"{name}_b"
        saved = frame.loc[reverse, left].copy()
        frame.loc[reverse, left] = frame.loc[reverse, right].to_numpy()
        frame.loc[reverse, right] = saved.to_numpy()
    for suffix in ["a", "b"]:
        frame[f"mutation_{suffix}"] = (frame[f"wt_{suffix}"] + frame[f"site_{suffix}"].astype(str) + frame[f"mut_{suffix}"])
    if frame.duplicated(["mutation_a", "mutation_b"]).any():
        raise ValueError("Duplicate unordered mutation pair")
    frame["double_fitness"] = (frame.selected_count + 1.0) / (frame.input_count + 1.0) / wt_ratio
    frame["log_fitness"] = np.log(frame.double_fitness)
    # Approximate count uncertainty only. Biological replication is unavailable.
    frame["se_log_fitness"] = np.sqrt(1.0 / (frame.selected_count + 1.0) + 1.0 / (frame.input_count + 1.0)
                                          + 1.0 / (wt_selected + 1.0) + 1.0 / (wt_input + 1.0))
    frame["fitness_count_lower95"] = np.exp(frame.log_fitness - 1.96 * frame.se_log_fitness)
    single_parts = [frame[[f"mutation_{s}", f"site_{s}", f"single_{s}"]].rename(columns={f"mutation_{s}": "mutation", f"site_{s}": "site", f"single_{s}": "fitness"}) for s in ["a", "b"]]
    all_singles = pd.concat(single_parts, ignore_index=True)
    if (all_singles.groupby("mutation").fitness.nunique() > 1).any():
        raise ValueError("Conflicting repeated single-mutant measurements")
    singles = all_singles.drop_duplicates("mutation").sort_values(["site", "mutation"])
    if len(singles) != 1045:
        raise ValueError(f"Expected 1045 singles, got {len(singles)}")
    single_counts["mutation"] = (single_counts["WT amino acid"] + single_counts["Position"].astype(str) + single_counts["Mutation"])
    singles = singles.merge(single_counts[["mutation", "Input Count", "Selection Count"]].rename(columns={
        "Input Count": "input_count", "Selection Count": "selected_count"}), on="mutation", validate="one_to_one")
    if singles.input_count.min() < 20:
        raise ValueError("Some single effects have input count below the declared quality minimum")
    singles.to_csv(processed / "singles.csv", index=False)
    metadata = {
        "cache_schema_version": 2, "sequence": SEQUENCE, "sequence_length": len(SEQUENCE), "assay_sites": [2, 56],
        "raw_pairs": len(frame), "single_mutations": len(singles), "wt_input_count": wt_input,
        "wt_selected_count": wt_selected, "wt_enrichment_pseudocount1": wt_ratio,
        "raw_sha256": hashlib.sha256(raw_path.read_bytes()).hexdigest(),
        "minimum_single_input_count": int(singles.input_count.min()),
        "fitness_definition": "(selected+1)/(input+1) normalized by WT (selected+1)/(input+1)",
        "single_fitness_definition": "Supplied experimental Mut1 Fitness/Mut2 Fitness; no imputation",
        "uncertainty": "Poisson count approximation; excludes biological replication and single-fitness uncertainty",
        "source": SOURCE, "documentation": DOCUMENTATION,
    }
    frame.to_csv(output, index=False, compression="gzip")
    metadata_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    return frame, metadata


def viability_report(pairs: pd.DataFrame, output_dir: Path | str) -> dict:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for min_count in [10, 20, 50]:
        valid = pairs.loc[pairs.input_count >= min_count]
        for damage in [0.10, 0.25]:
            for rescue in [0.50, 0.80]:
                parent_entries = []
                for s, t in [("a", "b"), ("b", "a")]:
                    selected = valid.loc[valid[f"single_{s}"] <= damage]
                    temp = pd.DataFrame({"parent": selected[f"mutation_{s}"],
                                         "rescued": selected.double_fitness >= rescue,
                                         "count_supported_rescue": selected.fitness_count_lower95 >= rescue})
                    parent_entries.append(temp)
                oriented = pd.concat(parent_entries, ignore_index=True)
                parents = oriented.groupby("parent").agg(candidates=("rescued", "size"), any_rescue=("rescued", "max"), any_count_supported=("count_supported_rescue", "max"))
                rows.append({"min_input_count": min_count, "damage_threshold": damage,
                             "rescue_threshold": rescue, "valid_pairs": len(valid),
                             "eligible_damaged_parents": len(parents),
                             "parents_with_rescue": int(parents.any_rescue.sum()),
                             "parents_with_count_supported_rescue": int(parents.any_count_supported.sum()),
                             "rescue_upper_bound": float(parents.any_rescue.mean()),
                             "rescuing_oriented_pairs": int(oriented.rescued.sum()),
                             "both_harmful_rescue_pairs": int(((valid.single_a <= damage) & (valid.single_b <= damage) & (valid.double_fitness >= rescue)).sum())})
    sensitivity = pd.DataFrame(rows)
    sensitivity.to_csv(output_dir / "viability_sensitivity.csv", index=False)
    main = sensitivity.loc[(sensitivity.min_input_count == 20) & (sensitivity.damage_threshold == 0.25) & (sensitivity.rescue_threshold == 0.5)].iloc[0].to_dict()
    main.update({"status": "data viable" if main["parents_with_rescue"] >= 30 else "limited rescue support",
                 "interpretation": "Published binding selection, retrospective rescue; threshold recovery does not by itself establish epistasis or mechanism."})
    (output_dir / "viability.json").write_text(json.dumps(main, indent=2), encoding="utf-8")
    return main
