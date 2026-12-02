"""Reproducible project commands; no external account or GPU required."""
from __future__ import annotations

import argparse
import json
import platform
import sys
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description="SecondSite: experimental GB1 rescue ranking")
    parser.add_argument("command", choices=["prepare", "benchmark", "report", "recommend", "esm"])
    parser.add_argument("--data", default="data", help="Data cache directory")
    parser.add_argument("--results", default="results/primary", help="Benchmark output directory")
    parser.add_argument("--iterations", type=int, default=200)
    parser.add_argument("--parent", help="Damaging mutation in original Olson numbering, e.g. a value from singles.csv")
    parser.add_argument("--model", default="structure_added")
    parser.add_argument("--with-esm", action="store_true", help="Require completed optional language-model cache")
    parser.add_argument("--esm-model", default="facebook/esm2_t30_150M_UR50D")
    parser.add_argument("--max-hours", type=float, default=6.0)
    args = parser.parse_args()
    from .data import prepare_data, viability_report
    if args.command == "report":
        from .report import make_report
        print(make_report(Path.cwd(), args.results))
        return
    if args.command == "recommend":
        import pandas as pd
        if not args.parent:
            parser.error("--parent is required for recommend")
        table = pd.read_csv(Path(args.results) / "top_candidates.csv.gz")
        method_col = "model" if "model" in table else "method"
        chosen = table.loc[(table.mutation_a == args.parent) & (table[method_col] == args.model)]
        if chosen.empty:
            parser.error("No out-of-fold recommendations for this parent/model; consult per_parent.csv")
        print("Retrospective held-out recommendations; observed binding is published experimental data.")
        print(chosen.head(5).to_string(index=False))
        return
    if args.command == "esm":
        from .esm import extract_conditional_scores
        print(json.dumps(extract_conditional_scores(args.data, model_name=args.esm_model, max_hours=args.max_hours), indent=2))
        return
    pairs, metadata = prepare_data(args.data)
    if args.command == "prepare":
        print(json.dumps({"data": metadata, "viability": viability_report(pairs, Path(args.results).parent / "viability")}, indent=2))
        return
    from .structure import load_structural_features
    from .evaluation import run_benchmark
    sf, sm = load_structural_features(Path(args.data) / "structure")
    destination = Path(args.results)
    destination.mkdir(parents=True, exist_ok=True)
    (destination / "data_manifest.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    (destination / "structure_manifest.json").write_text(json.dumps(sm, indent=2), encoding="utf-8")
    import importlib.metadata
    versions = {p: importlib.metadata.version(p) for p in ["numpy", "pandas", "scipy", "scikit-learn", "matplotlib", "openpyxl"]}
    (destination / "environment.json").write_text(json.dumps({"python": sys.version, "platform": platform.platform(), "packages": versions}, indent=2), encoding="utf-8")
    extra = None
    if args.with_esm:
        from .esm import build_pair_features
        extra = build_pair_features(pairs, args.data)
        if "esm_complete" not in extra or not extra.esm_complete.all():
            parser.error("ESM cache is incomplete; resume inference before running --with-esm. No candidate pools were dropped.")
    kwargs = {"pair_features": extra} if extra is not None else {}
    result = run_benchmark(pairs, sf, destination, max_iter=args.iterations, **kwargs)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
