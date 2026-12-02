"""Build the small source packet and an optional self-contained private Kaggle job.

This script prepares files only. It never authenticates, uploads, or starts a job.
"""
from __future__ import annotations
import argparse
import base64
import hashlib
import json
from pathlib import Path
import zipfile


def package(root: Path, destination: Path) -> dict:
    destination.parent.mkdir(parents=True, exist_ok=True)
    members = []
    for directory in ["secondsite", "tests", "docs", "notebooks", "scripts"]:
        members.extend(p for p in (root / directory).rglob("*") if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc")
    members.extend(root / name for name in ["pyproject.toml", "README.md", "LICENSE", ".gitignore"])
    with zipfile.ZipFile(destination, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for member in sorted(members):
            archive.write(member, member.relative_to(root).as_posix())
    return {"path": str(destination), "bytes": destination.stat().st_size,
            "sha256": hashlib.sha256(destination.read_bytes()).hexdigest(), "files": len(members)}


def research_package(root: Path, source_packet: Path) -> dict:
    """Bundle inspected results and frozen scores separately from the tiny source input."""
    destination = root.parent / "secondsite-research.zip"
    members = []
    for directory in ["results/primary_with_scores", "results/esm-150m", "results/esm-direct", "results/viability", "data/esm", "kaggle"]:
        members.extend(p for p in (root / directory).rglob("*") if p.is_file() and "__pycache__" not in p.parts)
    with zipfile.ZipFile(destination, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        with zipfile.ZipFile(source_packet) as source:
            for name in source.namelist():
                archive.writestr("secondsite/" + name, source.read(name))
        for member in sorted(members):
            archive.write(member, "secondsite/" + member.relative_to(root).as_posix())
    return {"path": str(destination), "bytes": destination.stat().st_size,
            "sha256": hashlib.sha256(destination.read_bytes()).hexdigest(),
            "note": "Source plus inspected results, complete score tables and ESM numerical cache; raw experimental workbook is downloaded on demand."}


def kaggle_job(packet: Path, job_dir: Path, owner: str) -> None:
    job_dir.mkdir(parents=True, exist_ok=True)
    encoded = base64.b64encode(packet.read_bytes()).decode("ascii")
    source = '''# Generated from the reviewed SecondSite source packet. Private bounded compute.
import os, sys, io, json, base64, zipfile, subprocess, shutil, time
from pathlib import Path
os.environ["TOKENIZERS_PARALLELISM"] = "false"
os.environ["OMP_NUM_THREADS"] = "4"
root = Path("/kaggle/working/secondsite")
root.mkdir(parents=True, exist_ok=True)
payload = base64.b64decode("__PAYLOAD__")
with zipfile.ZipFile(io.BytesIO(payload)) as archive:
    for info in archive.infolist():
        target = (root / info.filename).resolve()
        if root.resolve() not in target.parents:
            raise ValueError("Unsafe source archive member")
    archive.extractall(root)
print("Source packet SHA256:", __import__("hashlib").sha256(payload).hexdigest(), flush=True)
subprocess.check_call([sys.executable, "-m", "pip", "install", "-q", "-e", str(root) + "[protein_lm]"])
sys.path.insert(0, str(root))
os.chdir(root)
import torch
torch.set_num_threads(4)
if not torch.cuda.is_available():
    raise RuntimeError("GPU requested but CUDA unavailable; refusing an unbounded CPU fallback")
print("GPU:", torch.cuda.get_device_name(0), "device count:", torch.cuda.device_count(), flush=True)
from secondsite.data import prepare_data, viability_report
from secondsite.esm import extract_conditional_scores, build_pair_features
from secondsite.structure import load_structural_features
from secondsite.evaluation import run_benchmark, analyze_subgroups
from secondsite.report import make_report
pairs, data_manifest = prepare_data(root / "data")
print("Prepared", len(pairs), "experimental pairs", flush=True)
viability_report(pairs, root / "results/viability")
sf, structure_manifest = load_structural_features(root / "data/structure")
print("Starting label-independent ESM-2-150M conditional scoring; cumulative inference cap 2 hours", flush=True)
metadata = extract_conditional_scores(root / "data", batch_size=64, max_hours=2.0)
print("ESM status:", json.dumps(metadata), flush=True)
cache_packet = shutil.make_archive("/kaggle/working/secondsite-esm-cache", "zip", root_dir=root / "data", base_dir="esm")
if metadata.get("all_backgrounds_complete"):
    extra = build_pair_features(pairs, root / "data")
    if not extra.esm_complete.all():
        raise ValueError("Incomplete ESM candidate coverage")
    result = root / "results/esm-150m"
    result.mkdir(parents=True, exist_ok=True)
    (result / "data_manifest.json").write_text(json.dumps(data_manifest, indent=2))
    (result / "structure_manifest.json").write_text(json.dumps(structure_manifest, indent=2))
    (result / "esm_manifest.json").write_text(json.dumps(metadata, indent=2))
    metrics = run_benchmark(pairs, sf, result, max_iter=200, pair_features=extra)
    analyze_subgroups(result)
    make_report(root, result)
    print("BENCHMARK SUMMARY:", json.dumps(metrics["models"]), flush=True)
    shutil.make_archive("/kaggle/working/secondsite-esm-results", "zip", root_dir=root, base_dir="results")
else:
    print("Time-limited partial cache retained. No complete ESM comparison claimed.", flush=True)
print("Finished. Cache archive:", cache_packet, flush=True)
'''.replace("__PAYLOAD__", encoded)
    (job_dir / "secondsite_gpu.py").write_text(source, encoding="utf-8")
    (job_dir / "kernel-metadata.json").write_text(json.dumps({
        "id": f"{owner}/secondsite-gb1-rescue-esm150m", "title": "SecondSite GB1 Rescue ESM150M",
        "code_file": "secondsite_gpu.py", "language": "python", "kernel_type": "script",
        "is_private": True, "enable_gpu": True, "enable_internet": True,
        "machine_shape": "NvidiaL4", "dataset_sources": [], "competition_sources": [], "kernel_sources": [],
    }, indent=2), encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--owner", help="Prepare a private job under this Kaggle owner, without uploading")
    parser.add_argument("--with-results", action="store_true", help="Also bundle inspected results and caches for offline review")
    args = parser.parse_args()
    root = args.root.resolve()
    packet = root.parent / "secondsite-source.zip"
    print(json.dumps(package(root, packet), indent=2))
    if args.owner:
        kaggle_job(packet, root / "kaggle", args.owner)
    if args.with_results:
        print(json.dumps(research_package(root, packet), indent=2))
