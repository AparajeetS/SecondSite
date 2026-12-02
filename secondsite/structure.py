"""Verified AlphaFold reference geometry for the GB1 assay domain.

The structure is the SPG1_STRSG model distributed with ProteinGym v1.3,
not a new AlphaFold inference.  All geometry is calculated on the isolated
55-residue assay domain, rather than on the full-length protein G model.
"""

from __future__ import annotations

from collections import deque
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


ASSAY_SEQUENCE = "QYKLILNGKTLKGETTTEAVDAATAEKVFKQYANDNGVDGEWTYDDATKTFTVTE"
FIRST_ASSAY_SITE = 2
CONTACT_THRESHOLD_A = 8.0
EXPOSURE_RADIUS_A = 10.0
STRUCTURE_FILENAME = "SPG1_STRSG.pdb"
STRUCTURE_SHA256 = "91a324a521fde27e12757516606a349d6f7ab37b7249fdeecb3716667a4b8bb6"
ARCHIVE_SHA256 = "ed8611bf12cfb840ea1c2561be36254901008610a49b1be475e917b6c5d6d56a"
SOURCE_URL = "https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/ProteinGym_AF2_structures.zip"
SOURCE_MEMBER = "ProteinGym_AF2_structures/SPG1_STRSG.pdb"

_AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def _read_ca_records(path: Path) -> pd.DataFrame:
    """Read one CA per standard residue from the first PDB model.

    pLDDT is read from the model's B-factor field.  This interpretation is
    specific to this verified predicted structure, not experimental PDBs.
    """
    rows: list[dict] = []
    seen: set[tuple[str, int, str]] = set()
    for line in path.read_text(encoding="ascii").splitlines():
        if line.startswith("ENDMDL"):
            break
        if not line.startswith("ATOM  ") or line[12:16].strip() != "CA":
            continue
        if line[16] not in (" ", "A"):
            continue
        residue_name = line[17:20].strip()
        if residue_name not in _AA3:
            raise ValueError(f"Unsupported CA residue {residue_name!r}")
        chain, number, insertion = line[21], int(line[22:26]), line[26].strip()
        key = (chain, number, insertion)
        if key in seen:
            raise ValueError(f"Duplicate CA record for residue {key}")
        seen.add(key)
        rows.append({
            "chain": chain, "source_residue": number, "insertion_code": insertion,
            "aa": _AA3[residue_name],
            "x": float(line[30:38]), "y": float(line[38:46]),
            "z": float(line[46:54]), "plddt": float(line[60:66]),
        })
    if not rows:
        raise ValueError(f"No alpha-carbon coordinates in {path}")
    result = pd.DataFrame(rows)
    if not np.isfinite(result[["x", "y", "z", "plddt"]].to_numpy()).all():
        raise ValueError("Structure contains non-finite coordinates or pLDDT")
    if not result.plddt.between(0, 100).all():
        raise ValueError("Predicted confidence lies outside [0, 100]")
    return result


def _map_assay_domain(records: pd.DataFrame) -> pd.DataFrame:
    """Require one exact, contiguous sequence match; never guess an offset."""
    matches = []
    for _, chain in records.groupby("chain", sort=False):
        chain = chain.reset_index(drop=True)
        sequence = "".join(chain.aa)
        for start in range(len(sequence) - len(ASSAY_SEQUENCE) + 1):
            if sequence[start:start + len(ASSAY_SEQUENCE)] == ASSAY_SEQUENCE:
                matches.append(chain.iloc[start:start + len(ASSAY_SEQUENCE)].copy())
    if len(matches) != 1:
        raise ValueError(f"Expected one exact assay-sequence match, found {len(matches)}")
    domain = matches[0].reset_index(drop=True)
    if domain.insertion_code.astype(bool).any():
        raise ValueError("Insertion codes require an explicit mapping review")
    if not np.all(np.diff(domain.source_residue.to_numpy()) == 1):
        raise ValueError("Assay sequence does not have contiguous source residue numbers")
    domain.insert(0, "assay_site", np.arange(FIRST_ASSAY_SITE, FIRST_ASSAY_SITE + len(domain)))
    return domain


def _pair_features(domain: pd.DataFrame) -> pd.DataFrame:
    """Compute rotation/translation invariant features on the cropped domain.

    exposure is an inverse CA-neighbour-count proxy, not solvent-accessible
    surface area.  The contact graph includes sequential neighbours.
    """
    coords = domain[["x", "y", "z"]].to_numpy(dtype=float)
    if coords.shape != (len(domain), 3) or not np.isfinite(coords).all():
        raise ValueError("Invalid domain coordinates")
    distance = np.linalg.norm(coords[:, None] - coords[None, :], axis=-1)
    diagonal = np.eye(len(domain), dtype=bool)
    contacts = (distance <= CONTACT_THRESHOLD_A) & ~diagonal
    degree = contacts.sum(axis=1)
    neighbours = ((distance <= EXPOSURE_RADIUS_A) & ~diagonal).sum(axis=1)
    exposure = 1.0 / (1.0 + neighbours)
    shortest = np.full((len(domain), len(domain)), -1, dtype=int)
    for origin in range(len(domain)):
        shortest[origin, origin] = 0
        queue = deque([origin])
        while queue:
            current = queue.popleft()
            for target in np.flatnonzero(contacts[current]):
                if shortest[origin, target] == -1:
                    shortest[origin, target] = shortest[origin, current] + 1
                    queue.append(int(target))
    if (shortest < 0).any():
        raise ValueError("The assay-domain CA contact graph is disconnected")
    i, j = np.triu_indices(len(domain), k=1)
    sites = domain.assay_site.to_numpy(dtype=int)
    confidence = domain.plddt.to_numpy(dtype=float)
    return pd.DataFrame({
        "site_a": sites[i], "site_b": sites[j],
        "distance_A": distance[i, j], "contact": contacts[i, j],
        "graph_distance": shortest[i, j], "degree_a": degree[i], "degree_b": degree[j],
        "exposure_a": exposure[i], "exposure_b": exposure[j],
        "plddt_a": confidence[i], "plddt_b": confidence[j],
    })


def load_structural_features(cache_dir: Path | str) -> tuple[pd.DataFrame, dict]:
    """Return GB1 pair geometry and auditable reference/mapping metadata.

    Uses the bundled, hash-pinned ProteinGym AlphaFold model offline.  A cache
    containing a different file is rejected rather than silently accepted.
    The returned pair table has one row per unordered pair of original Olson
    assay positions 2..56, suitable for a validated many-to-one merge.
    """
    cache = Path(cache_dir)
    cache.mkdir(parents=True, exist_ok=True)
    structure_path = cache / STRUCTURE_FILENAME
    if not structure_path.exists():
        bundled = Path(__file__).resolve().parent / "resources" / STRUCTURE_FILENAME
        if not bundled.exists():
            raise FileNotFoundError(f"Bundled ProteinGym AlphaFold reference missing: {bundled}")
        payload = bundled.read_bytes()
        if hashlib.sha256(payload).hexdigest() != STRUCTURE_SHA256:
            raise ValueError("Bundled AlphaFold reference SHA256 does not match the pinned source")
        structure_path.write_bytes(payload)
    payload = structure_path.read_bytes()
    actual_hash = hashlib.sha256(payload).hexdigest()
    if actual_hash != STRUCTURE_SHA256:
        raise ValueError("Cached AlphaFold reference SHA256 does not match the pinned source")

    full = _read_ca_records(structure_path)
    domain = _map_assay_domain(full)
    # These identifiers pin the verified exact match in ProteinGym's model.
    if list(domain.source_residue) != list(range(228, 283)) or set(domain.chain) != {"A"}:
        raise ValueError("Exact assay match has unexpected ProteinGym residue mapping")
    features = _pair_features(domain)
    mapping = [
        {"assay_site": int(row.assay_site), "assay_aa": str(row.aa),
         "source_chain": str(row.chain), "source_residue": int(row.source_residue),
         "source_aa": str(row.aa), "plddt": float(row.plddt)}
        for row in domain.itertuples(index=False)
    ]
    metadata = {
        "source": "ProteinGym v1.3 supplied AlphaFold2 predicted reference",
        "structure_type": "predicted_AlphaFold2", "new_inference": False,
        "source_url": SOURCE_URL, "archive_member": SOURCE_MEMBER,
        "source_archive_sha256": ARCHIVE_SHA256, "structure_sha256": actual_hash,
        "structure_bytes": len(payload), "reference_file": STRUCTURE_FILENAME,
        "full_reference_residues": len(full), "assay_domain_residues": len(domain),
        "assay_sequence": ASSAY_SEQUENCE, "mapped_structure_sequence": "".join(domain.aa),
        "sequence_match": "exact", "sequence_mismatches": [],
        "mapping": mapping,
        "geometry_scope": "isolated 55-residue assay domain; other protein G domains excluded",
        "contact_definition": "CA distance <= 8 angstrom, excluding self; includes sequence neighbours",
        "contact_threshold_A": CONTACT_THRESHOLD_A,
        "graph_distance_definition": "shortest number of edges in the isolated-domain contact graph",
        "degree_definition": "number of other assay-domain CA atoms within 8 angstrom",
        "exposure_definition": "1 / (1 + number of other assay-domain CA atoms within 10 angstrom)",
        "exposure_is_sasa": False,
        "plddt_definition": "AlphaFold confidence in the PDB B-factor column; not experimental temperature factors",
        "training_exposure": "unknown; no claim of a structure-prediction holdout",
        "experimental_endpoint": "measured IgG-binding enrichment; structure is a covariate, not a binding label",
        "limitations": [
            "Reference geometry is a single predicted full-protein conformation cropped to the assay domain.",
            "Static CA geometry does not demonstrate mutation mechanisms, binding, stability, or rescue.",
            "Exposure is a CA neighbour-count proxy, not solvent-accessible surface area.",
            "No PAE is supplied with this archived PDB; inter-residue uncertainty is not modeled.",
        ],
        "feature_pairs": len(features),
        "generated_utc": datetime.now(timezone.utc).isoformat(),
    }
    features.to_csv(cache / "structure_features.csv", index=False)
    (cache / "structure_manifest.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    return features, metadata
