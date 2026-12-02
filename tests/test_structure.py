"""Checks for assay mapping, reference integrity, and geometric invariance."""

import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from secondsite.structure import (
    ASSAY_SEQUENCE, STRUCTURE_FILENAME, _map_assay_domain,
    _pair_features, _read_ca_records, load_structural_features,
)


class StructureTests(unittest.TestCase):
    def setUp(self):
        root = Path(__file__).resolve().parents[1]
        cached = root / "data" / "structure" / STRUCTURE_FILENAME
        self.reference = cached if cached.exists() else root / "secondsite" / "resources" / STRUCTURE_FILENAME
        self.full = _read_ca_records(self.reference)
        self.domain = _map_assay_domain(self.full)

    def test_exact_original_assay_mapping(self):
        self.assertEqual("".join(self.domain.aa), ASSAY_SEQUENCE)
        self.assertEqual(list(self.domain.assay_site), list(range(2, 57)))
        self.assertEqual(list(self.domain.source_residue), list(range(228, 283)))
        self.assertEqual(self.domain.iloc[0].aa, "Q")
        self.assertEqual(self.domain.iloc[-1].aa, "E")
        self.assertEqual(set(self.domain.chain), {"A"})

    def test_sequence_mismatch_is_rejected(self):
        changed = self.full.copy()
        changed.loc[(changed.chain == "A") & (changed.source_residue == 228), "aa"] = "T"
        with self.assertRaisesRegex(ValueError, "exact assay-sequence match"):
            _map_assay_domain(changed)

    def test_ambiguous_exact_mapping_is_rejected(self):
        second = self.full.copy()
        second["chain"] = "B"
        with self.assertRaisesRegex(ValueError, "found 2"):
            _map_assay_domain(pd.concat([self.full, second], ignore_index=True))

    def test_geometry_is_rigid_transform_invariant(self):
        baseline = _pair_features(self.domain)
        rotation, _ = np.linalg.qr(np.random.default_rng(17).normal(size=(3, 3)))
        transformed = self.domain.copy()
        transformed.loc[:, ["x", "y", "z"]] = self.domain[["x", "y", "z"]].to_numpy() @ rotation + [13.2, -77.1, 4.8]
        actual = _pair_features(transformed)
        for column in baseline:
            np.testing.assert_allclose(actual[column].to_numpy(dtype=float), baseline[column].to_numpy(dtype=float), atol=1e-12)

    def test_all_unordered_pairs_and_graph_consistency(self):
        features = _pair_features(self.domain)
        self.assertEqual(len(features), 55 * 54 // 2)
        self.assertTrue((features.site_a < features.site_b).all())
        self.assertFalse(features.duplicated(["site_a", "site_b"]).any())
        self.assertTrue((features.graph_distance >= 1).all())
        np.testing.assert_array_equal(features.graph_distance == 1, features.contact)
        consecutive = features[features.site_b == features.site_a + 1]
        self.assertEqual(len(consecutive), 54)
        self.assertTrue(consecutive.distance_A.between(3.5, 4.1).all())
        self.assertTrue(consecutive.contact.all())

    def test_cache_is_pinned_and_manifest_records_prediction(self):
        with tempfile.TemporaryDirectory() as directory:
            features, manifest = load_structural_features(directory)
            self.assertEqual(len(features), 1485)
            self.assertEqual(manifest["sequence_match"], "exact")
            self.assertEqual(manifest["structure_type"], "predicted_AlphaFold2")
            self.assertFalse(manifest["exposure_is_sasa"])
            self.assertEqual(len(manifest["mapping"]), 55)
            cached = Path(directory) / STRUCTURE_FILENAME
            cached.write_bytes(cached.read_bytes() + b"\n")
            with self.assertRaisesRegex(ValueError, "SHA256"):
                load_structural_features(directory)


if __name__ == "__main__":
    unittest.main()
