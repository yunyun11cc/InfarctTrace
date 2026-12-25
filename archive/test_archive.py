"""Check the migrated snapshot and its default input paths without rerunning models."""

import hashlib
from importlib import import_module
from pathlib import Path
import unittest


ARCHIVE = Path(__file__).resolve().parent
ROOT = ARCHIVE.parent
OUTPUTS = ARCHIVE / "outputs"


class ArchiveTests(unittest.TestCase):
    def test_snapshot(self):
        entries = (ARCHIVE / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
        self.assertEqual(len(entries), 200)
        for entry in entries:
            expected, name = entry.split("  ", 1)
            with self.subTest(path=name):
                path = ARCHIVE / name
                self.assertTrue(path.resolve().is_relative_to(OUTPUTS))
                self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), expected)

    def test_stage_inputs(self):
        first = import_module("archive.experiments.01_preprocessing_differential.config")
        second = import_module("archive.experiments.02_feature_selection.config")
        third = import_module("archive.experiments.03_external_validation.config")
        self.assertEqual(first.DISCOVERY, ROOT / "datasets/GSE252027")
        self.assertEqual(first.OUT, OUTPUTS / "01_preprocessing_differential")
        self.assertEqual(second.STAGE_ONE, first.OUT)
        self.assertEqual(second.STAGE_TWO, OUTPUTS / "02_feature_selection")
        self.assertEqual(third.OUT, OUTPUTS / "03_external_validation")
        self.assertEqual(third.FROZEN, second.FROZEN_CANDIDATES)
        self.assertEqual(hashlib.sha256(third.FROZEN.read_bytes()).hexdigest(),
                         third.FROZEN_LF_SHA256)
        self.assertTrue(third.DISCOVERY_MAPPING.is_file())
        self.assertTrue(third.PATHWAY_MEMBERSHIP.is_file())

    def test_benchmark_paths(self):
        for name in ("benchmark_4x50", "benchmark_8models_nsga2",
                     "repro_pr2026_mefs", "repro_icml2026_gotabpfn"):
            with self.subTest(name=name):
                config = import_module(f"archive.experiments.02_feature_selection.{name}.config")
                self.assertEqual(config.ROOT, ROOT)
                self.assertEqual(config.DEFAULT_OUTPUT_DIR, OUTPUTS / "02_feature_selection" / name)
