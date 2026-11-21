import importlib.util
from pathlib import Path

import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("graph_network", ROOT / "processes/graph_network/graph_network.py")
network = importlib.util.module_from_spec(spec)
spec.loader.exec_module(network)


class NetworkSummaryPathsTest(unittest.TestCase):
    def test_staged_summary_takes_precedence_over_legacy_path(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            staged = [root / f"type_group_indicator_species{suffix}" for suffix in
                      ("_summary.tsv", "_DULEG_summary.tsv")]
            for path in staged:
                path.touch()
            legacy = root / "legacy.tsv"
            with patch.object(Path, "glob", return_value=staged):
                for exists in (False, True):
                    if exists:
                        legacy.touch()
                    for mode, expected in zip(("default", "duleg"), staged):
                        paths = network.collect_isa_summary_paths(["type_group"], mode, [("type_group", None, legacy)])
                        self.assertEqual(Path(paths["type_group"]), expected)
                explicit = root / "override.tsv"
                explicit.touch()
                paths = network.collect_isa_summary_paths(["type_group"], "default", [("type_group", explicit, legacy)])
                self.assertEqual(Path(paths["type_group"]), explicit)


if __name__ == "__main__":
    unittest.main()
