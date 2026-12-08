import copy
import json
from pathlib import Path
import unittest

from verify import verify

CERTIFICATE = json.loads(Path(__file__).with_name("candidate.json").read_text())


class IharaCertificateTests(unittest.TestCase):
    def test_published_construction_and_strict_gain(self):
        result = verify(CERTIFICATE)
        self.assertEqual(result["roots"], 5)
        self.assertEqual(result["bound"], "1572864/4949243")
        self.assertEqual(result["previous_bound"], "65536/206231")
        self.assertEqual(result["tower_value"], "-13/6548")

    def test_reject_changed_residue_root(self):
        corrupt = copy.deepcopy(CERTIFICATE)
        corrupt["field"]["z"][2] ^= 2
        with self.assertRaisesRegex(ValueError, "does not split"):
            verify(corrupt)

    def test_reject_unsupported_inventory(self):
        corrupt = copy.deepcopy(CERTIFICATE)
        corrupt["conductor"]["7"] = 2
        with self.assertRaisesRegex(ValueError, "unsupported places"):
            verify(corrupt)

    def test_reject_nonnegative_tower_value(self):
        corrupt = copy.deepcopy(CERTIFICATE)
        corrupt["tau"] = "1/2"
        with self.assertRaisesRegex(ValueError, "tower inequality"):
            verify(corrupt)


if __name__ == "__main__":
    unittest.main()
