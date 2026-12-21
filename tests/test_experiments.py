import os
import tempfile
import unittest

from mutsim.experiments import run_all


class TestExperiments(unittest.TestCase):
    def test_reproducible_files(self):
        with tempfile.TemporaryDirectory() as d1, tempfile.TemporaryDirectory() as d2:
            text1 = run_all(d1, replicates=6, seed=11)
            text2 = run_all(d2, replicates=6, seed=11)
            self.assertEqual(text1, text2)
            for name in ("exp1_by_type.csv", "exp2_by_number.csv",
                         "exp3_by_position.csv", "summary.txt"):
                with open(os.path.join(d1, name), "rb") as f1, open(os.path.join(d2, name), "rb") as f2:
                    self.assertEqual(f1.read(), f2.read(), name)

    def test_row_counts(self):
        with tempfile.TemporaryDirectory() as d:
            run_all(d, replicates=4, seed=1)
            with open(os.path.join(d, "exp1_by_type.csv")) as handle:
                self.assertEqual(sum(1 for _ in handle) - 1, 2 * 5 * 4)
            with open(os.path.join(d, "exp2_by_number.csv")) as handle:
                self.assertEqual(sum(1 for _ in handle) - 1, 5 * 4)
            with open(os.path.join(d, "exp3_by_position.csv")) as handle:
                self.assertEqual(sum(1 for _ in handle) - 1, 4 * 4)


if __name__ == "__main__":
    unittest.main()
