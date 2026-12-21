import json
import unittest

from mutsim.web import run_experiments, run_mutation, samples

GENE = "ATGGCCATTGTAATGGGCCGCTGA"


class TestWeb(unittest.TestCase):
    def test_counts_mode_on_gene(self):
        data = run_mutation({"sequence": GENE, "mode": "counts", "seed": 5,
                             "counts": {"substitution": "2", "deletion": 1}})
        self.assertEqual(len(data["events"]), 3)
        self.assertTrue(data["coding"])
        self.assertIn("classification", data["effect"])
        self.assertEqual(data["net_length_change"], len(data["mutated"]) - len(GENE))
        json.dumps(data)   # must be serialisable

    def test_random_mode_and_reproducible(self):
        a = run_mutation({"sequence": GENE, "mode": "random", "n_random": 6, "seed": 9})
        b = run_mutation({"sequence": GENE, "mode": "random", "n_random": 6, "seed": 9})
        self.assertEqual(a, b)

    def test_non_coding_has_no_effect(self):
        data = run_mutation({"sequence": "ACGTTGCAAGG", "mode": "counts",
                             "counts": {"substitution": 1}})
        self.assertFalse(data["coding"])
        self.assertNotIn("effect", data)
        self.assertTrue(data["reason"])

    def test_diff_covers_both_sequences(self):
        data = run_mutation({"sequence": GENE, "counts": {"insertion": 2, "deletion": 1}, "seed": 1})
        self.assertEqual(data["diff"][-1][2], len(GENE))
        self.assertEqual(data["diff"][-1][4], len(data["mutated"]))

    def test_errors(self):
        bad = [
            {"sequence": ""},
            {"sequence": "ATGX"},
            {"sequence": GENE, "counts": {"substitution": -1}},
            {"sequence": GENE, "counts": {"substitution": "abc"}},
            {"sequence": GENE, "counts": {"substitution": 150, "insertion": 150}},
            {"sequence": GENE, "mode": "random", "n_random": 9999},
            {"sequence": GENE, "seed": "x"},
            {"sequence": "A" * 5000},
        ]
        for payload in bad:
            with self.assertRaises(ValueError, msg=str(payload)):
                run_mutation(payload)
        with self.assertRaises(ValueError):
            run_mutation([1, 2])

    def test_experiments_and_samples(self):
        self.assertIn("EXPERIMENT 1", run_experiments({"replicates": 3})["summary"])
        with self.assertRaises(ValueError):
            run_experiments({"replicates": 0})
        self.assertEqual(set(samples()), {"gene_demo", "gene_300", "noncoding_300"})


if __name__ == "__main__":
    unittest.main()
