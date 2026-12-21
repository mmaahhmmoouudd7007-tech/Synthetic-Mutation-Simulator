import unittest

from mutsim.mutations import KINDS
from mutsim.sequence import read_fasta
from mutsim.simulator import MutationSimulator

SEQ = dict(read_fasta("data/coding.fasta"))["gene_300"]


class TestSimulator(unittest.TestCase):
    def test_same_seed_same_events(self):
        a = MutationSimulator(SEQ, seed=7).simulate(n_random=15)
        b = MutationSimulator(SEQ, seed=7).simulate(n_random=15)
        self.assertEqual(a.events, b.events)
        self.assertEqual(a.mutated, b.mutated)

    def test_different_seed_differs(self):
        a = MutationSimulator(SEQ, seed=7).simulate(n_random=15)
        b = MutationSimulator(SEQ, seed=8).simulate(n_random=15)
        self.assertNotEqual(a.events, b.events)

    def test_same_simulator_continues_stream(self):
        sim = MutationSimulator(SEQ, seed=7)
        first = sim.simulate(n_random=5)
        second = sim.simulate(n_random=5)
        self.assertNotEqual(first.events, second.events)
        again = MutationSimulator(SEQ, seed=7)
        self.assertEqual(again.simulate(n_random=5).events, first.events)
        self.assertEqual(again.simulate(n_random=5).events, second.events)

    def test_counts_are_exact(self):
        counts = {"substitution": 3, "insertion": 2, "deletion": 2, "inversion": 1, "duplication": 4}
        result = MutationSimulator(SEQ, seed=3).simulate(counts=counts)
        found = {k: sum(1 for e in result.events if e.kind == k) for k in KINDS}
        self.assertEqual(found, counts)

    def test_length_matches_log_and_replay(self):
        for seed in range(25):
            result = MutationSimulator(SEQ, seed=seed).simulate(n_random=12)
            self.assertEqual(len(result.mutated) - len(SEQ),
                             sum(e.length_change for e in result.events))
            self.assertTrue(result.verify())

    def test_original_unchanged(self):
        sim = MutationSimulator(SEQ, seed=1)
        sim.simulate(n_random=30)
        self.assertEqual(sim.original, SEQ)
        self.assertTrue(sim.verify_original_unchanged())

    def test_events_are_in_range(self):
        result = MutationSimulator(SEQ, seed=5).simulate(n_random=40)
        length = len(SEQ)
        for e in result.events:
            self.assertTrue(0 <= e.start <= e.end <= e.length_before)
            self.assertEqual(e.length_before, length)
            length = e.length_after
        self.assertEqual(length, len(result.mutated))

    def test_only_selected_kinds(self):
        result = MutationSimulator(SEQ, seed=2).simulate(n_random=20, kinds=("substitution",))
        self.assertTrue(all(e.kind == "substitution" for e in result.events))
        self.assertEqual(len(result.mutated), len(SEQ))

    def test_zero_mutations(self):
        result = MutationSimulator(SEQ, seed=2).simulate(n_random=0)
        self.assertEqual(result.mutated, SEQ)
        self.assertEqual(result.events, ())

    def test_bad_arguments(self):
        sim = MutationSimulator(SEQ, seed=1)
        with self.assertRaises(ValueError):
            sim.simulate()
        with self.assertRaises(ValueError):
            sim.simulate(counts={"substitution": 1}, n_random=1)
        with self.assertRaises(ValueError):
            sim.simulate(counts={"teleport": 1})
        with self.assertRaises(ValueError):
            sim.simulate(counts={"substitution": -1})
        with self.assertRaises(ValueError):
            sim.simulate(n_random=-1)
        with self.assertRaises(ValueError):
            sim.simulate(n_random=2, kinds=("nope",))
        with self.assertRaises(ValueError):
            MutationSimulator("ATGX")
        with self.assertRaises(ValueError):
            MutationSimulator(SEQ, max_indel=0)

    def test_tiny_sequence(self):
        result = MutationSimulator("ACG", seed=4).simulate(counts={"substitution": 2, "insertion": 1})
        self.assertTrue(result.verify())
        # impossible request: a 1-base sequence has no segment to invert
        with self.assertRaises(RuntimeError):
            MutationSimulator("A", seed=4).simulate(counts={"inversion": 1})


if __name__ == "__main__":
    unittest.main()
