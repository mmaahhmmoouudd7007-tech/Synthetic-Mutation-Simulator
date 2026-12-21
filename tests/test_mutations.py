import unittest

from mutsim.mutations import (apply_event, deletion, duplication, insertion,
                              inversion, replay, substitution)

REF = "ATGGCC"


class TestKnownAnswers(unittest.TestCase):
    def test_substitution(self):
        mutated, ev = substitution(REF, 2, "C")
        self.assertEqual(mutated, "ATCGCC")
        self.assertEqual((ev.kind, ev.start, ev.end, ev.ref, ev.alt, ev.length_change),
                         ("substitution", 2, 3, "G", "C", 0))

    def test_insertion(self):
        self.assertEqual(insertion(REF, 3, "T")[0], "ATGTGCC")
        self.assertEqual(insertion(REF, 0, "AA")[0], "AAATGGCC")      # at the very start
        self.assertEqual(insertion(REF, 6, "AA")[0], "ATGGCCAA")      # at the very end
        self.assertEqual(insertion(REF, 3, "T")[1].length_change, 1)

    def test_deletion(self):
        self.assertEqual(deletion(REF, 1)[0], "AGGCC")
        self.assertEqual(deletion(REF, 4, 2)[0], "ATGG")              # up to the end
        self.assertEqual(deletion(REF, 0, 5)[0], "C")
        self.assertEqual(deletion(REF, 1, 2)[1].length_change, -2)

    def test_inversion(self):
        self.assertEqual(inversion(REF, 1, 4)[0], "ACCACC")           # reverse complement
        self.assertEqual(inversion(REF, 1, 4, mode="reverse")[0], "AGGTCC")

    def test_duplication(self):
        mutated, ev = duplication(REF, 1, 4)
        self.assertEqual(mutated, "ATGGTGGCC")
        self.assertEqual(ev.length_change, 3)


class TestValidation(unittest.TestCase):
    def test_substitution_errors(self):
        for args in [(REF, 6, "A"), (REF, -1, "A"), (REF, 0, "A"), (REF, 0, "AC"), (REF, 0, "N")]:
            with self.assertRaises(ValueError, msg=str(args)):
                substitution(*args)
        with self.assertRaises(TypeError):
            substitution(REF, "1", "C")
        with self.assertRaises(TypeError):
            substitution(REF, 1.0, "C")

    def test_insertion_errors(self):
        for args in [(REF, 7, "A"), (REF, -1, "A"), (REF, 0, ""), (REF, 0, "X")]:
            with self.assertRaises(ValueError, msg=str(args)):
                insertion(*args)

    def test_deletion_errors(self):
        for args in [(REF, 6, 1), (REF, 5, 2), (REF, 0, 0), (REF, 0, 6), (REF, 0, -1)]:
            with self.assertRaises(ValueError, msg=str(args)):
                deletion(*args)

    def test_inversion_errors(self):
        for args in [(REF, 3, 3), (REF, 4, 2), (REF, 0, 7), (REF, 2, 3), (REF, -1, 3)]:
            with self.assertRaises(ValueError, msg=str(args)):
                inversion(*args)
        with self.assertRaises(ValueError):
            inversion("ACGT", 0, 4)            # palindrome: reverse complement is the same
        with self.assertRaises(ValueError):
            inversion(REF, 1, 4, mode="nonsense")

    def test_duplication_errors(self):
        for args in [(REF, 3, 3), (REF, 0, 7), (REF, 5, 2)]:
            with self.assertRaises(ValueError, msg=str(args)):
                duplication(*args)

    def test_input_is_cleaned(self):
        self.assertEqual(substitution("atg gcc", 2, "c")[0], "ATCGCC")


class TestEvents(unittest.TestCase):
    def test_reference_untouched(self):
        ref = REF
        substitution(ref, 0, "C")
        deletion(ref, 0)
        self.assertEqual(ref, "ATGGCC")

    def test_apply_event_checks_fit(self):
        _, ev = substitution(REF, 2, "C")
        self.assertEqual(apply_event(REF, ev), "ATCGCC")
        with self.assertRaises(ValueError):
            apply_event("ATGGCCA", ev)         # different length
        with self.assertRaises(ValueError):
            apply_event("ATAGCC", ev)          # same length, different bases

    def test_replay_chain(self):
        seq = REF
        events = []
        for step in (lambda s: substitution(s, 0, "C"), lambda s: insertion(s, 2, "TT"),
                     lambda s: deletion(s, 1, 2), lambda s: duplication(s, 0, 3)):
            seq, ev = step(seq)
            events.append(ev)
        self.assertEqual(replay(REF, events), seq)
        self.assertEqual(len(seq), len(REF) + sum(e.length_change for e in events))


if __name__ == "__main__":
    unittest.main()
