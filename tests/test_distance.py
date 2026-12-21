import random
import unittest

from mutsim.distance import edit_distance, hamming_distance


def reference_edit_distance(a, b):
    """Plain full-table version, no shortcuts, used to check the fast one."""
    table = [[0] * (len(b) + 1) for _ in range(len(a) + 1)]
    for i in range(len(a) + 1):
        table[i][0] = i
    for j in range(len(b) + 1):
        table[0][j] = j
    for i in range(1, len(a) + 1):
        for j in range(1, len(b) + 1):
            table[i][j] = min(table[i - 1][j] + 1, table[i][j - 1] + 1,
                              table[i - 1][j - 1] + (a[i - 1] != b[j - 1]))
    return table[-1][-1]


class TestDistance(unittest.TestCase):
    def test_known(self):
        self.assertEqual(edit_distance("kitten", "sitting"), 3)
        self.assertEqual(edit_distance("", "abc"), 3)
        self.assertEqual(edit_distance("abc", ""), 3)
        self.assertEqual(edit_distance("abc", "abc"), 0)
        self.assertEqual(edit_distance("CAT", "CUT"), 1)
        self.assertEqual(edit_distance("ATGGCC", "ATGGTGGCC"), 3)

    def test_matches_reference_on_random_strings(self):
        rng = random.Random(1)
        for _ in range(300):
            a = "".join(rng.choice("ACGT") for _ in range(rng.randint(0, 12)))
            b = "".join(rng.choice("ACGT") for _ in range(rng.randint(0, 12)))
            self.assertEqual(edit_distance(a, b), reference_edit_distance(a, b), (a, b))
            self.assertEqual(edit_distance(a, b), edit_distance(b, a))

    def test_hamming(self):
        self.assertEqual(hamming_distance("ATGC", "ATCC"), 1)
        with self.assertRaises(ValueError):
            hamming_distance("AT", "ATG")


if __name__ == "__main__":
    unittest.main()
