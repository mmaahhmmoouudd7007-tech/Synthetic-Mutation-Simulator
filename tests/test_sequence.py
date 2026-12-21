import os
import tempfile
import unittest

from mutsim.sequence import (complement, normalize, read_fasta, reverse_complement,
                             sequence_digest, validate_dna, write_fasta)


class TestSequence(unittest.TestCase):
    def test_normalize_and_validate(self):
        self.assertEqual(normalize(" at g\nc "), "ATGC")
        self.assertEqual(validate_dna("atg c"), "ATGC")

    def test_invalid_and_empty(self):
        with self.assertRaises(ValueError):
            validate_dna("ATGN")
        with self.assertRaises(ValueError):
            validate_dna("   ")
        with self.assertRaises(ValueError):
            validate_dna("ATGU")

    def test_complement(self):
        self.assertEqual(complement("ATGC"), "TACG")
        self.assertEqual(reverse_complement("AAGC"), "GCTT")
        self.assertEqual(reverse_complement(reverse_complement("ATGGCC")), "ATGGCC")

    def test_digest_changes(self):
        self.assertNotEqual(sequence_digest("ATG"), sequence_digest("ATC"))


class TestFasta(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def _write(self, text):
        path = os.path.join(self.tmp.name, "x.fasta")
        with open(path, "w") as handle:
            handle.write(text)
        return path

    def test_roundtrip_multiline(self):
        path = os.path.join(self.tmp.name, "out.fasta")
        records = [("a", "ATGC" * 40), ("b", "GGCC")]
        write_fasta(path, records, width=30)
        self.assertEqual(read_fasta(path), records)

    def test_header_description_ignored(self):
        path = self._write(">id1 some description\nat\ngc\n\n>id2\nCC\n")
        self.assertEqual(read_fasta(path), [("id1", "ATGC"), ("id2", "CC")])

    def test_errors(self):
        with self.assertRaises(ValueError):
            read_fasta(self._write("ATGC\n"))            # no header
        with self.assertRaises(ValueError):
            read_fasta(self._write(">a\nATXC\n"))        # invalid base
        with self.assertRaises(ValueError):
            read_fasta(self._write(">a\n>b\nAT\n"))      # empty record
        with self.assertRaises(ValueError):
            read_fasta(self._write(""))                  # nothing at all
        with self.assertRaises(ValueError):
            read_fasta(self._write(">\nAT\n"))           # empty header


if __name__ == "__main__":
    unittest.main()
