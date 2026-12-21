import unittest

from mutsim.mutations import deletion, duplication, insertion, inversion, substitution
from mutsim.translation import (CODON_TABLE, STOP_CODONS, classify_effect,
                                is_valid_cds, translate)

GENE = "ATGGCCATTGTAATGGGCCGCTGA"     # M A I V M G R *


class TestTranslate(unittest.TestCase):
    def test_table(self):
        self.assertEqual(len(CODON_TABLE), 64)
        self.assertEqual(CODON_TABLE["ATG"], "M")
        self.assertEqual({c for c, a in CODON_TABLE.items() if a == "*"}, set(STOP_CODONS))
        self.assertEqual(CODON_TABLE["TGG"], "W")
        self.assertEqual(sum(1 for a in CODON_TABLE.values() if a == "L"), 6)

    def test_translate(self):
        self.assertEqual(translate(GENE), "MAIVMGR*")
        self.assertEqual(translate(GENE, to_stop=True), "MAIVMGR")
        self.assertEqual(translate("ATGGCCA"), "MA")                 # leftover ignored
        self.assertEqual(translate("ATGGCC", frame=1), "W")          # TGG, then CC is left over
        with self.assertRaises(ValueError):
            translate(GENE, frame=3)

    def test_cds_check(self):
        self.assertEqual(is_valid_cds(GENE), (True, ""))
        self.assertFalse(is_valid_cds("ATGGCCATTGTAATGGGCCGCT")[0])        # no stop / length
        self.assertFalse(is_valid_cds("GTGGCCTGA")[0])                     # no ATG
        self.assertFalse(is_valid_cds("ATGTGATTTTGA")[0])                  # stop inside


class TestClassify(unittest.TestCase):
    def test_no_change(self):
        self.assertEqual(classify_effect(GENE, GENE).classification, "no_change")

    def test_silent(self):
        mutated, _ = substitution(GENE, 8, "C")        # ATT -> ATC (both Ile)
        eff = classify_effect(GENE, mutated)
        self.assertEqual(eff.classification, "silent")
        self.assertEqual(eff.protein_edit_distance, 0)

    def test_missense(self):
        mutated, _ = substitution(GENE, 6, "G")        # ATT -> GTT (Ile -> Val)
        eff = classify_effect(GENE, mutated)
        self.assertEqual(eff.classification, "missense")
        self.assertEqual(eff.aa_changes, ("I3V",))
        self.assertEqual(eff.mut_protein, "MAVVMGR")

    def test_nonsense(self):
        ref = "ATGTGGAAATGA"                           # M W K *
        mutated, _ = substitution(ref, 5, "A")         # TGG -> TGA (stop)
        eff = classify_effect(ref, mutated)
        self.assertEqual(eff.classification, "nonsense")
        self.assertEqual(eff.mut_protein, "M")
        self.assertTrue(eff.premature_stop)

    def test_stop_lost(self):
        ref = "ATGAAATGA"                              # M K *
        mutated, _ = substitution(ref, 6, "C")         # TGA -> CGA (Arg)
        self.assertEqual(classify_effect(ref, mutated).classification, "stop_lost")

    def test_start_lost(self):
        mutated, _ = substitution(GENE, 0, "C")
        self.assertEqual(classify_effect(GENE, mutated).classification, "start_lost")

    def test_frameshift(self):
        mutated, _ = deletion(GENE, 3, 1)
        eff = classify_effect(GENE, mutated)
        self.assertEqual(eff.classification, "frameshift")
        self.assertEqual(eff.length_change_nt, -1)
        self.assertEqual(eff.mut_protein, "MPL")

    def test_frameshift_insertion(self):
        mutated, _ = insertion(GENE, 6, "TT")
        self.assertEqual(classify_effect(GENE, mutated).classification, "frameshift")

    def test_inframe(self):
        mutated, _ = insertion(GENE, 6, "AAA")
        eff = classify_effect(GENE, mutated)
        self.assertEqual(eff.classification, "inframe_indel")
        self.assertEqual(eff.mut_protein, "MAKIVMGR")
        mutated, _ = deletion(GENE, 6, 3)              # whole codon removed
        self.assertEqual(classify_effect(GENE, mutated).mut_protein, "MAVMGR")

    def test_duplication_and_inversion(self):
        mutated, _ = duplication(GENE, 3, 9)           # 6 bases = 2 codons, in frame
        self.assertEqual(classify_effect(GENE, mutated).classification, "inframe_indel")
        mutated, _ = inversion(GENE, 3, 9)             # same length
        eff = classify_effect(GENE, mutated)
        self.assertEqual(len(mutated), len(GENE))
        self.assertIn(eff.classification, ("missense", "nonsense", "silent", "stop_lost"))

    def test_change_after_stop_is_silent(self):
        ref = "ATGAAATGAGGG"
        mutated, _ = substitution(ref, 9, "C")
        self.assertEqual(classify_effect(ref, mutated).classification, "silent")


if __name__ == "__main__":
    unittest.main()
