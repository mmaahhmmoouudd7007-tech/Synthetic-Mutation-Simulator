"""DNA -> protein translation and the effect of a mutation on the protein."""

from dataclasses import asdict, dataclass
from itertools import product

from .distance import edit_distance
from .sequence import validate_dna

_BASE_ORDER = "TCAG"
_AMINO_ACIDS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"

# The standard genetic code: 64 codons -> one-letter amino acid ('*' = stop).
CODON_TABLE = {
    a + b + c: _AMINO_ACIDS[i]
    for i, (a, b, c) in enumerate(product(_BASE_ORDER, repeat=3))
}
STOP_CODONS = ("TAA", "TAG", "TGA")


def translate(dna, frame=0, to_stop=False):
    """Translate DNA to protein, reading codons from index `frame` (0, 1 or 2).

    to_stop=True ends the protein at the first stop codon (the stop itself is
    not included). A leftover of 1-2 bases at the end is ignored.
    """
    dna = validate_dna(dna)
    if frame not in (0, 1, 2):
        raise ValueError("frame must be 0, 1 or 2.")
    protein = []
    for i in range(frame, len(dna) - 2, 3):
        amino = CODON_TABLE[dna[i:i + 3]]
        if amino == "*" and to_stop:
            break
        protein.append(amino)
    return "".join(protein)


def is_valid_cds(dna):
    """A coding sequence: starts with ATG, ends with a stop, no stop inside,
    length a multiple of 3. Returns (True, '') or (False, reason)."""
    dna = validate_dna(dna)
    if len(dna) % 3 != 0:
        return False, "length is not a multiple of 3"
    if not dna.startswith("ATG"):
        return False, "does not start with ATG"
    if dna[-3:] not in STOP_CODONS:
        return False, "does not end with a stop codon"
    if "*" in translate(dna)[:-1]:
        return False, "contains a stop codon inside"
    return True, ""


@dataclass(frozen=True)
class ProteinEffect:
    classification: str
    ref_protein: str
    mut_protein: str
    aa_changes: tuple
    protein_edit_distance: int
    length_change_nt: int
    premature_stop: bool

    def to_dict(self):
        return asdict(self)


def classify_effect(ref_dna, mut_dna):
    """Compare the reference coding sequence with a mutated one.

    Classes (checked in this order):
      no_change     DNA identical
      start_lost    the first codon is no longer ATG
      silent        different DNA, same protein
      frameshift    length changed by a number that is NOT a multiple of 3
      inframe_indel length changed by a multiple of 3 (codons added/removed)
      nonsense      same length, protein got shorter (a stop appeared early)
      stop_lost     same length, protein got longer (the stop codon was destroyed)
      missense      same length, same protein length, amino acid(s) changed
    """
    ref = validate_dna(ref_dna)
    mut = validate_dna(mut_dna)
    delta = len(mut) - len(ref)

    ref_protein = translate(ref, to_stop=True)
    mut_protein = translate(mut, to_stop=True)
    mut_has_stop = "*" in translate(mut)

    if ref == mut:
        classification = "no_change"
    elif ref.startswith("ATG") and not mut.startswith("ATG"):
        classification = "start_lost"
    elif ref_protein == mut_protein:
        classification = "silent"
    elif delta % 3 != 0:
        classification = "frameshift"
    elif delta != 0:
        classification = "inframe_indel"
    elif len(mut_protein) < len(ref_protein):
        classification = "nonsense"
    elif len(mut_protein) > len(ref_protein):
        classification = "stop_lost"
    else:
        classification = "missense"

    changes = ()
    if len(ref_protein) == len(mut_protein):
        changes = tuple(f"{a}{i}{b}" for i, (a, b) in enumerate(zip(ref_protein, mut_protein), 1)
                        if a != b)

    return ProteinEffect(
        classification=classification,
        ref_protein=ref_protein,
        mut_protein=mut_protein,
        aa_changes=changes,
        protein_edit_distance=edit_distance(ref_protein, mut_protein),
        length_change_nt=delta,
        premature_stop=mut_has_stop and len(mut_protein) < len(ref_protein),
    )
