"""DNA basics: cleaning, validation, complement and FASTA input/output."""

import hashlib
from pathlib import Path

VALID_BASES = "ACGT"
_COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G"}


def normalize(seq):
    """Uppercase the text and remove every kind of whitespace."""
    return "".join(str(seq).split()).upper()


def validate_dna(seq):
    """Return the cleaned sequence, or raise ValueError if it is not pure ACGT."""
    clean = normalize(seq)
    if not clean:
        raise ValueError("DNA sequence is empty.")
    bad = sorted({ch for ch in clean if ch not in VALID_BASES})
    if bad:
        raise ValueError("Invalid DNA symbol(s): " + ", ".join(bad))
    return clean


def complement(seq):
    """A<->T and C<->G, base by base (same direction)."""
    return "".join(_COMPLEMENT[b] for b in seq)


def reverse_complement(seq):
    """The opposite DNA strand, read in its own 5'->3' direction."""
    return complement(seq)[::-1]


def sequence_digest(seq):
    """A fingerprint of the sequence; used to prove it was never modified."""
    return hashlib.sha256(seq.encode("ascii")).hexdigest()


def _finish_record(records, rec_id, chunks):
    try:
        records.append((rec_id, validate_dna("".join(chunks))))
    except ValueError as err:
        raise ValueError(f"Record '{rec_id}': {err}") from None


def read_fasta(path):
    """Read a FASTA file and return a list of (identifier, sequence) pairs."""
    records = []
    current_id = None
    chunks = []
    with open(path, encoding="utf-8") as handle:
        for line_no, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    _finish_record(records, current_id, chunks)
                header = line[1:].strip()
                if not header:
                    raise ValueError(f"Line {line_no}: empty FASTA header.")
                current_id = header.split()[0]
                chunks = []
            else:
                if current_id is None:
                    raise ValueError(f"Line {line_no}: sequence found before any '>' header.")
                chunks.append(line)
    if current_id is not None:
        _finish_record(records, current_id, chunks)
    if not records:
        raise ValueError("No FASTA records found.")
    return records


def write_fasta(path, records, width=60):
    """Write (identifier, sequence) pairs to a FASTA file."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        for rec_id, seq in records:
            handle.write(f">{rec_id}\n")
            for i in range(0, len(seq), width):
                handle.write(seq[i:i + width] + "\n")
