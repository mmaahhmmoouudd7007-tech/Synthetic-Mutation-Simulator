"""Create the two synthetic FASTA files used by the project (always identical)."""

import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from mutsim.sequence import write_fasta  # noqa: E402

rng = random.Random(2026)
stops = {"TAA", "TAG", "TGA"}
sense = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in stops]

gene_300 = "ATG" + "".join(rng.choice(sense) for _ in range(98)) + "TAA"   # 100 codons = 300 nt
noncoding_300 = "".join(rng.choice("ACGT") for _ in range(300))

write_fasta(HERE / "coding.fasta", [
    ("gene_demo", "ATGGCCATTGTAATGGGCCGCTGA"),
    ("gene_300", gene_300),
])
write_fasta(HERE / "noncoding.fasta", [("noncoding_300", noncoding_300)])
print("Wrote data/coding.fasta and data/noncoding.fasta")
