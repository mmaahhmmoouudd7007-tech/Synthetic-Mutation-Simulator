# Synthetic Mutation Simulator

Course project: *Introduction to Bioinformatics* (Project 5 of the team-project portfolio).
Pure Python 3.10+, standard library only.

The program introduces controlled **substitutions, insertions, deletions, inversions and
duplications** into DNA, keeps a full **mutation log**, translates coding sequences to protein
to classify the effect, and runs **experiments** that compare mutation type, number and position.

## Quick start

```bash
python -m mutsim web                          # graphical interface in the browser (or double-click start_web.bat on Windows)
python -m unittest discover -s tests          # 57 automated tests
python -m mutsim demo                         # known-answer demo on a tiny gene
python -m mutsim mutate --fasta data/coding.fasta --record gene_300 --counts sub=2,ins=1,del=1,inv=1,dup=1 --seed 42
python -m mutsim mutate --fasta data/noncoding.fasta --random 5 --seed 7 --out-fasta out.fasta --log-csv log.csv
python -m mutsim experiments --out results --replicates 100 --seed 42
```

Regenerate the data files (always identical): `python data/make_data.py`

## Project layout

| File | What it does |
|---|---|
| `mutsim/sequence.py` | cleaning, validation, reverse complement, FASTA read/write |
| `mutsim/mutations.py` | the five mutation operations, strict validation, uniform event record |
| `mutsim/simulator.py` | seeded random simulator, mutation log, invariants |
| `mutsim/translation.py` | genetic code, translation, protein-effect classification |
| `mutsim/distance.py` | Hamming and edit (Levenshtein) distance, written from scratch |
| `mutsim/experiments.py` | the three experiments, CSV export, text charts |
| `mutsim/cli.py` | command line interface |
| `mutsim/web.py`, `mutsim/static/index.html` | local graphical interface (browser, standard library only) |
| `tests/` | known-answer, boundary, invariant and reproducibility tests |
| `data/` | synthetic FASTA files (`gene_demo`, `gene_300`, `noncoding_300`) |
| `results/` | raw CSV results and `summary.txt` of the experiments (seed 42) |

## Conventions

* **Coordinates** are 0-based; a segment `[start, end)` includes `start` and excludes `end`.
* Every event is stored as: `after = before[:start] + alt + before[end:]`.
* In a log with several events, each position refers to the sequence **just before that event**.
* **Inversion** = reverse complement of the segment (biological). `mode="reverse"` gives a plain reverse.
* **Duplication** = tandem copy placed right after the segment.
* Protein effect classes: `no_change, start_lost, silent, frameshift, inframe_indel, nonsense, stop_lost, missense`.

## Requirements checklist

| Requirement | Where |
|---|---|
| Five mutation classes with strict coordinate and sequence validation | `mutations.py`, `tests/test_mutations.py` |
| User-chosen counts or seeded random mode | `MutationSimulator.simulate(counts=...)` / `(n_random=...)` |
| Mutation log; original stays unchanged | `SimulationResult.log_rows()`, `verify_original_unchanged()` |
| Translate reference and mutated DNA, summarize amino-acid changes / frameshifts | `translation.classify_effect` |
| Experiments: type, number, edit distance / protein change | `experiments.py`, `results/` |
| Minimum success: same seed -> identical events; length change matches log | `test_simulator.py`, `SimulationResult.verify()` |
| Known-answer example, failure/limitation analysis, biological interpretation | `tests/`, sections below |

## Biological interpretation (from `results/summary.txt`, seed 42, 100 runs per condition)

* **Substitutions are the gentlest change** (DNA edit distance 1). About a quarter are *silent*
  because the genetic code is redundant (several codons give the same amino acid), most are *missense*
  (one amino acid changes), and a few create an early stop (*nonsense*).
* **Insertions and deletions are far more damaging than their size suggests.** They change the DNA
  by only about 2 bases, yet the protein changes by about 28-32 amino acids on average, because most
  of them are *frameshifts* (length change not a multiple of 3) that rewrite every codon after the edit.
  Only the ones whose length is a multiple of 3 are *in-frame* and keep the rest of the protein.
* **Duplications** are big at DNA level (largest edit distance) and behave like indels: roughly one
  third have a length multiple of 3 (in-frame), the rest are frameshifts.
* **Inversions** keep the length, so they never cause a frameshift; most turn into missense changes
  inside the inverted region.
* **More mutations = more damage**, but the *share of frameshifts* first rises and then falls with 10-20
  mutations, because several indels can cancel to a multiple of 3 and because the protein becomes
  so short (random stops appear early) that the comparison saturates.
* **Position matters for nonsense mutations**: a stop codon near the start (region R1) removes many more
  amino acids than the same event near the end (region R4: 6.69 vs 0.30 on average).
* **What these results do NOT show:** the simulator uses uniform random positions and equal
  probabilities for all mutation types. Real mutation rates are very different (e.g. substitutions are far
  more common than inversions), and real protein impact depends on protein structure and function,
  which this project does not model. Numbers are educational, not predictions of disease.

## Failure and limitation analysis

* Only the standard genetic code and only A, C, G, T are supported (no N / ambiguity codes, no RNA).
* Protein effect is defined only for a *valid coding sequence* (starts with ATG, ends with a stop, no stop inside);
  for non-coding DNA only DNA edit distance is reported.
* Frameshift is decided from the **net** length change, so two frameshifts that cancel look like an "in-frame" change.
* An inversion of a palindromic segment (e.g. `ACGT`) changes nothing, so it is rejected; the random mode silently
  draws a new segment. A sequence too short for a requested mutation raises a clear `RuntimeError`
  (tested with a 1-base sequence and an inversion).
* Classification looks only at the first stop codon and the first reading frame; alternative start codons,
  splicing and regulatory effects are not modelled.
* Edit distance uses unit costs; real alignments use scoring matrices (a later lab).
* Educational simulation only: not a clinical or forensic tool.
