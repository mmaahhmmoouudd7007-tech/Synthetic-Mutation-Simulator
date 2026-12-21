"""Controlled, fully seeded experiments on the mutation simulator.

Experiment 1: effect of the mutation TYPE (coding and non-coding sequence).
Experiment 2: effect of the NUMBER of mutations.
Experiment 3: effect of the POSITION of a substitution inside the gene.
"""

import csv
import random
import statistics
from collections import OrderedDict
from pathlib import Path

from .distance import edit_distance
from .mutations import KINDS, substitution
from .sequence import VALID_BASES, read_fasta
from .simulator import MutationSimulator
from .translation import classify_effect

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
EFFECT_ORDER = ("no_change", "silent", "missense", "nonsense", "stop_lost",
                "start_lost", "inframe_indel", "frameshift")


def load_sequences(data_dir=DATA_DIR):
    """Return {name: (sequence, is_coding)} for the two experiment sequences."""
    coding = dict(read_fasta(Path(data_dir) / "coding.fasta"))
    noncoding = dict(read_fasta(Path(data_dir) / "noncoding.fasta"))
    return OrderedDict([
        ("gene_300", (coding["gene_300"], True)),
        ("noncoding_300", (noncoding["noncoding_300"], False)),
    ])


def _measure(result, coding):
    row = OrderedDict(
        net_length_change=result.net_length_change,
        dna_edit_distance=edit_distance(result.original, result.mutated),
    )
    if coding:
        effect = classify_effect(result.original, result.mutated)
        row["effect"] = effect.classification
        row["protein_edit_distance"] = effect.protein_edit_distance
        row["protein_length_ref"] = len(effect.ref_protein)
        row["protein_length_mut"] = len(effect.mut_protein)
        row["premature_stop"] = int(effect.premature_stop)
    else:
        row["effect"] = "n/a"
        row["protein_edit_distance"] = ""
        row["protein_length_ref"] = ""
        row["protein_length_mut"] = ""
        row["premature_stop"] = ""
    return row


def exp_by_type(sequences, replicates, seed):
    rows = []
    for s_idx, (name, (seq, coding)) in enumerate(sequences.items()):
        for k_idx, kind in enumerate(KINDS):
            sim = MutationSimulator(seq, seed=seed + 1000 * s_idx + 100 * k_idx)
            for rep in range(1, replicates + 1):
                result = sim.simulate(counts={kind: 1})
                event = result.events[0]
                row = OrderedDict(sequence=name, coding=int(coding), kind=kind,
                                  replicate=rep, start=event.start, end=event.end)
                row.update(_measure(result, coding))
                rows.append(row)
    return rows


def exp_by_number(cds, counts_list, replicates, seed):
    rows = []
    for number in counts_list:
        sim = MutationSimulator(cds, seed=seed + 10 * number)
        for rep in range(1, replicates + 1):
            result = sim.simulate(n_random=number)
            row = OrderedDict(num_mutations=number, replicate=rep)
            row.update(_measure(result, True))
            rows.append(row)
    return rows


def exp_by_position(cds, replicates, seed, regions=4):
    rng = random.Random(seed)
    n = len(cds)
    size = n // regions
    rows = []
    for r in range(regions):
        lo = r * size
        hi = (r + 1) * size if r < regions - 1 else n
        for _ in range(replicates):
            pos = rng.randrange(lo, hi)
            base = rng.choice([b for b in VALID_BASES if b != cds[pos]])
            mutated, _event = substitution(cds, pos, base)
            effect = classify_effect(cds, mutated)
            rows.append(OrderedDict(
                region=r + 1, region_nt_range=f"{lo}-{hi - 1}", position=pos,
                effect=effect.classification,
                protein_edit_distance=effect.protein_edit_distance,
                protein_length_lost=len(effect.ref_protein) - len(effect.mut_protein),
                premature_stop=int(effect.premature_stop)))
    return rows


def write_csv(path, rows):
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


# ----------------------------------------------------------------- reporting
def _group(rows, *keys):
    groups = OrderedDict()
    for row in rows:
        groups.setdefault(tuple(row[k] for k in keys), []).append(row)
    return groups


def _mean(rows, key):
    values = [float(r[key]) for r in rows if r[key] != ""]
    return statistics.mean(values) if values else None


def _fmt(value, digits=2):
    return "-" if value is None else f"{value:.{digits}f}"


def _share(rows, effect):
    return 100.0 * sum(1 for r in rows if r["effect"] == effect) / len(rows)


def _effects_text(rows):
    if rows[0]["effect"] == "n/a":
        return "n/a (non-coding)"
    parts = [f"{name} {_share(rows, name):.0f}%" for name in EFFECT_ORDER
             if any(r["effect"] == name for r in rows)]
    return ", ".join(parts)


def _table(headers, body):
    widths = [max(len(str(x)) for x in col) for col in zip(headers, *body)]
    line = "  ".join(h.ljust(w) for h, w in zip(headers, widths))
    sep = "  ".join("-" * w for w in widths)
    out = [line, sep]
    out += ["  ".join(str(c).ljust(w) for c, w in zip(r, widths)) for r in body]
    return "\n".join(out)


def bar_chart(title, labels, values, unit="", width=40):
    top = max(values) if values and max(values) > 0 else 1
    label_width = max(len(str(label)) for label in labels)
    lines = [title]
    for label, value in zip(labels, values):
        bar = "#" * int(round(width * value / top))
        lines.append(f"  {str(label):<{label_width}} | {bar} {value:.2f}{unit}")
    return "\n".join(lines)


def build_summary(r1, r2, r3, replicates, seed):
    out = ["MUTATION SIMULATOR - EXPERIMENT SUMMARY",
           f"seed = {seed}, replicates per condition = {replicates}",
           "(all numbers are reproducible: same seed -> same file)", ""]

    out.append("EXPERIMENT 1 - One mutation of each type")
    body = []
    for (seq_name, kind), rows in _group(r1, "sequence", "kind").items():
        body.append([seq_name, kind, len(rows), _fmt(_mean(rows, "dna_edit_distance")),
                     _fmt(_mean(rows, "net_length_change")),
                     _fmt(_mean(rows, "protein_edit_distance")), _effects_text(rows)])
    out.append(_table(["sequence", "type", "n", "DNA edit dist", "mean length chg",
                       "protein edit dist", "protein effects"], body))
    out.append("")
    coding_groups = [(k[1], rows) for k, rows in _group(r1, "sequence", "kind").items()
                     if k[0] == "gene_300"]
    out.append(bar_chart("Mean DNA edit distance (gene_300)", [k for k, _ in coding_groups],
                         [_mean(rows, "dna_edit_distance") for _, rows in coding_groups]))
    out.append("")
    out.append(bar_chart("Mean protein edit distance (gene_300)", [k for k, _ in coding_groups],
                         [_mean(rows, "protein_edit_distance") for _, rows in coding_groups]))
    out.append("")

    out.append("EXPERIMENT 2 - Number of random mutations (gene_300)")
    body, labels, dna_vals, fs_vals, prot_vals = [], [], [], [], []
    for (number,), rows in _group(r2, "num_mutations").items():
        dna = _mean(rows, "dna_edit_distance")
        prot = _mean(rows, "protein_edit_distance")
        frameshift = _share(rows, "frameshift")
        body.append([number, len(rows), _fmt(dna), _fmt(_mean(rows, "net_length_change")),
                     f"{frameshift:.0f}%", _fmt(prot), _fmt(_mean(rows, "protein_length_mut"), 1)])
        labels.append(f"{number} mutations")
        dna_vals.append(dna)
        fs_vals.append(frameshift)
        prot_vals.append(prot)
    out.append(_table(["mutations", "n", "DNA edit dist", "mean length chg", "frameshift",
                       "protein edit dist", "mean protein length"], body))
    out.append("")
    out.append(bar_chart("Mean DNA edit distance", labels, dna_vals))
    out.append("")
    out.append(bar_chart("Mean protein edit distance", labels, prot_vals))
    out.append("")
    out.append(bar_chart("Share of runs with a frameshift", labels, fs_vals, unit="%"))
    out.append("")

    out.append("EXPERIMENT 3 - Where does a single substitution land? (gene_300)")
    body, labels, lost_vals = [], [], []
    for (region,), rows in _group(r3, "region").items():
        lost = _mean(rows, "protein_length_lost")
        body.append([f"R{region} ({rows[0]['region_nt_range']})", len(rows),
                     f"{_share(rows, 'silent'):.0f}%", f"{_share(rows, 'missense'):.0f}%",
                     f"{_share(rows, 'nonsense'):.0f}%", _fmt(lost)])
        labels.append(f"R{region} nt {rows[0]['region_nt_range']}")
        lost_vals.append(lost)
    out.append(_table(["region", "n", "silent", "missense", "nonsense",
                       "mean amino acids lost"], body))
    out.append("")
    out.append(bar_chart("Mean amino acids lost per region", labels, lost_vals))
    out.append("")
    return "\n".join(out)


def run_all(out_dir="results", replicates=100, seed=42, data_dir=DATA_DIR):
    """Run the three experiments and write 3 CSV files plus summary.txt."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    sequences = load_sequences(data_dir)
    cds = sequences["gene_300"][0]

    r1 = exp_by_type(sequences, replicates, seed)
    r2 = exp_by_number(cds, (1, 2, 5, 10, 20), replicates, seed + 1)
    r3 = exp_by_position(cds, replicates, seed + 2)

    write_csv(out / "exp1_by_type.csv", r1)
    write_csv(out / "exp2_by_number.csv", r2)
    write_csv(out / "exp3_by_position.csv", r3)
    text = build_summary(r1, r2, r3, replicates, seed)
    with open(out / "summary.txt", "w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)
    return text
