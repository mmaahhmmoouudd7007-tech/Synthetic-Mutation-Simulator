"""Command line interface:  python -m mutsim <demo|mutate|experiments|web>"""

import argparse
import csv
import sys

from . import experiments
from .distance import edit_distance
from .mutations import (KINDS, deletion, duplication, insertion, inversion,
                        substitution)
from .sequence import read_fasta, write_fasta
from .simulator import MutationSimulator
from .translation import classify_effect, is_valid_cds

ALIASES = {"sub": "substitution", "ins": "insertion", "del": "deletion",
           "inv": "inversion", "dup": "duplication"}


def _wrap(seq, width=60):
    return "\n".join("    " + seq[i:i + width] for i in range(0, len(seq), width))


def _print_effect(original, mutated):
    effect = classify_effect(original, mutated)
    print(f"  Protein before : {effect.ref_protein}")
    print(f"  Protein after  : {effect.mut_protein}")
    print(f"  Effect         : {effect.classification}")
    if effect.aa_changes:
        print(f"  Amino acid changes: {', '.join(effect.aa_changes)}")
    print(f"  Protein edit distance: {effect.protein_edit_distance}"
          f"   premature stop: {'yes' if effect.premature_stop else 'no'}")


def cmd_demo(_args):
    gene = "ATGGCCATTGTAATGGGCCGCTGA"
    cases = [
        ("Substitution at 6 (A->G)", lambda: substitution(gene, 6, "G")),
        ("Substitution at 8 (T->C), silent", lambda: substitution(gene, 8, "C")),
        ("Insertion of AAA at 6", lambda: insertion(gene, 6, "AAA")),
        ("Deletion of 1 base at 3", lambda: deletion(gene, 3, 1)),
        ("Inversion of [3, 9)", lambda: inversion(gene, 3, 9)),
        ("Duplication of [3, 9)", lambda: duplication(gene, 3, 9)),
    ]
    print(f"Reference gene: {gene}\n")
    for title, make in cases:
        mutated, event = make()
        print(f"== {title}")
        print(f"  Event: {event.kind} [{event.start},{event.end}) "
              f"'{event.ref}' -> '{event.alt}' (length change {event.length_change:+d})")
        print(f"  DNA before : {gene}")
        print(f"  DNA after  : {mutated}")
        print(f"  DNA edit distance: {edit_distance(gene, mutated)}")
        _print_effect(gene, mutated)
        print()
    return 0


def _parse_counts(text):
    counts = {}
    for part in text.split(","):
        name, _, number = part.partition("=")
        name = ALIASES.get(name.strip(), name.strip())
        if name not in KINDS or not number.strip().isdigit():
            raise ValueError(f"Bad --counts item '{part}'. Example: substitution=2,deletion=1")
        counts[name] = int(number)
    return counts


def cmd_mutate(args):
    records = read_fasta(args.fasta)
    if args.record:
        found = dict(records)
        if args.record not in found:
            raise ValueError(f"Record '{args.record}' not found. Available: {', '.join(found)}")
        rec_id, seq = args.record, found[args.record]
    else:
        rec_id, seq = records[0]

    sim = MutationSimulator(seq, seed=args.seed)
    if args.counts:
        result = sim.simulate(counts=_parse_counts(args.counts))
    else:
        result = sim.simulate(n_random=args.random)

    print(f"Record: {rec_id}   seed: {args.seed}")
    print(f"Original ({len(result.original)} nt):\n{_wrap(result.original)}")
    print(f"Mutated  ({len(result.mutated)} nt):\n{_wrap(result.mutated)}")
    print(f"DNA edit distance: {edit_distance(result.original, result.mutated)}")
    print(f"Net length change: {result.net_length_change:+d}")
    print("\nMutation log (positions refer to the sequence just before each event):")
    for row in result.log_rows():
        print(f"  {row['event_no']:>2}. {row['kind']:<12} [{row['start']},{row['end']}) "
              f"'{row['ref']}' -> '{row['alt']}'  ({row['length_change']:+d})")
    if is_valid_cds(result.original)[0]:
        print("\nProtein effect (the reference is a valid coding sequence):")
        _print_effect(result.original, result.mutated)

    if args.out_fasta:
        write_fasta(args.out_fasta, [(rec_id + "_original", result.original),
                                     (rec_id + "_mutated", result.mutated)])
        print(f"\nWrote {args.out_fasta}")
    if args.log_csv:
        rows = result.log_rows()
        if rows:
            with open(args.log_csv, "w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()), lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
            print(f"Wrote {args.log_csv}")
    return 0


def cmd_experiments(args):
    text = experiments.run_all(args.out, replicates=args.replicates, seed=args.seed)
    print(text)
    print(f"Raw CSV files and summary.txt were written to: {args.out}")
    return 0


def cmd_web(args):
    from . import web
    web.serve(port=args.port, open_browser=not args.no_browser)
    return 0


def build_parser():
    parser = argparse.ArgumentParser(prog="mutsim", description="Synthetic DNA mutation simulator")
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser("demo", help="show every mutation type on a tiny gene")

    mutate = sub.add_parser("mutate", help="mutate a sequence from a FASTA file")
    mutate.add_argument("--fasta", required=True)
    mutate.add_argument("--record", help="record identifier (default: the first record)")
    group = mutate.add_mutually_exclusive_group(required=True)
    group.add_argument("--counts", help="e.g. substitution=2,insertion=1 (or sub=2,ins=1)")
    group.add_argument("--random", type=int, help="total number of random mutations")
    mutate.add_argument("--seed", type=int, default=42)
    mutate.add_argument("--out-fasta")
    mutate.add_argument("--log-csv")

    web_cmd = sub.add_parser("web", help="open the graphical interface in the browser")
    web_cmd.add_argument("--port", type=int, default=8000)
    web_cmd.add_argument("--no-browser", action="store_true")

    exp = sub.add_parser("experiments", help="run the three experiments")
    exp.add_argument("--out", default="results")
    exp.add_argument("--replicates", type=int, default=100)
    exp.add_argument("--seed", type=int, default=42)
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    handlers = {"demo": cmd_demo, "mutate": cmd_mutate, "experiments": cmd_experiments,
                "web": cmd_web}
    try:
        return handlers[args.command](args)
    except (ValueError, OSError) as err:
        print(f"Error: {err}", file=sys.stderr)
        return 1
