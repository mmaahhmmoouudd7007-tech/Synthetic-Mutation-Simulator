"""Seeded, reproducible mutation simulator with a complete event log."""

import random
from dataclasses import dataclass

from .mutations import (KINDS, deletion, duplication, insertion, inversion,
                        replay, substitution)
from .sequence import VALID_BASES, sequence_digest, validate_dna


@dataclass(frozen=True)
class SimulationResult:
    original: str
    mutated: str
    events: tuple
    seed: object

    @property
    def net_length_change(self):
        return len(self.mutated) - len(self.original)

    def verify(self):
        """Check the two promises of the simulator; raise if either is broken.

        1. The length change equals the sum of the lengths in the log.
        2. Replaying the log on the original gives exactly the mutated sequence.
        """
        total = sum(event.length_change for event in self.events)
        if self.net_length_change != total:
            raise RuntimeError("Length change does not match the mutation log.")
        if replay(self.original, self.events) != self.mutated:
            raise RuntimeError("Replaying the log does not reproduce the mutated sequence.")
        return True

    def log_rows(self):
        """The log as a list of dictionaries (ready for CSV)."""
        return [dict(event_no=i, **event.to_dict())
                for i, event in enumerate(self.events, 1)]


class MutationSimulator:
    """Introduce mutations into one reference sequence.

    The reference is never modified: every simulate() call starts from it.
    With the same seed, a new simulator gives exactly the same events.
    Positions in the log refer to the sequence AS IT WAS just before that
    event (events are applied one after another).
    """

    def __init__(self, sequence, seed=None, max_indel=3, max_segment=10):
        if max_indel < 1 or max_segment < 2:
            raise ValueError("max_indel must be >= 1 and max_segment >= 2.")
        self._original = validate_dna(sequence)
        self._digest = sequence_digest(self._original)
        self.seed = seed
        self.max_indel = max_indel
        self.max_segment = max_segment
        self._rng = random.Random(seed)

    @property
    def original(self):
        return self._original

    def verify_original_unchanged(self):
        if sequence_digest(self._original) != self._digest:
            raise RuntimeError("The original sequence was modified!")
        return True

    def simulate(self, counts=None, n_random=None, kinds=KINDS):
        """Run one simulation.

        counts   : {"substitution": 2, "deletion": 1, ...} exact numbers per type
        n_random : total number of mutations, types chosen randomly from `kinds`
        Exactly one of the two must be given.
        """
        if (counts is None) == (n_random is None):
            raise ValueError("Give exactly one of `counts` or `n_random`.")

        if counts is not None:
            unknown = set(counts) - set(KINDS)
            if unknown:
                raise ValueError(f"Unknown mutation kind(s): {sorted(unknown)}")
            plan = []
            for kind in KINDS:
                number = counts.get(kind, 0)
                if isinstance(number, bool) or not isinstance(number, int) or number < 0:
                    raise ValueError(f"Count for {kind} must be a non-negative integer.")
                plan += [kind] * number
            self._rng.shuffle(plan)
        else:
            if isinstance(n_random, bool) or not isinstance(n_random, int) or n_random < 0:
                raise ValueError("n_random must be a non-negative integer.")
            kinds = tuple(kinds)
            if not kinds or set(kinds) - set(KINDS):
                raise ValueError("kinds must be a non-empty subset of the five mutation types.")
            plan = [self._rng.choice(kinds) for _ in range(n_random)]

        seq = self._original
        events = []
        for kind in plan:
            seq, event = self._random_event(seq, kind)
            events.append(event)

        self.verify_original_unchanged()
        result = SimulationResult(self._original, seq, tuple(events), self.seed)
        result.verify()
        return result

    def _random_event(self, seq, kind):
        rng = self._rng
        n = len(seq)
        for _ in range(100):
            try:
                if kind == "substitution":
                    pos = rng.randrange(n)
                    base = rng.choice([b for b in VALID_BASES if b != seq[pos]])
                    return substitution(seq, pos, base)
                if kind == "insertion":
                    pos = rng.randint(0, n)
                    size = rng.randint(1, self.max_indel)
                    bases = "".join(rng.choice(VALID_BASES) for _ in range(size))
                    return insertion(seq, pos, bases)
                if kind == "deletion":
                    size = rng.randint(1, min(self.max_indel, n - 1))
                    pos = rng.randrange(n - size + 1)
                    return deletion(seq, pos, size)
                size = rng.randint(2, min(self.max_segment, n))
                start = rng.randrange(n - size + 1)
                if kind == "inversion":
                    return inversion(seq, start, start + size)
                return duplication(seq, start, start + size)
            except ValueError:
                continue  # e.g. a palindromic segment: just draw again
        raise RuntimeError(f"Could not create a valid {kind} on a sequence of length {n}.")
