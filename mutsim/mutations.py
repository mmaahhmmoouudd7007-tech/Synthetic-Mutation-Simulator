"""The five mutation operations with strict validation.

Coordinate convention (used everywhere in this project):
  * 0-based positions, like Python indexes.
  * A segment is [start, end): `start` is included, `end` is NOT.
  * Every event is stored in ONE uniform form:
        sequence_after = sequence_before[:start] + alt + sequence_before[end:]
    so   substitution  : ref = old base,        alt = new base
         insertion     : ref = "" (start==end), alt = inserted bases
         deletion      : ref = deleted bases,   alt = ""
         inversion     : ref = segment,         alt = inverted segment
         duplication   : ref = segment,         alt = segment twice
"""

from dataclasses import asdict, dataclass

from .sequence import reverse_complement, validate_dna

KINDS = ("substitution", "insertion", "deletion", "inversion", "duplication")


@dataclass(frozen=True)
class MutationEvent:
    kind: str
    start: int
    end: int
    ref: str
    alt: str
    length_before: int
    length_after: int

    @property
    def length_change(self):
        return self.length_after - self.length_before

    def to_dict(self):
        data = asdict(self)
        data["length_change"] = self.length_change
        return data


def apply_event(seq, event):
    """Apply one recorded event, after checking it really fits `seq`."""
    if len(seq) != event.length_before:
        raise ValueError("Event was recorded for a sequence of a different length.")
    if seq[event.start:event.end] != event.ref:
        raise ValueError("Event reference bases do not match the sequence.")
    return seq[:event.start] + event.alt + seq[event.end:]


def replay(original, events):
    """Re-apply a whole log to the original sequence."""
    seq = original
    for event in events:
        seq = apply_event(seq, event)
    return seq


def _check_ints(**values):
    for name, value in values.items():
        if isinstance(value, bool) or not isinstance(value, int):
            raise TypeError(f"{name} must be an integer, got {value!r}.")


def _check_segment(length, start, end, min_len):
    _check_ints(start=start, end=end)
    if not 0 <= start < end <= length:
        raise ValueError(f"Segment [{start}, {end}) is outside the sequence (length {length}).")
    if end - start < min_len:
        raise ValueError(f"Segment must contain at least {min_len} base(s).")


def _build(kind, seq, start, end, alt):
    ref = seq[start:end]
    event = MutationEvent(kind, start, end, ref, alt, len(seq), len(seq) - len(ref) + len(alt))
    return apply_event(seq, event), event


def substitution(seq, pos, new_base):
    """Replace the base at `pos` with a DIFFERENT base."""
    seq = validate_dna(seq)
    new_base = validate_dna(new_base)
    _check_ints(pos=pos)
    if len(new_base) != 1:
        raise ValueError("new_base must be exactly one base.")
    if not 0 <= pos < len(seq):
        raise ValueError(f"pos {pos} is outside 0..{len(seq) - 1}.")
    if seq[pos] == new_base:
        raise ValueError("A substitution must change the base.")
    return _build("substitution", seq, pos, pos + 1, new_base)


def insertion(seq, pos, bases):
    """Insert `bases` so that they start at index `pos` (0..len(seq))."""
    seq = validate_dna(seq)
    bases = validate_dna(bases)
    _check_ints(pos=pos)
    if not 0 <= pos <= len(seq):
        raise ValueError(f"pos {pos} is outside 0..{len(seq)}.")
    return _build("insertion", seq, pos, pos, bases)


def deletion(seq, pos, length=1):
    """Delete `length` bases starting at `pos`."""
    seq = validate_dna(seq)
    _check_ints(pos=pos, length=length)
    if length < 1:
        raise ValueError("length must be at least 1.")
    _check_segment(len(seq), pos, pos + length, 1)
    if length >= len(seq):
        raise ValueError("Cannot delete the whole sequence.")
    return _build("deletion", seq, pos, pos + length, "")


def inversion(seq, start, end, mode="reverse_complement"):
    """Flip the segment [start, end).

    mode="reverse_complement" is the biological inversion (the segment is
    replaced by what the opposite strand would read). mode="reverse" simply
    reads the letters backwards (a string exercise, not real biology).
    """
    seq = validate_dna(seq)
    _check_segment(len(seq), start, end, 2)
    segment = seq[start:end]
    if mode == "reverse_complement":
        flipped = reverse_complement(segment)
    elif mode == "reverse":
        flipped = segment[::-1]
    else:
        raise ValueError("mode must be 'reverse_complement' or 'reverse'.")
    if flipped == segment:
        raise ValueError("This inversion would not change the sequence.")
    return _build("inversion", seq, start, end, flipped)


def duplication(seq, start, end):
    """Copy the segment [start, end) and place the copy right after it."""
    seq = validate_dna(seq)
    _check_segment(len(seq), start, end, 1)
    segment = seq[start:end]
    return _build("duplication", seq, start, end, segment + segment)
