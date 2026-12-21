"""Distances between two strings (DNA or protein)."""


def hamming_distance(a, b):
    """Number of positions that differ. Only defined for equal lengths."""
    if len(a) != len(b):
        raise ValueError("Hamming distance needs strings of equal length.")
    return sum(1 for x, y in zip(a, b) if x != y)


def edit_distance(a, b):
    """Levenshtein distance: the fewest substitutions/insertions/deletions
    that turn `a` into `b`.

    Speed-up that keeps the answer exact: the identical beginning and the
    identical ending of both strings never need editing, so they are cut off
    before the table is filled in.
    """
    start = 0
    shortest = min(len(a), len(b))
    while start < shortest and a[start] == b[start]:
        start += 1
    a, b = a[start:], b[start:]

    end = 0
    shortest = min(len(a), len(b))
    while end < shortest and a[-1 - end] == b[-1 - end]:
        end += 1
    if end:
        a, b = a[:len(a) - end], b[:len(b) - end]

    if not a:
        return len(b)
    if not b:
        return len(a)

    previous = list(range(len(b) + 1))
    for i, char_a in enumerate(a, 1):
        current = [i] + [0] * len(b)
        for j, char_b in enumerate(b, 1):
            cost = 0 if char_a == char_b else 1
            current[j] = min(previous[j] + 1,        # delete char_a
                             current[j - 1] + 1,     # insert char_b
                             previous[j - 1] + cost) # substitute / keep
        previous = current
    return previous[-1]
