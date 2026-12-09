import random

DNA_BASES = ["A", "T", "C", "G"]


def validate_dna(sequence):
    sequence = sequence.upper().strip()

    if not sequence:
        return False

    for base in sequence:
        if base not in DNA_BASES:
            return False

    return True


def substitution(sequence):
    position = random.randrange(len(sequence))
    old_base = sequence[position]

    new_base = random.choice(
        [base for base in DNA_BASES if base != old_base]
    )

    mutated = (
        sequence[:position]
        + new_base
        + sequence[position + 1:]
    )

    return mutated


def insertion(sequence):
    position = random.randrange(len(sequence) + 1)
    base = random.choice(DNA_BASES)

    return sequence[:position] + base + sequence[position:]


def deletion(sequence):
    if len(sequence) < 2:
        return sequence

    position = random.randrange(len(sequence))

    return sequence[:position] + sequence[position + 1:]


def inversion(sequence):
    if len(sequence) < 2:
        return sequence

    start = random.randrange(len(sequence) - 1)
    end = random.randrange(start + 2, len(sequence) + 1)

    segment = sequence[start:end][::-1]

    return sequence[:start] + segment + sequence[end:]


def duplication(sequence):
    start = random.randrange(len(sequence))
    end = random.randrange(start + 1, len(sequence) + 1)

    segment = sequence[start:end]

    return sequence[:end] + segment + sequence[end:]


def main():
    print("=== DNA Mutation Simulator ===")

    sequence = input("Enter DNA sequence: ").upper().strip()

    if not validate_dna(sequence):
        print("Invalid DNA sequence!")
        print("Use only A, T, C, G.")
        return

    print("\nChoose mutation type:")
    print("1. Substitution")
    print("2. Insertion")
    print("3. Deletion")
    print("4. Inversion")
    print("5. Duplication")

    choice = input("\nYour choice: ")

    mutations = {
        "1": substitution,
        "2": insertion,
        "3": deletion,
        "4": inversion,
        "5": duplication
    }

    if choice not in mutations:
        print("Invalid choice!")
        return

    mutated_sequence = mutations[choice](sequence)

    print("\nOriginal DNA:", sequence)
    print("Mutated DNA:", mutated_sequence)


if __name__ == "__main__":
    main()
