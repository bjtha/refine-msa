ALLOWED_SYMBOLS = set("ACDEFGHIKLMNPQRSTVWY")
ALLOWED_ALIGNED_SYMBOLS = set("ACDEFGHIKLMNPQRSTVWY-")


def is_valid_sequence(sequence: str) -> bool:
    if not sequence:
        return False
    return not bool(set(sequence) - ALLOWED_SYMBOLS)

def is_valid_aligned_sequence(sequence: str) -> bool:
    if not sequence:
        return False
    return not bool(set(sequence) - ALLOWED_ALIGNED_SYMBOLS)