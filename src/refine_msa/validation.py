ALLOWED_SYMBOLS = set("ACDEFGHIKLMNPQRSTVWY-")

def is_valid_aa_sequence(sequence: str) -> bool:
    if not sequence:
        return False
    return not bool(set(sequence) - ALLOWED_SYMBOLS)