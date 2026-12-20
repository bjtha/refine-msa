from refine_msa.validation import is_valid_sequence, is_valid_aligned_sequence


def test_is_valid_sequence():
    assert is_valid_sequence("ACDEFGHIKLMNPQRSTVWY")
    assert not is_valid_sequence("M-")
    assert not is_valid_sequence("")
    assert not is_valid_sequence("AX")

def test_is_valid_aligned_sequence():
    assert is_valid_aligned_sequence("ACDEFGHIKLMNPQRSTVWY-")
    assert not is_valid_aligned_sequence("")
    assert not is_valid_aligned_sequence("AX")