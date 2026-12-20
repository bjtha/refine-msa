from refine_msa.validation import is_valid_aa_sequence


def test_is_valid_aa_sequence():
    assert is_valid_aa_sequence("ACDEFGHIKLMNPQRSTVWY-")
    assert not is_valid_aa_sequence("")
    assert not is_valid_aa_sequence("AX")