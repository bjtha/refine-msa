import tempfile

from refine_msa.output import *


def test_alignment_to_fasta_string():

    aln = {
        "P41407": "MSKVLVLK--ILAGYSQSNQLFLGF-----IGITDVKFVFAE",
        "Q50H63": "MKGLIIIGSAQVN--SHTSALLLGIAVPTQIATHDSDFAKNE"
    }

    text = "\n".join([
        ">P41407",
        "MSKVLVLK--ILAGYSQSNQLFLGF-----IGITDVKFVFAE",
        "",
        ">Q50H63",
        "MKGLIIIGSAQVN--SHTSALLLGIAVPTQIATHDSDFAKNE",
        ""
    ])

    # Alignments are converted to an aligned fasta string
    assert sequences_to_fasta_string(aln) == text

    # ...unless 'ungapped' is True, in which case gaps are stripped
    text = "\n".join([
        ">P41407",
        "MSKVLVLKILAGYSQSNQLFLGFIGITDVKFVFAE",
        "",
        ">Q50H63",
        "MKGLIIIGSAQVNSHTSALLLGIAVPTQIATHDSDFAKNE",
        ""
    ])
    assert sequences_to_fasta_string(aln, ungapped=True) == text


def test_write_alignment_to_fasta():

    aln = {
        "P41407": "MSKVLVLK--ILAGYSQSNQLFLGF-----IGITDVKFVFAE",
        "Q50H63": "MKGLIIIGSAQVN--SHTSALLLGIAVPTQIATHDSDFAKNE"
    }

    text = "\n".join([
        ">P41407",
        "MSKVLVLK--ILAGYSQSNQLFLGF-----IGITDVKFVFAE",
        "",
        ">Q50H63",
        "MKGLIIIGSAQVN--SHTSALLLGIAVPTQIATHDSDFAKNE",
        ""
    ])

    with tempfile.TemporaryDirectory() as tmpdir:
        path = Path(tmpdir) / "test.afa"
        write_sequences_to_fasta(aln, path)
        assert path.read_text() == text
