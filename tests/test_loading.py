import pytest

from tests import TEST_DATA_PATH
from refine_msa.loading import *

def test_read_aligned_fasta():

    # Fasta strings are parsed into a dictionary of { name: sequence }
    text = "\n".join([
        ">P41407",
        "MSKVLVLK--ILAGYSQSNQL",
        "FLGF-----IGITDVKFVFAE",
        "",
        ">Q50H63",
        "MKGLIIIGSAQVN--SHTSAL",
        "LLGIAVPTQIATHDSDFAKNE",
    ])

    data = read_fasta(text)
    assert len(data) == 2
    assert list(data) == ["P41407", "Q50H63"]
    seqs = list(data.values())
    assert seqs[0][:10] == "MSKVLVLK--"
    assert seqs[0][16:26] == "QSNQLFLGF-"
    assert seqs[-1][-10:] == "THDSDFAKNE"

    # Missing header raises a ParseError
    text = "\n".join([
        "MSKVLVLK--ILAGYSQSNQL",
        "FLGF-----IGITDVKFVFAE",
        "",
        ">Q50H63",
        "MKGLIIIGSAQVN--SHTSAL",
        "LLGIAVPTQIATHDSDFAKNE",
    ])

    with pytest.raises(ParseError):
        read_fasta(text)

    # Missing sequence raises a ParseError
    text = "\n".join([
        ">P41407",
        "",
        ">Q50H63",
        "MKGLIIIGSAQVN--SHTSAL",
        "LLGIAVPTQIATHDSDFAKNE",
    ])

    # Empty file raises a ParseError
    text = ""
    with pytest.raises(ParseError):
        read_fasta(text)


def test_read_clustal():

    # CLUSTAL alignment strings are read into a dictionary of { name: sequence }
    # Whitespace in names is tolerated
    text = "\n".join([
        "CLUSTAL O(1.2.4) multiple sequence alignment",
        "",
        "",
        "P41407 A    MSKVLVLKSSILAGYSQS--",
        "O07529      ------MNMLVINGTPRKHG",
        "            ::  :: *  :        :",
        "",
        "P41407 A    GALRPSDAPLTPRQQEALAL",
        "O07529      GE--------AEQSE--LLK",
        "            *         :   :     "
    ])
    data = read_clustal(text)
    assert len(data) == 2
    assert list(data) == ["P41407 A", "O07529"]
    seqs = list(data.values())
    assert seqs[0][:10] == "MSKVLVLKSS"
    assert seqs[1][15:25] == "PRKHGGE---"
    assert seqs[-1][-10:] == "AEQSE--LLK"

    # Alignments with line counts are read the same
    text = "\n".join([
        "CLUSTAL O(1.2.4) multiple sequence alignment",
        "",
        "",
        "P41407 A    MSKVLVLKSSILAGYSQS--   18",
        "O07529      ------MNMLVINGTPRKHG   14",
        "            ::  :: *  :        :",
        "",
        "P41407 A    GALRPSDAPLTPRQQEALAL   38",
        "O07529      GE--------AEQSE--LLK   24",
        "            *         :   :     "
    ])
    assert data == read_clustal(text)

    # Duplicated names raise a ParseError
    text = "\n".join([
        "CLUSTAL O(1.2.4) multiple sequence alignment",
        "",
        "",
        "P41407 A    MSKVLVLKSSILAGYSQS--   18",
        "P41407 A    ------MNMLVINGTPRKHG   14",
        "            ::  :: *  :        :",
        "",
        "P41407 A    GALRPSDAPLTPRQQEALAL   38",
        "P41407 A    GE--------AEQSE--LLK   24",
        "            *         :   :     "
    ])
    with pytest.raises(ParseError):
        read_clustal(text)

    # Empty file raises a ParseError
    text = ""
    with pytest.raises(ParseError):
        read_clustal(text)


def test_load():

    # Aligments are loaded from the given path
    path = str(TEST_DATA_PATH / "aln.afa")
    data = load(path)
    assert len(data) == 3

    # Attempting to load a file with an unrecognised extension
    # raises a ParseError
    path = str(TEST_DATA_PATH / "aln.xxx")
    with pytest.raises(ParseError, match="xxx"):
        load(path)

    # Parsing errors from the inner reader function are propogated up
    path = str(TEST_DATA_PATH / "bad-aln.afa")
    with pytest.raises(ParseError, match="P41407"):
        load(path)
