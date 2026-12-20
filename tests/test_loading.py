from tempfile import TemporaryDirectory

import pytest

from tests import TEST_DATA_PATH
from refine_msa.loading import *


def loader_with_string(loader_fn: Callable, filename: str, text: str):

    with TemporaryDirectory() as tmp_dir:
        input_file = Path(tmp_dir) / filename
        input_file.write_text(text)
        return loader_fn(input_file)


def test_read_fasta():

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
    with pytest.raises(ParseError):
        read_fasta(text)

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


def test_load_alignment():

    # Aligments are loaded from the given path
    path = str(TEST_DATA_PATH / "aln.afa")
    data = load_alignment(path)
    assert len(data) == 3

    # Attempting to load a file with an unrecognised extension raises a ParseError
    path = str(TEST_DATA_PATH / "seqs.fasta")
    with pytest.raises(ParseError, match="fasta"):
        load_alignment(path)

    # Parsing errors from the inner parser function are propogated up
    text = "\n".join([
        ">P41407",
        "",
        ">Q50H63",
        "MKGLIIIGSAQVN--SHTSAL",
        "LLGIAVPTQIATHDSDFAKNE",
    ])
    with pytest.raises(ParseError, match="P41407 has no sequence"):
        loader_with_string(load_alignment, "bad-aln.afa", text)

    # Invalid sequences raise a ValidationError
    text = "\n".join([
        ">name",
        "X",
    ])
    with pytest.raises(ValidationError, match="Invalid sequence"):
        loader_with_string(load_alignment, "bad-aln.afa", text)

    # Mismatched sequence lengths raise a ValidationError
    text = "\n".join([
        ">P41407",
        "MSKVLVLK--ILAGYSQSNQL",
        "FLGF-----IGITDVKF",
        "",
        ">Q50H63",
        "MKGLIIIGSAQVN--SHTSAL",
        "LLGIAVPTQIATHDSDFAKNE",
    ])
    with pytest.raises(ValidationError, match="length"):
        loader_with_string(load_alignment, "bad-aln.afa", text)


def test_load_sequences():

    # Sequences are loaded from the given path
    path = str(TEST_DATA_PATH / "seqs.fasta")
    data = load_sequences(path)
    assert len(data) == 3

    # Attempting to load a file with an unrecognised extension raises a ParseError
    path = str(TEST_DATA_PATH / "aln.afa")
    with pytest.raises(ParseError, match="afa"):
        load_sequences(path)

    # Parsing errors from the inner parser function are propogated up
    text = "\n".join([
        ">P41407",
        "",
        ">Q50H63",
        "MKGLIIIGSAQVNSHTSAL",
        "LLGIAVPTQIATHDSDFAKNE",
    ])
    with pytest.raises(ParseError, match="P41407 has no sequence"):
        loader_with_string(load_sequences, "bad-seqs.fa", text)

    # Invalid sequences raise a ValidationError
    text = "\n".join([
        ">name",
        "X",
    ])
    with pytest.raises(ValidationError, match="Invalid sequence"):
        loader_with_string(load_sequences, "bad-seqs.fa", text)