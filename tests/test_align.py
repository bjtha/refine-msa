import pytest

from refine_msa.alignment import *

def test_select_binary():

    select_binary()

    with pytest.raises(ValueError):
        select_binary(system="Dolphin")

def test_align():

    sequences = {
        "P41407": \
            "MSKVLVLKSSILAGYSQSNQLSDYFVEQWREKHSADEITVRDLAANPIPVLDGELVGALR"
            "PSDAPLTPRQQEALALSDELIAELKAHDVIVIAAPMYNFNISTQLKNYFDLVARAGVTFR"
            "YTENGPEGLVTGKKAIVITSRGGIHKDGPTDLVTPYLSTFLGFIGITDVKFVFAEGIAYG"
            "PEMAAKAQSDAKAAIDSIVSA",
        "Q50H63": \
            "MNMLVINGTPRKHGRTRIAASYIAALYHTDLIDLSEFVLPVFNGEAEQSELLKVQELKQR"
            "VTKADAIVLLSPEYHSGMSGALKNALDFLSSEQFKYKPVALLAVAGGGKGGINALNNMRT"
            "VMRGVYANVIPKQLVLDPVHIDVENATVAENIKESIKELVEELSMFAKAGNPGV"
    }

    aln = align(sequences)

    # The result should contain the same sequence names as the input
    assert list(aln) == ["P41407", "Q50H63"]

    # The output sequences should have been aligned, so should contain gaps
    assert "-" in aln["P41407"]

    # The output sequences without gaps should be identical to the input sequences
    assert aln["P41407"].replace("-", "") == sequences["P41407"]

@pytest.mark.slow
def test_alignment_error():

    # Malformed fasta causes alignment to fail and raises a RuntimeError
    with pytest.raises(RuntimeError, match="MUSCLE"):
        align({"P41407": ""})