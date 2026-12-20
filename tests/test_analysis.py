import pytest

from refine_msa.analysis import *

def test_alignment_into_gap_mask():

    aln = {
        "A": "M--",
        "B": "-M-",
        "C": "-MM",
        "D": "MMM",
        "E": "-MM"
    }
    correct_mask = [
        [1, 0, 0],
        [0, 1, 0],
        [0, 1, 1],
        [1, 1, 1],
        [0, 1, 1]
    ]

    # Non-gaps are represented with 1, gaps with 0.
    assert alignment_into_gap_mask(aln) == correct_mask


def test_calculate_score_matrix():

    mask = [
        [1, 0, 0],
        [0, 1, 0],
        [0, 1, 1],
        [1, 1, 1],
        [0, 1, 1]
    ]

    score_matrix = np.array([
        [0.25, 0.00, 0.25],
        [0.50, 0.75, 0.25],
        [0.50, 0.75, 0.50],
        [0.25, 0.75, 0.50],
        [0.50, 0.75, 0.50]
    ])

    # Each position is scored based on the proportion of other rows with the same value
    assert np.array_equal(calculate_score_matrix(mask), score_matrix)


def test_calculate_entropy_per_position():

    aln = {
        "A": "A-E-FI",
        "B": "-CE-GK",
        "C": "-DE-HK",
    }

    # Positions with more diversity, ignoring gaps, have higher entropy
    # Positions with zero diversity have zero entropy
    entropies = [0, 0.15, 0, 0, 0.37, 0.21]
    rounded_result = [round(e, 2) for e in calculate_entropy_per_position(aln)]

    aln = {
        "A": "AA",
        "B": "AC",
        "C": "CA",
    }

    weights = {
        "A": 1,
        "B": 2,
        "C": 0.5,
    }

    # Sequences with higher weights contribute more to the entropy
    rounded_result = [round(e, 2) for e in calculate_entropy_per_position(aln, weights)]
    assert rounded_result == [0.14, 0.23]

    # Supplying incomplete mapping of weights raises a ValueError
    aln = {
        "A": "AA",
        "B": "AC",
        "C": "CA",
        "Elephant": "CC"
    }

    with pytest.raises(ValueError, match="Elephant"):
        calculate_entropy_per_position(aln, weights)


def test_per_sequence_correspondence():

    aln = {
        "A": "M--",
        "B": "-M-",
        "C": "-MM",
        "D": "MMM",
        "E": "-MM"
    }

    scores = {
        "A": 0.17,
        "B": 0.5,
        "C": 0.58,
        "D": 0.5,
        "E": 0.58
    }
    rounded_result = {n: round(s, 2) for n, s in per_sequence_correspondence(aln).items()}

    # Correspondence is averaged over each sequence.
    assert rounded_result == scores

def test_overall_correspondence():

    aln = {
        "A": "M--",
        "B": "-M-",
        "C": "-MM",
        "D": "MMM",
        "E": "-MM"
    }
    # Correspondence is averaged over the whole alignment
    assert round(overall_correspondence(aln), 2) == 0.47

def test_include():

    aln = {
        "A": "M--",
        "B": "-M-",
        "C": "-MM",
        "D": "MMM",
        "E": "-MM"
    }

    result = analyse(aln)
    assert "list_names" not in result

    try:

        # Decorating a function with include adds it to the analysis list
        @include
        def list_names(aln: dict) -> list[str]:
            return list(aln)

        result = analyse(aln)
        assert result["list_names"] == ["A", "B", "C", "D", "E"]

        # Incorrect use raises ValueError
        with pytest.raises(ValueError, match="must be Callable, not str"):
            @include("banana")
            def count():
                ...

    finally:
        # Clean up registration dict
        for fn in ("list_names", "count"):
            if fn in ANALYSERS_BY_NAME:
                ANALYSERS_BY_NAME.pop(fn)


def test_report():

    try:
        @include(report_format="Weight = {:.2f} kg")
        def weight_in_kgs():
            ...

        @include
        def height_in_cms():
            ...

        results = {
            "weight_in_kgs": 0.9755834,
            "height_in_cms": 26,
        }

        items = report(results)
        assert items == ["Weight = 0.98 kg"]
    finally:
        # Clean up registration dict
        for fn in ("weight_in_kgs", "height_in_cms"):
            if fn in ANALYSERS_BY_NAME:
                ANALYSERS_BY_NAME.pop(fn)


def test_number_of_sequences():

    aln = {
        "A": "M--",
        "B": "-M-",
        "C": "-MM",
        "D": "MMM",
        "E": "-MM"
    }
    assert number_of_sequences(aln) == 5
