import pytest

from refine_msa.selection import *


def test_condition():

    scores = {
        "A": 1,
        "B": 4,
        "C": 2,
        "D": 3
    }

    # condition builds functions that test a name in a given cotext against a value using an operator
    greater_than_one = condition(scores, Operator.GREATER_THAN, 1)
    assert [greater_than_one(name) for name in scores] == [False, True, True, True]

    less_than_three = condition(scores, Operator.LESS_THAN, 3)
    assert [less_than_three(name) for name in scores] == [True, False, True, False]

    equal_to_four = condition(scores, Operator.EQUAL_TO, 4)
    assert [equal_to_four(name) for name in scores] == [False, True, False, False]

    between_two_and_three = condition(scores, Operator.BETWEEN, 2, 3)
    assert [between_two_and_three(name) for name in scores] == [False, False, True, True]

    with pytest.raises(ValueError, match="Elephant"):
        greater_than_one("Elephant")


def test_selection():

    aln = {
        "A": "MSVF",
        "B": "ML--",
        "C": "M-YT"
    }
    analysis = {
        "gappiness": {
            "A": 0,
            "B": 2,
            "C": 1
        },
        "flavour": {
            "A": "chocolatey",
            "B": "spicy",
            "C": "herby"
        }
    }

    gappiness_less_than_two = condition(analysis["gappiness"], Operator.LESS_THAN, 2)
    flavour_is_chocolatey = condition(analysis["flavour"], Operator.EQUAL_TO, "chocolatey")

    # Conditions are applied to alignment and selected sequences are returned ungapped
    selected = select(aln, [gappiness_less_than_two])
    assert list(selected) == ["A", "C"]
    assert selected["C"] == "MYT"

    selected = select(aln, [gappiness_less_than_two, flavour_is_chocolatey])
    assert list(selected) == ["A"]

    # Supplying no conditions returns all the sequences
    assert list(select(aln, [])) == ["A", "B", "C"]