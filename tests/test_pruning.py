import pytest

from refine_msa.pruning import *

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

def test_prune():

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

    # Conditions are applied to alignment, and a filtered alignment is returned
    pruned = prune(aln, [gappiness_less_than_two])
    assert list(pruned) == ["A", "C"]

    pruned = prune(aln, [gappiness_less_than_two, flavour_is_chocolatey])
    assert list(pruned) == ["A"]

    # Supplying no conditions returns the input alignment
    assert prune(aln, []) == aln