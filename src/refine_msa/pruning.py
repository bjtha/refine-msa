from enum import Enum
import operator
from typing import Callable, Any, Iterable

type Alignment = dict[str, str]
type Condition = Callable[[str], bool]

class Operator(Enum):
    GREATER_THAN = "greater_than"
    LESS_THAN = "less_than"
    EQUAL_TO = "equal_to"
    BETWEEN = "between"

OPERATOR_FUNCTIONS = {
    "greater_than": operator.gt,
    "less_than": operator.lt,
    "equal_to": operator.eq,
    "between": lambda x, lo, hi: lo <= x <= hi
}

assert all(op.value in OPERATOR_FUNCTIONS for op in Operator), "Missing operator function"

def condition(context: dict, op: Operator, *args: Any) -> Condition:

    """
    Build a condition function

    :param context: mapping from names to reference values which will be compared
    :param op: operator to use for the comparison
    :param args: value(s) to compare the reference value
    :return: a callable which takes a name in the context and
    """

    def fn(name: str) -> bool:
        operator_fn = OPERATOR_FUNCTIONS[op.value]
        try:
            item = context[name]
        except KeyError:
            msg = f"Name {name} does not appear in the condition context."
            raise ValueError(msg)
        return operator_fn(item, *args)
    return fn

def prune(aln: Alignment, conditions: Iterable[Condition]) -> Alignment:

    """
    Filter an alignment based on given conditions.

    :param aln: sequence alignment in the form { name : sequence }
    :param conditions: iterable of functions which take a name from the sequence
                       and return a bool
    :return: the filtered alignment
    """

    for cnd in conditions:
        aln = {name: seq for name, seq in aln.items() if cnd(name)}

    return aln