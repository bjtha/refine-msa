from collections import defaultdict
from math import log2
from typing import Callable, Any

import numpy as np

type Alignment = dict[str, str]
type AnalysisFn = Callable[[Alignment], Any]

ANALYSERS_BY_NAME: dict[str, AnalysisFn] = {}


def analyse(aln: Alignment) -> dict:

    """
    Run every analysis function against the alignment, collate and return results.

    :param aln: sequence alignment as a dictionary of { name : sequence }
    :return: dictionary of results
    """

    results = {}

    for name, fn in ANALYSERS_BY_NAME.items():
        results[name] = fn(aln)

    return results


def include(
        function: AnalysisFn | None = None,
        *, as_name: str | None = None
):

    """
    Decorator for registering analysis functions.

    Call without arguments to use function name as the key in the results.
    Otherwise, use 'as_name' to give an alternative name.

    :param function: analysis function to be registered
    :param as_name: (Optional) alternative key for the results
    :returns: wrapper function
    """

    def wrapper(fn: AnalysisFn):
        name = as_name or fn.__name__
        ANALYSERS_BY_NAME[name] = fn
        return fn

    if isinstance(function, Callable):
        return wrapper(function)

    return wrapper


def alignment_into_gap_mask(aln: Alignment) -> list[list[int]]:

    """
    Convert alignment into a gap mask matrix, where each row represents a sequence,
    and each position is zero if a gap is present in the sequence, or one otherwise.

    :param aln: dict of {name: sequence}
    :return: matrix of shape (number of sequences, length of sequences)
    """

    return [[0 if c == "-" else 1 for c in seq] for seq in aln.values()]


def calculate_score_matrix(gap_mask: list[list[int]]) -> np.ndarray:

    """
    Convert a gap mask into a score matrix.

    The score for a given sequence, for a given position, is the proportion of
    other sequences which match that given sequence in terms of the presence of a
    gap. For example:

    Alignment   ->  Gap mask    ->  Score matrix

        M E D       1 1 1           0.0  1.0  0.5
        - S T       0 1 1           0.5  1.0  0.5
        - D -       0 1 0           0.5  1.0  0.0

    In the first line of the score matrix:
        Position 1: the sequence doesn't have a gap, but the other two do, so the
        correspondence to those sequences at that position is zero.
        Position 2: the sequence doesn't have a gap, and both other sequences do too,
        so the correspondence is one.
        Position 3: the sequences doesn't have a gap, and only one of the two other
        sequences also doesn't have a gap, so the correspondence is 0.5.

    :param gap_mask:
    :return: matrix of shape (number of sequences, length of sequences) containing scores.
    """

    mask = np.array(gap_mask)
    nongap_count = mask.sum(axis=0)

    nongap_scores = (nongap_count - 1) / (len(mask) - 1)
    gap_scores = (len(mask) - nongap_count - 1) / (len(mask) - 1)

    tile_shape = (len(mask), 1)

    nongap_score_matrix = np.tile(nongap_scores, tile_shape)
    gap_score_matrix = np.tile(gap_scores, tile_shape)

    score_matrix = np.where(mask, nongap_score_matrix, gap_score_matrix)

    return score_matrix

@include
def per_sequence_correspondence(aln: Alignment) -> dict[str, float]:

    """
    Calculate the average correspondence score for each sequence in an alignment.

    Correspondence for each position in a given sequence is the proportion of other
    sequences in the alignment which also have a gap when if the position is a gap,
    or also have a residue if the position is a residue.

    Sequences with higher average correspondence are better aligned with the group.

    :param aln: sequence alignment as a dictionary in the form { name : sequence }
    :return: dictionary in the form { name : score}
    """

    gap_mask = alignment_into_gap_mask(aln)
    score_matrix = calculate_score_matrix(gap_mask)
    avg_score_per_sequence = np.average(score_matrix, axis=1)
    return {name: float(score) for name, score in zip(aln, avg_score_per_sequence)}

@include
def overall_correspondence(aln: Alignment) -> float:

    """
    Calculate overall correspondence score for an alignment.

    Correspondence for each position in a given sequence is the proportion of other
    sequences in the alignment which also have a gap when if the position is a gap,
    or also have a residue if the position is a residue.

    Alignments with higher correspondence have fewer sequences with uncommon gaps.

    :param aln: sequence alignment as a dictionary in the form { name : sequence }
    :return: score
    """

    gap_mask = alignment_into_gap_mask(aln)
    score_matrix = calculate_score_matrix(gap_mask)
    avg_score = np.average(score_matrix)
    return float(avg_score)

def calculate_entropy_per_position(
        aln: Alignment,
        weights: dict[str, float] | None = None
) -> list[float]:

    """
    Calculate per-position entropy from a sequence alignment.

    Optionally provide weights for each sequence. If weights are provided, each sequence
    must have a corresponding weight, matched by name, else a ValueError is raised.

    :param aln: sequence alignment as a dictionary of { name: sequence }
    :param weights: (Optional) dictionary of weights for each sequence in the form { name : weight }
    :raises ValueError: if weights are provided but any sequence name has no corresponding weight
    :return: list of entropy scores for each position of the alignment
    """

    seq_names = list(aln.keys())
    seq_length = len(aln[seq_names[0]])

    if weights is None:
        weights = dict.fromkeys(aln, 1)
    else:
        if unweighted := set(aln) - set(weights):
            msg = f"These sequences are missing weights: {", ".join(unweighted)}"
            raise ValueError(msg)
    total_seq_weight = sum(weights.values())

    scores = []

    for i in range(seq_length):  # For each position...

        aa_weighted_count = defaultdict(float)
        column_total_weight = 0

        for name in seq_names:  # For each sequence in the alignment...
            amino_acid = aln[name][i]  # Get the amino acid at this position

            if amino_acid != "-":  # Skip gaps
                weight = weights[name]
                aa_weighted_count[amino_acid] += weight
                column_total_weight += weight

        entropy = 0
        if column_total_weight > 0:
            for w_count in aa_weighted_count.values():
                probability = w_count / column_total_weight
                entropy -= probability * log2(probability)

        # Normalise to maximum possible entropy for 20 amino acids
        normalised_entropy = entropy / log2(20)

        # Correct by how much of the weight from all sequences was distributed, i.e. proportion of non-gaps
        nongap_fraction = 1 - (total_seq_weight - column_total_weight) / total_seq_weight
        corrected_entropy = normalised_entropy * nongap_fraction

        scores.append(corrected_entropy)

    return scores

@include
def overall_entropy(aln: Alignment) -> float:

    """
    Calculate average entropy across the alignment.

    :param aln: sequence alignment as a dictionary of { name: sequence }
    :return:
    """

    entropy_per_position = calculate_entropy_per_position(aln)
    return sum(entropy_per_position) / len(entropy_per_position)