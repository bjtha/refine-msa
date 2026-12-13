import os
from pathlib import Path

type Alignment = dict[str, str]
type PathType = str | os.PathLike

def alignment_to_fasta_string(aln: Alignment, ungapped: bool = False) -> str:

    """
    Convert sequence alignment into a fasta string.

    :param aln: sequence alignment in the form { name : sequence }
    :param ungapped: Whether to strip the gap symbol '-' from the output, default False
    :return: fasta string
    """

    lines = []
    for name, seq in aln.items():
        lines.extend(
            [f">{name}",
             f"{seq.replace("-", "") if ungapped else seq}",
             f""]
        )
    return "\n".join(lines)

def write_alignment_to_fasta(aln: Alignment, path: PathType, ungapped: bool = False) -> None:

    """
    Write alignment to a fasta string.

    :param aln: sequence alignment as a dict in the form { name : sequence }
    :param path: file to write the sequences to
    :param ungapped: whether to strip gaps from the sequences, default False
    :return:
    """

    Path(path).write_text(alignment_to_fasta_string(aln, ungapped))
