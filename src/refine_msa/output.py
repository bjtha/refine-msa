import os
from pathlib import Path

type Alignment = dict[str, str]
type PathType = str | os.PathLike

def sequences_to_fasta_string(sequences: dict[str, str], ungapped: bool = False) -> str:

    """
    Convert sequences into a fasta string.

    :param sequences: sequences in the form { name : sequence }
    :param ungapped: Whether to strip the gap symbol '-' from the output, default False
    :return: fasta string
    """

    lines = []
    for name, seq in sequences.items():
        lines.extend(
            [f">{name}",
             f"{seq.replace("-", "") if ungapped else seq}",
             f""]
        )
    return "\n".join(lines)

def write_sequences_to_fasta(
        sequences: dict[str, str],
        path: PathType,
        ungapped: bool = False
) -> None:

    """
    Write sequences to a fasta file.

    :param sequences: sequences as a dict in the form { name : sequence }
    :param path: file to write the sequences to
    :param ungapped: whether to strip gaps from the sequences, default False
    :return:
    """

    Path(path).write_text(sequences_to_fasta_string(sequences, ungapped))
