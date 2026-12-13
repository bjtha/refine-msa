from collections import defaultdict
from os import PathLike
from pathlib import Path
import re
from typing import Callable, Any

from refine_msa.exceptions import ParseError

type PathType = str | PathLike[str]
type ParserFn = Callable[[str], dict[str, str]]

PARSERS_BY_FILETYPE: dict[str, ParserFn] = {}


def load(path: PathType, filetype: str | None = None) -> dict[str, str]:

    """
    Load sequences from an alignment file.

    :param path: Path to alignment file
    :param filetype: (Optional) specific filetype to use. If not given, infer from path.
    :raises ParseError: if any ParseError raised by the parsing function.
    :return: Dictionary of aligned sequences in the form {name: sequence}.
    """

    path = Path(path)
    parser = get_parser(
        filetype or path.suffix.replace(".", "")
    )
    try:
        sequence_data = parser(path.read_text())
    except ParseError as e:
        raise ParseError(f"Error while reading sequences from {path}: {e}")
    return sequence_data


def get_parser(filetype: str) -> ParserFn:

    """
    Return parsing function for a given filetype extension.

    :param filetype: extension of the filetype to parse, with no '.'
    :raises ParseError: if filetype not recognised
    :returns: parsing function
    """

    reader = PARSERS_BY_FILETYPE.get(filetype)
    if not reader:
        msg = (f"Cannot parse filetype '{filetype}'. "
               f"Allowed file types are: {", ".join(PARSERS_BY_FILETYPE)}")
        raise ParseError(msg)
    return reader


def parses(*__filetypes: str) -> Callable[[ParserFn], ParserFn]:

    """
    Decorator for registering functions to the filetypes they parse.

    :param __filetypes: extensions of the filetypes the decorated function can parse.
    :returns: wrapper function
    """

    def wrapper(fn: ParserFn):
        for ft in __filetypes:
            PARSERS_BY_FILETYPE[ft] = fn
        return fn
    return wrapper


@parses("afa", "fasta", "fa")
def read_fasta(text: str) -> dict[str, str]:

    """
    Read fasta string.

    :param text: fasta string

    :raises ParseError: if an entry has no sequence
    :raises ParseError: if the file is missing a header
    :raises ParseError: if no sequences were read

    :returns: dictionary of { name : sequence }
    """

    reversed_lines = [line.strip() for line in text.split("\n")][::-1]

    sequences: dict[str, str] = {}
    segments: list[str] = []

    for line in reversed_lines:
        if line.startswith('>'):
            name = line.lstrip('>')
            seq = "".join(segments)
            if not seq:
                raise ParseError(f"{name} has no sequence")
            sequences[name] = seq
            segments = []
        elif line:
            segments.insert(0, line)

    if segments:
        raise ParseError(f"Header missing")
    if not sequences:
        raise ParseError(f"No sequences were read")

    sequences = {name: seq for name, seq in reversed(sequences.items())}

    return sequences


@parses("aln-clustal", "aln-clustal_num")
def read_clustal(text: str) -> dict[str, str]:

    """
    Read CLUSTAL alignment string.

    :param text: CLUSTAL alignment string
    :raises ParseError: if sequence names are duplicated
    :raises ParseError: if no sequences were read
    :return: dictionary of { name : sequence }
    """

    blocks = [
        block for block in
        re.split(r"\n\s*\n", text)
        if not block.startswith("CLUSTAL")
    ]

    segments_by_name: defaultdict[str, list[str]] = defaultdict(list)
    for block in blocks:
        seen_this_block = set()
        for line in block.split("\n"):
            if not line or line.startswith(tuple(" .:*")):
                continue
            beginning, end = line.rsplit(maxsplit=1)
            if is_int(end):
                name, segment = beginning.rsplit(maxsplit=1)
            else:
                name, segment = beginning, end

            if name in seen_this_block:
                raise ParseError(f"Name {name} is duplicated" )
            seen_this_block.add(name)

            segments_by_name[name].append(segment)

    sequences_by_name = {
        name: "".join(segments)
        for name, segments in segments_by_name.items()
    }

    if not sequences_by_name:
        raise ParseError(f"No sequences were read")

    return sequences_by_name

def is_int(item: Any) -> bool:

    """
    Test if item can be parsed as an int.

    :param item: object to test
    :return: True if item is parseable as an int, False if not.
    """

    try:
        int(item)
        return True
    except ValueError:
        return False