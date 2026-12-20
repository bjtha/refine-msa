from collections import defaultdict
from os import PathLike
from pathlib import Path
import re
from typing import Callable, Any

from refine_msa.exceptions import ParseError, ValidationError
from refine_msa.validation import is_valid_sequence, is_valid_aligned_sequence

type PathType = str | PathLike[str]
type ParserFn = Callable[[str], dict[str, str]]

PARSERS_BY_FILETYPE: dict[str, ParserFn] = {}

PARSERS_BY_FILETYPE_BY_LOADER: dict[str, dict[str, ParserFn]] = {}

def loader(fn: Callable):

    """
    Decorator for functions which can use multiple parsers to load data.

    Gives the function (fn) two functions as properties:
        - fn.parser(), a decorator to register parser functions for this loader
        - fn.get_parser(), a function to access registered parsers by filetype

    :param fn: loader function
    :return:
    """

    parsers: dict[str, ParserFn] = {}

    def parser(*__filetypes: str) -> Callable[[ParserFn], ParserFn]:

        """
        Decorator for registering functions to the filetypes they parse.

        :param __filetypes: extensions of the filetypes the decorated function can parse.
        :returns: wrapper function
        """

        def wrapper(fn: ParserFn):
            for ft in __filetypes:
                parsers[ft] = fn
            return fn
        return wrapper

    def get_parser(filetype: str) -> ParserFn:

        """
        Return parsing function for a given filetype extension.

        :param filetype: extension of the filetype to parse, with no '.'
        :raises ParseError: if filetype not recognised
        :returns: parsing function
        """

        parser = parsers.get(filetype)
        if not parser:
            msg = (f"Cannot parse filetype '{filetype}'. "
                   f"Allowed file types are: {", ".join(parsers)}")
            raise ParseError(msg)
        return parser

    fn.parser = parser
    fn.get_parser = get_parser

    return fn


@loader
def load_alignment(path: PathType, filetype: str | None = None):

    """
    Load sequences from an alignment file.

    :param path: Path to alignment file
    :param filetype: (Optional) specific filetype to use. If not given, infer from path.
    :raises ParseError: if any ParseError raised by the parsing function.
    :raises ValidationError: if sequences fail validation.
    :return: Dictionary of aligned sequences in the form {name: sequence}.
    """

    path = Path(path)
    parser = load_alignment.get_parser(
        filetype or path.suffix.replace(".", "")
    )
    try:
        data = parser(path.read_text())
    except ParseError as e:
        raise ParseError(f"Error while reading sequences from {path}: {e}")

    first_length = len(list(data.values())[0])
    for name, seq in data.items():
        if len(seq) != first_length:
            raise ValidationError("Aligned sequences should all have the same length.")
        if not is_valid_aligned_sequence(seq):
            raise ValidationError(f"Invalid sequence ({name}): {seq}")

    return data


@loader
def load_sequences(path: PathType, filetype: str | None = None) -> dict[str, str]:

    """
    Load sequences from a file.

    :param path: Path to file
    :param filetype: (Optional) specific filetype to use. If not given, infer from path.
    :raises ParseError: if any ParseError raised by the parsing function.
    :raises ValidationError: if any sequences fail validation.
    :return: Dictionary of sequences in the form {name: sequence}.
    """

    path = Path(path)
    parser = load_sequences.get_parser(
        filetype or path.suffix.replace(".", "")
    )
    try:
        data = parser(path.read_text())
    except ParseError as e:
        raise ParseError(f"Error while reading sequences from {path}: {e}")

    for name, seq in data.items():
        if not is_valid_sequence(seq):
            raise ValidationError(f"Invalid sequence ({name}): {seq}")

    return data


@load_sequences.parser("fasta", "fa")
@load_alignment.parser("afa")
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

@load_alignment.parser("aln-clustal", "aln-clustal_num")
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