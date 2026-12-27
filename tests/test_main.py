from pathlib import Path
from tempfile import TemporaryDirectory, tempdir

import pytest

from refine_msa.loading import load_sequences
from tests import TEST_DATA_PATH
from refine_msa.__main__ import *


def run_main(**params) -> dict[str, str]:
    with TemporaryDirectory() as temp_dir:
        output_path = str(Path(temp_dir) / "test_output.afa")
        params.update({"output": output_path})
        main(**params)
        return load_alignment(output_path)


def test_with_alignment():
    output = run_main(
        alignment=str(TEST_DATA_PATH / "aln.afa")
    )
    assert len(output) == 2


def test_with_sequences():
    output = run_main(
        sequences=str(TEST_DATA_PATH / "seqs.fasta")
    )
    assert len(output) == 2


def test_error_when_no_source_provided():
    with pytest.raises(SystemExit):
        run_main()


def test_error_when_two_sources_provided():
    with pytest.raises(SystemExit):
        run_main(
            alignment=str(TEST_DATA_PATH / "aln.afa"),
            sequences=str(TEST_DATA_PATH / "seqs.fasta")
        )


def test_error_when_no_sequences_pass_threshold():
    with pytest.raises(SystemExit):
        run_main(
            alignment=str(TEST_DATA_PATH / "aln.afa"),
            threshold=1
        )