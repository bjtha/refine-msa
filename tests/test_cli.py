from pathlib import Path
from tempfile import TemporaryDirectory

from click.testing import CliRunner, Result

from tests import TEST_DATA_PATH
from refine_msa.__main__ import cli


def run_cli(arguments: list[str]) -> Result :
    runner = CliRunner(catch_exceptions=False)
    with TemporaryDirectory() as temp_dir:
        output_path = str(Path(temp_dir) / "test_output.fa")
        arguments.extend(["--output", output_path])
        result = runner.invoke(cli, arguments, catch_exceptions=False)
        return result


def test_cli_with_sequences():
    sequences = str(TEST_DATA_PATH / "seqs.fasta")
    result = run_cli(["--sequences", sequences])
    assert result.exit_code == 0


def test_cli_with_alignment():
    alignment = str(TEST_DATA_PATH / "aln.afa")
    result = run_cli(["--alignment", alignment])
    assert result.exit_code == 0


def test_threshold_limits():

    sequences = str(TEST_DATA_PATH / "seqs.fasta")
    result = run_cli(["--sequences", sequences, "--threshold", "2"])
    assert "Invalid value" in result.output

    result = run_cli(["--sequences", sequences, "--threshold", "-1"])
    assert "Invalid value" in result.output

