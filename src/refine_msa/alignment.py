from pathlib import Path
import platform
import subprocess
from tempfile import TemporaryDirectory

from refine_msa.output import write_sequences_to_fasta
from refine_msa.loading import load_alignment

type Alignment = dict[str, str]

BINARIES = {
    ("Windows", "64bit"): "src/bin/muscle-win64.v5.3.exe",
    ("Linux", "64bit"): "src/bin/muscle-linux-x86.v5.3"
}

def select_binary(
        system: str | None = None,
        arch: str | None = None
) -> Path:

    """
    Decide the correct muscle binary to use based on system variables

    :return: path to the binary
    """

    system = system or platform.system()
    arch, _ = platform.architecture() if arch is None else (arch, "")

    path = BINARIES.get( (system, arch) )

    if not path:
        raise ValueError(f"No binary for this system {system, arch}")

    return path


def align(seqs_by_name: dict[str, str]) -> Alignment:

    """
    Align sequences using MUSCLE

    :param seqs_by_name: dictionary in the form { name : sequence }
    :raises RuntimeError: if non-zero return code from the executable
    :return: alignment as a dictionary in the form { name : sequence }
    """

    path_to_binary = select_binary()

    with TemporaryDirectory() as tmpdir:
        tmpdir = Path(tmpdir)
        seqs_path = str(tmpdir / "seqs.fa")
        aln_path = str(tmpdir / "aln.afa")

        write_sequences_to_fasta(seqs_by_name, seqs_path, ungapped=True)

        command = [str(path_to_binary), "--align", seqs_path, "--output", aln_path]
        try:
            subprocess.run(command, capture_output=True, check=True)
        except subprocess.CalledProcessError as err:
            msg = f"Call to MUSCLE failed with error {err.stderr}"
            raise RuntimeError(msg)

        aln = load_alignment(aln_path)

    return aln
