import click
from loguru import logger
import sys

from refine_msa.loading import load_alignment, load_sequences
from refine_msa.alignment import align
from refine_msa.analysis import analyse, report
from refine_msa.selection import condition, select, Operator
from refine_msa.output import write_sequences_to_fasta

@click.command()
@click.option(
    '--alignment', '-a',
    help="Alignment file to refine",
    type=click.Path(exists=True, dir_okay=False)
)
@click.option(
    "--sequences", "-s",
    help="Sequences to align, then refine",
    type=click.Path(exists=True, dir_okay=False)
)
@click.option(
    "--threshold", "-t",
    help=\
            "Correspondence threshold between 0 and 1 to apply "
            "when selecting sequences. Default: 0.8.",
    type=click.FloatRange(0.0, 1.0),
    default=0.8,
)
@click.option(
    "--output", "-o",
    help="Path for output. Default: './refined.fa'.",
    type=click.Path(),
    default="./refined.fa"
)
def cli(*args, **kwargs) -> None:
    main(*args, **kwargs)

def main(
        alignment: str | None = None,
        sequences: str | None = None,
        threshold: float= 0.8,
        output: str = "./refined.fa"
) -> None:

    if bool(alignment) == bool(sequences):
        logger.error("Error: Provide one of '--alignment' or '--sequences'")
        sys.exit(1)

    if sequences:
        seqs = load_sequences(sequences)
        logger.info(f"{len(seqs)} sequences loaded.")
        aln = align(seqs)
        logger.info(f"Sequences aligned.")
    else:
        aln = load_alignment(alignment)
        logger.info(f"Alignment with {len(aln)} sequences loaded.")

    results = analyse(aln)
    logger.info(f"Pre-refinement analysis:")
    for item in report(results):
        logger.info(item)

    logger.info(f"Refining with a threshold of {threshold}")
    conditions = [
        condition(
            results["per_sequence_correspondence"], Operator.GREATER_THAN, threshold
        )
    ]
    selected = select(aln, conditions)
    if len(selected) == 0:
        logger.error(f"No sequences pass the threshold of {threshold}, aborting.")
        sys.exit(1)

    logger.info(f"Re-aligning {len(selected)} selected sequences")
    aln = align(selected)
    results = analyse(aln)
    logger.info("Post-refinement analysis:")
    for item in report(results):
        logger.info(item)

    write_sequences_to_fasta(aln, output, ungapped=True)
    logger.info(f"Sequences written to {output}")

if __name__ == "__main__":
    cli()