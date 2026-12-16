import click
from loguru import logger
import sys

from refine_msa.loading import load
from refine_msa.alignment import align
from refine_msa.analysis import analyse, report
from refine_msa.selection import condition, select, Operator

@click.command()
@click.option('--alignment', help="Alignment file to refine")
@click.option("--sequences", help="Sequences to align, then refine")
def main(alignment: str, sequences: str) -> None:

    if bool(alignment) == bool(sequences):
        logger.error("Error: Provide one of '--alignment' or '--sequences'", err=True)
        sys.exit(1)

    if sequences:
        seqs = load(sequences)
        logger.info(f"{len(seqs)} sequences loaded.")
        aln = align(seqs)
        logger.info(f"Sequences aligned.")
    else:
        aln = load(alignment)
        logger.info(f"Alignment with {len(aln)} sequences loaded.")

    results = analyse(aln)
    items = report(results)
    logger.info(f"Pre-refinement: {", ".join(items)}")

    correspondence = results["per_sequence_correspondence"]
    cr_greater_than_0_7 = condition(correspondence, Operator.GREATER_THAN, 0.83)
    pruned_aln = select(aln, [cr_greater_than_0_7])

    pruned_seqs = {name: seq.replace("-", "") for name, seq in pruned_aln.items()}

    aln = align(pruned_seqs)
    results = analyse(aln)
    items = report(results)
    logger.info(f"Post-refinement: {", ".join(items)}")
