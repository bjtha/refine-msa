# refine-msa
A tool for removing outlier sequences from protein multiple sequence alignments.

The input can be an alignment, or sequences to be aligned. Accepted file formats are fasta and clustal. Once 
aligned, sequences are scored based on their correspondence, which is the extent to which gaps and non-gaps in the given 
sequence line up with gaps and non-gaps in the other sequences. 

In the example below, sequence 1 has a correspondence of 0.5: when it has a gap, half the other sequences also have a 
gap, and the same when it doesn't. Sequence 3, meanwhile has a correspondence of 0. 

```text
1   --MM
2   --MM
3   MM--
```

Sequences below the threshold of correspondence are pruned, and the 
remaining sequences re-aligned. The scoring both
before and after the refinement includes average correspondence across all sequences and average entropy across all positions in the alignment.
The latter is a measure of diversity, and helps guide the choice of a threshold which eliminates
outliers while keeping variety. The default threshold is 0.8, but a good value depends on application.

The tool outputs the passing sequences as an aligned fasta.

This project uses [Muscle v5](https://github.com/rcedgar/muscle) for the alignment steps, and comes packaged with the relevant binaries.

### Container

The tool is distributed as a docker container, which can be installed with:
```commandline
docker pull ghcr.io/bjtha/refine-msa:latest
```

The container can be used with `docker run` while mounting the location of the data. For example:
```commandline
docker run --rm /path/to/data:/data refine-msa -s /data/sequences.fasta
```

The CLI has the following usage:
```commandline
Usage: refine-msa [OPTIONS]

Options:
  -a, --alignment FILE         Alignment file to refine
  -s, --sequences FILE         Sequences to align, then refine
  -t, --threshold FLOAT RANGE  Correspondence threshold between 0 and 1 to
                               apply when selecting sequences. Default: 0.8.
                               [0.0<=x<=1.0]
  -o, --output PATH            Path for output. Default: './refined.afa'.
  --help                       Show this message and exit.
```