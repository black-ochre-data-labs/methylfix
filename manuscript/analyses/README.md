# Create analysis datasets

## Setup

Steps to build methylfix on DUG.

```
# Change to software directory
$ cd /data/tki_bodl_dname/al-testing/methylfix

# Create conda environment & activate
$ export PATH=/data/tki_bodl/sw/miniconda3/bin:$PATH
$ eval "$(conda shell.bash hook)"
$ conda create --prefix /data/tki_bodl/alastair/software/methylfix python=3.12
$ conda activate /data/tki_bodl/alastair/software/methylfix

# Install methylfix into conda environment
$ pip install .
```

## Submission script

Submit to cluster using `rj run-data-processing.sh`. The cluster nodes have
the instructions needed by `Polars` (access node does not).


