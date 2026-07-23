#!/usr/bin/env bash
#rj name=methylfix_manuscirpt_data queue=tki_bodl logdir=logs_rj features=knl cpus=10 mem=20G

export PATH=/data/tki_bodl/sw/miniconda3/bin:$PATH
eval "$(conda shell.bash hook)"

conda activate /data/tki_bodl/alastair/software/methylfix
bash run-data-processing.sh
conda deactivate