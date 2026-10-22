#!/bin/bash
#$ -N tiger_b001
#$ -pe parallel 1
#$ -o /ebio/abt3_scratch/jmarsh/software/science/integration/latent_calling_9793a8f/CC-26/before/jobs/logs/tiger_b001.out
#$ -j y
#$ -cwd
#$ -l h_rt=400:0:0
#$ -l h_vmem=20G
#$ -m eab
#$ -e /ebio/abt3_scratch/jmarsh/software/science/integration/latent_calling_9793a8f/CC-26/before/jobs/logs/tiger_b001.err
#$ -M 

# First, source ~/.bashrc (assuming that conda has already been setup)
. ~/.bashrc

# Next, activate the conda environment
mamba activate none

# Make the TIGER/Islander executables available and set the pipeline env
export PATH="/ebio/abt3_scratch/jmarsh/software/science/integration/latent_calling_9793a8f/base_tree/TIGER/bin:$PATH"
export OUTBASE="/ebio/abt3_scratch/jmarsh/software/science/integration/latent_calling_9793a8f/CC-26/before/per_genome"
export TIGER_DB="/ebio/abt3_scratch/jmarsh/software/meth_islands/output/refdb/all_genomes"
export GENOME_TO_DB=""
export LEAVE_ONE_OUT="1"
export TAX="A"
export CPU=1

mkdir -p "$OUTBASE"
# run 1 genomes at once (one cpu each) to fill the 20-slot job
xargs -a "/ebio/abt3_scratch/jmarsh/software/science/integration/latent_calling_9793a8f/CC-26/before/jobs/batches/batch_001.list" -P 1 -I GENOME \
    bash "/ebio/abt3_scratch/jmarsh/software/science/integration/latent_calling_9793a8f/CC-26/before/jobs/run_tiger_islander.sh" GENOME
