#!/bin/bash
# SGE body of the June real-data validation (see june_validation.py). Run from a directory holding code.tar
# (`git archive <commit>` of this repository) and commit.txt; writes out/. Inputs are read-only:
#   P=/ebio/abt3_scratch/jmarsh/software/meth_islands/output (the June run)
#   ENV=/ebio/abt3_scratch/jmarsh/software/science/env/tiger_islander (production Python stack, BLAST+ 2.16.0)
echo "running on: $(hostname) slots=$NSLOTS jobid=$JOB_ID"
set +e
P=${P:-/ebio/abt3_scratch/jmarsh/software/meth_islands/output}
ENV=${ENV:-/ebio/abt3_scratch/jmarsh/software/science/env/tiger_islander}
source /ebio/abt3_projects/software/miniconda3/etc/profile.d/conda.sh
conda activate "$ENV"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg PYTHONUNBUFFERED=1
export TMPDIR=/tmp/$USER/aggval_$JOB_ID; mkdir -p "$TMPDIR"
python -c "import pandas, numpy, scipy, statsmodels, matplotlib, pytest" || exit 3
blastn -version | head -1
mkdir -p repo out/results out/plots
cp commit.txt out/commit.txt
tar -xf code.tar -C repo
python repo/bin/collect_islands.py --outbase "$P/per_genome" --genome-list "$P/logs/genomes.list" \
  --out-table out/results/island_calls.tsv --out-summary out/results/island_summary_per_genome.tsv \
  --out-genes out/results/island_genes.tsv --out-replicons out/results/replicon_summary.tsv \
  --out-missing out/results/genomes_without_islesFinal.txt --fasta out/results/island_sequences.fna > out/collect.log 2>&1
echo "collect rc=$?" >> out/rc.txt
python repo/bin/island_reblast.py --islands out/results/island_calls.tsv --outbase "$P/per_genome" \
  --genome-table out/results/island_summary_per_genome.tsv --subject-map-from-outbase \
  --blastn "$(which blastn)" --blastdbcmd "$(which blastdbcmd)" --threads 1 --jobs 2 --blast-timeout 3600 \
  --out-status out/results/island_reference_status.tsv --out-summary out/results/island_presence_absence.tsv \
  --tmpdir "$TMPDIR" > out/reblast.log 2>&1
echo "reblast rc=$?" >> out/rc.txt
python repo/bin/plot_islands.py --results out/results --outdir out/plots --domain A > out/plots.log 2>&1
echo "plots rc=$?" >> out/rc.txt
(cd repo && python -m pytest -o addopts= -q -rs -p no:cacheprovider -m "not morty" tests/aggregation tests/common > ../out/pytest.log 2>&1; echo "pytest rc=$?" >> ../out/rc.txt)
rm -rf "$TMPDIR"
echo done
