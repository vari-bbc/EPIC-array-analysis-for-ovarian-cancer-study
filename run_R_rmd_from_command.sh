#!/bin/bash
#SBATCH --export=NONE
#SBATCH -J rmd
#SBATCH -o rmd.o
#SBATCH -e rmd.e
#SBATCH --ntasks 8
#SBATCH --time=24:00:00
#SBATCH --mem=48G
#SBATCH -p bbc
#SBATCH --mail-user=daisy.fu@vai.org
#SBATCH --mail-type=END,FAIL

cd $SLURM_SUBMIT_DIR

module load bbc2/R/alt/R-4.6.0-setR_LIBS_USER
module load bbc2/pandoc/pandoc-3.1.2

Rscript --vanilla analysis_workflow.R
#Rscript -e "rmarkdown::render('Cell_cycle_related_genes_with_tables2.Rmd')"
