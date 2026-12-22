#!/bin/bash
#############
# this code runs bowtie2 through rsem
#############

fastq=$1
orgMus=$2
outRsemMus=$3

#SBATCH -n 4
#SBATCH --time=1:0:0
#SBATCH --mem=4g

module load rsem

/cs/cbio/tommy/Software/RSEM/rsem-calculate-expression --bowtie2 --single-cell-prior -p 4 --estimate-rspd $fastq /sci/labs/oren.ram/oren.ram/icore-home/icore/RefGenomes/$orgMus/RSEM/RefSeq_RSEM $outRsemMus
