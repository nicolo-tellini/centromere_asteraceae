#!/bin/bash
#SBATCH --job-name=chipseq_cenh3_sunflower
#SBATCH --account=nn12026k
#SBATCH --time=48:00:00
#SBATCH --mem=120G
#SBATCH --cpus-per-task=12
#SBATCH --output=nf_chipseq_sunflower_%j.log
#SBATCH --partition=normal

module load Nextflow/24.04.2

export APPTAINER_CACHEDIR=/cluster/projects/nn12026k/tellinin/singularity_cache
export NXF_HOME=/cluster/projects/nn12026k/tellinin/.nextflow

BASEDIR=/cluster/work/users/tellinin/centromere/sunflower

nextflow run nf-core/chipseq -r 2.1.0 \
    -profile apptainer \
    --input ${BASEDIR}/chipseq2/samplesheet.csv \
    --outdir ${BASEDIR}/chipseq2/results \
    --fasta ${BASEDIR}/chipseq2/HanXRQr2.0_upper.fna \
    --gtf ${BASEDIR}/chipseq2/ncbi_dataset/data/GCF_002127325.2/genomic.gtf \
    --read_length 150 \
    --broad_cutoff 0.01 \
    --min_reps_consensus 1 \
    -c ${BASEDIR}/chipseq2/custom.config \
    -work-dir ${BASEDIR}/chipseq2/work \
    -resume
