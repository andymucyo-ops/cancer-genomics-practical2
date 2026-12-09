#!/bin/bash
#SBATCH --job-name=manta
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=48G
#SBATCH --cpus-per-task=6
#SBATCH --time=10:00:00
#SBATCH --account=class-407009-ws-2026
#SBATCH --output=/data/users/ankunzimana/cancer-genomics-practical2/logs/out/02_%x_%j.out
#SBATCH --error=/data/users/ankunzimana/cancer-genomics-practical2/logs/err/02_%x_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=andy.nkunzimana@students.unibe.ch

set -euo pipefail

TUMOR="/data/courses/cancergenomics/2026/bam/AD2881.recal.bam"
CONTROL="/data/courses/cancergenomics/2026/bam/AD2882.recal.bam"
WORKDIR="/data/users/ankunzimana/cancer-genomics-practical2"
OUT_DIR="/data/users/ankunzimana/cancer-genomics-practical2/results/manta"
MANTA_SIF="/data/courses/cancergenomics/2026/containers/manta_1.6.0.sif"
REF_FASTA="/data/courses/cancergenomics/2026/references/Homo_sapiens_assembly38.fasta"

cd $WORKDIR
mkdir -p $OUT_DIR

#run manta configuration
apptainer exec --bind /data $MANTA_SIF configManta.py \
--normalBam $CONTROL \
--tumorBam $TUMOR \
--referenceFasta $REF_FASTA \
--runDir $OUT_DIR

# run analysis 
apptainer exec --bind /data $MANTA_SIF python2 $OUT_DIR/runWorkflow.py \
    -m local \
    -j $SLURM_CPUS_PER_TASK \
    -g 45
