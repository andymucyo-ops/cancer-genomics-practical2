#!/bin/bash
#SBATCH --job-name=delly
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=48G
#SBATCH --cpus-per-task=6
#SBATCH --time=05:00:00
#SBATCH --account=class-407009-ws-2026
#SBATCH --output=/data/users/ankunzimana/cancer-genomics-practical2/logs/out/01_%x_%j.out
#SBATCH --error=/data/users/ankunzimana/cancer-genomics-practical2/logs/err/01_%x_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=andy.nkunzimana@students.unibe.ch

set -euo pipefail
TUMOR="/data/courses/cancergenomics/2026/bam/AD2881.recal.bam"
CONTROL="/data/courses/cancergenomics/2026/bam/AD2882.recal.bam"
WORKDIR="/data/users/ankunzimana/cancer-genomics-practical2"
OUT_DIR="/data/users/ankunzimana/cancer-genomics-practical2/results/delly"
DELLY_SIF="/data/courses/cancergenomics/2026/containers/delly.sif"
REF_FASTA="/data/courses/cancergenomics/2026/references/Homo_sapiens_assembly38.fasta"

cd $WORKDIR
mkdir -p $OUT_DIR

#run somatic variant calling
apptainer exec --bind /data $DELLY_SIF delly sr \
    -o $OUT_DIR/delly.bcf \
    -g $REF_FASTA \
    $TUMOR $CONTROL

#create tab-delimited sample description, matching the sample IDs, for filtering
printf "AD2881\ttumor\nAD2882\tcontrol\n" > "$OUT_DIR/samples.tsv"

#run somatic filtering
apptainer exec --bind /data $DELLY_SIF delly filter \
    -f somatic \
    -o $OUT_DIR/delly.somatic.bcf \
    -s $OUT_DIR/samples.tsv \
    $OUT_DIR/delly.bcf
