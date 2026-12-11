#!/bin/bash
#SBATCH --job-name=facets
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=64G
#SBATCH --cpus-per-task=2
#SBATCH --time=04:00:00
#SBATCH --account=class-407009-ws-2026
#SBATCH --output=/data/users/ankunzimana/cancer-genomics-practical2/logs/out/04_%x_%j.out
#SBATCH --error=/data/users/ankunzimana/cancer-genomics-practical2/logs/err/04_%x_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=andy.nkunzimana@students.unibe.ch

set -euo pipefail

WORKDIR="/data/users/ankunzimana/cancer-genomics-practical2"
RESULTS_DIR="$WORKDIR/results"
FACETS_SIF="/data/courses/cancergenomics/2026/containers/facets-suite-dev.img"
SNP_PILEUP="/data/courses/cancergenomics/2026/facets/AD2881__AD2882.snp_pileup.gz"

# Tumor = AD2881, normal = AD2882 (matches the pileup file name)
SAMPLE_ID="AD2881__AD2882"
GENOME="hg38"          # same assembly as Homo_sapiens_assembly38.fasta
PURITY_CVAL=1000       # pass 1: coarse segmentation -> purity/ploidy/dipLogR
CVAL=500               # pass 2: more sensitive, seeded with pass-1 dipLogR
MIN_NHET=15            # facets-suite default
SEED=100               # fixed for reproducibility

# The wrapper treats --directory as relative to the working directory and
# appends the sample ID, so output lands in results/facets/<SAMPLE_ID>
OUT_NAME="facets"
OUT_DIR="$RESULTS_DIR/$OUT_NAME/$SAMPLE_ID"

mkdir -p "$RESULTS_DIR" "$WORKDIR/logs/out" "$WORKDIR/logs/err"
cd "$RESULTS_DIR"

command -v apptainer >/dev/null 2>&1 || {
    echo "[ERROR] apptainer not found" >&2; exit 1; }

for input in "$FACETS_SIF" "$SNP_PILEUP"; do
    [[ -r "$input" ]] || { echo "[ERROR] Missing or unreadable: $input" >&2; exit 1; }
done

# Sanity check: valid gzip + header
gzip -t "$SNP_PILEUP"
echo "[INFO] Pileup header:"
read -r header < <(zcat "$SNP_PILEUP") || true
echo "$header"
echo "[INFO] Pileup lines (incl. header): $(zcat "$SNP_PILEUP" | wc -l)"

apptainer exec --bind /data "$FACETS_SIF" run-facets-wrapper.R \
    --counts-file "$SNP_PILEUP" \
    --sample-id "$SAMPLE_ID" \
    --directory "$OUT_NAME" \
    --genome "$GENOME" \
    --purity-cval "$PURITY_CVAL" \
    --cval "$CVAL" \
    --purity-min-nhet "$MIN_NHET" \
    --min-nhet "$MIN_NHET" \
    --seed "$SEED" \
    --everything

[[ -d "$OUT_DIR" ]] || { echo "[ERROR] Output not found: $OUT_DIR" >&2; exit 1; }

echo "[DONE] FACETS finished: $OUT_DIR"
ls -lh "$OUT_DIR"

