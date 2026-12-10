#!/bin/bash
#SBATCH --job-name=wally
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
#SBATCH --time=05:00:00
#SBATCH --account=class-407009-ws-2026
#SBATCH --output=/data/users/ankunzimana/cancer-genomics-practical2/logs/out/03_%x_%j.out
#SBATCH --error=/data/users/ankunzimana/cancer-genomics-practical2/logs/err/03_%x_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=andy.nkunzimana@students.unibe.ch

set -euo pipefail

# Input files and project directories.
TUMOR="/data/courses/cancergenomics/2026/bam/AD2881.recal.bam"
CONTROL="/data/courses/cancergenomics/2026/bam/AD2882.recal.bam"
WORKDIR="/data/users/ankunzimana/cancer-genomics-practical2"

DELLY_IN="$WORKDIR/results/delly"
MANTA_IN="$WORKDIR/results/manta/results"
OUT_TABLES="$WORKDIR/results/tables"
OUT_WALLY="$WORKDIR/results/wally"

WALLY_SIF="/data/courses/cancergenomics/2026/containers/wally.sif"
REF_FASTA="/data/courses/cancergenomics/2026/references/Homo_sapiens_assembly38.fasta"

DELLY_BCF="$DELLY_IN/delly.somatic.bcf"
MANTA_VCF="$MANTA_IN/variants/somaticSV.vcf.gz"

# Plot settings.
WINDOW=300
PLOT_WIDTH=2400
READ_HEIGHT=4

cd "$WORKDIR"
mkdir -p "$OUT_TABLES" "$OUT_WALLY"

# Load BCFtools if it is not already available.
if ! command -v bcftools >/dev/null 2>&1; then
    module load BCFtools
fi

for executable in bcftools apptainer awk; do
    command -v "$executable" >/dev/null 2>&1 || {
        echo "[ERROR] Required executable not found: $executable" >&2
        exit 1
    }
done

# Check required input files.
for input in "$TUMOR" "$CONTROL" "$REF_FASTA" \
             "$WALLY_SIF" "$DELLY_BCF" "$MANTA_VCF"; do
    if [[ ! -r "$input" ]]; then
        echo "[ERROR] Missing or unreadable input: $input" >&2
        exit 1
    fi
done

# 1. Retain PASS records and recreate their indexes.
bcftools view -f PASS "$DELLY_BCF" \
    -Oz -o "$DELLY_IN/delly.somatic.pass.vcf.gz"

bcftools index -f -t "$DELLY_IN/delly.somatic.pass.vcf.gz"

bcftools view -f PASS "$MANTA_VCF" \
    -Oz -o "$MANTA_IN/somatic.pass.vcf.gz"

bcftools index -f -t "$MANTA_IN/somatic.pass.vcf.gz"

# 2. Create normalized TSV files.
# Columns: chrom1, pos1, chrom2, pos2, type, id.
# Positions remain 1-based until BED generation.

# Delly BND records use CHR2/POS2; other SVs use CHROM/END.
# If CHR2/POS2 are unavailable, try reading the partner from ALT.
# Undefined INFO tags are emitted as "." using bcftools query -u.
bcftools query -u \
    -f '%CHROM\t%POS\t%INFO/CHR2\t%INFO/POS2\t%INFO/END\t%INFO/SVTYPE\t%ID\t%ALT\n' \
    "$DELLY_IN/delly.somatic.pass.vcf.gz" \
| awk -v OFS='\t' '
    function valid_pos(x) {
        return x ~ /^[0-9]+$/ && x > 0
    }

    {
        c1 = $1
        p1 = $2
        type = $6
        id = $7

        if (type == "BND") {
            c2 = $3
            p2 = $4

            if (c2 == "." || c2 == "" || !valid_pos(p2)) {
                n = split($8, parts, /\]|\[/)

                for (i = 1; i <= n; i++) {
                    if (parts[i] ~ /:[0-9]+$/) {
                        k = match(parts[i], /:[0-9]+$/)
                        c2 = substr(parts[i], 1, k - 1)
                        p2 = substr(parts[i], k + 1)
                        break
                    }
                }
            }
        } else {
            c2 = c1
            p2 = $5
        }

        if (c2 == "." || c2 == "" ||
            !valid_pos(p1) || !valid_pos(p2)) {
            print "[ERROR] Invalid Delly coordinates for " id \
                > "/dev/stderr"
            failed = 1
            next
        }

        print c1, p1, c2, p2, type, id
    }

    END {
        if (failed) exit 1
    }
' > "$OUT_TABLES/delly.tsv.tmp"

mv "$OUT_TABLES/delly.tsv.tmp" "$OUT_TABLES/delly.tsv"

# Manta BND records occur as paired records.
# Keep the :0 record using the naming convention observed in this dataset.
# Read the second breakpoint from ALT, splitting on the final colon.
bcftools query \
    -f '%CHROM\t%POS\t%INFO/END\t%INFO/SVTYPE\t%ID\t%ALT\n' \
    "$MANTA_IN/somatic.pass.vcf.gz" \
| awk -v OFS='\t' '
    function valid_pos(x) {
        return x ~ /^[0-9]+$/ && x > 0
    }

    $4 == "BND" {
        if ($5 !~ /:0$/) next

        c2 = ""
        p2 = ""
        n = split($6, parts, /\]|\[/)

        for (i = 1; i <= n; i++) {
            if (parts[i] ~ /:[0-9]+$/) {
                k = match(parts[i], /:[0-9]+$/)
                c2 = substr(parts[i], 1, k - 1)
                p2 = substr(parts[i], k + 1)
                break
            }
        }

        if (c2 == "" || !valid_pos($2) || !valid_pos(p2)) {
            print "[ERROR] Invalid Manta BND coordinates for " $5 \
                > "/dev/stderr"
            failed = 1
            next
        }

        print $1, $2, c2, p2, $4, $5
        next
    }

    {
        if (!valid_pos($2) || !valid_pos($3)) {
            print "[ERROR] Invalid Manta coordinates for " $5 \
                > "/dev/stderr"
            failed = 1
            next
        }

        print $1, $2, $1, $3, $4, $5
    }

    END {
        if (failed) exit 1
    }
' > "$OUT_TABLES/manta.tsv.tmp"

mv "$OUT_TABLES/manta.tsv.tmp" "$OUT_TABLES/manta.tsv"

# 3. Generate exactly two consecutive BED rows per normalized record.
# Do not sort: Wally -s 2 groups rows 1-2, 3-4, and so on.
make_bed () {
    local input="$1"
    local output="$2"

    awk -v OFS='\t' -v w="$WINDOW" '
        function valid_pos(x) {
            return x ~ /^[0-9]+$/ && x > 0
        }

        function start(p, x) {
            x = p - 1 - w
            return x < 0 ? 0 : x
        }

        {
            if (NF != 6 ||
                $1 == "." || $3 == "." ||
                !valid_pos($2) || !valid_pos($4)) {
                print "[ERROR] Invalid normalized TSV row: " $0 \
                    > "/dev/stderr"
                failed = 1
                next
            }

            id = $6
            if (id == "." || id == "") id = "SV_" NR
            gsub(/[^A-Za-z0-9_.-]/, "_", id)

            # Convert to 0-based, half-open BED windows.
            print $1, start($2), $2 + w, id "_left"
            print $3, start($4), $4 + w, id "_paired"
        }

        END {
            if (failed) exit 1
        }
    ' "$input" > "${output}.tmp"

    mv "${output}.tmp" "$output"
}

make_bed "$OUT_TABLES/delly.tsv" "$OUT_TABLES/delly.bed"
make_bed "$OUT_TABLES/manta.tsv" "$OUT_TABLES/manta.bed"

# 4. Plot paired breakpoint windows for tumor and matched control.
# BED/TSV stay in results/tables; figures go to results/wally/<tool>.
for tool in delly manta; do
    bed="$OUT_TABLES/$tool.bed"
    out="$OUT_WALLY/$tool"

    lines=$(wc -l < "$bed")

    if (( lines == 0 )); then
        echo "[WARNING] No records to visualize for $tool"
        continue
    fi

    if (( lines % 2 != 0 )); then
        echo "[ERROR] Odd number of BED rows: $bed" >&2
        exit 1
    fi

    mkdir -p "$out"

    echo "[INFO] $tool: $((lines / 2)) paired plots"
    echo "[INFO] Breakpoint window: ±${WINDOW} bp"
    echo "[INFO] Output directory: $out"

    (
        cd "$out"

        apptainer exec --bind /data "$WALLY_SIF" wally region \
            -cup \
            -s 2 \
            -x "$PLOT_WIDTH" \
            --rdheight "$READ_HEIGHT" \
            -R "$bed" \
            -g "$REF_FASTA" \
            "$TUMOR" "$CONTROL" \
            > wally.stdout.log \
            2> wally.stderr.log
    )
done

echo "[DONE] Wally analysis completed: $OUT_WALLY"

